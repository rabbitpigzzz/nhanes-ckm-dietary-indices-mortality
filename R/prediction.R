source('R/diet_preprocessing.R')
# Internal validation is by survey PSU. All models use exactly the same folds.
assign_folds <- function(d, K=config$folds) {
  key<-interaction(d$cycle,d$SDMVSTRA,d$SDMVPSU,drop=TRUE)
  strata<-interaction(d$cycle,d$SDMVSTRA,drop=TRUE)
  out<-integer(nrow(d))
  for(s in unique(strata)) {
    ids<-unique(key[strata==s]); need(length(ids)>=2,"A survey stratum has fewer than two PSUs")
    f<-sample(rep(seq_len(K),length.out=max(K,length(ids))))[seq_along(ids)]
    out[strata==s]<-f[match(key[strata==s],ids)]
  }
  need(setequal(unique(out),seq_len(K)),"Missing cross-validation fold")
  out
}
fit_weighted_cox <- function(train,event,terms) {
  train$weight<-train$weight/mean(train$weight)
  fit_once<-function(control=NULL){warnings<-character();f<-withCallingHandlers(survival::coxph(model_formula(event,terms),data=train,weights=weight,ties="breslow",x=TRUE,y=TRUE,model=TRUE,na.action=na.fail,singular.ok=FALSE,control=if(is.null(control))survival::coxph.control() else control),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')});list(fit=f,warnings=warnings)}
  first<-fit_once();bad<-grepl('infinite|converg',first$warnings)
  if(any(bad)) {
    # Retry only an identifiable candidate model. A categorical level with no
    # events remains a genuine sparse-data failure; never regularize/drop it.
    zero_level<-any(vapply(intersect(terms,names(train)),function(v){x<-train[[v]];if(!is.factor(x)&&!is.logical(x))return(FALSE);n<-table(x);e<-tapply(train[[event]],x,sum);any(n>0&!is.na(e)&e==0)},logical(1)))
    if(zero_level)stop(paste(first$warnings[bad],collapse='; '),call.=FALSE)
    second<-fit_once(survival::coxph.control(eps=1e-11,iter.max=100))
    need(!length(second$warnings),'Equivalent numerical retry still warned; retain failure')
    f<-second$fit;orig<-first$fit
    need(all(is.finite(coef(f)))&&all(is.finite(vcov(f))),'Numerical retry nonestimable')
    need(max(abs(f$linear.predictors-orig$linear.predictors))<1e-5,'Numerical retry changed linear predictions beyond equivalence tolerance')
    need(abs(f$loglik[2]-orig$loglik[2])<1e-6*(1+abs(orig$loglik[2])),'Numerical retry changed likelihood beyond equivalence tolerance')
    attr(f,'numerical_retry')<-list(original_warning=first$warnings,max_beta_difference=max(abs(coef(f)-coef(orig))),max_lp_difference=max(abs(f$linear.predictors-orig$linear.predictors)),eps=1e-11,iter.max=100)
  } else {f<-first$fit;if(length(first$warnings))for(w in first$warnings)warning(w,call.=FALSE)}
  need(all(is.finite(coef(f))),"Prediction Cox failed or nonestimable")
  f
}

predict_absolute <- function(train,test,terms,outcome,times=config$prediction_times) {
  if(outcome=="all_death") {
    f<-fit_weighted_cox(train,"all_death",terms)
    bh<-survival::basehaz(f,centered=FALSE)
    lp<-as.numeric(predict(f,test,type="lp",reference="zero"))
    H<-c(0,bh$hazard)[findInterval(times,bh$time)+1L]
    risk<-1-exp(-outer(exp(lp),H))
    return(list(risk=risk,score=risk[,length(times)]))
  }
  train$other_death<-as.integer(train$all_death==1&train$cvd_death==0)
  f1<-fit_weighted_cox(train,"cvd_death",terms)
  f2<-fit_weighted_cox(train,"other_death",terms)
  h1<-survival::basehaz(f1,centered=FALSE);h2<-survival::basehaz(f2,centered=FALSE)
  tt<-sort(unique(c(h1$time,h2$time))); tt<-tt[tt<=max(times)]
  H1<-c(0,h1$hazard)[findInterval(tt,h1$time)+1L]
  H2<-c(0,h2$hazard)[findInterval(tt,h2$time)+1L]
  dh1<-diff(c(0,H1));dh2<-diff(c(0,H2))
  r1<-exp(predict(f1,test,type="lp",reference="zero"));r2<-exp(predict(f2,test,type="lp",reference="zero"))
  # Integrate both hazards, yielding CVD CIF; 1-S_CVD is not a CVD risk.
  S<-rep(1,nrow(test));F<-rep(0,nrow(test));risk<-matrix(0,nrow(test),length(times))
  j<-1L
  for(a in seq_along(tt)) {
    while(j<=length(times)&&times[j]<tt[a]) {risk[,j]<-F;j<-j+1L}
    z1<-r1*dh1[a];z2<-r2*dh2[a];z<-z1+z2
    inc<-ifelse(z>0,-expm1(-z)*z1/pmax(z,.Machine$double.eps),0)
    F<-F+S*inc;S<-S*exp(-z)
  }
  while(j<=length(times)) {risk[,j]<-F;j<-j+1L}
  list(risk=risk,score=risk[,length(times)])
}
censor_survival <- function(train,test,t,left=FALSE) {
  ans<-rep(NA_real_,nrow(test))
  for(cyc in unique(test$cycle)) {
    a<-train[train$cycle==cyc,,drop=FALSE];idx<-which(test$cycle==cyc)
    need(nrow(a)>0,paste("No training censoring sample in cycle",cyc))
    need(max(a$followup_months)>=max(t[idx]),paste("No follow-up support in cycle",cyc,"for requested prediction horizon; never extrapolate 5-year scores"))
    km<-survival::survfit(survival::Surv(followup_months,1-all_death)~1,data=a,weights=weight)
    # Left limit for event observations; right-continuous G(t) for survivors.
    ii<-findInterval(t[idx],km$time)
    if(left) ii<-ii-as.integer(ii>0L & t[idx]==km$time[pmax(1L,ii)])
    ans[idx]<-c(1,km$surv)[ii+1L]
  }
  need(all(is.finite(ans)&ans>0),"Censoring positivity violated; IPCW undefined")
  ans
}
ipcw_at <- function(train,test,t,outcome) {
  event<-test$all_death==1 & test$followup_months<=t
  survivor<-test$followup_months>t
  case<-event & test[[outcome]]==1
  control<-survivor | (outcome=="cvd_death" & event & test$cvd_death==0)
  g<-rep(1,nrow(test))
  if(any(event)) g[event]<-censor_survival(train,test[event,,drop=FALSE],test$followup_months[event],TRUE)
  if(any(survivor)) g[survivor]<-censor_survival(train,test[survivor,,drop=FALSE],rep(t,sum(survivor)),FALSE)
  list(y=as.integer(case),case=case,control=control,w=test$weight/g*as.integer(case|control))
}
weighted_auc <- function(p,case,control,w) {
  need(sum(w[case])>0&&sum(w[control])>0,"AUC requires events and controls")
  a<-aggregate(w[control],list(score=p[control]),sum);a<-a[order(a$score),]
  cs<-c(0,cumsum(a$x));hi<-findInterval(p[case],a$score)
  equal<-hi>0 & p[case]==a$score[pmax(1,hi)]
  lo<-hi-as.integer(equal)
  credit<-(cs[lo+1L]+cs[hi+1L])/2
  sum(w[case]*credit)/(sum(w[case])*sum(w[control]))
}
evaluate_predictions <- function(d,pred,ipcw,outcome) {
  last<-length(config$prediction_times); pp<-pred$risk[,last]; obs<-ipcw[[last]]
  need(all(is.finite(pp)&pp>=0&pp<=1),"Invalid absolute risk predictions")
  brier<-vapply(seq_along(config$prediction_times),function(j)sum(ipcw[[j]]$w*(ipcw[[j]]$y-pred$risk[,j])^2)/sum(d$weight),numeric(1))
  ibs<-sum(diff(config$prediction_times)*(head(brier,-1)+tail(brier,-1))/2)/config$horizon
  dd<-data.frame(t=pmin(d$followup_months,config$horizon),event=as.integer(d[[outcome]]==1&d$followup_months<=config$horizon),score=pred$score,w=d$weight)
  cc<-survival::concordance(survival::Surv(t,event)~score,data=dd,weights=w,reverse=TRUE)$concordance
  keep<-obs$w>0; cal<-data.frame(y=obs$y[keep],lp=qlogis(pmin(1-1e-8,pmax(1e-8,pp[keep]))),w=obs$w[keep])
  cal$w<-cal$w/mean(cal$w)
  cf<-glm(y~lp,data=cal,weights=w,family=quasibinomial(),start=c(0,1),control=glm.control(maxit=100,epsilon=1e-10))
  need(cf$converged&&all(is.finite(coef(cf))),"Calibration fit did not converge")
  slope<-coef(cf)[["lp"]]
  c(C_index=cc,AUC5=weighted_auc(pp,obs$case,obs$control,obs$w),Brier5=tail(brier,1),IBS=ibs,calibration_slope=slope,calibration_intercept=unname(coef(cf)[1]))
}
cv_compare <- function(d,fold=NULL,outcomes=config$primary_outcomes,fold_se=TRUE) {
  validate_analysis_scope(d,config$primary_outcomes,"main")
  if(is.null(fold)) fold<-assign_folds(d)
  need(length(fold)==nrow(d),"Invalid fold vector")
  d<-attach_diet_inputs(d)
  key<-interaction(d$cycle,d$SDMVSTRA,d$SDMVPSU,drop=TRUE);need(all(tapply(fold,key,function(z)length(unique(z)))==1),'PSU crossed CV folds')
  n<-nrow(d);J<-length(config$prediction_times)
  outputs<-list();predictions<-list();observations<-list()
  for(outcome in outcomes) {
    preds<-lapply(c("Base",config$indices),function(x)list(risk=matrix(NA_real_,n,J),score=rep(NA_real_,n)))
    names(preds)<-c("Base",config$indices)
    obs<-lapply(seq_len(J),function(j)list(y=integer(n),case=rep(FALSE,n),control=rep(FALSE,n),w=numeric(n)))
    for(fold_i in sort(unique(fold))) {
      train<-d[fold!=fold_i,,drop=FALSE];test<-d[fold==fold_i,,drop=FALSE];ix<-which(fold==fold_i)
      scored<-fold_diet_scores(train,test);train<-scored$train;test<-scored$test
      for(j in seq_len(J)) {
        o<-ipcw_at(train,test,config$prediction_times[j],outcome)
        for(name in names(o))obs[[j]][[name]][ix]<-o[[name]]
      }
      for(model in names(preds)) {
        # Both empirical score cutpoints and SD are fitted exclusively on training subjects.
        terms<-clinical_covariates
        if(model!="Base") {
          mu<-wmean(train[[model]],train$weight);sd<-wsd(train[[model]],train$weight)
          need(is.finite(sd)&&sd>0,paste("Training index SD invalid:",model))
          train$diet_z<-config$direction[[model]]*(train[[model]]-mu)/sd
          test$diet_z<-config$direction[[model]]*(test[[model]]-mu)/sd
          terms<-c(terms,"diet_z")
        }
        pp<-predict_absolute(train,test,terms,outcome)
        preds[[model]]$risk[ix,]<-pp$risk;preds[[model]]$score[ix]<-pp$score
      }
    }
    metrics<-do.call(rbind,lapply(preds,function(p)evaluate_predictions(d,p,obs,outcome)))
    base<-metrics["Base",];tab<-data.frame(model=rownames(metrics),outcome=outcome,metrics,row.names=NULL)
    tab$delta_C_index<-tab$C_index-base["C_index"]
    tab$delta_AUC5<-tab$AUC5-base["AUC5"]
    tab$delta_Brier5<-base["Brier5"]-tab$Brier5
    tab$relative_IBS_improvement<-(base["IBS"]-tab$IBS)/base["IBS"]
    tab$continuous_NRI<-tab$IDI<-0
    obs5<-obs[[J]];cases<-obs5$case;controls<-obs5$control
    for(model in config$indices) {
      delta<-preds[[model]]$risk[,J]-preds$Base$risk[,J]
      i<-match(model,tab$model)
      tab$continuous_NRI[i]<-wmean(sign(delta[cases]),obs5$w[cases])-wmean(sign(delta[controls]),obs5$w[controls])
      tab$IDI[i]<-wmean(delta[cases],obs5$w[cases])-wmean(delta[controls],obs5$w[controls])
    }
    tab$delta_IBS<-base['IBS']-tab$IBS
    # Paired fold-specific increments; descriptive SE across 5 validation folds.
    if(fold_se){fm<-lapply(sort(unique(fold)),function(ff){ix<-which(fold==ff);oo<-lapply(obs,function(z)lapply(z,`[`,ix));mm<-do.call(rbind,lapply(preds,function(z)evaluate_predictions(d[ix,],list(risk=z$risk[ix,,drop=FALSE],score=z$score[ix]),oo,outcome)));mm[,c('C_index','AUC5','Brier5','IBS'),drop=FALSE]-matrix(mm['Base',c('C_index','AUC5','Brier5','IBS')],nrow(mm),4,byrow=TRUE)})
    for(mt in c('C_index','AUC5','Brier5','IBS'))tab[[paste0('CV_SE_',mt)]]<-vapply(tab$model,function(m)sd(vapply(fm,function(x)x[m,mt],numeric(1)))/sqrt(length(fm)),numeric(1))
    }
    tab$validation<-"5_fold_PSU_grouped_cross_validation"
    tab$c_index_definition<-if(outcome=="cvd_death")"60_month_cause_specific_Harrell_competing_death_censored" else "60_month_Harrell"
    outputs[[outcome]]<-tab;predictions[[outcome]]<-preds;observations[[outcome]]<-obs
  }
  list(metrics=do.call(rbind,outputs),fold=fold,predictions=predictions,observations=observations)
}
