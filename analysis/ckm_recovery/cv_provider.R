# Existing CV pipeline with an optional fold-specific imputed data provider.
cv_compare_recovery <- function(d,fold=NULL,outcomes=config$primary_outcomes,fold_se=TRUE,fold_data=NULL,shared_preprocessing=NULL) {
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
      source_data<-if(is.null(fold_data))d else attach_diet_inputs(fold_data[[as.character(fold_i)]])
      need(identical(source_data$SEQN,d$SEQN),"MI fold sample IDs differ")
      train<-source_data[fold!=fold_i,,drop=FALSE];test<-source_data[fold==fold_i,,drop=FALSE];ix<-which(fold==fold_i)
      cached<-NULL; cachekey<-as.character(fold_i)
      if(!is.null(shared_preprocessing)){
        protected<-unique(c('SEQN','cycle','weight','followup_months','all_death','cvd_death',intersect('bootstrap_frequency',names(train)),names(cached_input('data/derived/03_score_inputs.rds'))))
        fingerprint<-digest::digest(list(train[protected],test[protected],config$prediction_times),algo='sha256')
        if(exists(cachekey,shared_preprocessing,inherits=FALSE)){cached<-get(cachekey,shared_preprocessing,inherits=FALSE);need(identical(fingerprint,cached$fingerprint),'MI shared preprocessing inputs changed')}
      }
      if(is.null(cached)){scored<-fold_diet_scores(train,test);train<-scored$train;test<-scored$test
        if(!is.null(shared_preprocessing))cached<-list(fingerprint=fingerprint,train_scores=train[config$indices],test_scores=test[config$indices],ipcw=list())
      } else {train[config$indices]<-cached$train_scores;test[config$indices]<-cached$test_scores}
      for(j in seq_len(J)) {
        audit_context$last<-list(model='shared IPCW',fold=fold_i,event=outcome,N=nrow(train),CVD_events=sum(train$cvd_death),PSUs=length(unique(psukey(train))),zero_levels='',stage='IPCW')
        obskey<-paste(outcome,j,sep=':')
        o<-if(!is.null(cached)&&!is.null(cached$ipcw[[obskey]]))cached$ipcw[[obskey]] else ipcw_at(train,test,config$prediction_times[j],outcome)
        if(!is.null(cached))cached$ipcw[[obskey]]<-o
        for(name in names(o))obs[[j]][[name]][ix]<-o[[name]]
      }
      if(!is.null(shared_preprocessing))assign(cachekey,cached,shared_preprocessing)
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
    metrics<-do.call(rbind,lapply(names(preds),function(k){audit_context$last<-list(model=k,fold=NA_integer_,event=outcome,N=nrow(d),CVD_events=sum(d$cvd_death),PSUs=length(unique(psukey(d))),zero_levels='',stage='metrics/calibration');evaluate_predictions(d,preds[[k]],obs,outcome)}));rownames(metrics)<-names(preds)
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
