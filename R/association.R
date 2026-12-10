tidy_survey_cox <- function(fit, df) {
  b<-coef(fit); se<-sqrt(diag(vcov(fit)))
  need(all(is.finite(b))&&all(is.finite(se)&se>0),"Nonestimable Cox coefficients; no silent term dropping")
  need(df>0,"Nonpositive survey residual degrees of freedom")
  crit<-qt(.975,df)
  data.frame(term=names(b),beta=unname(b),se=unname(se),hr=exp(b),lower=exp(b-crit*se),upper=exp(b+crit*se),p=2*pt(-abs(b/se),df),df=df,row.names=NULL)
}
fit_associations <- function(design, label="main", include_fg=TRUE, outcomes=config$primary_outcomes, scope="main") {
  design$variables<-droplevels(design$variables)
  d<-design$variables
  validate_analysis_scope(d,outcomes,scope)
  if(include_fg)need("cvd_death"%in%outcomes&&scope=="main","Fine-Gray requires primary combined CVD scope")
  need(all(complete.cases(d[c(all_covariates,paste0(config$indices,"_z"),paste0(config$indices,"_q"))])),"Association sample differs by variable")
  results<-list(); ph<-list(); interactions<-list(); models<-list()
  for(k in config$indices) for(outcome in outcomes) for(model in c("A","B")) {
    covs<-association_covariates
    if(model=="B") covs<-c(covs,"ckm_stage")
    for(scale in c("z","q")) {
      exposure<-paste0(k,"_",scale); terms<-c(exposure,covs)
      form<-model_formula(outcome,terms,start="entry_months"%in%names(d))
      fit<-survey::svycoxph(form,design=design,x=TRUE,y=TRUE,model=TRUE,na.action=na.fail)
      tab<-tidy_survey_cox(fit,survey::degf(design))
      tab<-tab[startsWith(tab$term,exposure),,drop=FALSE]
      tab$index<-k; tab$outcome<-outcome;tab$model<-model;tab$scale<-scale;tab$analysis<-label;tab$estimand<-"cause_specific_HR"
      id<-paste(label,k,outcome,model,scale,sep="__")
      results[[id]]<-tab;models[[id]]<-fit
      # cox.zph uses the weighted fitted Cox model, but its reference test is
      # NOT design-adjusted. Export its scope explicitly; never claim otherwise.
      zph<-survival::cox.zph(fit,transform="km",terms=TRUE)
      zz<-as.data.frame(zph$table); zz$term<-rownames(zz);rownames(zz)<-NULL
      zz$fit<-id;zz$test_scope<-"weighted_Schoenfeld_diagnostic_not_design_adjusted"
      ph[[id]]<-zz
    }
    if(model=="B") {
      interaction<-paste0(k,"_z:ckm_stage")
      fit_i<-survey::svycoxph(model_formula(outcome,c(paste0(k,"_z"),covs,interaction),start="entry_months"%in%names(d)),design=design,na.action=na.fail)
      test<-survey::regTermTest(fit_i,reformulate(interaction),method="Wald")
      interactions[[paste(k,outcome)]]<-data.frame(index=k,outcome=outcome,p=as.numeric(test$p),analysis=label)
    }
  }
  res<-do.call(rbind,results);res$q_primary<-NA_real_;res$q_sensitivity<-NA_real_;res$scope<-scope
  primary<-res$model=="B"&res$scale=="z"&res$estimand=="cause_specific_HR"
  need(sum(primary)==length(config$indices)*length(outcomes),"Incomplete index-by-outcome FDR family")
  if(scope=="main")res$q_primary[primary]<-p.adjust(res$p[primary],method="BH") else res$q_sensitivity[primary]<-p.adjust(res$p[primary],method="BH")
  inter<-do.call(rbind,interactions); inter$q_interaction<-p.adjust(inter$p,"BH")
  fg<-NULL
  if(include_fg) fg<-fit_finegray(d,label)
  list(associations=res,ph=do.call(rbind,ph),interactions=inter,models=models,finegray=fg)
}
fit_finegray <- function(d,label="main") {
  validate_analysis_scope(d,config$primary_outcomes,"main")
  need(!"entry_months"%in%names(d),"Fine-Gray delayed-entry sensitivity not enabled; cause-specific landmark models remain available")
  d$event_state<-factor(ifelse(d$cvd_death==1,"cvd",ifelse(d$all_death==1,"other","censor")),levels=c("censor","cvd","other"))
  terms<-unique(c(paste0(config$indices,"_z"),paste0(config$indices,"_q"),association_covariates,"ckm_stage","SEQN","SDMVSTRA","SDMVPSU","cycle"))
  # These variables are carried through expansion. They are NOT fitted jointly.
  form<-reformulate(c(setdiff(terms,"cycle"),"strata(cycle)"),response="survival::Surv(followup_months,event_state)")
  strata<-survival::strata
  environment(form)<-environment()
  expanded<-survival::finegray(form,data=d,weights=weight,etype="cvd",id=SEQN,na.action=na.fail)
  expanded$cycle<-d$cycle[match(expanded$SEQN,d$SEQN)]
  # finegray's fgwt ALREADY contains input survey weights.
  expanded$weight<-expanded$fgwt
  des<-design_of(expanded)
  ans<-list()
  for(k in config$indices) for(model in c("A","B")) for(scale in "z") {
    covs<-c(association_covariates,if(model=="B")"ckm_stage")
    expo<-paste0(k,"_",scale)
    f<-reformulate(c(expo,covs),response="survival::Surv(fgstart,fgstop,fgstatus)")
    fit<-survey::svycoxph(f,design=des,na.action=na.fail)
    tab<-tidy_survey_cox(fit,survey::degf(des))
    tab<-tab[startsWith(tab$term,expo),,drop=FALSE]
    tab$index<-k;tab$model<-model;tab$scale<-scale;tab$analysis<-label
    tab$estimand<-"Fine_Gray_subdistribution_HR"
    tab$variance_note<-"survey_linearization_conditional_on_estimated_censoring_weights"
    ans[[paste(k,model,scale)]]<-tab
  }
  do.call(rbind,ans)
}
