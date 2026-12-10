# Official 2019 public LMF codebook, pp 1-3; see metadata/mortality_evidence.md.
# Heart disease and cerebrovascular disease form ONE combined CVD endpoint.
validate_protocol <- function() {
  need(identical(config$primary_outcomes,c("all_death","cvd_death")),"Only two primary outcomes are permitted")
  need(identical(config$cvd_codes,c("001","005")),"CVD must combine 001 and 005; heart-only CVD is prohibited")
  need(identical(config$cycles,seq(2005L,2013L,2L)),"Primary analysis must use NHANES 2005-2014")
  need(identical(config$extension_cycles,seq(2005L,2017L,2L))&&identical(config$extension_outcomes,"all_death"),"2005-2018 extension is all-cause mortality only")
  need(config$mortality_year==2019L&&identical(config$mortality_access,"public"),"Protocol requires 2019 public-use LMF")
}
validate_analysis_scope <- function(d,outcomes,scope=c("main","extended_allcause")) {
  scope<-match.arg(scope);require_cols(d,"cycle")
  years<-suppressWarnings(as.integer(as.character(d$cycle)))
  need(!anyNA(years),"Unknown survey cycle")
  allowed<-if(scope=="main") config$cycles else config$extension_cycles
  need(all(years%in%allowed),paste("Survey cycles outside",scope,"scope"))
  need(length(outcomes)>0&&!anyDuplicated(outcomes)&&all(outcomes%in%config$primary_outcomes),"Unsupported outcome: cerebrovascular mortality is not a separate endpoint")
  if(scope=="extended_allcause")need(identical(outcomes,"all_death"),"Extended 2005-2018 analysis cannot fit CVD or separate cerebrovascular mortality")
  if("cvd_death"%in%outcomes)need(all(years<=2013L),"005 unavailable in 2015-2018 public LMF; CVD scope rejected")
  invisible(TRUE)
}
classify_lmf_2019 <- function(raw,scope=c("main","extended_allcause")) {
  scope<-match.arg(scope)
  outcomes<-if(scope=="main")config$primary_outcomes else config$extension_outcomes
  validate_analysis_scope(raw,outcomes,scope)
  require_cols(raw,c("SEQN","cycle","ELIGSTAT","MORTSTAT","UCOD_LEADING","PERMTH_EXM"))
  unique_key(raw)
  need(is.character(raw$UCOD_LEADING),"UCOD_LEADING must be a character field preserving 001/005; do not guess numeric recodes")
  need(all(!is.na(raw$ELIGSTAT)&raw$ELIGSTAT%in%1:3),"Unknown ELIGSTAT code")
  eligible<-raw$ELIGSTAT==1L
  need(all(!is.na(raw$MORTSTAT[eligible])&raw$MORTSTAT[eligible]%in%0:1),"Unknown eligible mortality status")
  dead<-eligible & !is.na(raw$MORTSTAT) & raw$MORTSTAT==1L
  alive<-eligible & !is.na(raw$MORTSTAT) & raw$MORTSTAT==0L
  code<-trimws(raw$UCOD_LEADING)
  known_codes<-sprintf("%03d",1:10)
  supplied<-!is.na(code)&nzchar(code)
  need(all(code[supplied]%in%known_codes),"Unknown UCOD_LEADING code")
  need(!any(alive&supplied),"Cause code present for assumed-alive participant; source review required")
  early<-as.integer(as.character(raw$cycle))<=2013L
  need(!any(dead&!early&supplied&!code%in%c("001","002","010")),"Unexpected fine cause code in late-cycle 2019 public LMF")
  result<-data.frame(SEQN=raw$SEQN,eligible=as.integer(eligible),all_death=ifelse(eligible,as.integer(dead),NA_integer_),followup_months=ifelse(eligible,raw$PERMTH_EXM,NA_real_))
  if(scope=="main") {
    # Missing causes remain unknown. The common CVD sample excludes them.
    result$cause_known<-alive | (dead&supplied)
    result$cvd_death<-NA_integer_
    result$cvd_death[alive]<-0L
    result$cvd_death[dead&supplied]<-as.integer(code[dead&supplied]%in%config$cvd_codes)
  }
  # In the extension there is intentionally no CVD outcome column at all.
  result
}
pooled_diet_weight <- function(d,scope=c("main","extended_allcause")) {
  scope<-match.arg(scope)
  require_cols(d,c("cycle","WTDRD1"))
  cycles<-if(scope=="main")config$cycles else config$extension_cycles
  need(setequal(as.integer(as.character(unique(d$cycle))),cycles),paste("Missing or extra cycles for",scope,"weight denominator"))
  d$WTDRD1/length(cycles)
}
