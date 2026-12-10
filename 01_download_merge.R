source("R/core.R")
run_step("01_download_merge", {
  validate_protocol()
  # This gate precedes any participant-data download, as explicitly requested.
  if(config$mortality_year==2022L && config$mortality_access=="public") {
    need(config$mortality_public_2022_verified,
      paste("2022_PUBLIC_LMF_UNAVAILABLE: official NCHS page checked",config$source_checked,
      "lists 2019 public-use and 2022 restricted-use (RDC). No 2022 public file/codebook exists in the verified release. No substitution to 2019. Source:",config$mortality_landing))
  }
  audit_gate(c("mortality_release","mortality_codes"))
  source("adapters/mortality.R")
  ensure_mortality_files(config$cycles)
  raw<-read_mortality_raw(config$mortality_data,config$cycles)
  m<-classify_lmf_2019(raw,"main");unique_key(m)
  saveRDS(m,"data/derived/01_mortality_main.rds")
  source("R/preflight_sample.R")
  run_step("01_preflight_sample",audit_early_sample(m))
  source("R/construct.R")
  source("adapters/harmonize.R")
  d<-harmonize(); unique_key(d)
  require_cols(d,c("cycle","SDMVSTRA","SDMVPSU","WTDRD1","DR1DRSTZ","age"))
  validate_analysis_scope(d,config$primary_outcomes,"main")
  d$weight<-pooled_diet_weight(d,"main")
  require_cols(m,c("SEQN","eligible","all_death","cvd_death","followup_months","cause_known"))
  need(all(na.omit(m$all_death)%in%0:1)&&all(na.omit(m$cvd_death)%in%0:1),"Invalid outcome codes")
  need(!any(m$cvd_death==1 & m$all_death!=1,na.rm=TRUE),"CVD event without all-cause event")
  unknown_cause<-sum(m$eligible==1&m$all_death==1&!m$cause_known,na.rm=TRUE)
  if(unknown_cause>0)log_event("01_mortality","EXCLUDED_FROM_COMMON_SAMPLE",paste(unknown_cause,"deaths have unavailable causes; cvd_death remains NA and they are not classified as non-CVD"))
  need(!any(m$followup_months<0,na.rm=TRUE),"Negative follow-up requires source review")
  log_event("01_mortality","MISSING_RETAINED",paste(sum(m$eligible==1&is.na(m$followup_months)),"eligible records missing examination follow-up; excluded separately by analysis sample rules"))
  zero_followup<-sum(m$eligible==1&m$followup_months==0,na.rm=TRUE)
  if(zero_followup>0)log_event("01_mortality","EXCLUDED_FROM_COMMON_SAMPLE",paste(zero_followup,"eligible records have official zero-month follow-up; excluded by positive-followup domain rule, no epsilon added"))
  d<-join_strict(d,m); source('R/milestone_audit.R'); audit_variables(d); saveRDS(d,"data/derived/01_merged.rds")
})
