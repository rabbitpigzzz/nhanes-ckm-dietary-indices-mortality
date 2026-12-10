# Early feasibility only. This is not the seven-index common analysis sample.
cached_download <- function(url,path,type) {
  if(file.exists(path)) {
    need(file.exists("logs/downloads.csv"),paste("Cache without provenance:",path))
    log<-read.csv("logs/downloads.csv",stringsAsFactors=FALSE)
    r<-log[log$url==url&log$path==path,,drop=FALSE]
    need(nrow(r)>0&&identical(tail(r$sha256,1),digest::digest(file=path,algo="sha256")),paste("Cache checksum mismatch:",path))
  } else download_checked(url,path,type)
  invisible(path)
}
audit_early_sample <- function(mortality) {
  all<-list();spec<-list(DEMO=c("SEQN","RIDAGEYR","SDMVSTRA","SDMVPSU"),DR1TOT=c("SEQN","DR1DRSTZ","WTDRD1","DR1TKCAL"))
  for(cycle in config$cycles) {
    suffix<-LETTERS[4L+(cycle-2005L)/2L]
    tables<-list()
    for(kind in names(spec)) {
      name<-paste0(kind,"_",suffix)
      base<-sprintf("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%d/DataFiles/%s",cycle,name)
      doc<-paste0("metadata/codebooks/",name,".htm")
      cached_download(paste0(base,".htm"),doc,"html")
      txt<-paste(readLines(doc,warn=FALSE),collapse=" ")
      need(all(vapply(spec[[kind]],function(v)grepl(v,txt,fixed=TRUE),logical(1))),paste("Codebook field missing:",name))
      path<-paste0("data/raw/",cycle,"/",name,".xpt")
      cached_download(paste0(base,".xpt"),path,"xpt")
      d<-as.data.frame(haven::read_xpt(path));unique_key(d);require_cols(d,spec[[kind]],name)
      tables[[kind]]<-d[spec[[kind]]]
    }
    d<-join_strict(tables$DEMO,tables$DR1TOT)
    d$cycle<-cycle;all[[as.character(cycle)]]<-d
    log_event("01_preflight_sample","CYCLE_READY",paste(cycle,nrow(d),"demographic records; age and day-one fields checked against codebooks"))
  }
  d<-do.call(rbind,all);unique_key(d)
  need(setequal(d$SEQN,mortality$SEQN),"DEMO and mortality participant identifiers differ")
  d<-join_strict(d,mortality);d$weight<-pooled_diet_weight(d,"main")
  steps<-list();keep<-rep(TRUE,nrow(d))
  add<-function(label,test) {
    before<-sum(keep);keep<<-keep&!is.na(test)&test
    steps[[length(steps)+1L]]<<-data.frame(step=label,n=sum(keep),excluded=before-sum(keep),all_deaths=sum(d$all_death[keep],na.rm=TRUE),cvd_deaths=sum(d$cvd_death[keep],na.rm=TRUE),scope="preflight_only_not_common_diet_sample")
  }
  add("all_demographic_records",rep(TRUE,nrow(d)))
  add("age_30_79",d$RIDAGEYR>=30&d$RIDAGEYR<=79)
  add("reliable_day1",d$DR1DRSTZ==1)
  add("positive_day1_weight_valid_design",is.finite(d$WTDRD1)&d$WTDRD1>0&!is.na(d$SDMVSTRA)&!is.na(d$SDMVPSU))
  add("mortality_eligible",d$eligible==1)
  add("known_outcomes_positive_followup",complete.cases(d[c("all_death","cvd_death","followup_months")])&d$followup_months>0)
  csv_out(do.call(rbind,steps),"preflight_sample_flow")
  bycycle<-do.call(rbind,lapply(config$cycles,function(cyc) {
    ix<-keep&d$cycle==cyc
    data.frame(cycle=cyc,n=sum(ix),all_deaths=sum(d$all_death[ix]),cvd_deaths=sum(d$cvd_death[ix]),max_followup_months=max(d$followup_months[ix]),scope="preflight_only_not_common_diet_sample")
  }))
  csv_out(bycycle,"preflight_by_cycle")
  d$preflight_domain<-keep;saveRDS(d,"data/derived/01_preflight_population.rds")
  invisible(d)
}
