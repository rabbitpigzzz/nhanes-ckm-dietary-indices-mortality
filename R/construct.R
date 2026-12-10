egfr_2021 <- function(creatinine_mg_dl, age, female) {
  need(all(na.omit(creatinine_mg_dl)>0),"Nonpositive creatinine")
  k<-ifelse(female,0.7,0.9); a<-ifelse(female,-0.241,-0.302)
  142*pmin(creatinine_mg_dl/k,1)^a*pmax(creatinine_mg_dl/k,1)^(-1.2)*0.9938^age*ifelse(female,1.012,1)
}
ckm_assign <- function(d) {
  # Component phenotypes must be derived with reviewed definitions, including
  # PREVENT eligibility, medication classes, metabolic syndrome and CVD proxies.
  cols<-c("adiposity_or_prediabetes","metabolic_risk","ckd_moderate_high","ckd_very_high","high_predicted_cvd","clinical_cvd")
  require_cols(d,cols)
  need(all(vapply(d[cols],is.logical,logical(1))),"CKM flags must be logical TRUE/FALSE/NA, not recoded numbers")
  # Conservative classification: lower stages require exclusion of higher stages.
  s1<-d$adiposity_or_prediabetes
  s2<-d$metabolic_risk|d$ckd_moderate_high
  s3<-d$ckd_very_high|d$high_predicted_cvd
  s4<-d$clinical_cvd
  s<-rep(NA_integer_,nrow(d))
  s[which(!s4 & !s3 & !s2 & !s1)]<-0L
  s[which(!s4 & !s3 & !s2 & s1)]<-1L
  s[which(!s4 & !s3 & s2)]<-2L
  s[which(!s4 & s3)]<-3L
  s[which(s4)]<-4L
  d$ckm_stage<-factor(s,levels=0:4)
  d$ckm_0_3<-ifelse(is.na(s),NA,s<=3)
  d$ckm_1_4<-ifelse(is.na(s),NA,s>=1)
  d
}
standardize_indices <- function(d, ref=d) {
  constants<-list()
  for(k in config$indices) {
    x<-config$direction[[k]]*ref[[k]]
    mu<-wmean(x,ref$weight); sd<-wsd(x,ref$weight)
    need(is.finite(sd)&&sd>0,paste("Zero/invalid SD:",k))
    cuts<-wquantile(x,ref$weight,c(.25,.5,.75))
    need(length(unique(cuts))==3L,paste("Tied quartile cutpoints:",k,"; do not split identical scores with ntile"))
    d[[paste0(k,"_z")]]<-(config$direction[[k]]*d[[k]]-mu)/sd
    d[[paste0(k,"_q")]]<-cut(config$direction[[k]]*d[[k]],c(-Inf,cuts,Inf),labels=paste0("Q",1:4),include.lowest=TRUE)
    need(all(table(d[[paste0(k,"_q")]])>0),paste("Empty quartile:",k))
    constants[[k]]<-data.frame(index=k,healthy_direction=config$direction[[k]],mean=mu,sd=sd,q25=cuts[1],q50=cuts[2],q75=cuts[3])
  }
  list(data=d,constants=do.call(rbind,constants))
}
