source('analysis/ckm_recovery/common.R')

freeze_dir <- 'results/final_method_freeze'
freeze_report_dir <- 'reports/final_method_freeze'
freeze_meta_dir <- 'metadata/final_method_freeze'
dir.create(freeze_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(freeze_report_dir, recursive=TRUE, showWarnings=FALSE)
dir.create(freeze_meta_dir, recursive=TRUE, showWarnings=FALSE)

fwrite_csv <- function(x, name) write.csv(x, file.path(freeze_dir, name), row.names=FALSE, na='')

# Published PREVENT base 10-year total-CVD translation equation, Supplemental
# Table S12A. Coefficients are deliberately frozen here and are not read from
# preventr at run time. BMI spline terms are retained with their published zero
# coefficients so that the design matrix is auditable term-for-term.
prevent_terms <- c(
  'age_c10','nonhdl_c_mmol','hdl_c_03','sbp_below110_20','sbp_above110_20',
  'diabetes','current_smoking','bmi_below30_5','bmi_above30_5',
  'egfr_below60_neg15','egfr_above60_neg15','bp_treatment','statin',
  'bp_treatment_x_sbp_above110','statin_x_nonhdl','age_x_nonhdl',
  'age_x_hdl','age_x_sbp_above110','age_x_diabetes','age_x_smoking',
  'age_x_bmi_above30','age_x_egfr_below60','intercept')

prevent_coef <- data.frame(
  term=prevent_terms,
  female=c(0.7939329,0.0305239,-0.1606857,-0.2394003,0.3600781,
           0.8667604,0.5360739,0,0,0.6045917,0.0433769,0.3151672,
           -0.1477655,-0.0663612,0.1197879,-0.0819715,0.0306769,
           -0.0946348,-0.2705700,-0.0787150,0,-0.1637806,-3.3077280),
  male=c(0.7688528,0.0736174,-0.0954431,-0.4347345,0.3362658,
         0.7692857,0.4386871,0,0,0.5378979,0.0164827,0.2888790,
         -0.1337349,-0.0475924,0.1502730,-0.0517874,0.0191169,
         -0.1049477,-0.2251948,-0.0895067,0,-0.1543702,-3.0311680),
  stringsAsFactors=FALSE)

# AHA calculator/Quickstart validation domain. The SBP upper limit of 200 is
# the specific correction relative to preventr 0.12.0 (which stops at 180).
official_prevent_bounds <- list(
  age=c(30,79), sbp=c(90,200), total_c=c(130,320), hdl_c=c(20,100),
  egfr=c(15,140), bmi=c(18.5,39.9))

official_prevent_matrix <- function(p) {
  age <- (p$age-55)/10
  nonhdl <- ((p$total_c-p$hdl_c)*0.02586)-3.5
  hdl <- ((p$hdl_c*0.02586)-1.3)/0.3
  sb1 <- (pmin(p$sbp,110)-110)/20
  sb2 <- (pmax(p$sbp,110)-130)/20
  bm1 <- (pmin(p$bmi,30)-25)/5
  bm2 <- (pmax(p$bmi,30)-30)/5
  eg1 <- (pmin(p$egfr,60)-60)/(-15)
  eg2 <- (pmax(p$egfr,60)-90)/(-15)
  X <- cbind(age,nonhdl,hdl,sb1,sb2,as.numeric(p$dm),as.numeric(p$smoking),
             bm1,bm2,eg1,eg2,as.numeric(p$bp_tx),as.numeric(p$statin),
             as.numeric(p$bp_tx)*sb2,as.numeric(p$statin)*nonhdl,
             age*nonhdl,age*hdl,age*sb2,age*as.numeric(p$dm),
             age*as.numeric(p$smoking),age*bm2,age*eg1,1)
  colnames(X) <- prevent_terms
  X
}

official_prevent <- function(p, rounded=FALSE) {
  stopifnot(identical(colnames(p),c('age','sex','sbp','bp_tx','total_c','hdl_c','statin','dm','smoking','egfr','bmi')))
  ok <- complete.cases(p) & p$sex %in% c('female','male')
  for (v in names(official_prevent_bounds)) {
    b <- official_prevent_bounds[[v]]
    ok <- ok & !is.na(p[[v]]) & p[[v]]>=b[1] & p[[v]]<=b[2]
  }
  out <- rep(NA_real_,nrow(p)); if(!any(ok)) return(out)
  x <- p[ok,,drop=FALSE]; X <- official_prevent_matrix(x)
  B <- t(vapply(x$sex,function(s)prevent_coef[[s]],numeric(nrow(prevent_coef))))
  eta <- rowSums(X*B); out[ok] <- plogis(eta)
  if(rounded) out[ok] <- floor(out[ok]*1000+0.5)/1000
  out
}

tri_any <- function(...) {
  m <- cbind(...); yes <- rowSums(m==TRUE,na.rm=TRUE)>0
  no <- rowSums(m==FALSE,na.rm=TRUE)==ncol(m)
  ifelse(yes,TRUE,ifelse(no,FALSE,NA))
}

official_restage <- function(d) {
  d$egfr <- egfr_2021(d$creatinine,d$age,d$sex=='Female')
  d$log_uacr <- log(d$uacr); d$non_hdl <- d$total_c-d$hdl_c
  d$prevent10 <- official_prevent(prevent_inputs(d),rounded=FALSE)
  d$prevent10_display <- official_prevent(prevent_inputs(d),rounded=TRUE)
  d$prevent_input_problem <- NA_character_
  p <- prevent_inputs(d)
  miss <- !complete.cases(p)
  oor <- rep(FALSE,nrow(p))
  for(v in names(official_prevent_bounds)) { b<-official_prevent_bounds[[v]]; oor<-oor|(!is.na(p[[v]])&(p[[v]]<b[1]|p[[v]]>b[2])) }
  d$prevent_input_problem[miss] <- 'missing required input'
  d$prevent_input_problem[oor] <- ifelse(miss[oor],'missing required input; out of official range','out of official range')
  prior_cvd<-d$clinical_cvd%in%TRUE
  d$prevent10[prior_cvd]<-NA_real_;d$prevent10_display[prior_cvd]<-NA_real_
  d$prevent_input_problem[prior_cvd]<-'not applicable: baseline clinical CVD (stage 4)'
  d$kdigo_g<-cut(d$egfr,c(-Inf,15,30,45,60,90,Inf),right=FALSE,labels=c('G5','G4','G3b','G3a','G2','G1'))
  d$kdigo_a<-cut(d$uacr,c(-Inf,30,300,Inf),right=FALSE,labels=c('A1','A2','A3'))
  mat<-as.matrix(read.csv('metadata/KDIGO_RISK_MATRIX.csv',row.names=1,check.names=FALSE))
  d$kdigo_risk<-mat[cbind(match(d$kdigo_g,rownames(mat)),match(d$kdigo_a,colnames(mat)))]
  d$ckd_very_high<-ifelse(!is.na(d$kdigo_risk),d$kdigo_risk=='very_high',ifelse(!is.na(d$egfr)&d$egfr<30,TRUE,ifelse(!is.na(d$egfr)&d$egfr>=60,FALSE,NA)))
  d$ckd_moderate_high<-ifelse(!is.na(d$kdigo_risk),d$kdigo_risk!='low',ifelse((!is.na(d$egfr)&d$egfr<60)|(!is.na(d$uacr)&d$uacr>=30),TRUE,NA))
  d$high_predicted_cvd<-d$prevent10>=.20
  central<-d$waist>=ifelse(d$sex=='Female',88,102); pre<-d$hba1c>=5.7&d$hba1c<6.5
  hyp<-d$sbp>=130|d$dbp>=80|d$antihypertensive|ifelse(d$BPQ020==1,TRUE,ifelse(d$BPQ020==2,FALSE,NA))
  mc<-cbind(central,d$hdl_c<ifelse(d$sex=='Female',50,40),d$triglycerides>=150,hyp,d$hba1c>=5.7)
  met<-ifelse(rowSums(mc,na.rm=TRUE)>=3,TRUE,ifelse(rowSums(!mc,na.rm=TRUE)>=3,FALSE,NA))
  d$adiposity_or_prediabetes<-d$bmi>=25|central|pre
  d$metabolic_risk<-hyp|d$diabetes|d$triglycerides>=135|met
  d<-ckm_assign(d)
  need(all(as.character(d$ckm_stage[which(d$clinical_cvd %in% TRUE)])=='4'),'Clinical CVD outside stage 4')
  d
}
