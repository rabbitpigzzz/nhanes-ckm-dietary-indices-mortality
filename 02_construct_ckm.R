source('R/core.R');source('R/construct.R')
run_step('02_construct_ckm', {
 d<-read_required('data/derived/01_merged.rds')
 adult<-which(d$age>=30&d$age<=79)
 p<-data.frame(age=d$age[adult],sex=tolower(as.character(d$sex[adult])),sbp=d$sbp[adult],bp_tx=d$antihypertensive[adult],total_c=d$total_c[adult],hdl_c=d$hdl_c[adult],statin=d$statin[adult],dm=d$diabetes[adult],smoking=as.character(d$smoking[adult])=='Current',egfr=d$egfr[adult],bmi=d$bmi[adult])
 # Invalid/out-of-domain input remains unavailable; no silent clipping.
 risk<-preventr::estimate_risk(use_dat=p,model='base',time=10,quiet=TRUE,progress=FALSE,add_to_dat=FALSE)
 need(nrow(risk)==length(adult),'PREVENT did not preserve input row count')
 saveRDS(risk,'data/derived/prevent_inputs_results.rds')
 d$prevent10<-NA_real_;d$prevent10[adult]<-risk$total_cvd
 d$prevent_input_problem<-NA_character_;d$prevent_input_problem[adult]<-risk$input_problems
 csv_out(data.frame(SEQN=d$SEQN[adult],risk),'prevent_audit')
 source('R/milestone_audit.R');d<-kdigo_matrix(d)
 d$high_predicted_cvd<-d$prevent10>=0.20
 central<-d$waist>=ifelse(d$sex=='Female',88,102)
 prediabetes<-d$hba1c>=5.7&d$hba1c<6.5
 hypertension<-d$sbp>=130 | d$dbp>=80 | d$antihypertensive | ifelse(d$BPQ020==1,TRUE,ifelse(d$BPQ020==2,FALSE,NA))
 # Operational MetS: HbA1c proxy, routine nonfasting biochemistry TG. Explicit in methods.
 mets_components<-cbind(central,d$hdl_c<ifelse(d$sex=='Female',50,40),d$triglycerides>=150,hypertension,d$hba1c>=5.7)
 metsyes<-rowSums(mets_components,na.rm=TRUE)>=3
 metsno<-rowSums(!mets_components,na.rm=TRUE)>=3
 mets<-ifelse(metsyes,TRUE,ifelse(metsno,FALSE,NA))
 d$adiposity_or_prediabetes<-d$bmi>=25 | central | prediabetes
 d$metabolic_risk<-hypertension | d$diabetes | d$triglycerides>=135 | mets
 # Imaging is deliberately excluded from the operational stage-3 definition.
 d<-ckm_assign(d);audit_ckm(d)
 csv_out(as.data.frame(table(d$cycle,d$ckm_stage,useNA='ifany')),'ckm_stage_by_cycle')
 vars<-c('sbp','dbp','bmi','waist','hba1c','creatinine','egfr','uacr','total_c','hdl_c','triglycerides','smoking','antihypertensive','statin','diabetes','clinical_cvd','prevent10','ckm_stage')
 base<-d[adult,]
 csv_out(data.frame(variable=vars,n=nrow(base),missing=vapply(base[vars],function(x)sum(is.na(x)),integer(1))),'ckm_variable_missing')
 saveRDS(d,'data/derived/02_ckm.rds')
})
