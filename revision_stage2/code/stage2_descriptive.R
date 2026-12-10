args<-commandArgs(TRUE)
root<-if(length(args)>=1) args[1] else '.'
out<-if(length(args)>=2) args[2] else 'revision_stage2'
stopifnot(dir.exists(file.path(out,'results')))
suppressPackageStartupMessages(library(survey))
write_out<-function(x,name)write.csv(x,file.path(out,'results',paste0(name,'.csv')),row.names=FALSE,na='')
checks<-list();check<-function(name,ok,detail='') {checks[[length(checks)+1L]]<<-data.frame(check=name,status=if(isTRUE(ok))'PASS' else 'FAIL',detail=detail);if(!isTRUE(ok))stop(name,': ',detail)}
d<-readRDS(file.path(root,'results/final_method_freeze/official_prevent_rescued_eligible.rds'))
scores<-readRDS(file.path(root,'data/derived/FULL14_FINAL_SCORE_DATA_OUTCOME_BLIND.rds'))
vscore<-setdiff(names(scores),'SEQN');check('unique frozen inputs',!anyDuplicated(d$SEQN)&&!anyDuplicated(scores$SEQN))
check('frozen score clinical ID equality',setequal(d$SEQN,scores$SEQN))
d<-d[,setdiff(names(d),vscore),drop=FALSE];ii<-match(d$SEQN,scores$SEQN);d[vscore]<-scores[ii,vscore]
saved<-readRDS(file.path(root,'data/derived/full14_formal/FULL14_COMMON_SAMPLES.rds'))
ac<-c('age','sex','race','education','pir','smoking','alcohol','physical_activity','energy','cycle','ckm_stage')
pr<-c('age','sex','race','ckm_stage','sbp','hba1c','diabetes','non_hdl','egfr','log_uacr','smoking','antihypertensive','lipid_lowering','glucose_lowering')
base<-is.finite(d$weight)&d$weight>0&!is.na(d$SDMVSTRA)&!is.na(d$SDMVPSU)&d$eligible==1&d$DR1DRSTZ==1&d$age>=30&d$age<=79&d$followup_months>0
check('score construction N and eligibility',nrow(d)==19427L&&all(base))
check('pooled dietary weights',max(abs(d$weight-d$WTDRD1/5))<1e-10)
ck<-!is.na(d$ckm_stage);sc<-complete.cases(d[vscore]);branch<-ck&sc
incA<-base&branch&complete.cases(d[ac])&!is.na(d$all_death)&!is.na(d$cvd_death)
incP<-base&branch&complete.cases(d[pr])&!is.na(d$all_death)&!is.na(d$cvd_death)
for(nm in names(saved)) {flag<-if(grepl('association',nm))incA else incP;check(paste('exact saved ID',nm),setequal(d$SEQN[flag],saved[[nm]]$SEQN))}
check('frozen sample counts',sum(incA)==13691&&sum(incP)==15214&&sum(ck)==15875&&sum(branch)==15529)
check('association events',sum(d$all_death[incA])==1609&&sum(d$cvd_death[incA])==462)
check('prediction events',sum(d$all_death[incP])==1652&&sum(d$cvd_death[incP])==470)
flow<-data.frame(population=c('score-construction','CKM assignable','CKM assignable and 14 scores complete','association included','prediction included','association excluded from 19427','prediction excluded from 19427','association covariate exclusions from 15529','prediction covariate exclusions from 15529'),N=c(nrow(d),sum(ck),sum(branch),sum(incA),sum(incP),sum(!incA),sum(!incP),sum(branch&!incA),sum(branch&!incP)))
write_out(flow,'COHORT_FLOW')
labels<-c(age='Age (years)',sex='Sex',race='Race and ethnicity',education='Education',pir='Poverty-income ratio',smoking='Smoking',alcohol='Alcohol use',physical_activity='Leisure-time physical activity',energy='Total energy intake (kcal/day)',cycle='NHANES cycle',ckm_stage='CKM stage',sbp='Systolic blood pressure (mm Hg)',dbp='Diastolic blood pressure (mm Hg)',bmi='Body mass index (kg/m²)',waist='Waist circumference (cm)',hba1c='HbA1c (%)',creatinine='Calibrated serum creatinine (mg/dL)',egfr='eGFR (mL/min/1.73 m²)',uacr='Urine albumin-creatinine ratio (mg/g)',log_uacr='Log urine albumin-creatinine ratio',total_c='Total cholesterol (mg/dL)',hdl_c='HDL cholesterol (mg/dL)',non_hdl='Non-HDL cholesterol (mg/dL)',triglycerides='Triglycerides (mg/dL)',diabetes='Diabetes',antihypertensive='Antihypertensive medication',lipid_lowering='Lipid-lowering medication',glucose_lowering='Glucose-lowering medication',statin='Statin use',clinical_cvd='Clinical cardiovascular disease',prevent10='PREVENT 10-year cardiovascular risk',kdigo_risk='KDIGO risk category',ckd_very_high='Very-high kidney risk',ckd_moderate_high='Moderate/high kidney risk',high_predicted_cvd='High predicted cardiovascular risk',adiposity_or_prediabetes='Adiposity or prediabetes',metabolic_risk='Metabolic risk',mAHEI2010='modified AHEI-2010',HEI2020='HEI-2020',DASH='DASH',aMED='aMED',PDI='PDI',hPDI='hPDI',uPDI='uPDI',PHDI='PHDI',DII='DII',CDAI='CDAI',`DI-GM`='DI-GM',`NOVA-UPF`='NOVA-UPF',FII='FII',KDR='KDR')
core<-c('sbp','dbp','bmi','waist','hba1c','creatinine','egfr','uacr','log_uacr','total_c','hdl_c','non_hdl','triglycerides','diabetes','antihypertensive','lipid_lowering','glucose_lowering','statin','clinical_cvd')
derived<-c('prevent10','kdigo_risk','ckd_very_high','ckd_moderate_high','high_predicted_cvd','adiposity_or_prediabetes','metabolic_risk','ckm_stage')
vars<-unique(c(ac,pr,core,derived,vscore))
pop<-list(score_construction=rep(TRUE,nrow(d)),CKM_assignable=ck,common_branch_15529=branch)
miss<-do.call(rbind,lapply(names(pop),function(pn)do.call(rbind,lapply(vars,function(v){k<-pop[[pn]];app<-k;if(v%in%c('prevent10','high_predicted_cvd'))app<-k&!(d$clinical_cvd%in%TRUE);data.frame(population=pn,variable=v,label=labels[[v]],N=sum(k),NA_N=sum(is.na(d[[v]][k])),NA_percent=100*mean(is.na(d[[v]][k])),weighted_NA_percent=100*sum(d$weight[k]*is.na(d[[v]][k]))/sum(d$weight[k]),applicable_N=sum(app),not_applicable_N=sum(k&!app),applicable_unavailable_N=sum(is.na(d[[v]][app])),applicable_unavailable_percent=100*mean(is.na(d[[v]][app])),association_covariate=v%in%ac,prediction_covariate=v%in%pr,CKM_component=v%in%c(core,derived),diet_score=v%in%vscore)}))))
write_out(miss,'VARIABLE_MISSINGNESS')
cyclemiss<-do.call(rbind,lapply(levels(d$cycle),function(cy)do.call(rbind,lapply(vars,function(v){k<-d$cycle==cy;data.frame(cycle=cy,variable=v,N=sum(k),NA_N=sum(is.na(d[[v]][k])),NA_percent=100*mean(is.na(d[[v]][k])))}))))
write_out(cyclemiss,'MISSINGNESS_BY_CYCLE')
byStage<-do.call(rbind,lapply(c(levels(d$ckm_stage),'Unknown'),function(st)do.call(rbind,lapply(vars,function(v){k<-if(st=='Unknown')!ck else d$ckm_stage%in%st;data.frame(CKM_stage=st,variable=v,N=sum(k),NA_N=sum(is.na(d[[v]][k])),NA_percent=100*mean(is.na(d[[v]][k])))}))))
write_out(byStage,'MISSINGNESS_BY_CKM_STAGE')
issues<-data.frame(CKM_unassignable=!ck,one_or_more_scores_missing=!sc,association_covariate_missing=!complete.cases(d[ac[ac!='ckm_stage']]),prediction_covariate_missing=!complete.cases(d[pr[pr!='ckm_stage']]))
pat<-apply(issues,1,function(z)paste(names(issues)[z],collapse=';'));pat[pat=='']<-'None'
write_out(as.data.frame(table(pattern=pat)), 'OVERLAPPING_EXCLUSION_PATTERNS')
unknownvars<-c('clinical_cvd','prevent10','kdigo_risk','metabolic_risk','adiposity_or_prediabetes')
pat<-apply(is.na(d[unknownvars])[!ck,,drop=FALSE],1,function(z)paste(unknownvars[z],collapse=';'));pat[pat=='']<-'No NA in these summarized domains'
write_out(as.data.frame(table(unavailable_domains=pat)),'CKM_UNASSIGNABLE_PATTERNS')
reason<-data.frame(analysis=rep(c('association','prediction'),each=4),reason=rep(c('CKM unassignable','Scores incomplete after CKM assignability','Covariates incomplete after CKM and scores','Included'),2),N=c(sum(!ck),sum(ck&!sc),sum(branch&!incA),sum(incA),sum(!ck),sum(ck&!sc),sum(branch&!incP),sum(incP)))
write_out(reason,'MUTUALLY_EXCLUSIVE_SELECTION_REASONS')
check('exclusive reason sums',all(tapply(reason$N,reason$analysis,sum)==19427))
pv<-as.character(d$prevent_input_problem);pv[is.na(pv)]<-'Calculated'
write_out(as.data.frame(table(reason=pv,CKM_assignable=ck)),'PREVENT_AVAILABILITY_REASONS')
rescue<-read.csv(file.path(root,'results/final_method_freeze/FINAL_RAW_DATA_RESCUE.csv'),stringsAsFactors=FALSE)
rescue<-rescue[rescue$SEQN%in%d$SEQN,]; jj<-match(rescue$SEQN,d$SEQN)
rescue$still_NA<-vapply(seq_len(nrow(rescue)),function(i)is.na(d[[rescue$variable[i]]][jj[i]]),logical(1))
rescue$meaning<-ifelse(rescue$final_classification=='STRUCTURALLY_UNAVAILABLE','Unresolved medication ascertainment; legacy rescue classification, not proof of noncollection',ifelse(rescue$final_classification=='TRUE_MEASUREMENT_MISSING','Unavailable measurement or phenotype in rescue audit','Recovered or derived from raw source'))
write_out(aggregate(list(N=rep(1L,nrow(rescue))),rescue[c('variable','final_classification','meaning','still_NA')],sum),'RESCUE_CLASSIFICATION_AGGREGATE')
# Raw fields: cycle-specific field presence and explicit special codes are kept separate.
# Blank values are not assigned a cause beyond documented skip rules.
rawspec<-list(BMX=c('BMXBMI','BMXWAIST'),BPX=c(paste0('BPXSY',1:4),paste0('BPXDI',1:4)),GHB='LBXGH',BIOPRO=c('LBXSCR','LBXSTR'),HDL='LBDHDD',TCHOL='LBXTC',ALB_CR=c('URXUMA','URXUCR'),DIQ=c('DIQ010','DIQ050','DID070','DIQ070'),BPQ=c('BPQ020','BPQ050A','BPQ100D'),MCQ=paste0('MCQ160',c('B','C','D','E','F')),SMQ=c('SMQ020','SMQ040'),ALQ=c('ALQ101','ALQ110','ALQ120Q','ALQ120U','ALQ130'),PAQ=c('PAD200','PAD320','PAQ650','PAQ665'))
rawrows<-list()
for(cy in levels(d$cycle))for(stem in names(rawspec)) {
 suf<-LETTERS[4+(as.integer(cy)-2005)/2];path<-file.path(root,'data/raw',cy,paste0(stem,'_',suf,'.xpt'));stopifnot(file.exists(path))
 x<-as.data.frame(haven::read_xpt(path));k<-d$cycle==cy;j<-match(d$SEQN[k],x$SEQN)
 for(v in rawspec[[stem]]) {
  present<-v%in%names(x);app<-rep(present,sum(k));z<-if(present)x[[v]][j] else rep(NA_real_,sum(k));skip<-rep(FALSE,length(z))
  if(v=='SMQ040'&&present)skip<-is.na(z)&d$SMQ020[k]%in%2
  special<-rep(FALSE,length(z));if(stem%in%c('DIQ','BPQ','MCQ','SMQ','PAQ')&&present)special<-!is.na(z)&z%in%c(7,9)
  if(stem=='ALQ'&&present)special<-!is.na(z)&z%in%if(v%in%c('ALQ101','ALQ110','ALQ120U'))c(7,9) else c(777,999)
  invalid<-if(stem=='BPX')!is.na(z)&z<=0 else rep(FALSE,length(z))
  rawrows[[length(rawrows)+1L]]<-data.frame(cycle=cy,variable=v,source=path,cohort_N=sum(k),field_present=present,structural_field_absence_N=sum(!app),explicit_skip_N=sum(skip),blank_or_unmatched_unresolved_N=sum(app&is.na(z)&!skip),explicit_special_code_N=sum(special),nonpositive_BP_reading_N=sum(invalid),observed_other_N=sum(app&!is.na(z)&!special&!invalid))
 }
}
rawrows<-do.call(rbind,rawrows);write_out(rawrows,'RAW_FIELD_AVAILABILITY')
check('raw availability partition',all(rowSums(rawrows[c('structural_field_absence_N','explicit_skip_N','blank_or_unmatched_unresolved_N','explicit_special_code_N','nonpositive_BP_reading_N','observed_other_N')])==rawrows$cohort_N))
# Full positive-weight sampling frame, followed by domain selection; no new fitting.
frame<-readRDS(file.path(root,'data/derived/full14_formal/FULL_POSITIVE_WEIGHT_DESIGN_FRAME.rds'))
check('frame ID uniqueness',!anyDuplicated(frame$SEQN));j<-match(frame$SEQN,d$SEQN);frame$cohort<-!is.na(j)
check('all cohort IDs in full design',all(d$SEQN%in%frame$SEQN))
frame$grpA<-ifelse(!frame$cohort,NA,ifelse(incA[j],'Included','Excluded'));frame$grpP<-ifelse(!frame$cohort,NA,ifelse(incP[j],'Included','Excluded'))
comparevars<-c('age','sex','race','education','pir','smoking','alcohol','physical_activity','energy','ckm_stage','bmi','sbp','hba1c','diabetes','egfr','uacr','non_hdl','antihypertensive','lipid_lowering','glucose_lowering','clinical_cvd')
for(v in comparevars)frame[[v]]<-d[[v]][j]
check('frame weight parity',max(abs(frame$weight[frame$cohort]-d$weight[j[frame$cohort]]))<1e-10)
des<-svydesign(ids=~psu_id,strata=~stratum_id,weights=~weight,data=frame,nest=TRUE)
check('frozen design support',length(unique(frame$psu_id))==154&&length(unique(frame$stratum_id))==75&&degf(des)==79)
levellabel<-list(sex=c(Male='Male',Female='Female'),race=c('1'='Mexican American','2'='Other Hispanic','3'='Non-Hispanic White','4'='Non-Hispanic Black','5'='Other race or ethnicity'),education=c('1'='Less than 9th grade','2'='9th–11th grade','3'='High school graduate/GED','4'='Some college/associate degree','5'='College graduate or above'),smoking=c(Never='Never',Former='Former',Current='Current'),alcohol=c(Rare_lifetime='Rare lifetime use',Former='Former',Current_moderate='Current moderate',Above_moderate='Above moderate'),physical_activity=c(No_leisure_MVPA='No leisure-time moderate/vigorous activity',Any_leisure_MVPA='Any leisure-time moderate/vigorous activity'))
summ<-list();smdrows<-list();parity<-list()
for(analysis in c('association','prediction')) {
 group<-if(analysis=='association')'grpA' else 'grpP'
 for(v in comparevars) {
  isnum<-is.numeric(d[[v]]);lv<-if(isnum)'Continuous' else if(is.logical(d[[v]]))c('FALSE','TRUE') else levels(d[[v]])
  for(level in lv){pair<-list()
   for(g in c('Included','Excluded')) {
    ix<-frame$cohort&!is.na(frame[[group]])&frame[[group]]==g;observed<-ix&!is.na(frame[[v]]);z<-frame[[v]][observed];w<-frame$weight[observed]
    y<-if(isnum)as.numeric(z) else as.numeric(as.character(z)==level)
    mu<-sum(w*y)/sum(w);vpop<-sum(w*(y-mu)^2)/sum(w)
    # Compare point estimates to survey domain estimator, keeping the full design.
    tmp<-des;tmp$variables$.audit_value<-if(isnum)as.numeric(frame[[v]]) else as.numeric(as.character(frame[[v]])==level)
    dm<-tmp[observed,];survey_mu<-as.numeric(coef(svymean(~.audit_value,dm,na.rm=TRUE)))
    parity[[length(parity)+1L]]<-data.frame(analysis=analysis,variable=v,level=level,group=g,manual=mu,survey=survey_mu,abs_difference=abs(mu-survey_mu))
    lname<-if(isnum)'' else if(is.logical(d[[v]]))if(level=='TRUE')'Yes' else 'No' else if(v=='ckm_stage')paste('Stage',level) else if(!is.null(levellabel[[v]]))unname(levellabel[[v]][level]) else level
    row<-data.frame(analysis=analysis,variable=v,label=labels[[v]],level=level,level_label=lname,type=if(isnum)'continuous' else 'categorical',group=g,total_N=sum(ix),available_N=sum(observed),missing_N=sum(ix&is.na(frame[[v]])),missing_percent_unweighted=100*sum(ix&is.na(frame[[v]]))/sum(ix),weighted_mean=if(isnum)mu else NA_real_,weighted_SD=if(isnum)sqrt(vpop) else NA_real_,level_N=if(isnum)NA_integer_ else sum(y),weighted_percent=if(isnum)NA_real_ else 100*mu,weight_sum_observed=sum(w),weighted_moment=mu,weighted_variance=vpop)
    summ[[length(summ)+1L]]<-row;pair[[g]]<-row
   }
   a<-pair$Included;b<-pair$Excluded;den<-if(isnum)sqrt((a$weighted_variance+b$weighted_variance)/2) else sqrt((a$weighted_moment*(1-a$weighted_moment)+b$weighted_moment*(1-b$weighted_moment))/2)
   delta<-a$weighted_moment-b$weighted_moment;smd<-if(is.finite(den)&&den>0)delta/den else NA_real_
   smdrows[[length(smdrows)+1L]]<-data.frame(analysis=analysis,variable=v,label=labels[[v]],level=level,level_label=a$level_label,type=a$type,included_N=a$total_N,excluded_N=b$total_N,included_available_N=a$available_N,excluded_available_N=b$available_N,included_missing_N=a$missing_N,excluded_missing_N=b$missing_N,included_moment=a$weighted_moment,excluded_moment=b$weighted_moment,included_variance=a$weighted_variance,excluded_variance=b$weighted_variance,pooled_scale=den,signed_SMD=smd,absolute_SMD=abs(smd),SMD_status=if(is.finite(smd))'ESTIMABLE' else 'ZERO_OR_UNDEFINED_DENOMINATOR')
  }
 }
}
summ<-do.call(rbind,summ);smdrows<-do.call(rbind,smdrows);parity<-do.call(rbind,parity)
write_out(summ,'INCLUDED_EXCLUDED_DESCRIPTIVE_RAW');write_out(smdrows,'INCLUDED_EXCLUDED_SMD_RAW');write_out(parity,'SURVEY_POINT_ESTIMATE_VALIDATION')
check('manual and survey point estimates',max(parity$abs_difference)<1e-8)
for(analysis in c('association','prediction')){write_out(summ[summ$analysis==analysis,],paste0(toupper(analysis),'_DESCRIPTIVE'));write_out(smdrows[smdrows$analysis==analysis,],paste0(toupper(analysis),'_SMD'))}
write_out(do.call(rbind,checks),'VALIDATION')
capture.output(sessionInfo(),file=file.path(out,'SESSION_INFO.txt'))
cat('Completed descriptive-only stage 2.\n');print(flow);print(head(smdrows[order(-smdrows$absolute_SMD),c('analysis','variable','level','absolute_SMD')],12))
