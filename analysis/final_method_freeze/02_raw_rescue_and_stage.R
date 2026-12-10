source('analysis/final_method_freeze/common.R')
d <- readRDS(file.path(freeze_dir,'official_prevent_before_rescue.rds'))
before <- d
audit <- list(); add_audit <- function(variable, source_file, source_fields, original, candidate, rule, missing_class='TRUE_MEASUREMENT_MISSING') {
  ii <- which(is.na(original))
  if(!length(ii)) return()
  status <- ifelse(!is.na(candidate[ii]), ifelse(grepl('derive|ratio|mean',rule,ignore.case=TRUE),'DERIVED_VALID_RAW','RECOVERED_RAW'), missing_class)
  audit[[length(audit)+1]] <<- data.frame(SEQN=d$SEQN[ii],cycle=as.character(d$cycle[ii]),variable=variable,
    source_file=source_file[ii],source_fields=source_fields,original_missing=TRUE,
    final_value=as.character(candidate[ii]),final_classification=status,rule=rule,stringsAsFactors=FALSE)
}

# Load fields omitted by the original adapter projection. The original XPTs are
# read only; no raw file is modified.
bmx_extra <- list(); alb_extra <- list()
for(y in config$cycles) {
  s <- LETTERS[4+(y-2005)/2]
  b <- as.data.frame(haven::read_xpt(sprintf('data/raw/%s/BMX_%s.xpt',y,s)))[c('SEQN','BMXWT','BMXHT','BMXBMI')]
  b$cycle<-y; bmx_extra[[as.character(y)]]<-b
  u <- as.data.frame(haven::read_xpt(sprintf('data/raw/%s/ALB_CR_%s.xpt',y,s)))
  keep<-intersect(c('SEQN','URXUMA','URXUCR','URDACT'),names(u));u<-u[keep];u$cycle<-y;alb_extra[[as.character(y)]]<-u
}
bmx<-dplyr::bind_rows(bmx_extra); alb<-dplyr::bind_rows(alb_extra)
k<-paste(d$cycle,d$SEQN); mb<-match(k,paste(bmx$cycle,bmx$SEQN)); ma<-match(k,paste(alb$cycle,alb$SEQN))
source_file<-sprintf('BMX_%s.xpt',LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2])

# SBP/DBP: independently re-evaluate all available readings. This should equal
# the adapter result; an all-missing set remains a true measurement missing.
mean_bp <- function(prefix){m<-as.matrix(d[paste0(prefix,1:4)]);m[m<=0]<-NA;z<-rowMeans(m,na.rm=TRUE);z[!is.finite(z)]<-NA;z}
sbp_raw<-mean_bp('BPXSY');dbp_raw<-mean_bp('BPXDI')
need(all.equal(d$sbp,sbp_raw,check.attributes=FALSE)==TRUE,'SBP adapter did not use all readings')
need(all.equal(d$dbp,dbp_raw,check.attributes=FALSE)==TRUE,'DBP adapter did not use all readings')
add_audit('sbp',sub('BMX','BPX',source_file),'BPXSY1-BPXSY4',before$sbp,sbp_raw,'mean of every positive available BPXSY reading')
add_audit('dbp',sub('BMX','BPX',source_file),'BPXDI1-BPXDI4',before$dbp,dbp_raw,'mean of every positive available BPXDI reading')

# BMI: prefer released BMXBMI, then derive only when both measured weight and
# height are present. In this cohort none of the missing released BMI records
# has both components, which is itself retained in the audit.
bmi_calc <- bmx$BMXWT[mb]/(bmx$BMXHT[mb]/100)^2
bmi_candidate <- ifelse(!is.na(bmx$BMXBMI[mb]),bmx$BMXBMI[mb],ifelse(is.finite(bmi_calc)&bmi_calc>0,bmi_calc,NA))
add_audit('bmi',source_file,'BMXBMI; BMXWT/BMXHT',before$bmi,bmi_candidate,'released BMI or derive kg/m2 from measured weight and height')
d$bmi[is.na(d$bmi)] <- bmi_candidate[is.na(d$bmi)]

# Creatinine/eGFR: 2005 calibration and CKD-EPI 2021 are frozen. Missing serum
# creatinine cannot be recovered from a different analyte.
creat_candidate <- ifelse(as.character(d$cycle)=='2005',-0.016+0.978*d$LBXSCR,d$LBXSCR)
add_audit('creatinine',sprintf('BIOPRO_%s.xpt',LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2]),'LBXSCR',before$creatinine,creat_candidate,'released serum creatinine; 2005 calibration -0.016 + 0.978*LBXSCR')
egfr_candidate<-egfr_2021(creat_candidate,d$age,d$sex=='Female')
add_audit('egfr',sprintf('BIOPRO_%s.xpt',LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2]),'LBXSCR + age + sex',before$egfr,egfr_candidate,'derive frozen CKD-EPI 2021 eGFR from calibrated serum creatinine')
d$creatinine[is.na(d$creatinine)]<-creat_candidate[is.na(d$creatinine)]
d$egfr<-egfr_2021(d$creatinine,d$age,d$sex=='Female')

# UACR: direct released ratio (where present) may rescue a missing pair-derived
# value; otherwise derive 100*mg/L / mg/dL = mg/g.
ratio <- 100*alb$URXUMA[ma]/alb$URXUCR[ma]
direct <- if('URDACT'%in%names(alb)) alb$URDACT[ma] else rep(NA_real_,nrow(d))
uacr_candidate<-ifelse(is.finite(ratio)&ratio>0,ratio,ifelse(is.finite(direct)&direct>0,direct,NA))
add_audit('uacr',sprintf('ALB_CR_%s.xpt',LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2]),'URXUMA/URXUCR; URDACT',before$uacr,uacr_candidate,'derive 100*URXUMA/URXUCR mg/g; released URDACT fallback')
d$uacr[is.na(d$uacr)]<-uacr_candidate[is.na(d$uacr)]

# Remaining measured CKM/PREVENT inputs were already projected from the full
# official files. Re-read equivalence is explicit so every missing value is
# classified rather than disappearing from the rescue audit.
add_audit('waist',source_file,'BMXWAIST',before$waist,d$BMXWAIST,'released measured waist circumference')
add_audit('hba1c',sprintf('GHB_%s.xpt',LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2]),'LBXGH',before$hba1c,d$LBXGH,'released measured HbA1c')
add_audit('total_c',sprintf('TCHOL_%s.xpt',LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2]),'LBXTC',before$total_c,d$LBXTC,'released measured total cholesterol')
add_audit('hdl_c',sprintf('HDL_%s.xpt',LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2]),'LBDHDD',before$hdl_c,d$LBDHDD,'released measured HDL cholesterol')
add_audit('triglycerides',sprintf('BIOPRO_%s.xpt',LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2]),'LBXSTR',before$triglycerides,d$LBXSTR,'released measured triglycerides')
smoke_candidate<-factor(ifelse(d$SMQ020==2,'Never',ifelse(d$SMQ020==1&d$SMQ040==3,'Former',ifelse(d$SMQ020==1&d$SMQ040%in%1:2,'Current',NA))),levels=c('Never','Former','Current'))
add_audit('smoking',sprintf('SMQ_%s.xpt',LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2]),'SMQ020; SMQ040',before$smoking,smoke_candidate,'explicit lifetime/current cigarette responses')

# Questionnaire rescue is accepted only for explicit yes/no answers. Skips,
# don't know and refusals remain unknown.
yn <- function(x) ifelse(x==1,TRUE,ifelse(x==2,FALSE,NA))
bpq_tx <- yn(d$BPQ050A)
anti_candidate <- ifelse(!is.na(before$antihypertensive),before$antihypertensive,bpq_tx)
add_audit('antihypertensive',sprintf('RXQ_RX_%s.xpt; BPQ_%s.xpt',LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2],LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2]),'RXDUSE/RXDDRGID; BPQ050A',before$antihypertensive,anti_candidate,'RX therapeutic class; explicit BPQ050A yes/no rescue','STRUCTURALLY_UNAVAILABLE')
d$antihypertensive<-as.logical(anti_candidate)

lipid_q <- yn(d$BPQ100D)
lipid_candidate <- ifelse(!is.na(before$lipid_lowering),before$lipid_lowering,lipid_q)
add_audit('lipid_lowering',sprintf('RXQ_RX_%s.xpt; BPQ_%s.xpt',LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2],LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2]),'RXDUSE/RXDDRGID; BPQ100D',before$lipid_lowering,lipid_candidate,'RX therapeutic class; explicit BPQ100D yes/no rescue','STRUCTURALLY_UNAVAILABLE')
d$lipid_lowering<-as.logical(lipid_candidate)

# BPQ100D=no rules out prescribed cholesterol-lowering medicine; yes does not
# identify a statin and therefore remains unknown without a mapped RX drug.
statin_candidate <- before$statin
statin_candidate[is.na(statin_candidate)&lipid_q%in%FALSE] <- FALSE
add_audit('statin',sprintf('RXQ_RX_%s.xpt; BPQ_%s.xpt',LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2],LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2]),'RXDUSE/RXDDRGID; BPQ100D',before$statin,statin_candidate,'mapped statin class; explicit no cholesterol medication rules out statin','STRUCTURALLY_UNAVAILABLE')
d$statin<-as.logical(statin_candidate)

pill <- ifelse(as.character(d$cycle)%in%c('2005','2007'),yn(d$DID070),yn(d$DIQ070))
insulin <- yn(d$DIQ050)
diq_med <- tri_any(insulin,pill)
gluc_candidate <- before$glucose_lowering
gluc_candidate[is.na(gluc_candidate)&!is.na(diq_med)]<-diq_med[is.na(gluc_candidate)&!is.na(diq_med)]
add_audit('glucose_lowering',sprintf('RXQ_RX_%s.xpt; DIQ_%s.xpt',LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2],LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2]),'RXDUSE/RXDDRGID; DIQ050; DID070/DIQ070',before$glucose_lowering,gluc_candidate,'mapped antidiabetic class; explicit insulin/pill yes or both explicit no','STRUCTURALLY_UNAVAILABLE')
d$glucose_lowering<-as.logical(gluc_candidate)

diagnosis<-yn(d$DIQ010); diagnosis[d$DIQ010==3]<-FALSE
diabetes_candidate<-tri_any(diagnosis,d$hba1c>=6.5,d$glucose_lowering)
add_audit('diabetes',sprintf('DIQ_%s.xpt; GHB_%s.xpt; RXQ_RX_%s.xpt',LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2],LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2],LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2]),'DIQ010; LBXGH; medication evidence',before$diabetes,diabetes_candidate,'frozen diagnosis OR HbA1c>=6.5 OR glucose-lowering medication; false requires all three observed false','TRUE_MEASUREMENT_MISSING')
d$diabetes<-as.logical(diabetes_candidate)

cvd_parts<-lapply(d[paste0('MCQ160',c('B','C','D','E','F'))],yn)
cvd_candidate<-do.call(tri_any,cvd_parts)
add_audit('clinical_cvd',sprintf('MCQ_%s.xpt',LETTERS[4+(as.integer(as.character(d$cycle))-2005)/2]),'MCQ160B-F',before$clinical_cvd,cvd_candidate,'HF OR CHD OR angina OR MI OR stroke; false requires five explicit no answers','TRUE_MEASUREMENT_MISSING')
d$clinical_cvd<-as.logical(cvd_candidate)

raw_audit<-do.call(rbind,audit);fwrite_csv(raw_audit,'FINAL_RAW_DATA_RESCUE.csv')
summary <- do.call(rbind,lapply(split(raw_audit,list(raw_audit$cycle,raw_audit$variable),drop=TRUE),function(x)data.frame(
  cycle=x$cycle[1],variable=x$variable[1],original_missing=nrow(x),
  RECOVERED_RAW=sum(x$final_classification=='RECOVERED_RAW'),DERIVED_VALID_RAW=sum(x$final_classification=='DERIVED_VALID_RAW'),
  TRUE_MEASUREMENT_MISSING=sum(x$final_classification=='TRUE_MEASUREMENT_MISSING'),NOT_COLLECTED=sum(x$final_classification=='NOT_COLLECTED'),
  STRUCTURALLY_UNAVAILABLE=sum(x$final_classification=='STRUCTURALLY_UNAVAILABLE'))))
summary<-summary[order(summary$variable,summary$cycle),];fwrite_csv(summary,'FINAL_MISSINGNESS_AUDIT.csv')

final <- official_restage(d)
need(all(final$cvd_death<=final$all_death),'CVD death not subset of all death')
need(all(final$followup_months>0),'Non-positive follow-up')
need(all(final$weight>0),'Non-positive weight')
need(!anyDuplicated(final$SEQN),'Duplicate participant IDs')

cmp_path<-file.path(freeze_dir,'CKM_STAGE_BEFORE_AFTER_OFFICIAL_PREVENT.csv');cmp<-read.csv(cmp_path,stringsAsFactors=FALSE)
m<-match(cmp$SEQN,final$SEQN);cmp$stage_official_after_rescue<-as.character(final$ckm_stage[m]);cmp$prevent_official_after_rescue<-final$prevent10[m]
cmp$changed_before_to_final<-!(is.na(cmp$stage_before)&is.na(cmp$stage_official_after_rescue)) &
  (is.na(cmp$stage_before)!=is.na(cmp$stage_official_after_rescue) | ifelse(is.na(cmp$stage_before)|is.na(cmp$stage_official_after_rescue),FALSE,cmp$stage_before!=cmp$stage_official_after_rescue))
fwrite_csv(cmp,'CKM_STAGE_BEFORE_AFTER_OFFICIAL_PREVENT.csv')
saveRDS(final,file.path(freeze_dir,'official_prevent_rescued_eligible.rds'))
fwrite_csv(stage_counts(final,'OFFICIAL_PREVENT_RESCUED'),'FINAL_CKM_STAGE_SUPPORT.csv')
stage_export<-final[c('SEQN','cycle','prevent10','prevent10_display','prevent_input_problem','kdigo_g','kdigo_a','kdigo_risk','ckd_very_high','high_predicted_cvd','clinical_cvd','ckm_stage')]
names(stage_export)[names(stage_export)=='ckm_stage']<-'OFFICIAL_PREVENT_CKM_STAGE'
fwrite_csv(stage_export,'OFFICIAL_PREVENT_CKM_STAGE.csv')

cat('Final assigned',sum(!is.na(final$ckm_stage)),'of',nrow(final),'\n')
print(stage_counts(final,'OFFICIAL_PREVENT_RESCUED'))
print(aggregate(cbind(RECOVERED_RAW,DERIVED_VALID_RAW,TRUE_MEASUREMENT_MISSING,NOT_COLLECTED,STRUCTURALLY_UNAVAILABLE)~variable,summary,sum))
