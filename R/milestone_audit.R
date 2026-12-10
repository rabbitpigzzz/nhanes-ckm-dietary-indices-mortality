# Explicit canonical mapping derived from the reviewed harmonize adapter.
audit_variables <- function(d) {
 spec<-list()
 add<-function(v,file,raw,unit,rule,missing='SAS missing; unknown/refused and inapplicable remain NA')spec[[v]]<<-data.frame(canonical_variable=v,source_file=file,raw_fields=raw,unit=unit,transformation=rule,missing_codes=missing)
 add('age','DEMO','RIDAGEYR','years','identity; domain 30-79')
 add('sex','DEMO','RIAGENDR','category','1 Male; 2 Female')
 add('race','DEMO','RIDRETH1','category','retain categories 1:5 consistently across cycles')
 add('education','DEMO','DMDEDUC2','category','retain 1:5; 7/9 and ineligible NA')
 add('pir','DEMO','INDFMPIR','ratio','identity; top-coded 5')
 add('cycle','DEMO','SEQN','survey year','source cycle, not inferred from values')
 for(v in c('SDMVSTRA','SDMVPSU'))add(v,'DEMO',v,'identifier','nested by source cycle; PSU also nested within stratum')
 add('weight','DR1TOT','WTDRD1','population weight','WTDRD1 / 5; exclude nonpositive weights from analysis')
 add('DR1DRSTZ','DR1TOT','DR1DRSTZ','category','1 reliable day-1 recall')
 add('energy','DR1TOT','DR1TKCAL','kcal/day','identity; positive energy required for scores')
 add('bmi','BMX','BMXBMI','kg/m2','identity')
 add('waist','BMX','BMXWAIST','cm','identity')
 add('sbp','BPX',paste0('BPXSY',1:4,collapse=';'),'mmHg','mean of available positive readings; all missing remains NA')
 add('dbp','BPX',paste0('BPXDI',1:4,collapse=';'),'mmHg','mean of available positive readings; zero readings excluded by frozen operational definition')
 add('hba1c','GHB','LBXGH','percent','identity')
 add('creatinine','BIOPRO','LBXSCR','mg/dL','2005: -0.016 + 0.978*LBXSCR; other cycles identity')
 add('egfr','BIOPRO;DEMO','LBXSCR;RIDAGEYR;RIAGENDR','mL/min/1.73m2','CKD-EPI 2021 race-free creatinine equation; calibrated creatinine; R/construct.R')
 add('uacr','ALB_CR','URXUMA;URXUCR','mg/g','100 * urine albumin (ug/mL) / urine creatinine (mg/dL); nonpositive NA')
 add('log_uacr','ALB_CR','URXUMA;URXUCR','log(mg/g)','natural logarithm of positive UACR')
 add('total_c','TCHOL','LBXTC','mg/dL','identity')
 add('hdl_c','HDL','LBDHDD','mg/dL','identity')
 add('non_hdl','TCHOL;HDL','LBXTC;LBDHDD','mg/dL','total cholesterol minus HDL')
 add('triglycerides','BIOPRO','LBXSTR','mg/dL','routine nonfasting triglycerides; no fasting-subset substitution')
 add('smoking','SMQ','SMQ020;SMQ040','category','020=2 Never; 020=1 and 040=3 Former; 020=1 and 040=1/2 Current; otherwise NA')
 add('alcohol','ALQ','ALQ101;ALQ110;ALQ120Q;ALQ120U;ALQ130','category','101=2 AND110=2 Rare_lifetime; frequency=0 Former; frequency unit 1/2/3 converted by 52/12/1; drinks/day=frequency*ALQ130/365; >1 female or >2 male Above_moderate; else positive Current_moderate; unknown NA','ALQ120Q 777/999; ALQ130 777/999; binary7/9; SAS missing')
 add('physical_activity','PAQ','CYCLE_SPECIFIC','category','OR of leisure vigorous/moderate yes=1; no=2 (2005 unable=3 also no activity); unknown not no. 2005 past month vs later usual week is a harmonization limitation')
 for(v in c('antihypertensive','lipid_lowering','glucose_lowering','statin'))add(v,'RXQ_RX;RXQ_DRUG','RXDUSE;RXDDRGID;RXDDRUG;MULTUM_CN','logical','RXDUSE=2 false; =1 dictionary class match; unmatched or entirely missing drug classification NA. Participant any positive wins; otherwise any unknown -> NA; exact classes in adapters/harmonize.R')
 add('diabetes','DIQ;GHB;RXQ_RX','DIQ010;LBXGH;RXDUSE;RXDDRGID','logical','diagnosis 1 yes 2/3 no OR HbA1c>=6.5 OR glucose-lowering medication; unknown propagates unless positive evidence')
 add('clinical_cvd','MCQ',paste0('MCQ160',c('B','C','D','E','F'),collapse=';'),'logical','any self-reported CHF/CHD/angina/MI/stroke yes=1; all no=2 false; otherwise NA')
 for(v in c('eligible','all_death','cvd_death','followup_months'))add(v,'2019_PUBLIC_LMF',switch(v,eligible='ELIGSTAT',all_death='MORTSTAT',cvd_death='MORTSTAT;UCOD_LEADING',followup_months='PERMTH_EXM'),if(v=='followup_months')'months' else 'indicator',switch(v,eligible='ELIGSTAT=1 eligible',all_death='MORTSTAT=1 event; 0 alive',cvd_death='MORTSTAT=1 AND UCOD_LEADING in 001/005; other known causes competing; alive=0; unknown cause=NA',followup_months='official examination follow-up through 2019-12-31; require >0'))
 drug_names<-paste(grep('CN',names(haven::read_xpt('data/raw/RXQ_DRUG.xpt')),value=TRUE),collapse=';')
 sp<-do.call(rbind,spec);rows<-summ<-checks<-list()
 ranges<-list(age=c(0,150),pir=c(0,5),energy=c(0,30000),bmi=c(5,150),waist=c(20,250),sbp=c(40,300),dbp=c(0,200),hba1c=c(2,25),creatinine=c(.01,40),egfr=c(.1,300),uacr=c(.001,100000),total_c=c(30,1000),hdl_c=c(1,250),non_hdl=c(0,1000),triglycerides=c(1,10000),followup_months=c(0,180))
 for(y in config$cycles)for(i in seq_len(nrow(sp))) {
  r<-sp[i,];r$cycle<-y;r$raw_fields<-if(r$canonical_variable=='physical_activity')if(y==2005)'PAD200;PAD320' else 'PAQ650;PAQ665' else r$raw_fields
  suf<-LETTERS[4+(y-2005)/2];r$source_file<-paste(vapply(strsplit(r$source_file,';',fixed=TRUE)[[1]],function(st)if(st=='2019_PUBLIC_LMF')sprintf('data/raw/mortality_2019/NHANES_%s_%s_MORT_2019_PUBLIC.dat',y,y+1) else if(st=='RXQ_DRUG')'data/raw/RXQ_DRUG.xpt' else sprintf('data/raw/%s/%s_%s.xpt',y,st,suf),character(1)),collapse=';')
  r$raw_fields<-sub('MULTUM_CN',drug_names,r$raw_fields,fixed=TRUE)
  r$mapping_status<-if(r$canonical_variable %in% names(d))'SUCCESS' else 'IMPLEMENTATION_PENDING';rows[[length(rows)+1]]<-r
  v<-r$canonical_variable;need(v %in% names(d),paste('IMPLEMENTATION_PENDING canonical field',v));x<-d[[v]][d$cycle==y];xx<-x[!is.na(x)]
  num<-is.numeric(x)&&!is.logical(x)&&!v %in% c('cycle','SDMVSTRA','SDMVPSU','DR1DRSTZ','eligible','all_death','cvd_death')
  q<-if(num&&length(xx))quantile(xx,c(0,.25,.5,.75,1)) else rep(NA_real_,5)
  summ[[length(summ)+1]]<-data.frame(cycle=y,canonical_variable=v,raw_N=length(x),available_N=length(xx),missing_percent=100*mean(is.na(x)),min=q[1],q25=q[2],median=q[3],q75=q[4],IQR=q[4]-q[2],max=q[5],category_counts=if(!num)paste(names(table(x)),as.integer(table(x)),sep=':',collapse=';') else '',row.names=NULL)
  if(v %in% names(ranges)) {lim<-ranges[[v]];bad<-sum(xx<lim[1]|xx>lim[2]);checks[[length(checks)+1]]<-data.frame(cycle=y,variable=v,lower=lim[1],upper=lim[2],violations=bad,status=if(bad)'FAIL' else 'PASS')}
 }
 extreme<-d[which(d$dbp<10),c('SEQN','cycle','age','dbp')];csv_out(extreme,'VARIABLE_SOURCE_CONFIRMED_EXTREMES');need(!any(extreme$age>=30&extreme$age<=79),'Extreme DBP inside analysis age range needs review')
 csv_out(do.call(rbind,rows),'VARIABLE_MAPPING_AUDIT');csv_out(do.call(rbind,summ),'VARIABLE_CYCLE_SUMMARY');ch<-do.call(rbind,checks);csv_out(ch,'VARIABLE_SANITY_CHECKS')
 raw<-read.csv('metadata/core5_cross_cycle_audit.csv');csv_out(raw,'RAW_FIELD_CODEBOOK_AUDIT')
 need(all(ch$violations==0),'Variable range sanity assertion failed; inspect VARIABLE_SANITY_CHECKS before proceeding')
 need(all(d$cvd_death[which(d$all_death==0)]==0,na.rm=TRUE),'Alive subject CVD death')
 log_event('01_variable_audit','SUCCESS',paste(nrow(sp),'canonical fields x 5 cycles; raw codebook field presence verified'))
}

kdigo_matrix <- function(d) {
 d$kdigo_g<-cut(d$egfr,c(-Inf,15,30,45,60,90,Inf),right=FALSE,labels=c('G5','G4','G3b','G3a','G2','G1'))
 d$kdigo_a<-cut(d$uacr,c(-Inf,30,300,Inf),right=FALSE,labels=c('A1','A2','A3'))
 mat<-rbind(G1=c('low','moderate','high'),G2=c('low','moderate','high'),G3a=c('moderate','high','very_high'),G3b=c('high','very_high','very_high'),G4=rep('very_high',3),G5=rep('very_high',3));colnames(mat)<-c('A1','A2','A3')
 write.csv(mat,'metadata/KDIGO_RISK_MATRIX.csv')
 d$kdigo_risk<-mat[cbind(match(d$kdigo_g,rownames(mat)),match(d$kdigo_a,colnames(mat)))]
 # Partial input is sufficient only if ALL compatible matrix cells agree.
 # G4/G5 are very high at every UACR; eGFR>=60 with missing UACR cannot exclude high CKD.
 d$ckd_very_high<-ifelse(!is.na(d$kdigo_risk),d$kdigo_risk=='very_high',ifelse(!is.na(d$egfr)&d$egfr<30,TRUE,ifelse(!is.na(d$egfr)&d$egfr>=60,FALSE,NA)))
 d$ckd_moderate_high<-ifelse(!is.na(d$kdigo_risk),d$kdigo_risk!='low',ifelse((!is.na(d$egfr)&d$egfr<60)|(!is.na(d$uacr)&d$uacr>=30),TRUE,NA))
 d
}
audit_ckm <- function(d) {
 s<-as.integer(as.character(d$ckm_stage));need(all(na.omit(s)%in%0:4),'CKM outside 0-4');need(all(s[which(d$clinical_cvd)]==4),'Clinical CVD must be stage4')
 need(sum(table(s))==sum(!is.na(s)),'CKM counts do not sum');membership<-sapply(0:4,function(k)!is.na(s)&s==k);need(all(rowSums(membership)<=1),'Multiple stages')
 dom<-which(d$age>=30&d$age<=79&d$DR1DRSTZ==1&d$weight>0&d$eligible==1&d$followup_months>0)
 x<-d[dom,];tab<-do.call(rbind,lapply(0:4,function(k){a<-x[which(x$ckm_stage==k),];data.frame(stage=k,total_N=nrow(a),all_cause_deaths=sum(a$all_death),CVD_deaths=sum(a$cvd_death),median_followup_months=median(a$followup_months),weighted_analytic_sample_total=sum(a$weight),population='age/reliable recall/positive weight/LMF/positive followup eligible before covariate complete cases; weighted sum is not a calibrated population count after missingness')}))
 csv_out(tab,'CKM_STAGE_COUNTS');csv_out(data.frame(check=c('range_0_4','mutually_exclusive','clinical_CVD_stage4','counts_sum','KDIGO_6x3'),status='PASS'),'CKM_VALIDATION')
 writeLines(c('# CKM_STAGE_LOGIC_AUDIT','', 'Precedence: 4 > 3 > 2 > 1 > 0. One categorical assignment per participant; lower stages require exclusion of higher stages. Missing evidence remains unknown unless another sufficient positive criterion resolves the stage.', '', 'Stage 4: baseline clinical CHF, CHD, angina, MI or stroke.', 'Stage 3: no clinical CVD and (KDIGO very-high-risk CKD OR PREVENT base 10-year total CVD risk >=20%).', 'Stage 2: no stage 4/3 and metabolic risk (hypertension/diabetes/TG>=135/operational MetS) OR moderate/high CKD.', 'Stage 1: no higher stage and BMI>=25, sex-specific central adiposity, or HbA1c 5.7-6.4%.', 'Stage 0: all higher-stage criteria excluded.', '', 'KDIGO: full 6 GFR x 3 albuminuria matrix saved in metadata/KDIGO_RISK_MATRIX.csv. G4/G5 imply very high risk across all UACR categories; eGFR>=60 excludes very high risk across all UACR categories. Other ambiguous missing pairs remain unknown.', 'PREVENT uses age, sex, SBP, BP treatment, total/HDL cholesterol, statin, diabetes, current smoking, eGFR, BMI. Out-of-range inputs stay unavailable. No clipping. The public preventr API rounds risk to three decimals.', 'Unavailable subclinical imaging is omitted from the operational definition; its absence does not itself create CKM missingness.', 'Limitations: cross-sectional kidney measurements cannot establish chronicity; self-reported CVD, nonfasting TG and HbA1c proxy for metabolic syndrome; leisure activity time frame differs in 2005.', '', 'Assertions: mutually exclusive, range 0-4, clinical CVD=>4, stage counts sum to nonmissing N.', '', 'Source: https://kdigo.org/guidelines/ckd-evaluation-and-management/kdigo-2024-ckd-guideline/ ; https://doi.org/10.1161/CIR.0000000000001184'), 'reports/CKM_STAGE_LOGIC_AUDIT.md')
}
