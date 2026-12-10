source('analysis/yellow_resolution/common.R')
source('R/prediction.R')
recovery_dir<-'results/ckm_recovery/models'
rcsv<-function(d,n)write.csv(d,paste0('results/tables/',n,'.csv'),row.names=FALSE,na='')
psukey<-function(d)paste(d$cycle,d$SDMVSTRA,d$SDMVPSU,sep=':')
strkey<-function(d)paste(d$cycle,d$SDMVSTRA,sep=':')
get_bounds<-function(){v<-get('valid',asNamespace('preventr'));list(age=v$age_prevent,sbp=v$sbp,total_c=v$total_c[['mg/dL']],hdl_c=v$hdl_c[['mg/dL']],egfr=v$egfr,bmi=v$bmi)}
prevent_inputs<-function(d) data.frame(age=d$age,sex=tolower(as.character(d$sex)),sbp=d$sbp,bp_tx=d$antihypertensive,total_c=d$total_c,hdl_c=d$hdl_c,statin=d$statin,dm=d$diabetes,smoking=as.character(d$smoking)=='Current',egfr=d$egfr,bmi=d$bmi)
boundary_inputs<-function(p){for(v in names(get_bounds())){b<-get_bounds()[[v]];p[[v]]<-pmax(b[1],pmin(b[2],p[[v]]))};p}
# Vectorized evaluation of the pinned package's own base_10yr coefficients.
# Same transforms, unit conversion and three-decimal half-up rounding; validated
# against every original available risk and real boundary cases before use.
prevent_vector<-function(p){
 ok<-complete.cases(p);for(v in names(get_bounds())){b<-get_bounds()[[v]];ok<-ok&!is.na(p[[v]])&p[[v]]>=b[1]&p[[v]]<=b[2]}
 ok<-ok&p$sex%in%c('female','male');ans<-rep(NA_real_,nrow(p));x<-p[which(ok),];if(!nrow(x))return(ans)
 age<-(x$age-55)/10;nh<-preventr:::convert_chol_to_mmol(x$total_c-x$hdl_c)-3.5;hd<-(preventr:::convert_chol_to_mmol(x$hdl_c)-1.3)/.3;sb1<-(pmin(x$sbp,110)-110)/20;sb2<-(pmax(x$sbp,110)-130)/20;bm1<-(pmin(x$bmi,30)-25)/5;bm2<-(pmax(x$bmi,30)-30)/5;eg1<-(pmin(x$egfr,60)-60)/-15;eg2<-(pmax(x$egfr,60)-90)/-15
 X<-cbind(age,nh,hd,sb1,sb2,x$dm,x$smoking,bm1,bm2,eg1,eg2,x$bp_tx,x$statin,x$bp_tx*sb2,x$statin*nh,age*nh,age*hd,age*sb2,age*x$dm,age*x$smoking,age*bm2,age*eg1,1)
 co<-preventr:::base_10yr;need(ncol(X)==nrow(co),'PREVENT coefficient count changed')
 eta<-rowSums(X*t(vapply(x$sex,function(s)co[[paste0(s,'_total_cvd')]],numeric(ncol(X)))))
 ans[which(ok)]<-preventr:::round_half_up(exp(eta)/(1+exp(eta)),3);ans
}
rederive_ckm<-function(d,boundary=FALSE){
 d$egfr<-egfr_2021(d$creatinine,d$age,d$sex=='Female');d$log_uacr<-log(d$uacr);d$non_hdl<-d$total_c-d$hdl_c
 diag<-if('hx_diabetes'%in%names(d))d$hx_diabetes else ifelse(d$DIQ010==1,TRUE,ifelse(d$DIQ010%in%c(2,3),FALSE,NA));d$diabetes<-diag|d$hba1c>=6.5|d$glucose_lowering
 yn<-function(x)ifelse(x==1,TRUE,ifelse(x==2,FALSE,NA));d$clinical_cvd<-if('hx_MCQ160B'%in%names(d))Reduce(`|`,d[paste0('hx_MCQ160',c('B','C','D','E','F'))]) else Reduce(`|`,lapply(d[paste0('MCQ160',c('B','C','D','E','F'))],yn))
 p<-prevent_inputs(d);if(boundary)p<-boundary_inputs(p);d$prevent10<-prevent_vector(p)
 d$kdigo_g<-cut(d$egfr,c(-Inf,15,30,45,60,90,Inf),right=FALSE,labels=c('G5','G4','G3b','G3a','G2','G1'));d$kdigo_a<-cut(d$uacr,c(-Inf,30,300,Inf),right=FALSE,labels=c('A1','A2','A3'))
 mat<-as.matrix(read.csv('metadata/KDIGO_RISK_MATRIX.csv',row.names=1,check.names=FALSE));d$kdigo_risk<-mat[cbind(match(d$kdigo_g,rownames(mat)),match(d$kdigo_a,colnames(mat)))]
 d$ckd_very_high<-ifelse(!is.na(d$kdigo_risk),d$kdigo_risk=='very_high',ifelse(!is.na(d$egfr)&d$egfr<30,TRUE,ifelse(!is.na(d$egfr)&d$egfr>=60,FALSE,NA)))
 d$ckd_moderate_high<-ifelse(!is.na(d$kdigo_risk),d$kdigo_risk!='low',ifelse((!is.na(d$egfr)&d$egfr<60)|(!is.na(d$uacr)&d$uacr>=30),TRUE,NA))
 d$high_predicted_cvd<-d$prevent10>=.20;central<-d$waist>=ifelse(d$sex=='Female',88,102);pre<-d$hba1c>=5.7&d$hba1c<6.5
 hyp<-d$sbp>=130|d$dbp>=80|d$antihypertensive|if('hx_hypertension'%in%names(d))d$hx_hypertension else yn(d$BPQ020)
 mc<-cbind(central,d$hdl_c<ifelse(d$sex=='Female',50,40),d$triglycerides>=150,hyp,d$hba1c>=5.7)
 met<-ifelse(rowSums(mc,na.rm=TRUE)>=3,TRUE,ifelse(rowSums(!mc,na.rm=TRUE)>=3,FALSE,NA))
 d$adiposity_or_prediabetes<-d$bmi>=25|central|pre;d$metabolic_risk<-hyp|d$diabetes|d$triglycerides>=135|met
 d<-ckm_assign(d);need(all(as.character(d$ckm_stage[which(d$clinical_cvd)])=='4'),'Clinical CVD outside stage 4');d
}
stage_counts<-function(d,version,imputation=0,sample='eligible')do.call(rbind,lapply(c(as.character(0:4),'UNASSIGNED'),function(s){ii<-if(s=='UNASSIGNED')which(is.na(d$ckm_stage)) else which(d$ckm_stage==s);x<-d[ii,];data.frame(analysis_version=version,imputation=imputation,sample=sample,stage=s,N=nrow(x),all_cause_deaths=sum(x$all_death),CVD_deaths=sum(x$cvd_death),CVD_event_PSUs=length(unique(psukey(x[x$cvd_death==1,]))))}))
make_sample<-function(d,type){v<-if(type=='association')c(association_covariates,'ckm_stage') else clinical_covariates;x<-d[complete.cases(d[c(v,config$indices)]),];standardize_indices(x)$data}
