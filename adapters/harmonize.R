# Core-5 explicit cross-cycle harmonization. No unavailable field is guessed.
harmonize <- function(manifest=NULL) {
  source('R/preflight_sample.R')
  audits<-list(); out<-list()
  yn<-function(x) ifelse(x==1,TRUE,ifelse(x==2,FALSE,NA))
  valid<-function(x,values) ifelse(x %in% values,x,NA)
  dict_path<-'data/raw/RXQ_DRUG.xpt'
  for(ext in c('htm','xpt')) {
    path<-if(ext=='htm') 'metadata/codebooks/RXQ_DRUG.htm' else dict_path
    if(!file.exists(path)) download_checked(paste0('https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/1988/DataFiles/RXQ_DRUG.',ext),path,if(ext=='xpt') 'xpt' else 'html')
  }
  dict<-as.data.frame(haven::read_xpt(dict_path));unique_key(dict,'RXDDRGID')
  drug_categories<-dict[grep('CN',names(dict))]
  bpclasses<-c('ANGIOTENSIN CONVERTING ENZYME (ACE) INHIBITORS','ANGIOTENSIN II INHIBITORS','BETA-ADRENERGIC BLOCKING AGENTS','CALCIUM CHANNEL BLOCKING AGENTS','DIURETICS','ANTIADRENERGIC AGENTS, CENTRALLY ACTING','ANTIADRENERGIC AGENTS, PERIPHERALLY ACTING','VASODILATORS','RENIN INHIBITORS','ANTIHYPERTENSIVE COMBINATIONS')
  classflag<-function(classes) apply(drug_categories,1,function(x)if(all(is.na(x)|trimws(x)=='',na.rm=TRUE)) NA else any(x %in% classes))
  dict$antihypertensive<-classflag(bpclasses)
  dict$lipid_lowering<-classflag('ANTIHYPERLIPIDEMIC AGENTS')
  dict$statin<-classflag('HMG-COA REDUCTASE INHIBITORS (STATINS)')
  dict$glucose_lowering<-classflag('ANTIDIABETIC AGENTS')
  write.csv(dict[c('RXDDRGID','RXDDRUG','antihypertensive','lipid_lowering','statin','glucose_lowering')],'metadata/medication_classification.csv',row.names=FALSE)
  for(y in config$cycles) {
    suffix<-LETTERS[4+(y-2005)/2]
    getd<-function(stem,cols) {
      name<-paste0(stem,'_',suffix);path<-sprintf('data/raw/%s/%s.xpt',y,name); doc<-paste0('metadata/codebooks/',name,'.htm')
      base<-sprintf('https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%s/DataFiles/%s',y,name)
      cached_download(paste0(base,'.xpt'),path,'xpt');cached_download(paste0(base,'.htm'),doc,'html')
      d<-as.data.frame(haven::read_xpt(path));require_cols(d,cols,name)
      html<-paste(readLines(doc,warn=FALSE),collapse=' ')
      for(v in cols) {
        need(grepl(tolower(paste0('id="',v,'"')),tolower(html),fixed=TRUE),paste('Codebook variable missing',y,name,v))
        audits[[length(audits)+1]]<<-data.frame(cycle=y,dataset=name,variable=v,label=attr(d[[v]],'label'),n=nrow(d),missing=sum(is.na(d[[v]])),verified=TRUE,source=base,sha256=digest::digest(file=path,algo='sha256'))
      }
      d[,cols,drop=FALSE]
    }
    d<-getd('DEMO',c('SEQN','RIDAGEYR','RIAGENDR','RIDRETH1','DMDEDUC2','INDFMPIR','SDMVPSU','SDMVSTRA'))
    fields<-list(DR1TOT=c('WTDRD1','DR1DRSTZ','DR1TKCAL'),BMX=c('BMXBMI','BMXWAIST'),BPX=c(paste0('BPXSY',1:4),paste0('BPXDI',1:4)),GHB='LBXGH',BIOPRO=c('LBXSCR','LBXSTR'),HDL='LBDHDD',TCHOL='LBXTC',ALB_CR=c('URXUMA','URXUCR'),DIQ=c('DIQ010','DIQ050',if(y<=2007)'DID070' else 'DIQ070'),BPQ=c('BPQ020','BPQ040A','BPQ050A','BPQ060','BPQ080','BPQ090D','BPQ100D'),MCQ=paste0('MCQ160',c('B','C','D','E','F')),SMQ=c('SMQ020','SMQ040'),ALQ=c('ALQ101','ALQ110','ALQ120Q','ALQ120U','ALQ130'),PAQ=if(y==2005)c('PAD200','PAD320') else c('PAQ650','PAQ665'))
    for(st in names(fields)) d<-join_strict(d,getd(st,c('SEQN',fields[[st]])))
    rx<-getd('RXQ_RX',c('SEQN','RXDUSE','RXDDRGID','RXDDRUG'))
    mid<-match(rx$RXDDRGID,dict$RXDDRGID)
    for(k in c('antihypertensive','lipid_lowering','statin','glucose_lowering')) {
      v<-ifelse(rx$RXDUSE==2,FALSE,ifelse(rx$RXDUSE==1,dict[[k]][mid],NA))
      grouped<-tapply(v,rx$SEQN,function(x)if(any(x %in% TRUE)) TRUE else if(anyNA(x)) NA else FALSE)
      d[[k]]<-as.logical(grouped[as.character(d$SEQN)])
    }
    badrx<-rx[rx$RXDUSE==1&is.na(mid),];badrx<-badrx[!is.na(badrx$SEQN),]
    csv_out(transform(badrx,cycle=y),paste0('unmapped_drugs_',y))
    d$cycle<-y;d$age<-d$RIDAGEYR;d$sex<-factor(d$RIAGENDR,1:2,c('Male','Female'));d$race<-factor(valid(d$RIDRETH1,1:5));d$education<-factor(valid(d$DMDEDUC2,1:5));d$pir<-d$INDFMPIR
    d$energy<-d$DR1TKCAL;d$weight<-d$WTDRD1/length(config$cycles)
    # Available valid repeated examination readings; all missing remains NA.
    meanbp<-function(prefix) {m<-as.matrix(d[paste0(prefix,1:4)]);m[m<=0]<-NA;v<-rowMeans(m,na.rm=TRUE);v[!is.finite(v)]<-NA;v}
    d$sbp<-meanbp('BPXSY');d$dbp<-meanbp('BPXDI');d$bmi<-d$BMXBMI;d$waist<-d$BMXWAIST;d$hba1c<-d$LBXGH
    d$creatinine<-if(y==2005)-0.016+0.978*d$LBXSCR else d$LBXSCR
    d$egfr<-egfr_2021(d$creatinine,d$age,d$RIAGENDR==2);d$uacr<-100*d$URXUMA/d$URXUCR;d$uacr[!is.finite(d$uacr)|d$uacr<=0]<-NA
    d$log_uacr<-log(d$uacr);d$total_c<-d$LBXTC;d$hdl_c<-d$LBDHDD;d$non_hdl<-d$total_c-d$hdl_c;d$triglycerides<-d$LBXSTR
    d$smoking<-factor(ifelse(d$SMQ020==2,'Never',ifelse(d$SMQ020==1&d$SMQ040==3,'Former',ifelse(d$SMQ020==1&d$SMQ040 %in% 1:2,'Current',NA))),levels=c('Never','Former','Current'))
    # Binary past-year regular drinking uses identical question across all cycles;
    # it does not misclassify skipped frequency questions as unknown/zero.
    freq<-ifelse(d$ALQ120Q %in% 0:365,d$ALQ120Q,NA_real_)
    annual<-freq*ifelse(d$ALQ120U==1,52,ifelse(d$ALQ120U==2,12,ifelse(d$ALQ120U==3,1,NA)))
    drinks<-ifelse(d$ALQ130 %in% 1:99,d$ALQ130,NA_real_)*annual/365
    d$alcohol<-factor(ifelse(d$ALQ101==2&d$ALQ110==2,'Rare_lifetime',ifelse(freq==0,'Former',ifelse(drinks>ifelse(d$sex=='Female',1,2),'Above_moderate',ifelse(drinks>0,'Current_moderate',NA)))),levels=c('Rare_lifetime','Former','Current_moderate','Above_moderate'))
    a<-if(y==2005) d$PAD200 else d$PAQ650;b<-if(y==2005)d$PAD320 else d$PAQ665
    pa<-function(x)ifelse(x==1,TRUE,ifelse(x %in% if(y==2005)c(2,3) else 2,FALSE,NA))
    d$physical_activity<-factor(pa(a)|pa(b),levels=c(FALSE,TRUE),labels=c('No_leisure_MVPA','Any_leisure_MVPA'))
    # Borderline diagnosis is not diabetes; diagnostic/treatment/lab evidence wins.
    diagnosis<-ifelse(d$DIQ010==1,TRUE,ifelse(d$DIQ010 %in% c(2,3),FALSE,NA))
    d$diabetes<-diagnosis | d$hba1c>=6.5 | d$glucose_lowering
    d$clinical_cvd<-Reduce(`|`,lapply(d[paste0('MCQ160',c('B','C','D','E','F'))],yn))
    out[[as.character(y)]]<-d
  }
  audit<-do.call(rbind,audits);write.csv(audit,'metadata/core5_cross_cycle_audit.csv',row.names=FALSE)
  dplyr::bind_rows(out)
}
