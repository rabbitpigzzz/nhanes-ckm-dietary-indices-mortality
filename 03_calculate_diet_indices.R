source('R/core.R');source('R/food_download.R');library(dietaryindex)
run_step('03_calculate_diet_indices', {
 need(as.character(packageVersion('dietaryindex'))=='2.1','Expected audited dietaryindex 2.1')
 d<-read_required('data/derived/02_ckm.rds')
 ids<-d$SEQN[which(d$age>=30&d$age<=79&d$DR1DRSTZ==1&d$WTDRD1>0&d$energy>0)]
 tots<-iffs<-fps<-fpis<-demos<-list(); foodaudit<-list();rawaudit<-list()
 for(y in config$cycles) {
  suf<-LETTERS[4+(y-2005)/2];code<-sprintf('%02d%02d',y%%100,(y+1)%%100)
  ensure_food_inputs(y,suf,code)
  readn<-function(st)as.data.frame(haven::read_xpt(sprintf('data/raw/%s/%s_%s.xpt',y,st,suf)))
  readf<-function(ty) {f<-sprintf('data/raw/fped/FPED_%s_%s_sas/fped_%s_%s.sas7bdat',ty,code,tolower(ty),code);need(file.exists(f),paste('Missing USDA FPED',f));as.data.frame(haven::read_sas(f))}
  tot<-readn('DR1TOT');iff<-readn('DR1IFF');fp<-readf('DR1TOT');fi<-readf('DR1IFF');demo<-readn('DEMO')
  required_tot<-paste0('DR1T',c('ALCO','VB12','VB6','BCAR','CAFF','CARB','CHOL','KCAL','TFAT','FIBE','FA','IRON','MAGN','MFAT','NIAC','P183','P184','P205','P225','P226','P182','P204','PROT','PFAT','VB2','SFAT','SELE','VB1','VARA','VC','ATOC','ZINC','SODI'))
  require_cols(tot,required_tot,paste('Core-5 nutrients',y))
  require_cols(iff,c('SEQN','DR1ILINE','DR1IFDCD','DR1DRSTZ',paste0('DR1I',c('KCAL','P182','P183','P184','P204','P225','P205','P226','SODI'))),paste('Individual nutrients',y))
  cb<-paste(readLines(paste0('metadata/codebooks/DR1TOT_',suf,'.htm'),warn=FALSE),collapse=' ')
  need(all(vapply(required_tot,function(v)grepl(v,cb,fixed=TRUE),logical(1))),paste('Dietary codebook mismatch',y))
  tot<-tot[tot$SEQN %in% ids,];iff<-iff[iff$SEQN %in% ids,];fp<-fp[fp$SEQN %in% ids,];fi<-fi[fi$SEQN %in% ids,];demo<-demo[demo$SEQN %in% ids,]
  unique_key(tot);unique_key(fp);unique_key(fi,c('SEQN','DR1ILINE'));unique_key(iff,c('SEQN','DR1ILINE'))
  mi<-match(paste(iff$SEQN,iff$DR1ILINE),paste(fi$SEQN,fi$DR1ILINE))
  need(!anyNA(mi)&&all(iff$DR1IFDCD==fi$DR1IFDCD[mi]),paste('FPED food line/code mismatch',y))
  # Determine food membership from EACH cycle's official description, including
  # modification descriptions, rather than 2017-18 default code lists.
  desc<-tolower(fi$DESCRIPTION);fc<-as.character(fi$DR1IFDCD)
  fi$core_ssb<-grepl('^(921|922|923|924|925|951|953|11511|11512|11519|1156)',fc)
  fi$core_lowfat_milk<-grepl('^(111|112)',fc)&grepl('skim|nonfat|lowfat|low-fat|1%|2%|reduced fat',desc)&!grepl('whole',desc)
  fi$core_lowfat_cheese<-grepl('^14',fc)&grepl('nonfat|fat.free|lowfat|low-fat|reduced fat',desc)
  foodaudit[[as.character(y)]]<-unique(data.frame(cycle=y,food_code=fi$DR1IFDCD,description=fi$DESCRIPTION,ssb=fi$core_ssb,lowfat_milk=fi$core_lowfat_milk,lowfat_cheese=fi$core_lowfat_cheese))
  for(v in names(tot)[grepl('^DR1T',names(tot))]) rawaudit[[length(rawaudit)+1]]<-data.frame(cycle=y,variable=v,n=nrow(tot),missing=sum(is.na(tot[[v]])))
  tots[[as.character(y)]]<-tot;iffs[[as.character(y)]]<-iff;fps[[as.character(y)]]<-fp;fpis[[as.character(y)]]<-fi;demos[[as.character(y)]]<-demo
 }
 bind<-function(x)as.data.frame(dplyr::bind_rows(x))
 tot<-bind(tots);iff<-bind(iffs);fp<-bind(fps);fi<-bind(fpis);demo<-bind(demos)
 csv_out(bind(rawaudit),'diet_raw_variable_missing');write.csv(bind(foodaudit),'metadata/core5_food_classification.csv',row.names=FALSE)
 # The fixed 27-component DII omits vitamin D in ALL cycles (not in 2005 totals).
 dii_fields<-paste0('DR1T',c('ALCO','VB12','VB6','BCAR','CAFF','CARB','CHOL','KCAL','TFAT','FIBE','FA','IRON','MAGN','MFAT','NIAC','P183','P184','P205','P225','P226','P182','P204','PROT','PFAT','VB2','SFAT','SELE','VB1','VARA','VC','ATOC','ZINC'))
 require_cols(tot,dii_fields,'DII fixed nutrients');tn<-tot[complete.cases(tot[dii_fields]),setdiff(names(tot),'DR1TVD')]
 # Missing food components propagate to scores; no na.rm=TRUE food sums.
 ftcols<-grep('^DR1T_',names(fp),value=TRUE);ficols<-grep('^DR1I_',names(fi),value=TRUE)
 goodfp<-fp$SEQN[complete.cases(fp[ftcols])]
 goodfi<-setdiff(unique(fi$SEQN),fi$SEQN[!complete.cases(fi[ficols])])
 goodnu<-setdiff(unique(iff$SEQN),iff$SEQN[!complete.cases(iff[grep('^DR1I(KCAL|P182|P183|P184|P204|P225|P205|P226|SODI)$',names(iff))])])
 iid<-intersect(goodfi,goodnu);fi<-fi[fi$SEQN %in% iid,];iff<-iff[iff$SEQN %in% iid,]
 # Persist exact scored function bodies, including every component threshold.
 dir.create('metadata/scoring_source',showWarnings=FALSE)
 for(fun in c('AHEI_NHANES_FPED','DASH_NHANES_FPED','HEI2020_NHANES_FPED','MED_NHANES_FPED','DII_NHANES_FPED'))writeLines(c(paste0('# dietaryindex commit ',config$dietaryindex_sha),paste0(fun,' <- '),deparse(getExportedValue('dietaryindex',fun))),paste0('metadata/scoring_source/',fun,'.R'))
 # Narrow reviewed adapters: per-record cycle-specific membership; include fruit
 # juice in AHEI combined beverage component (upstream wrapper omitted it).
 adapt<-function(fun) {
  f<-getExportedValue('dietaryindex',fun);src<-paste(deparse(body(f),width.cutoff=500),collapse='\n')
  src<-gsub('DR1IFDCD.x %in% SSB','core_ssb',src,fixed=TRUE)
  src<-gsub('DR1IFDCD.x %in% SKIM_MILK','core_lowfat_milk',src,fixed=TRUE)
  src<-gsub('DR1IFDCD.x %in% LOWF_CHEESE','core_lowfat_cheese',src,fixed=TRUE)
  if(fun=='AHEI_NHANES_FPED')src<-sub('sum((ADDED_SUGAR_SSB_SERV * 4/26))','sum((ADDED_SUGAR_SSB_SERV * 4/26) + DR1I_F_JUICE)',src,fixed=TRUE)
  body(f)<-parse(text=src)[[1]]
  if(fun=='AHEI_NHANES_FPED')need(grepl('4/26) + DR1I_F_JUICE',src,fixed=TRUE),'AHEI juice patch did not match audited source')
  writeLines(c(paste0(fun,'_core5 <- '),deparse(f)),paste0('metadata/scoring_source/',fun,'_core5.R'));f
 }
 a<-adapt('AHEI_NHANES_FPED')(fi,iff,SSB_code=numeric())
 da<-adapt('DASH_NHANES_FPED')(fi,iff,SKIM_MILK_code=numeric(),LOWF_CHEESE_code=numeric(),SSB_code=numeric())
 h<-HEI2020_NHANES_FPED(fp[fp$SEQN %in% goodfp,],tot,demo)
 med<-MED_NHANES_FPED(fp[fp$SEQN %in% goodfp,],tot,demo)
 di<-DII_NHANES_FPED(fp,tn,demo)
 scores<-list(mAHEI2010=a,HEI2020=h,DASH=da,aMED=med,DII=di)
 totalnames<-c(mAHEI2010='AHEI_ALL',HEI2020='HEI2020_ALL',DASH='DASH_ALL',aMED='MED_ALL',DII='DII_ALL')
 for(k in names(scores)) {
  s<-as.data.frame(scores[[k]]);unique_key(s);require_cols(s,totalnames[[k]],k)
  score_cols<-setdiff(names(s),c('SEQN',totalnames[[k]],grep('NOETOH|SERV|HEALTHY|UNHEALTHY',names(s),value=TRUE)))
  # Save all package component outputs, not only total scores.
  write.csv(s,paste0('results/tables/components_',k,'.csv'),row.names=FALSE)
  z<-s[c('SEQN',totalnames[[k]])];names(z)[2]<-k;d<-join_strict(d,z)
 }
 need(all(na.omit(d$mAHEI2010)>=0&na.omit(d$mAHEI2010)<=100),'modified AHEI outside 0-100')
 need(ncol(a)-3==10,'modified AHEI must have ten components')
 need(max(abs(a$AHEI_ALL-rowSums(a[setdiff(names(a),c('SEQN','AHEI_ALL','AHEI_NOETOH'))])),na.rm=TRUE)<1e-7,'AHEI component sum mismatch')
 csv_out(data.frame(index=config$indices,available=vapply(d[config$indices],function(x)sum(!is.na(x)),integer(1))),'index_maximum_available')
 # Capture native pre-score serving data, without reimplementing FPED conversion.
 extract_servings<-function(f,marker,...) {
  src<-paste(deparse(body(f),width.cutoff=500),collapse='\n')
  need(grepl(marker,src,fixed=TRUE),paste('Cannot locate scoring boundary',marker))
  src<-sub(marker,paste0('return(as.data.frame(COHORT)); ',marker),src,fixed=TRUE)
  body(f)<-parse(text=src)[[1]];f(...)
 }
 ar<-extract_servings(adapt('AHEI_NHANES_FPED'),'SODIUM_DECILE =',fi,iff,SSB_code=numeric())
 dr<-extract_servings(adapt('DASH_NHANES_FPED'),'quintile_healthy =',fi,iff,SKIM_MILK_code=numeric(),LOWF_CHEESE_code=numeric(),SSB_code=numeric())
 mr<-extract_servings(getExportedValue('dietaryindex','MED_NHANES_FPED'),'median_healthy =',fp[fp$SEQN %in% goodfp,],tot,demo)
 prep<-function(z,prefix){z<-z[c('SEQN',grep('_SERV$',names(z),value=TRUE))];names(z)[-1]<-paste0(prefix,names(z)[-1]);z}
 inputs<-d[which(complete.cases(d[config$indices])),c('SEQN',config$indices)]
 for(z in list(prep(ar,'AH_'),prep(dr,'DA_'),prep(mr,'ME_')))inputs<-join_strict(inputs,z)
 inputs$AH_FIXED<-a$AHEI_ALL[match(inputs$SEQN,a$SEQN)]-a$AHEI_SODIUM[match(inputs$SEQN,a$SEQN)]
 source('R/diet_preprocessing.R');same<-score_with_reference(inputs,inputs)
 for(k in config$indices)need(max(abs(same[[k]]-inputs[[k]]))<1e-8,paste('Native/reference score equivalence failed',k))
 saveRDS(inputs,'data/derived/03_score_inputs.rds')
 dict<-read.csv('metadata/index_component_dictionary.csv')
 audit<-do.call(rbind,lapply(config$indices,function(k){v<-d[[k]][d$age>=30&d$age<=79&d$DR1DRSTZ==1&d$weight>0];q<-quantile(v,c(0,.25,.5,.75,1),na.rm=TRUE);data.frame(score_name=if(k=='mAHEI2010')'modified AHEI-2010' else k,version=if(k=='mAHEI2010')'10 components; no trans fat; 0-100' else if(k=='DII')'27 common components' else 'dietaryindex 2.1 pinned source',components=paste(dict$component[dict$index==k],collapse=';'),raw_variables_and_conversion=paste0('metadata/scoring_source/',dict$scoring_source[match(k,dict$index)],'; docs/CORE5_METHODS.md; raw food classifications metadata/core5_food_classification.csv'),direction=paste('per SD healthier; multiplier',config$direction[[k]]),theoretical_range=switch(k,mAHEI2010='0-100',HEI2020='0-100',DASH='8-40',aMED='0-9',DII='fixed 27 parameter contribution bounds; see DII reference'),observed_min=q[1],observed_max=q[5],mean=mean(v,na.rm=TRUE),SD=sd(v,na.rm=TRUE),median=q[3],IQR=q[4]-q[2],missing_N=sum(is.na(v)),available_N=sum(!is.na(v)),status='SUCCESS',row.names=NULL)}))
 csv_out(audit,'DIET_SCORE_AUDIT')
 saveRDS(d,'data/derived/03_indices.rds')
})
