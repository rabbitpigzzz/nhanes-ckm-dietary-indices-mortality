# Exact native component formulas; empirical references fit on training subjects only.
# Association exposures use the original pooled dietary reference definition.
score_with_reference <- function(x,ref) {
 out<-x[c('SEQN','HEI2020','DII')]
 q<-quantile(ref$AH_SODIUM_SERV,seq(0,1,1/11),na.rm=TRUE)
 sod<-10-findInterval(x$AH_SODIUM_SERV,q[2:11]);sod<-pmax(0,pmin(10,sod))
 # Preserve upstream >= boundary assignment except q[11] belongs to worst band.
 out$mAHEI2010<-x$AH_FIXED+sod
 dc<-c('FRT_FRTJ_SERV','VEG_SERV','NUTSLEG_SERV','WGRAIN_SERV','LOWF_DAIRY_SERV','SODIUM_SERV','REDPROC_MEAT_SERV','SSB_FRTJ_SERV')
 ds<-sapply(seq_along(dc),function(i){v<-paste0('DA_',dc[i]);q<-quantile(ref[[v]],seq(0,1,.2));z<-1+findInterval(x[[v]],q[2:5]);z[x[[v]]==0]<-1;if(i>5)6-z else z})
 out$DASH<-rowSums(ds)
 mc<-c('FRT_FRTJ_SERV','VEG_SERV','WGRAIN_SERV','LEGUMES_SERV','NUTS_SERV','FISH_SERV','REDPROC_MEAT_SERV','MONSATFAT_SERV')
 ms<-sapply(seq_along(mc),function(i){v<-paste0('ME_',mc[i]);z<-as.integer(x[[v]]>=median(ref[[v]],na.rm=TRUE)&x[[v]]!=0);if(i==7)1-z else z})
 out$aMED<-rowSums(ms)+as.integer(x$ME_ALCOHOL_SERV>=10&x$ME_ALCOHOL_SERV<=25)
 need(all(complete.cases(out)),'Missing training-only diet score')
 out
}
attach_diet_inputs <- function(d) {
 r<-read_required('data/derived/03_score_inputs.rds');ii<-match(d$SEQN,r$SEQN);need(!anyNA(ii),'CV missing raw diet serving inputs')
 for(v in setdiff(names(r),names(d)))d[[v]]<-r[[v]][ii]
 d
}
fold_diet_scores <- function(train,test) {
 # Native empirical quantiles are unweighted. Bootstrap references repeat
 # each selected participant by the actual PSU draw count (including 3-PSU strata).
 ref<-train
 if('bootstrap_frequency'%in%names(train)){need(all(train$bootstrap_frequency>=1&train$bootstrap_frequency==as.integer(train$bootstrap_frequency)),'Invalid PSU draw count');ref<-train[rep(seq_len(nrow(train)),train$bootstrap_frequency),]}
 tr<-score_with_reference(train,ref);te<-score_with_reference(test,ref)
 for(k in config$indices){train[[k]]<-tr[[k]];test[[k]]<-te[[k]]}
 list(train=train,test=test)
}
