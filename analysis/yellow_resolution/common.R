source('R/core.R');source('R/construct.R')
yr_csv<-function(d,n)csv_out(d,n)
yr_md<-function(x){if(is.null(x)||!nrow(x))return('NOT RUN / unavailable');x[]<-lapply(x,function(z)if(is.numeric(z))ifelse(is.na(z),'NA',formatC(z,digits=5,format='fg')) else gsub('[|\n]',' ',as.character(z)));c(paste('|',paste(names(x),collapse=' | '),'|'),paste('|',paste(rep('---',ncol(x)),collapse=' | '),'|'),apply(x,1,function(z)paste('|',paste(z,collapse=' | '),'|')))}
yr_eligible<-function(){d<-readRDS('data/derived/03_indices.rds');d<-d[which(d$age>=30&d$age<=79&d$DR1DRSTZ==1&d$weight>0&d$eligible==1&d$followup_months>0&!is.na(d$all_death)&!is.na(d$cvd_death)&complete.cases(d[config$indices])),];d$cycle<-factor(d$cycle,levels=config$cycles);d}
