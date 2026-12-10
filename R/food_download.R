# USDA self-extracting archives are READ as archives; never execute Windows EXEs.
ensure_food_inputs <- function(y,suffix,code) {
 source('R/preflight_sample.R')
 for(ext in c('htm','xpt')) {
  file<-paste0('DR1IFF_',suffix,'.',ext);path<-if(ext=='xpt')paste0('data/raw/',y,'/',file) else paste0('metadata/codebooks/',file)
  cached_download(sprintf('https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%s/DataFiles/%s',y,file),path,if(ext=='xpt')'xpt' else 'html')
 }
 for(ty in c('DR1TOT','DR1IFF')) {
  filename<-sprintf('FPED_%s_%s_sas.exe',ty,code);archive<-paste0('data/raw/fped/',filename)
  cached_download(paste0('https://www.ars.usda.gov/ARSUserFiles/80400530/apps/',filename),archive,'binary')
  dir<-sub('\\.exe$','',archive);sas<-file.path(dir,sprintf('fped_%s_%s.sas7bdat',tolower(ty),code))
  if(!file.exists(sas)) {
   ex<-Sys.which('7zz');if(!nzchar(ex))ex<-Sys.which('7z')
   if(!nzchar(ex)&&Sys.info()[['sysname']]=='Darwin'&&file.exists('tools/7zz'))ex<-normalizePath('tools/7zz')
   need(nzchar(ex),'7-Zip extractor required for USDA archives; install 7zz/7z or use included extracted cache')
   rc<-system2(ex,c('x',shQuote(archive),shQuote(paste0('-o',dir)),'-y'),stdout=TRUE,stderr=TRUE)
   need(is.null(attr(rc,'status'))&&file.exists(sas),paste('USDA extraction failed',filename,paste(rc,collapse=' ')))
  }
 }
}
