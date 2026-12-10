# FWF positions transcribed from official 2019 NHANES R reader, lines 175-185.
# Source snapshot: metadata/2019_official_reader.txt (not executed).
ensure_mortality_files <- function(cycles) {
  manifest<-read.csv("metadata/mortality_files.csv",stringsAsFactors=FALSE)
  manifest<-manifest[manifest$cycle%in%cycles,,drop=FALSE]
  need(setequal(manifest$cycle,cycles)&&!anyDuplicated(manifest$cycle),"Incomplete mortality file manifest")
  for(i in seq_len(nrow(manifest))) {
    path<-file.path(config$mortality_data,manifest$filename[i])
    if(file.exists(path)) {
      need(file.exists("logs/downloads.csv"),"Cached LMF lacks provenance log")
      dl<-read.csv("logs/downloads.csv",stringsAsFactors=FALSE)
      saved<-dl[dl$path==path & dl$url==manifest$url[i],,drop=FALSE]
      need(nrow(saved)>0&&tail(saved$sha256,1)==digest::digest(file=path,algo="sha256"),"Cached LMF checksum/provenance mismatch")
    } else download_checked(manifest$url[i],path,"binary")
  }
}
read_lmf_fwf <- function(path,cycle) {
  need(file.exists(path),paste("Mortality file missing:",path))
  lines<-readLines(path,warn=FALSE)
  # CDC records omit trailing blanks in the final field (PERMTH_EXM 46:48).
  # Preserve field positions; only right-pad missing trailing spaces, not values.
  width<-nchar(lines,type="bytes")
  need(length(lines)>0&&all(width>=46L&width<=48L),paste("Unexpected 2019 LMF fixed record length:",path))
  lines<-sprintf("%-48s",lines)
  number<-function(start,end,name) {
    x<-trimws(substr(lines,start,end));miss<-x%in%c("",".")
    need(all(miss|grepl("^[0-9]+$",x)),paste("Invalid numeric FWF field:",name))
    x[miss]<-NA_character_;as.integer(x)
  }
  cause<-trimws(substr(lines,17,19));cause[cause%in%c("",".")]<-NA_character_
  d<-data.frame(SEQN=number(1,6,"SEQN"),cycle=as.integer(cycle),ELIGSTAT=number(15,15,"ELIGSTAT"),MORTSTAT=number(16,16,"MORTSTAT"),UCOD_LEADING=cause,PERMTH_EXM=number(46,48,"PERMTH_EXM"),stringsAsFactors=FALSE)
  unique_key(d);d
}
read_mortality_raw <- function(path,cycles) {
  need(identical(path,config$mortality_data),"Unexpected mortality input path")
  d<-do.call(rbind,lapply(cycles,function(cycle)read_lmf_fwf(file.path(path,sprintf("NHANES_%d_%d_MORT_2019_PUBLIC.dat",cycle,cycle+1L)),cycle)))
  unique_key(d);d
}
