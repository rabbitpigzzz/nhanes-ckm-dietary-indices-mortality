root <- normalizePath(getwd(), mustWork=TRUE)
if (!file.exists("config.R")) stop("Run Rscript from the project root.")
source("config.R")
for (p in c("logs", "data/raw", "data/input", "data/derived", "metadata", "results/tables", "results/figures", "results/models", "reports")) dir.create(p, recursive=TRUE, showWarnings=FALSE)
set.seed(config$seed)
options(survey.lonely.psu="fail", survey.adjust.domain.lonely=TRUE)

log_event <- function(step, status, message) {
  line <- data.frame(time=format(Sys.time(), tz="UTC", usetz=TRUE), step=step, status=status, message=gsub("[\r\n]", " ", message))
  file <- "logs/events.csv"
  write.table(line, file, sep=",", row.names=FALSE, col.names=!file.exists(file), append=file.exists(file), qmethod="double")
  message(sprintf("[%s] %s: %s", status, step, line$message))
}
abort <- function(message) stop(message, call.=FALSE)
need <- function(condition, message) if (!isTRUE(condition)) abort(message)
require_cols <- function(d, cols, label="data") {
  missing <- setdiff(cols, names(d)); need(!length(missing), paste(label, "missing columns:", paste(missing, collapse=", ")))
}
source("R/outcomes.R")
unique_key <- function(d, key="SEQN") {
  require_cols(d,key); need(!anyNA(d[key]) && !anyDuplicated(d[key]), paste("Missing/duplicate key:", paste(key, collapse="+")))
}
join_strict <- function(x,y,by="SEQN") {
  unique_key(x,by); unique_key(y,by)
  overlap <- intersect(setdiff(names(x),by),setdiff(names(y),by))
  need(!length(overlap), paste("Ambiguous overlapping fields:",paste(overlap,collapse=",")))
  merge(x,y,by=by,all.x=TRUE,sort=FALSE)
}
csv_out <- function(d, name) write.csv(d, file.path("results/tables",paste0(name,".csv")), row.names=FALSE, na="")
read_required <- function(file) { need(file.exists(file),paste("Required input missing:",file)); readRDS(file) }
run_step <- function(name, code) {
  log_event(name,"START","Started")
  tryCatch(withCallingHandlers({ force(code); log_event(name,"COMPLETE","Finished") },
    warning=function(w) { log_event(name,"WARNING",conditionMessage(w)) }),
    error=function(e) { log_event(name,"FAILED",conditionMessage(e)); stop(e) })
}
audit_gate <- function(items) {
  a <- read.csv(config$audit_file,stringsAsFactors=FALSE)
  require_cols(a,c("item","verified","evidence_file","sha256","notes"))
  for (key in items) {
    r <- a[a$item==key,,drop=FALSE]
    need(nrow(r)==1L,paste("Audit record missing:",key))
    need(isTRUE(r$verified),paste("Unresolved audit:",key,r$notes))
    need(nzchar(r$evidence_file) && file.exists(r$evidence_file),paste("Evidence file missing:",key))
    need(identical(digest::digest(file=r$evidence_file,algo="sha256"),r$sha256),paste("Evidence hash mismatch:",key))
  }
}
download_checked <- function(url,dest,type=c("binary","xpt","html","pdf")) {
  type<-match.arg(type); dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
  tmp<-paste0(dest,".partial"); on.exit(unlink(c(tmp,paste0(tmp,".curltmp"))),add=TRUE)
  curl::curl_download(url,tmp,quiet=TRUE,handle=curl::new_handle(failonerror=TRUE,timeout=120,connecttimeout=30))
  need(file.exists(tmp)&&file.info(tmp)$size>0,paste("Empty download:",url))
  sig<-if(type=="binary")"" else rawToChar(readBin(tmp,"raw",n=80),multiple=FALSE)
  if(type=="xpt") need(startsWith(sig,"HEADER RECORD*******LIBRARY HEADER RECORD"),paste("Not SAS transport (possibly HTML):",url))
  if(type=="pdf") need(startsWith(sig,"%PDF"),paste("Not PDF:",url))
  if(type=="html") need(grepl("<",sig,fixed=TRUE),paste("Not HTML:",url))
  need(file.rename(tmp,dest),paste("Cannot commit download:",dest))
  row<-data.frame(url=url,path=dest,sha256=digest::digest(file=dest,algo="sha256"),bytes=file.info(dest)$size,utc=format(Sys.time(),tz="UTC",usetz=TRUE))
  file<-"logs/downloads.csv"
  write.table(row,file,sep=",",row.names=FALSE,col.names=!file.exists(file),append=file.exists(file),qmethod="double")
  invisible(dest)
}
design_of <- function(d) {
  require_cols(d,c("SDMVPSU","SDMVSTRA","cycle","weight"))
  need(all(is.finite(d$weight)&d$weight>0),"Invalid positive dietary weights")
  d$stratum_id<-interaction(d$cycle,d$SDMVSTRA,drop=TRUE)
  d$psu_id<-interaction(d$cycle,d$SDMVSTRA,d$SDMVPSU,drop=TRUE)
  survey::svydesign(ids=~psu_id,strata=~stratum_id,weights=~weight,data=d,nest=TRUE)
}
wmean <- function(x,w) sum(x*w)/sum(w)
wsd <- function(x,w) sqrt(wmean((x-wmean(x,w))^2,w))
wquantile <- function(x,w,p) {
  need(all(is.finite(x))&&all(is.finite(w)&w>0),"Invalid weighted quantile input")
  o<-order(x); x<-x[o]; w<-w[o]
  vapply(p,function(q) x[which(cumsum(w)/sum(w)>=q)[1]],numeric(1))
}
association_covariates <- c("age","sex","race","education","pir","smoking","alcohol","physical_activity","energy","cycle")
clinical_covariates <- c("age","sex","race","ckm_stage","sbp","hba1c","diabetes","non_hdl","egfr","log_uacr","smoking","antihypertensive","lipid_lowering","glucose_lowering")
all_covariates <- unique(c(association_covariates, clinical_covariates))
model_formula <- function(event, terms, start=FALSE) {
  response<-if(start) sprintf("survival::Surv(entry_months, followup_months, %s)",event) else sprintf("survival::Surv(followup_months, %s)",event)
  reformulate(terms,response=response)
}
