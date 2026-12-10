source("R/core.R")
run_step("00_packages", {
  packages<-c("survey","survival","mice","haven","digest","curl","jsonlite","ggplot2","splines","dplyr","tidyr","readr","preventr","dietaryindex")
  missing<-packages[!vapply(packages,requireNamespace,quietly=TRUE,FUN.VALUE=logical(1))]
  install_requested<-"--install" %in% commandArgs(TRUE)
  if(install_requested) {
    cran_missing<-setdiff(missing,"dietaryindex")
    if(length(cran_missing))install.packages(cran_missing,repos="https://cloud.r-project.org")
  }
  if((install_requested&&!requireNamespace("dietaryindex",quietly=TRUE)) || "--install-dietaryindex" %in% commandArgs(TRUE)) {
    if(!requireNamespace("remotes",quietly=TRUE)&&install_requested)install.packages("remotes",repos="https://cloud.r-project.org")
    need(requireNamespace("remotes",quietly=TRUE),"Install remotes first")
    remotes::install_github(paste0("jamesjiadazhan/dietaryindex@",config$dietaryindex_sha),upgrade="never")
  }
  missing<-packages[!vapply(packages,requireNamespace,quietly=TRUE,FUN.VALUE=logical(1))]
  need(!length(missing),paste("Missing packages:",paste(missing,collapse=","),"; run Rscript 00_packages.R --install or restore_environment.R"))
  if(file.exists("renv.lock")) {
    lock<-jsonlite::read_json("renv.lock",simplifyVector=FALSE)
    need(identical(as.character(getRversion()),lock$R$Version),"R version differs from lock; restore the recorded environment or explicitly revise the protocol")
    for(p in packages) if(!is.null(lock$Packages[[p]])) need(isTRUE(packageVersion(p)==package_version(lock$Packages[[p]]$Version)),paste("Package version differs from lock:",p,"; use restore_environment.R"))
  }
  versions<-data.frame(package=packages,version=vapply(packages,function(p)as.character(packageVersion(p)),character(1)))
  write.csv(versions,"metadata/runtime_packages.csv",row.names=FALSE)
  writeLines(capture.output(sessionInfo()),"logs/sessionInfo.txt")
})
