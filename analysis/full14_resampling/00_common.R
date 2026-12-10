source("analysis/full14_formal/00_common.R")

old_def_only <- Sys.getenv("FULL14_DEFINITIONS_ONLY", unset = NA_character_)
Sys.setenv(FULL14_DEFINITIONS_ONLY = "1")
source("analysis/full14_formal/03_prediction.R")
if (is.na(old_def_only)) Sys.unsetenv("FULL14_DEFINITIONS_ONLY") else Sys.setenv(FULL14_DEFINITIONS_ONLY = old_def_only)

suppressPackageStartupMessages({
  library(dplyr)
  library(survey)
  library(survival)
  library(svrep)
})

resampling_seed <- 20260905L
rw_attempts <- 500L
fay_attempts <- 80L
resampling_dir <- "results/full14_resampling"
resampling_raw_dir <- file.path(resampling_dir, "raw")
resampling_checkpoint_dir <- file.path(resampling_dir, "checkpoints")
resampling_meta_dir <- "metadata/full14_resampling"
resampling_log_dir <- "logs/full14_resampling"
resampling_figure_dir <- "figures/full14_resampling"
for (p in c(resampling_dir, resampling_raw_dir, resampling_checkpoint_dir,
            resampling_meta_dir, resampling_log_dir, resampling_figure_dir))
  dir.create(p, recursive = TRUE, showWarnings = FALSE)

res_write <- function(x, name, dir = resampling_dir) {
  write.csv(x, file.path(dir, name), row.names = FALSE, na = "")
}

psu_key <- function(x) interaction(x$cycle, x$SDMVSTRA, x$SDMVPSU, drop = TRUE)
stratum_key <- function(x) interaction(x$cycle, x$SDMVSTRA, drop = TRUE)

capture_warnings <- function(expr) {
  w <- character()
  value <- withCallingHandlers(expr, warning = function(e) {
    w <<- c(w, conditionMessage(e))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = unique(w))
}

q3 <- function(x) {
  if (!length(x) || all(!is.finite(x))) return(c(lower = NA_real_, median = NA_real_, upper = NA_real_))
  setNames(as.numeric(stats::quantile(x[is.finite(x)], c(.025, .5, .975), names = FALSE)),
           c("lower", "median", "upper"))
}

rank_string <- function(x) {
  z <- table(factor(x, levels = seq_along(full14)))
  paste(seq_along(z), as.integer(z), sep = ":", collapse = ";")
}

replicate_support <- function(x, multiplier, outcome) {
  pos <- is.finite(multiplier) & multiplier > 0
  ev <- pos & x[[outcome]] == 1L
  c(N = sum(pos), events = sum(x[[outcome]][pos]),
    PSU = length(unique(psu_key(x)[pos])),
    event_PSU = length(unique(psu_key(x)[ev])))
}

full14_point_assoc <- function(outcome) {
  a <- read.csv(file.path(formal_dir, "FULL14_ASSOCIATION_POINT_ESTIMATES.csv"), check.names = FALSE)
  a[a$outcome_variable == outcome & a$model == "B", ]
}

full14_point_pred <- function(outcome) {
  p <- read.csv(file.path(formal_dir, "FULL14_PREDICTION_POINT_ESTIMATES.csv"), check.names = FALSE)
  p[p$outcome == outcome, ]
}

load_resampling_inputs <- function() {
  list(
    samples = readRDS(file.path(formal_derived_dir, "FULL14_COMMON_SAMPLES.rds")),
    std = read.csv(file.path(formal_dir, "FULL14_STANDARDIZATION.csv"), check.names = FALSE),
    fold_map = read.csv(file.path(formal_dir, "FULL14_PSU_CV_FOLDS.csv"), check.names = FALSE),
    weights = readRDS(file.path(resampling_meta_dir, "FULL14_SHARED_REPLICATE_MULTIPLIERS.rds"))
  )
}

prediction_one_replicate <- function(replicate_id, outcome, x, fold, multiplier, method) {
  support <- replicate_support(x, multiplier, outcome)
  tryCatch({
    keep <- is.finite(multiplier) & multiplier > 0
    z <- x[keep, , drop = FALSE]
    z$weight <- z$weight * multiplier[keep]
    f <- fold[keep]
    key <- psu_key(z)
    stopifnot(all(tapply(f, key, function(v) length(unique(v))) == 1L))
    ans <- capture_warnings(cv_compare(z, fold = f, outcomes = outcome, fold_se = FALSE))
    tab <- ans$value$metrics
    tab$replicate <- replicate_id
    tab$method <- method
    tab$N_positive <- support[["N"]]
    tab$events <- support[["events"]]
    tab$PSU_positive <- support[["PSU"]]
    tab$event_PSU <- support[["event_PSU"]]
    tab$warning <- paste(ans$warnings, collapse = " | ")
    tab$status <- "SUCCESS"
    list(metrics = tab, status = data.frame(
      replicate = replicate_id, outcome = outcome, analysis = "prediction",
      method = method, status = "SUCCESS", N = support[["N"]],
      events = support[["events"]], PSU = support[["PSU"]],
      event_PSU = support[["event_PSU"]], stage = "complete CV",
      message = paste(ans$warnings, collapse = " | ")))
  }, error = function(e) list(metrics = NULL, status = data.frame(
    replicate = replicate_id, outcome = outcome, analysis = "prediction",
    method = method, status = "FAIL", N = support[["N"]],
    events = support[["events"]], PSU = support[["PSU"]],
    event_PSU = support[["event_PSU"]], stage = "CV/model/IPCW/calibration",
    message = conditionMessage(e))))
}

run_prediction_replicates <- function(outcome, method, attempts, x, fold, mult_matrix,
                                      checkpoint_subdir, cores = 4L) {
  cp <- file.path(resampling_checkpoint_dir, checkpoint_subdir)
  dir.create(cp, recursive = TRUE, showWarnings = FALSE)
  one <- function(b) {
    path <- file.path(cp, sprintf("replicate_%03d.rds", b))
    if (file.exists(path)) return(readRDS(path))
    mult <- mult_matrix[match(as.character(psu_key(x)), rownames(mult_matrix)), b]
    if (anyNA(mult)) stop("Replicate multiplier mapping failed")
    out <- prediction_one_replicate(b, outcome, x, fold, mult, method)
    saveRDS(out, path, version = 3)
    out
  }
  allres <- vector("list", attempts)
  for (batch in split(seq_len(attempts), ceiling(seq_len(attempts) / cores))) {
    z <- parallel::mclapply(batch, one, mc.cores = min(cores, length(batch)), mc.set.seed = FALSE)
    allres[batch] <- z
    cat(sprintf("%s %s: %d/%d replicates checkpointed\n", outcome, method, max(batch), attempts))
    flush.console()
  }
  list(
    metrics = bind_rows(lapply(allres, `[[`, "metrics")),
    status = bind_rows(lapply(allres, `[[`, "status"))
  )
}

