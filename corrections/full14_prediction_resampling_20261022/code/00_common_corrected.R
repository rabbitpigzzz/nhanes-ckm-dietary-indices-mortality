source("analysis/full14_resampling/00_common.R")

correction_root <- "corrections/full14_prediction_resampling_20261022"
resampling_dir <- file.path(correction_root, "results")
resampling_raw_dir <- file.path(resampling_dir, "raw")
resampling_checkpoint_dir <- file.path(correction_root, "checkpoints")
resampling_meta_dir <- file.path(correction_root, "metadata")
resampling_log_dir <- file.path(correction_root, "logs")
resampling_figure_dir <- file.path(resampling_dir, "figures")
for (p in c(resampling_dir, resampling_raw_dir, resampling_checkpoint_dir,
            resampling_meta_dir, resampling_log_dir, resampling_figure_dir))
  dir.create(p, recursive = TRUE, showWarnings = FALSE)

source(file.path(correction_root, "code", "weighted_preprocessing.R"))

rao_wu_draw_count <- function(x, multiplier) {
  ps <- unique(data.frame(stratum = as.character(stratum_key(x)),
                          PSU = as.character(psu_key(x)), stringsAsFactors = FALSE))
  mh <- table(ps$stratum)
  m <- as.numeric(mh[as.character(stratum_key(x))])
  count <- multiplier * (m - 1) / m
  need(all(is.finite(count)) && max(abs(count - round(count))) < 1e-10,
       "Rao-Wu multiplier is inconsistent with integer PSU draw frequency")
  as.integer(round(count))
}

prediction_one_replicate <- function(replicate_id, outcome, x, fold, multiplier, method) {
  support <- replicate_support(x, multiplier, outcome)
  audit_env <- new.env(parent = emptyenv())
  audit_env$replicate <- replicate_id
  audit_env$outcome <- outcome
  audit_env$method <- method
  audit_env$fold <- 0L
  audit_env$rows <- list()
  assign(".correction_audit", audit_env, envir = .GlobalEnv)
  on.exit(if (exists(".correction_audit", envir = .GlobalEnv, inherits = FALSE))
    rm(".correction_audit", envir = .GlobalEnv), add = TRUE)

  tryCatch({
    keep <- is.finite(multiplier) & multiplier > 0
    z <- x[keep, , drop = FALSE]
    z$replicate_multiplier <- multiplier[keep]
    if (identical(method, "Rao-Wu")) {
      counts <- rao_wu_draw_count(x, multiplier)
      z$preprocess_weight <- counts[keep]
      need(all(z$preprocess_weight >= 1L), "Positive Rao-Wu units require positive draw counts")
    } else if (identical(method, "balanced Fay generalized")) {
      z$preprocess_weight <- multiplier[keep]
      need(all(is.finite(z$preprocess_weight) & z$preprocess_weight > 0),
           "Invalid Fay preprocessing multiplier")
    } else stop("Unsupported prediction replicate method")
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
      message = paste(ans$warnings, collapse = " | ")),
      preprocessing = bind_rows(audit_env$rows))
  }, error = function(e) list(metrics = NULL, status = data.frame(
    replicate = replicate_id, outcome = outcome, analysis = "prediction",
    method = method, status = "FAIL", N = support[["N"]],
    events = support[["events"]], PSU = support[["PSU"]],
    event_PSU = support[["event_PSU"]], stage = "CV/model/IPCW/calibration",
    message = conditionMessage(e)), preprocessing = bind_rows(audit_env$rows)))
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
    status = bind_rows(lapply(allres, `[[`, "status")),
    preprocessing = bind_rows(lapply(allres, `[[`, "preprocessing")))
}
