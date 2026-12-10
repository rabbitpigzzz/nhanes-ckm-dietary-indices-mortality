source("analysis/full14_resampling/00_common.R")
inp <- load_resampling_inputs()

make_rep_design <- function(outcome, method) {
  sample_name <- paste0(ifelse(outcome == "all_death", "all_cause", "cvd"), "_association")
  x <- inp$samples[[sample_name]]
  constants <- inp$std[inp$std$sample == sample_name, ]
  for (index in full14) {
    cc <- constants[constants$index == index, ]
    x[[full14_safe[[index]]]] <-
      (full14_direction[[index]] * x[[index]] - cc$directed_mean) / cc$SD
  }
  keys <- as.character(psu_key(x))
  mult <- if (method == "Rao-Wu") inp$weights$rao_wu else inp$weights$fay
  mult <- mult[match(keys, rownames(mult)), , drop = FALSE]
  stopifnot(!anyNA(mult))
  if (method == "Rao-Wu") {
    design <- svrepdesign(data = x, weights = ~weight, repweights = mult,
                          type = "other", combined.weights = FALSE,
                          scale = 1 / rw_attempts, rscales = rep(1, rw_attempts), mse = TRUE)
  } else {
    design <- svrepdesign(data = x, weights = ~weight, repweights = mult,
                          type = "other", combined.weights = FALSE,
                          scale = inp$weights$fay_scale,
                          rscales = inp$weights$fay_rscales,
                          mse = inp$weights$fay_mse)
  }
  list(x = x, mult = mult, design = design)
}

fit_rep_family <- function(outcome, method) {
  obj <- make_rep_design(outcome, method)
  x <- obj$x
  B <- ncol(obj$mult)
  raw <- list(); statuses <- list(); fits <- list()
  covs <- c(association_terms, "ckm_stage")
  support <- bind_rows(lapply(seq_len(B), function(b) {
    ss <- replicate_support(x, obj$mult[, b], outcome)
    data.frame(replicate = b, outcome = outcome, analysis = "association",
               method = method, status = "PENDING", N = ss[["N"]],
               events = ss[["events"]], PSU = ss[["PSU"]],
               event_PSU = ss[["event_PSU"]], stage = "survey Cox Model B",
               message = "")
  }))
  point <- full14_point_assoc(outcome)
  for (index in full14) {
    expo <- full14_safe[[index]]
    ftxt <- paste0("survival::Surv(followup_months,", outcome, ")~",
                   paste(c(expo, covs), collapse = "+"))
    call_text <- paste0("svycoxph(", ftxt,
                        ",design=obj$design,return.replicates=TRUE,ties='efron',na.action=na.fail)")
    ans <- tryCatch(capture_warnings(eval(parse(text = call_text))),
                    error = function(e) e)
    if (inherits(ans, "error")) {
      z <- support
      z$status <- "FAIL"
      z$message <- conditionMessage(ans)
      z$index <- index
      statuses[[length(statuses) + 1L]] <- z
      next
    }
    fit <- ans$value
    pos <- match(expo, names(coef(fit)))
    stopifnot(!is.na(pos), nrow(fit$replicates) == B)
    beta <- fit$replicates[, pos]
    ok <- is.finite(beta)
    full_beta <- unname(coef(fit)[expo])
    expected <- point$beta[point$index == index]
    stopifnot(length(expected) == 1L, abs(full_beta - expected) < 1e-9)
    raw[[length(raw) + 1L]] <- data.frame(
      replicate = seq_len(B), outcome = outcome, method = method,
      index = index, index_label = unname(full14_label[index]),
      direction = unname(full14_direction_label[index]), beta = beta,
      HR = exp(beta), status = ifelse(ok, "SUCCESS", "FAIL"),
      warning = paste(ans$warnings, collapse = " | "))
    z <- support
    z$status <- ifelse(ok, "SUCCESS", "FAIL")
    z$message <- ifelse(ok, paste(ans$warnings, collapse = " | "),
                        "Nonfinite diet coefficient in replicate fit")
    z$index <- index
    statuses[[length(statuses) + 1L]] <- z
    fits[[index]] <- fit
  }
  list(raw = bind_rows(raw), status = bind_rows(statuses), fits = fits,
       design = obj$design)
}

cat("Running 500 shared Rao-Wu all-cause Model B association replicates\n")
rw <- fit_rep_family("all_death", "Rao-Wu")
res_write(rw$raw, "FULL14_ALLCAUSE_ASSOCIATION_REPLICATES.csv", resampling_raw_dir)
res_write(rw$status, "FULL14_ALLCAUSE_ASSOCIATION_STATUS.csv", resampling_raw_dir)
saveRDS(rw$fits, file.path(resampling_checkpoint_dir, "FULL14_ALLCAUSE_ASSOCIATION_FITS.rds"), version = 3)

cat("Running 80 shared balanced Fay CVD Model B association replicates\n")
fay <- fit_rep_family("cvd_death", "Fay generalized")
res_write(fay$raw, "FULL14_CVD_FAY_ASSOCIATION_REPLICATES.csv", resampling_raw_dir)
res_write(fay$status, "FULL14_CVD_FAY_ASSOCIATION_STATUS.csv", resampling_raw_dir)
saveRDS(fay$fits, file.path(resampling_checkpoint_dir, "FULL14_CVD_FAY_ASSOCIATION_FITS.rds"), version = 3)

cat("Association replicate fits complete\n")
