source("corrections/full14_prediction_resampling_20261022/code/00_common_corrected.R")
inp <- load_resampling_inputs()
x <- inp$samples$cvd_prediction
fold <- inp$fold_map$fold[match(x$SEQN, inp$fold_map$SEQN)]
stopifnot(!anyNA(fold), all(tapply(fold, psu_key(x), function(v) length(unique(v))) == 1L))

set.seed(resampling_seed)
out <- run_prediction_replicates(
  outcome = "cvd_death", method = "balanced Fay generalized", attempts = fay_attempts,
  x = x, fold = fold, mult_matrix = inp$weights$fay,
  checkpoint_subdir = "cvd_prediction_fay_corrected", cores = 4L
)
res_write(out$metrics, "FULL14_CVD_FAY_PREDICTION_REPLICATES_CORRECTED.csv", resampling_raw_dir)
res_write(out$status, "FULL14_CVD_FAY_PREDICTION_STATUS_CORRECTED.csv", resampling_raw_dir)
res_write(out$preprocessing, "FULL14_CVD_FAY_PREPROCESSING_AUDIT.csv", resampling_raw_dir)
cat("Corrected CVD prediction replicates complete:",
    sum(out$status$status == "SUCCESS"), "/", fay_attempts, "\n")
