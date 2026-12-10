source("corrections/full14_prediction_resampling_20261022/code/00_common_corrected.R")
inp <- load_resampling_inputs()
x <- inp$samples$all_cause_prediction
fold <- inp$fold_map$fold[match(x$SEQN, inp$fold_map$SEQN)]
stopifnot(!anyNA(fold), all(tapply(fold, psu_key(x), function(v) length(unique(v))) == 1L))

set.seed(resampling_seed)
out <- run_prediction_replicates(
  outcome = "all_death", method = "Rao-Wu", attempts = rw_attempts,
  x = x, fold = fold, mult_matrix = inp$weights$rao_wu,
  checkpoint_subdir = "allcause_prediction_rao_wu_corrected", cores = 4L
)
res_write(out$metrics, "FULL14_ALLCAUSE_PREDICTION_REPLICATES_CORRECTED.csv", resampling_raw_dir)
res_write(out$status, "FULL14_ALLCAUSE_PREDICTION_STATUS_CORRECTED.csv", resampling_raw_dir)
res_write(out$preprocessing, "FULL14_ALLCAUSE_PREPROCESSING_AUDIT.csv", resampling_raw_dir)
cat("Corrected all-cause prediction replicates complete:",
    sum(out$status$status == "SUCCESS"), "/", rw_attempts, "\n")
