source("corrections/full14_prediction_resampling_20261022/code/00_common_corrected.R")

ac_p <- read.csv(file.path(resampling_raw_dir, "FULL14_ALLCAUSE_PREDICTION_REPLICATES_CORRECTED.csv"), check.names = FALSE)
cv_p <- read.csv(file.path(resampling_raw_dir, "FULL14_CVD_FAY_PREDICTION_REPLICATES_CORRECTED.csv"), check.names = FALSE)
ac_ps <- read.csv(file.path(resampling_raw_dir, "FULL14_ALLCAUSE_PREDICTION_STATUS_CORRECTED.csv"), check.names = FALSE)
cv_ps <- read.csv(file.path(resampling_raw_dir, "FULL14_CVD_FAY_PREDICTION_STATUS_CORRECTED.csv"), check.names = FALSE)
bundle <- readRDS(file.path(resampling_meta_dir, "FULL14_SHARED_REPLICATE_MULTIPLIERS.rds"))
ac_point <- full14_point_pred("all_death")
cv_point <- full14_point_pred("cvd_death")
fay_psu_data <- bundle$psu
fay_psu_data$base_weight <- 1
fay_psu_data$validation_value <- seq_len(nrow(fay_psu_data))
fay_design <- survey::svrepdesign(
  variables = fay_psu_data, weights = fay_psu_data$base_weight,
  repweights = bundle$fay, type = "other", combined.weights = FALSE,
  scale = bundle$fay_scale, rscales = bundle$fay_rscales, mse = bundle$fay_mse)
fay_df <- survey::degf(fay_design)
stopifnot(ncol(bundle$fay) == 80L, bundle$fay_mse, bundle$fay_scale == 1,
          length(bundle$fay_rscales) == 80L, fay_df == 78L)

# Independent end-to-end check through an actual survey replicate-design object.
# The validation statistic is deterministic and is not a research result.
fay_mean <- survey::svymean(~validation_value, fay_design)
fay_rep_means <- apply(bundle$fay, 2, function(w)
  sum(w * fay_psu_data$validation_value) / sum(w))
fay_mean_point <- mean(fay_psu_data$validation_value)
fay_mean_manual_var <- bundle$fay_scale * sum(bundle$fay_rscales *
  (fay_rep_means - fay_mean_point)^2)
fay_design_check <- data.frame(
  statistic = "deterministic PSU-level mean",
  point_manual = fay_mean_point,
  point_survey_design = as.numeric(coef(fay_mean)),
  variance_manual = fay_mean_manual_var,
  variance_survey_design = as.numeric(vcov(fay_mean)),
  SE_manual = sqrt(fay_mean_manual_var),
  SE_survey_design = as.numeric(survey::SE(fay_mean)),
  taylor_design_df = nrow(bundle$psu) - length(unique(bundle$psu$stratum_id)),
  fay_replicate_design_df = fay_df,
  replicate_weight_rank = qr(bundle$fay)$rank,
  status = ifelse(abs(fay_mean_manual_var - as.numeric(vcov(fay_mean))) < 1e-14, "PASS", "FAIL"))
write.csv(fay_design_check, file.path(correction_root, "validation", "FAY_DESIGN_OBJECT_CHECK.csv"), row.names = FALSE)
stopifnot(fay_design_check$status == "PASS")

prediction_complete <- function(raw) {
  ok <- tapply(raw$status == "SUCCESS" & is.finite(raw$C_index) & is.finite(raw$AUC5) &
                 is.finite(raw$Brier5) & is.finite(raw$IBS), raw$replicate,
               function(v) length(v) == 15L && all(v))
  as.integer(names(ok)[ok])
}

fay_variance <- function(replicates, theta) {
  stopifnot(length(replicates) == length(bundle$fay_rscales), all(is.finite(replicates)), is.finite(theta))
  center <- if (isTRUE(bundle$fay_mse)) theta else mean(replicates)
  manual <- bundle$fay_scale * sum(bundle$fay_rscales * (replicates - center)^2)
  survey_v <- as.numeric(survey::svrVar(matrix(replicates, ncol = 1),
    scale = bundle$fay_scale, rscales = bundle$fay_rscales,
    mse = bundle$fay_mse, coef = theta))
  crit <- qt(.975, df = fay_df)
  c(variance = manual, survey_variance = survey_v, SE = sqrt(manual),
    lower = theta - crit * sqrt(manual), upper = theta + crit * sqrt(manual),
    center = center, df = fay_df)
}

metrics <- c("C_index", "AUC5", "Brier5", "IBS", "calibration_slope", "calibration_intercept",
             "delta_C_index", "delta_AUC5", "delta_Brier5", "delta_IBS", "relative_IBS_improvement")
fay_validation <- list()
for (model in c("Base", full14)) for (metric in metrics) {
  z <- cv_p[cv_p$model == model & cv_p$status == "SUCCESS", metric]
  z <- z[is.finite(z)]
  if (!length(z)) next
  theta <- cv_point[cv_point$model == model, metric]
  if (!length(theta) || !is.finite(theta)) next
  vv <- fay_variance(z, theta)
  rawq <- quantile(z, c(.025, .975), names = FALSE)
  fay_validation[[length(fay_validation) + 1L]] <- data.frame(
    outcome = "cvd_death", model = model, metric = metric, point_estimate = theta,
    n_replicates = length(z), scale = bundle$fay_scale,
    rscale_min = min(bundle$fay_rscales), rscale_max = max(bundle$fay_rscales),
    mse = bundle$fay_mse, variance_center = ifelse(bundle$fay_mse, "full-sample point estimate", "replicate mean"),
    manual_variance = vv[["variance"]], survey_svrVar = vv[["survey_variance"]],
    absolute_variance_difference = abs(vv[["variance"]] - vv[["survey_variance"]]),
    SE = vv[["SE"]], df = vv[["df"]], lower_95 = vv[["lower"]], upper_95 = vv[["upper"]],
    old_raw_percentile_lower = rawq[1], old_raw_percentile_upper = rawq[2],
    interval_method = "t interval from balanced Fay replicate variance",
    applicability = ifelse(metric %in% c("C_index", "AUC5", "Brier5", "IBS"),
      "bounded nonlinear statistic; design-based linearization-by-replication interval retained and boundary checked",
      "design-based replicate-variance interval"),
    status = ifelse(abs(vv[["variance"]] - vv[["survey_variance"]]) < 1e-14, "PASS", "FAIL"))
}
fay_validation <- bind_rows(fay_validation)
write.csv(fay_validation, file.path(correction_root, "FULL14_FAY_VARIANCE_VALIDATION.csv"), row.names = FALSE)
stopifnot(all(fay_validation$status == "PASS"))

prediction_summary <- function(raw, point, attempts, method) {
  complete <- prediction_complete(raw)
  d <- raw[raw$model != "Base", ]
  target_metrics <- c("delta_C_index", "delta_AUC5", "delta_Brier5", "delta_IBS", "relative_IBS_improvement")
  thresholds <- c(delta_C_index = .003, delta_AUC5 = .005, delta_Brier5 = NA_real_,
                  delta_IBS = NA_real_, relative_IBS_improvement = .005)
  bind_rows(lapply(full14, function(index) bind_rows(lapply(target_metrics, function(metric) {
    z <- d[d$model == index & d$status == "SUCCESS" & is.finite(d[[metric]]), ]
    theta <- point[[metric]][point$model == index]
    if (method == "balanced Fay generalized") {
      iv <- fay_variance(z[[metric]], theta)
      lo <- iv[["lower"]]; hi <- iv[["upper"]]; se <- iv[["SE"]]
      im <- "t interval from balanced Fay replicate variance"
    } else {
      qq <- q3(z[[metric]])
      lo <- qq[["lower"]]; hi <- qq[["upper"]]; se <- stats::sd(z[[metric]])
      im <- "paired Rao-Wu bootstrap percentile interval"
    }
    th <- thresholds[[metric]]
    data.frame(index = index, index_label = unname(full14_label[index]), metric = metric,
      point_estimate = theta, lower = lo, median = median(z[[metric]]), upper = hi,
      replicate_SE = se, interval_method = im,
      n_attempted = attempts, n_valid = nrow(z), n_complete_14_family = length(complete),
      proportion_delta_gt_0 = mean(z[[metric]] > 0),
      frozen_threshold = th,
      proportion_at_or_above_threshold = if (is.finite(th)) mean(z[[metric]] >= th) else NA_real_)
  }))))
}

prediction_ranks <- function(raw, attempts, method) {
  complete <- prediction_complete(raw)
  d <- raw[raw$replicate %in% complete & raw$model != "Base", ]
  target_metrics <- c("delta_C_index", "delta_AUC5", "relative_IBS_improvement")
  bind_rows(lapply(target_metrics, function(metric) {
    d$rank_value <- ave(-d[[metric]], d$replicate, FUN = function(z) rank(z, ties.method = "min"))
    bind_rows(lapply(full14, function(index) {
      z <- d[d$model == index, ]
      data.frame(index = index, index_label = unname(full14_label[index]), metric = metric,
        method = method, interpretation = "descriptive replicate proportion",
        n_attempted = attempts, n_complete_14_family = length(complete),
        mean_rank = mean(z$rank_value), median_rank = median(z$rank_value),
        rank_distribution = rank_string(z$rank_value),
        rank_first_proportion = mean(z$rank_value == 1),
        rank_top3_proportion = mean(z$rank_value <= 3))
    }))
  }))
}

calibration_summary <- function(raw, point, attempts, method) {
  bind_rows(lapply(c("Base", full14), function(index) {
    z <- raw[raw$model == index & raw$status == "SUCCESS", ]
    pi <- point[point$model == index, ]
    if (method == "balanced Fay generalized") {
      ss <- fay_variance(z$calibration_slope, pi$calibration_slope)
      ii <- fay_variance(z$calibration_intercept, pi$calibration_intercept)
      im <- "t interval from balanced Fay replicate variance"
    } else {
      qs <- q3(z$calibration_slope); qi <- q3(z$calibration_intercept)
      ss <- c(lower = qs[["lower"]], upper = qs[["upper"]], SE = sd(z$calibration_slope))
      ii <- c(lower = qi[["lower"]], upper = qi[["upper"]], SE = sd(z$calibration_intercept))
      im <- "paired Rao-Wu bootstrap percentile interval"
    }
    data.frame(outcome = unique(raw$outcome), method = method, index = index,
      index_label = ifelse(index == "Base", "Base clinical model", unname(full14_label[index])),
      n_attempted = attempts, n_valid = nrow(z), interval_method = im,
      point_slope = pi$calibration_slope, slope_SE = ss[["SE"]],
      slope_lower = ss[["lower"]], slope_median = median(z$calibration_slope), slope_upper = ss[["upper"]],
      point_intercept = pi$calibration_intercept, intercept_SE = ii[["SE"]],
      intercept_lower = ii[["lower"]], intercept_median = median(z$calibration_intercept), intercept_upper = ii[["upper"]])
  }))
}

ac_summary <- prediction_summary(ac_p, ac_point, rw_attempts, "Rao-Wu")
cv_summary <- prediction_summary(cv_p, cv_point, fay_attempts, "balanced Fay generalized")
ac_ranks <- prediction_ranks(ac_p, rw_attempts, "Rao-Wu")
cv_ranks <- prediction_ranks(cv_p, fay_attempts, "balanced Fay generalized")
calibration <- bind_rows(calibration_summary(ac_p, ac_point, rw_attempts, "Rao-Wu"),
                         calibration_summary(cv_p, cv_point, fay_attempts, "balanced Fay generalized"))

res_write(ac_summary, "FULL14_ALLCAUSE_PREDICTION_RESAMPLING_CORRECTED.csv")
res_write(cv_summary, "FULL14_CVD_FAY_PREDICTION_CORRECTED.csv")
res_write(ac_ranks, "FULL14_ALLCAUSE_PREDICTION_RANKS_CORRECTED.csv")
res_write(cv_ranks, "FULL14_CVD_FAY_PREDICTION_RANKS_CORRECTED.csv")
res_write(calibration, "FULL14_CALIBRATION_RESAMPLING_CORRECTED.csv")

completion <- data.frame(
  outcome = c("all_death", "cvd_death"),
  method = c("Rao-Wu", "balanced Fay generalized"),
  attempted = c(rw_attempts, fay_attempts),
  successful = c(sum(ac_ps$status == "SUCCESS"), sum(cv_ps$status == "SUCCESS")),
  complete_14_family = c(length(prediction_complete(ac_p)), length(prediction_complete(cv_p))))
completion$status <- ifelse(completion$attempted == completion$successful &
                              completion$attempted == completion$complete_14_family, "PASS", "FAIL")
res_write(completion, "FULL14_CORRECTED_REPLICATE_COMPLETION.csv")
stopifnot(all(completion$status == "PASS"))

# Before/after comparison of every affected prediction summary and rank.
old_ac <- read.csv("results/full14_resampling/FULL14_ALLCAUSE_PREDICTION_BOOTSTRAP.csv", check.names = FALSE)
old_cv <- read.csv("results/full14_resampling/FULL14_CVD_FAY_PREDICTION.csv", check.names = FALSE)
old_ar <- read.csv("results/full14_resampling/FULL14_ALLCAUSE_PREDICTION_RANKS.csv", check.names = FALSE)
old_cr <- read.csv("results/full14_resampling/FULL14_CVD_FAY_PREDICTION_RANKS.csv", check.names = FALSE)
compare_one <- function(old, new, outcome) {
  m <- merge(old, new, by = c("index", "index_label", "metric"), suffixes = c("_before", "_after"))
  data.frame(outcome = outcome, index = m$index, index_label = m$index_label, metric = m$metric,
    point_estimate_before = m$point_estimate_before, point_estimate_after = m$point_estimate_after,
    lower_before = m$lower_before, lower_after = m$lower_after,
    median_before = m$median_before, median_after = m$median_after,
    upper_before = m$upper_before, upper_after = m$upper_after,
    proportion_gt0_before = m$P_delta_gt_0_conditional,
    proportion_gt0_after = m$proportion_delta_gt_0,
    threshold_before = m$P_threshold_conditional,
    threshold_after = m$proportion_at_or_above_threshold,
    interval_method_after = m$interval_method, stringsAsFactors = FALSE)
}
cmp_metric <- bind_rows(compare_one(old_ac, ac_summary, "all_death"), compare_one(old_cv, cv_summary, "cvd_death"))
compare_rank <- function(old, new, outcome) {
  m <- merge(old, new, by = c("index", "index_label", "metric"), suffixes = c("_before", "_after"))
  data.frame(outcome = outcome, index = m$index, index_label = m$index_label, metric = paste0("rank_", m$metric),
    point_estimate_before = NA_real_, point_estimate_after = NA_real_,
    lower_before = NA_real_, lower_after = NA_real_, median_before = m$median_rank_before,
    median_after = m$median_rank_after, upper_before = NA_real_, upper_after = NA_real_,
    proportion_gt0_before = m$rank_first_probability_conditional,
    proportion_gt0_after = m$rank_first_proportion,
    threshold_before = m$rank_top3_probability_conditional,
    threshold_after = m$rank_top3_proportion,
    interval_method_after = "descriptive replicate ranks", stringsAsFactors = FALSE)
}
cmp <- bind_rows(cmp_metric, compare_rank(old_ar, ac_ranks, "all_death"), compare_rank(old_cr, cv_ranks, "cvd_death"))
write.csv(cmp, file.path(correction_root, "FULL14_BEFORE_AFTER_COMPARISON.csv"), row.names = FALSE)

cat("Corrected prediction-resampling summaries complete\n")
print(completion)
