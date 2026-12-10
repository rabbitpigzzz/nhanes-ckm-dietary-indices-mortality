source("analysis/final_sensitivity_lock/00_common.R")
sens_log("lmf_summary", "START", "Summarizing frozen cycle-sex-age-band-race LMF calibration")

cal <- read.csv(file.path(formal_dir, "FULL14_LMF_CALIBRATION_SENSITIVITY.csv"), check.names = FALSE)
need(all(cal$status == "SUCCESS"), "Existing frozen LMF calibration contains failed rows")

cal_a <- cal[cal$analysis_type == "association" & cal$model == "B", , drop = FALSE]
pri_a <- primary_assoc[primary_assoc$model == "B", , drop = FALSE]
key_a <- paste(cal_a$outcome, cal_a$index)
key_pa <- paste(pri_a$outcome_variable, pri_a$index)
ii <- match(key_a, key_pa)
need(!anyNA(ii) && nrow(cal_a) == 28L, "LMF association comparator alignment failed")
lmf_assoc <- data.frame(
  analysis_type = "association", outcome = cal_a$outcome, index = cal_a$index,
  N = cal_a$N, events = cal_a$events,
  primary_beta = pri_a$beta[ii], calibrated_beta = cal_a$beta,
  beta_difference = cal_a$beta - pri_a$beta[ii],
  primary_HR = pri_a$HR[ii], calibrated_HR = cal_a$HR,
  primary_CI_low = pri_a$CI_low[ii], primary_CI_high = pri_a$CI_high[ii],
  calibrated_CI_low = cal_a$CI_low, calibrated_CI_high = cal_a$CI_high,
  primary_q_BH = pri_a$q_BH[ii], calibrated_q_BH = cal_a$q_BH,
  direction_consistent = sign(cal_a$beta) == sign(pri_a$beta[ii]),
  primary_delta_C_index = NA_real_, calibrated_delta_C_index = NA_real_, delta_C_difference = NA_real_,
  primary_delta_AUC5 = NA_real_, calibrated_delta_AUC5 = NA_real_, delta_AUC_difference = NA_real_,
  primary_relative_IBS_improvement = NA_real_, calibrated_relative_IBS_improvement = NA_real_,
  relative_IBS_improvement_difference = NA_real_, status = "SUCCESS"
)

cal_p <- cal[cal$analysis_type == "prediction" & cal$model != "Base", , drop = FALSE]
pri_p <- primary_pred[primary_pred$model != "Base", , drop = FALSE]
key_p <- paste(cal_p$outcome, cal_p$model)
key_pp <- paste(pri_p$outcome, pri_p$model)
jj <- match(key_p, key_pp)
need(!anyNA(jj) && nrow(cal_p) == 28L, "LMF prediction comparator alignment failed")
lmf_pred <- data.frame(
  analysis_type = "prediction", outcome = cal_p$outcome, index = cal_p$model,
  N = cal_p$N, events = cal_p$events,
  primary_beta = NA_real_, calibrated_beta = NA_real_, beta_difference = NA_real_,
  primary_HR = NA_real_, calibrated_HR = NA_real_,
  primary_CI_low = NA_real_, primary_CI_high = NA_real_,
  calibrated_CI_low = NA_real_, calibrated_CI_high = NA_real_,
  primary_q_BH = NA_real_, calibrated_q_BH = NA_real_, direction_consistent = NA,
  primary_delta_C_index = pri_p$delta_C_index[jj], calibrated_delta_C_index = cal_p$delta_C_index,
  delta_C_difference = cal_p$delta_C_index - pri_p$delta_C_index[jj],
  primary_delta_AUC5 = pri_p$delta_AUC5[jj], calibrated_delta_AUC5 = cal_p$delta_AUC5,
  delta_AUC_difference = cal_p$delta_AUC5 - pri_p$delta_AUC5[jj],
  primary_relative_IBS_improvement = pri_p$relative_IBS_improvement[jj],
  calibrated_relative_IBS_improvement = cal_p$relative_IBS_improvement,
  relative_IBS_improvement_difference = cal_p$relative_IBS_improvement - pri_p$relative_IBS_improvement[jj],
  status = "SUCCESS"
)

out <- bind_rows(lmf_assoc, lmf_pred)
sens_write(out, "FINAL_SENS_LMF.csv")
saveRDS(out, file.path(sens_data_dir, "FINAL_SENS_LMF.rds"), version = 3)
sens_log("lmf_summary", "COMPLETE", paste(nrow(out), "primary-versus-calibrated comparisons"))
