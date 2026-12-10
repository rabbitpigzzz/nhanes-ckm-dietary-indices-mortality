source("analysis/final_sensitivity_lock/00_common.R")
sens_log("nova_fii", "START", "Frozen NOVA NA-semantics and FII implementation sensitivities")

# -------------------------------------------------------------------------
# NOVA: primary remains category-specific NA = missing. The sensitivity
# expands the common sample only by applying the documented paired NA->0 file.
# -------------------------------------------------------------------------
nova_sens <- read.csv("results/external_data_authentication/NOVA_UPF_SEMANTIC_SENSITIVITY.csv",
                      check.names = FALSE)
need(!anyDuplicated(nova_sens$SEQN), "Duplicate SEQN in NOVA sensitivity file")
d_nova <- formal_universe[, setdiff(names(formal_universe), "NOVA-UPF"), drop = FALSE] %>%
  left_join(nova_sens[, c("SEQN", "NOVA_UPF_energy_share_sensitivity", "NA_to_zero_flag")], by = "SEQN")
names(d_nova)[names(d_nova) == "NOVA_UPF_energy_share_sensitivity"] <- "NOVA-UPF"
need(all(is.finite(d_nova$`NOVA-UPF`) & d_nova$`NOVA-UPF` >= 0 & d_nova$`NOVA-UPF` <= 100),
     "NOVA NA->0 sensitivity contains an invalid energy share")

nova_assoc_sample <- common_filter(d_nova, "association")
nova_pred_sample <- common_filter(d_nova, "prediction")
nova_cache <- file.path(sens_data_dir, "FINAL_SENS_NOVA.rds")
if (!file.exists(nova_cache)) {
nova_fixed_parity <- bind_rows(lapply(c("all_cause_association", "cvd_association",
                                        "all_cause_prediction", "cvd_prediction"), function(nm) {
  x <- primary_samples[[nm]]
  alt <- d_nova$`NOVA-UPF`[match(x$SEQN, d_nova$SEQN)]
  data.frame(
    section = "fixed_primary_ID_parity", analysis = nm, N = nrow(x),
    maximum_absolute_score_difference = max(abs(x$`NOVA-UPF` - alt)),
    newly_zero_converted_N = sum(d_nova$NA_to_zero_flag[match(x$SEQN, d_nova$SEQN)]),
    note = "On primary complete-case IDs the sensitivity value is identical; substantive sensitivity uses expanded common sample"
  )
}))

nova_assoc_rows <- list()
for (outcome in c("all_death", "cvd_death")) {
  z <- fit_survey_model_b(
    nova_assoc_sample, scenario = "NOVA paired NA-to-zero expanded common sample",
    population = "CKM 0-4", outcome = outcome, include_ckm = TRUE,
    data_version = "Official NCI/USP NOVA; paired category NA-to-zero semantic sensitivity"
  )
  nova_assoc_rows[[outcome]] <- z
}
nova_assoc <- bind_rows(nova_assoc_rows)
nova_assoc$section <- "association_expanded_common_sample"

old_indices <- config$indices
old_direction <- config$direction
config$indices <- full14
config$direction <- full14_direction
nova_fold <- frozen_fold(nova_pred_sample)
nova_cv <- cv_compare(nova_pred_sample, fold = nova_fold,
                      outcomes = c("all_death", "cvd_death"), fold_se = TRUE)
config$indices <- old_indices
config$direction <- old_direction
nova_pred <- nova_cv$metrics
nova_pred$section <- "prediction_expanded_common_sample"
nova_pred$sensitivity <- "NOVA paired NA-to-zero expanded common sample"
nova_pred$N <- nrow(nova_pred_sample)
nova_pred$events <- ifelse(nova_pred$outcome == "all_death",
                           sum(nova_pred_sample$all_death), sum(nova_pred_sample$cvd_death))
nova_pred$status <- "SUCCESS"
nova_pred$delta_C_rank <- ave(-nova_pred$delta_C_index, nova_pred$outcome,
                              FUN = function(z) rank(z, ties.method = "min"))
nova_pred$delta_AUC_rank <- ave(-nova_pred$delta_AUC5, nova_pred$outcome,
                                FUN = function(z) rank(z, ties.method = "min"))
nova_pred$NOVA_is_delta_C_leader <- nova_pred$model == "NOVA-UPF" & nova_pred$delta_C_rank == 1
nova_pred$NOVA_is_delta_AUC_leader <- nova_pred$model == "NOVA-UPF" & nova_pred$delta_AUC_rank == 1

nova_sample_audit <- data.frame(
  section = "sample_audit",
  analysis = c("primary association", "sensitivity association", "primary prediction", "sensitivity prediction"),
  N = c(nrow(primary_samples$all_cause_association), nrow(nova_assoc_sample),
        nrow(primary_samples$all_cause_prediction), nrow(nova_pred_sample)),
  all_cause_deaths = c(sum(primary_samples$all_cause_association$all_death), sum(nova_assoc_sample$all_death),
                       sum(primary_samples$all_cause_prediction$all_death), sum(nova_pred_sample$all_death)),
  CVD_deaths = c(sum(primary_samples$all_cause_association$cvd_death), sum(nova_assoc_sample$cvd_death),
                 sum(primary_samples$all_cause_prediction$cvd_death), sum(nova_pred_sample$cvd_death)),
  zero_converted_N = c(0L, sum(nova_assoc_sample$NA_to_zero_flag), 0L, sum(nova_pred_sample$NA_to_zero_flag)),
  stringsAsFactors = FALSE
)

nova_out <- bind_rows(nova_sample_audit, nova_fixed_parity, nova_assoc, nova_pred)
sens_write(nova_out, "FINAL_SENS_NOVA.csv")
saveRDS(list(sample_audit = nova_sample_audit, fixed_parity = nova_fixed_parity,
             association = nova_assoc, prediction = nova_pred,
             sample_ids = list(association = nova_assoc_sample$SEQN, prediction = nova_pred_sample$SEQN)),
        nova_cache, version = 3)
} else {
  sens_log("nova", "CACHED", "Reusing completed NOVA sensitivity after downstream FII assertion")
}

# -------------------------------------------------------------------------
# FII: replace only the score on the frozen primary common-sample IDs.
# The author/team-supplied FII remains primary; this is implementation-only.
# -------------------------------------------------------------------------
fii_candidate <- read.csv("results/full14_resource_rescue/FII_PARTICIPANT_SCORES_OUTCOME_BLIND_CANDIDATE.csv",
                          check.names = FALSE)
need(!anyDuplicated(fii_candidate$SEQN), "Duplicate SEQN in reconstructed FII candidate")

replace_fii <- function(x) {
  alt <- fii_candidate$FII[match(x$SEQN, fii_candidate$SEQN)]
  keep <- !is.na(alt)
  out <- x[keep, , drop = FALSE]
  out$FII <- alt[keep]
  list(data = factorize_formal(out), excluded_N = sum(!keep), source_N = nrow(x))
}

fii_assoc_rows <- list()
for (outcome in c("all_death", "cvd_death")) {
  nm <- if (outcome == "all_death") "all_cause_association" else "cvd_association"
  fx <- replace_fii(primary_samples[[nm]])
  x <- fx$data
  z <- fit_survey_model_b(
    x, scenario = "independently reconstructed FII", population = "CKM 0-4",
    outcome = outcome, include_ckm = TRUE,
    data_version = "Independent historical FNDDS reconstruction; primary author/team FII unchanged"
  )
  fii_assoc_rows[[outcome]] <- z[z$index == "FII", , drop = FALSE]
  fii_assoc_rows[[outcome]]$source_primary_N <- fx$source_N
  fii_assoc_rows[[outcome]]$reconstruction_missing_excluded_N <- fx$excluded_N
}
fii_assoc <- bind_rows(fii_assoc_rows)
fii_assoc$primary_beta <- vapply(fii_assoc$outcome, function(o)
  primary_assoc$beta[primary_assoc$outcome_variable == o & primary_assoc$model == "B" &
                       primary_assoc$index == "FII"], numeric(1))
fii_assoc$primary_HR <- exp(fii_assoc$primary_beta)
fii_assoc$beta_difference_sensitivity_minus_primary <- fii_assoc$beta - fii_assoc$primary_beta
fii_assoc$section <- "association_fixed_primary_IDs"

fii_pred_rows <- list()
for (outcome in c("all_death", "cvd_death")) {
  nm <- if (outcome == "all_death") "all_cause_prediction" else "cvd_prediction"
  fx <- replace_fii(primary_samples[[nm]])
  x <- fx$data
  z <- run_one_index_cv(x, outcome, "FII", "independently reconstructed FII; fixed primary IDs")
  z <- z[z$model == "FII", , drop = FALSE]
  p0 <- primary_metric(outcome, "FII")
  z$primary_C_index <- p0$C_index
  z$primary_delta_C_index <- p0$delta_C_index
  z$primary_AUC5 <- p0$AUC5
  z$primary_delta_AUC5 <- p0$delta_AUC5
  z$primary_Brier5 <- p0$Brier5
  z$primary_IBS <- p0$IBS
  z$primary_relative_IBS_improvement <- p0$relative_IBS_improvement
  z$difference_delta_C_index <- z$delta_C_index - p0$delta_C_index
  z$difference_delta_AUC5 <- z$delta_AUC5 - p0$delta_AUC5
  z$difference_relative_IBS_improvement <- z$relative_IBS_improvement - p0$relative_IBS_improvement
  z$section <- "prediction_fixed_primary_IDs"
  z$source_primary_N <- fx$source_N
  z$reconstruction_missing_excluded_N <- fx$excluded_N
  fii_pred_rows[[outcome]] <- z
}
fii_pred <- bind_rows(fii_pred_rows)

fii_value_comparison <- bind_rows(lapply(c("all_cause_association", "all_cause_prediction"), function(nm) {
  x <- primary_samples[[nm]]
  y <- fii_candidate$FII[match(x$SEQN, fii_candidate$SEQN)]
  keep <- !is.na(y)
  data.frame(
    section = "score_comparison", analysis = nm, source_primary_N = nrow(x),
    N = sum(keep), reconstruction_missing_excluded_N = sum(!keep),
    Pearson = cor(x$FII[keep], y[keep]), Spearman = cor(x$FII[keep], y[keep], method = "spearman"),
    mean_absolute_difference = mean(abs(y[keep] - x$FII[keep])),
    median_difference = median(y[keep] - x$FII[keep]),
    note = "Primary=author/team supplied; sensitivity=independent reconstruction; no food-level FII was imputed"
  )
}))

fii_out <- bind_rows(fii_value_comparison, fii_assoc, fii_pred)
sens_write(fii_out, "FINAL_SENS_FII.csv")
saveRDS(list(score_comparison = fii_value_comparison, association = fii_assoc, prediction = fii_pred),
        file.path(sens_data_dir, "FINAL_SENS_FII.rds"), version = 3)

sens_log("nova_fii", "COMPLETE", paste("NOVA expanded association N", nrow(nova_assoc_sample),
                                         "prediction N", nrow(nova_pred_sample),
                                         "; FII fixed-ID sensitivity complete"))
