source("analysis/final_sensitivity_lock/00_common.R")

sens_log("early_ckm", "START", "Frozen Model B early-death and CKM population sensitivities")
old_models <- list.files(sens_model_dir,
                         pattern = "^(exclude_deaths_within_first|complete_case_CKM_population_sensitivity)",
                         full.names = TRUE)
if (length(old_models)) unlink(old_models)
x0 <- primary_samples$all_cause_association
need(identical(x0$SEQN, primary_samples$cvd_association$SEQN),
     "Frozen outcome-specific association IDs unexpectedly differ")

early_rows <- list()
for (months in c(24, 60)) {
  x <- x0[x0$followup_months > months, , drop = FALSE]
  x <- factorize_formal(x)
  scenario <- if (months == 24) "exclude deaths within first 2 years" else "exclude deaths within first 5 years"
  for (outcome in c("all_death", "cvd_death")) {
    early_rows[[length(early_rows) + 1L]] <- fit_survey_model_b(
      x, scenario = scenario, population = "CKM 0-4", outcome = outcome,
      entry_months = months, include_ckm = TRUE,
      data_version = "formal FULL14; landmark left truncation"
    )
  }
}
early <- bind_rows(early_rows)
sens_write(early, "FINAL_SENS_EARLY_DEATH.csv")
saveRDS(early, file.path(sens_data_dir, "FINAL_SENS_EARLY_DEATH.rds"), version = 3)

ckm_rows <- list()
populations <- list(
  `CKM 0-3` = function(d) d$ckm_stage != "4",
  `CKM 1-4` = function(d) d$ckm_stage != "0",
  `CKM stage 4` = function(d) d$ckm_stage == "4"
)
for (population in names(populations)) {
  x <- x0[populations[[population]](x0), , drop = FALSE]
  x <- factorize_formal(x)
  for (outcome in c("all_death", "cvd_death")) {
    ckm_rows[[length(ckm_rows) + 1L]] <- fit_survey_model_b(
      x, scenario = "complete-case CKM population sensitivity", population = population,
      outcome = outcome, include_ckm = population != "CKM stage 4",
      data_version = if (population == "CKM stage 4")
        "formal FULL14; descriptive; CKM covariate omitted because constant" else
        "formal FULL14; frozen categorical CKM adjustment"
    )
  }
}
ckm_cc <- bind_rows(ckm_rows)
sens_write(ckm_cc, "FINAL_SENS_CKM_COMPLETE_CASE.csv")
saveRDS(ckm_cc, file.path(sens_data_dir, "FINAL_SENS_CKM_COMPLETE_CASE.rds"), version = 3)

qa <- bind_rows(
  early %>% group_by(scenario, outcome) %>% summarise(
    N = first(N), events = first(events), successful_indices = sum(status == "SUCCESS"),
    direction_consistency = mean(direction_consistent_with_primary, na.rm = TRUE), .groups = "drop"),
  ckm_cc %>% group_by(population, outcome) %>% summarise(
    N = first(N), events = first(events), successful_indices = sum(status == "SUCCESS"),
    direction_consistency = mean(direction_consistent_with_primary, na.rm = TRUE), .groups = "drop") %>%
    mutate(scenario = "complete-case CKM population sensitivity") %>%
    select(scenario, outcome, N, events, successful_indices, direction_consistency)
)
sens_write(qa, "FINAL_SENS_EARLY_CKM_QA.csv")
if (file.exists(file.path(sens_dir, "FINAL_SENS_CKM_COMPONENT_MI_ASSOCIATION.csv")) &&
    file.exists(file.path(sens_dir, "FINAL_SENS_CKM_COMPONENT_MI_PREDICTION.csv"))) {
  mi_a <- read.csv(file.path(sens_dir, "FINAL_SENS_CKM_COMPONENT_MI_ASSOCIATION.csv"), check.names = FALSE)
  mi_p <- read.csv(file.path(sens_dir, "FINAL_SENS_CKM_COMPONENT_MI_PREDICTION.csv"), check.names = FALSE)
  sens_write(bind_rows(
    ckm_cc %>% mutate(analysis_type = "association"),
    mi_a %>% mutate(analysis_type = "association"),
    mi_p %>% mutate(index = model, analysis_type = "prediction")
  ), "FINAL_SENS_CKM.csv")
}
sens_log("early_ckm", "COMPLETE", paste("Rows:", nrow(early), "early-death and", nrow(ckm_cc), "CKM complete-case"))
