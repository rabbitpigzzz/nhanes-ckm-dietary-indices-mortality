Sys.setenv(FULL14_DEFINITIONS_ONLY = "1")
source("analysis/full14_formal/03_prediction.R")
Sys.unsetenv("FULL14_DEFINITIONS_ONLY")

d <- load_formal_data()
samples <- readRDS(file.path(formal_derived_dir, "FULL14_COMMON_SAMPLES.rds"))
frame0 <- readRDS(file.path(formal_derived_dir, "FULL_POSITIVE_WEIGHT_DESIGN_FRAME.rds"))
merged <- readRDS("data/derived/01_merged.rds")

target <- merged$age >= 30 & merged$age <= 79 & merged$DR1DRSTZ == 1 &
  is.finite(merged$WTDRD1) & merged$WTDRD1 > 0 &
  !is.na(merged$SDMVSTRA) & !is.na(merged$SDMVPSU)
z <- merged[target, ]
z$age_band <- cut(z$age, c(30, 40, 60, 80), right = FALSE,
                  labels = c("30-39", "40-59", "60-79"))
cell_vars <- c("cycle", "sex", "age_band", "race")
factors <- z %>% group_by(across(all_of(cell_vars))) %>% summarise(
  target_N = n(), eligible_N = sum(eligible == 1L, na.rm = TRUE),
  target_WTDRD1 = sum(WTDRD1), eligible_WTDRD1 = sum(WTDRD1[eligible == 1L]),
  calibration_factor = target_WTDRD1 / eligible_WTDRD1, .groups = "drop"
)
need(all(is.finite(factors$calibration_factor) & factors$calibration_factor >= 1),
     "Invalid LMF eligibility calibration cell")
f14_write(factors, "FULL14_LMF_CALIBRATION_FACTORS.csv")

add_cal_weight <- function(x) {
  x$age_band <- cut(x$age, c(30, 40, 60, 80), right = FALSE,
                    labels = c("30-39", "40-59", "60-79"))
  key <- interaction(x$cycle, x$sex, x$age_band, x$race, drop = TRUE)
  fkey <- interaction(factors$cycle, factors$sex, factors$age_band, factors$race, drop = TRUE)
  cf <- factors$calibration_factor[match(key, fkey)]
  need(!anyNA(cf), "Common sample calibration cell missing")
  x$original_weight <- x$weight
  x$weight <- x$weight * cf
  x$lmf_calibration_factor <- cf
  x
}

# Full design gets neutral weights outside the calibration target and calibrated
# weights inside it, then the formal sample is selected as a survey domain.
tmp <- merged[, c("SEQN", "age", "sex", "race")]
ii <- match(frame0$SEQN, tmp$SEQN)
frame0$age <- tmp$age[ii]; frame0$sex <- tmp$sex[ii]; frame0$race <- tmp$race[ii]
frame0$age_band <- cut(frame0$age, c(30, 40, 60, 80), right = FALSE,
                       labels = c("30-39", "40-59", "60-79"))
fk <- interaction(factors$cycle, factors$sex, factors$age_band, factors$race, drop = TRUE)
xk <- interaction(frame0$cycle, frame0$sex, frame0$age_band, frame0$race, drop = TRUE)
cf <- factors$calibration_factor[match(xk, fk)]
cf[is.na(cf)] <- 1
frame0$calibrated_weight <- frame0$weight * cf
need(all(is.finite(frame0$calibrated_weight) & frame0$calibrated_weight > 0),
     "Invalid calibrated design weights")

association_rows <- list()
for (outcome in c("all_death", "cvd_death")) {
  nm <- paste0(ifelse(outcome == "all_death", "all_cause", "cvd"), "_association")
  x <- add_cal_weight(samples[[nm]])
  cc <- standardization_table(x, paste0(nm, "_LMF_calibrated"))
  frame <- add_z_to_frame(frame0, cc)
  des <- make_domain_design(frame, x$SEQN, "calibrated_weight")
  df <- survey::degf(des); need(df == 79L, "Calibrated survey design df changed")
  for (model in c("A", "B")) for (index in full14) {
    covs <- association_terms
    if (model == "B") covs <- c(covs, "ckm_stage")
    exposure <- full14_safe[[index]]
    fit <- survey::svycoxph(formal_surv_formula(outcome, c(exposure, covs)),
                            design = des, ties = "efron", x = TRUE, y = TRUE,
                            model = TRUE, na.action = na.fail)
    b <- unname(coef(fit)[exposure]); se <- unname(sqrt(diag(vcov(fit)))[exposure])
    crit <- qt(.975, df); p <- 2 * pt(abs(b / se), df, lower.tail = FALSE)
    association_rows[[length(association_rows) + 1L]] <- data.frame(
      sensitivity = "LMF eligibility calibrated", analysis_type = "association",
      outcome = outcome, model = model, index = index, N = nrow(x), events = sum(x[[outcome]]),
      beta = b, SE = se, HR = exp(b), CI_low = exp(b - crit * se), CI_high = exp(b + crit * se),
      p = p, q_BH = NA_real_, C_index = NA_real_, delta_C_index = NA_real_,
      AUC5 = NA_real_, delta_AUC5 = NA_real_, Brier5 = NA_real_, IBS = NA_real_,
      relative_IBS_improvement = NA_real_, calibration_intercept = NA_real_,
      calibration_slope = NA_real_, design_df = df, status = "SUCCESS"
    )
  }
}
association <- bind_rows(association_rows)
for (o in unique(association$outcome)) for (m in c("A", "B")) {
  jj <- association$outcome == o & association$model == m
  association$q_BH[jj] <- p.adjust(association$p[jj], "BH")
}

fold_map <- read.csv(file.path(formal_dir, "FULL14_PSU_CV_FOLDS.csv"))
prediction_rows <- list()
for (outcome in c("all_death", "cvd_death")) {
  nm <- paste0(ifelse(outcome == "all_death", "all_cause", "cvd"), "_prediction")
  x <- add_cal_weight(samples[[nm]])
  fold <- fold_map$fold[match(x$SEQN, fold_map$SEQN)]
  need(!anyNA(fold), "LMF sensitivity fold mapping failed")
  result <- cv_compare(x, fold = fold, outcomes = outcome, fold_se = TRUE)
  mm <- result$metrics
  prediction_rows[[outcome]] <- data.frame(
    sensitivity = "LMF eligibility calibrated", analysis_type = "prediction",
    outcome = outcome, model = mm$model, index = mm$model, N = nrow(x), events = sum(x[[outcome]]),
    beta = NA_real_, SE = NA_real_, HR = NA_real_, CI_low = NA_real_, CI_high = NA_real_,
    p = NA_real_, q_BH = NA_real_, C_index = mm$C_index, delta_C_index = mm$delta_C_index,
    AUC5 = mm$AUC5, delta_AUC5 = mm$delta_AUC5, Brier5 = mm$Brier5, IBS = mm$IBS,
    relative_IBS_improvement = mm$relative_IBS_improvement,
    calibration_intercept = mm$calibration_intercept, calibration_slope = mm$calibration_slope,
    design_df = NA_real_, status = "SUCCESS"
  )
}
prediction <- bind_rows(prediction_rows)
out <- bind_rows(association, prediction)
f14_write(out, "FULL14_LMF_CALIBRATION_SENSITIVITY.csv")
cat("LMF eligibility calibration sensitivity complete\n")
print(factors %>% summarise(cells = n(), min_factor = min(calibration_factor), max_factor = max(calibration_factor), ineligible_N = sum(target_N - eligible_N)))
