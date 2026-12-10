source("analysis/full14_formal/00_common.R")
source("R/diet_preprocessing.R")

# Reuse the validated prediction/CIF implementation with the frozen FULL14 list.
config$indices <- full14
config$direction <- full14_direction
config$folds <- 5L
config$prediction_times <- seq(0, 60, 6)
config$horizon <- 60
source("R/prediction.R")

raw_core <- readRDS("data/derived/03_score_inputs.rds")
raw14 <- readRDS("data/derived/full14_score_inputs.rds")
raw_all <- raw_core[match(raw14$pdi_raw$SEQN, raw_core$SEQN), ]
stopifnot(!anyNA(raw_all$SEQN), identical(raw_all$SEQN, raw14$pdi_raw$SEQN))
for (part in names(raw14)) {
  z <- raw14[[part]]
  ii <- match(raw_all$SEQN, z$SEQN)
  stopifnot(!anyNA(ii))
  for (v in setdiff(names(z), c("SEQN", names(raw_all)))) raw_all[[v]] <- z[[v]][ii]
}

attach_diet_inputs <- function(d) {
  ii <- match(d$SEQN, raw_all$SEQN)
  need(!anyNA(ii), "FULL14 CV missing raw score inputs")
  for (v in setdiff(names(raw_all), names(d))) d[[v]] <- raw_all[[v]][ii]
  d
}

pdi_cols <- grep("^pdi_", names(raw_all), value = TRUE)
pdi_healthy <- paste0("pdi_", c("whole_grain", "fruit", "vegetable", "nuts", "legumes", "veg_oils", "tea_coffee"))
pdi_unhealthy <- paste0("pdi_", c("fruit_juice", "refined_grain", "potato", "ssb", "sweets"))
pdi_animal <- paste0("pdi_", c("animal_fat", "dairy", "eggs", "fish", "meat", "misc_animal"))
cdai_cols <- c("DR1TVARA", "DR1TVC", "DR1TATOC", "total_carotenoids", "DR1TZINC", "DR1TSELE")
digm_healthy <- c("avocado", "broccoli", "chickpea", "coffee", "cranberry", "fermented_dairy",
                  "fiber", "green_tea", "soybean", "whole_grain")
digm_unhealthy <- c("processed_meat", "red_meat", "refined_grain")

pdi_apply <- function(ref, x, v) {
  out <- integer(nrow(x))
  for (g in unique(ref$sex)) {
    rr <- ref[[v]][ref$sex == g]
    pos <- rr[rr > 0 & is.finite(rr)]
    need(length(pos) > 10, paste("Insufficient PDI training support", v, g))
    cuts <- quantile(pos, c(.25, .5, .75), na.rm = TRUE, type = 7)
    ii <- which(x$sex == g)
    out[ii] <- ifelse(x[[v]][ii] == 0, 1L, 2L + findInterval(x[[v]][ii], cuts))
  }
  out
}

digm_apply <- function(ref, x, v, healthy = TRUE) {
  out <- integer(nrow(x))
  for (g in unique(ref$sex)) {
    med <- median(ref[[v]][ref$sex == g], na.rm = TRUE)
    ii <- which(x$sex == g)
    if (healthy) out[ii] <- as.integer(x[[v]][ii] >= med & x[[v]][ii] != 0)
    else out[ii] <- as.integer(!(x[[v]][ii] >= med & x[[v]][ii] != 0))
  }
  out
}

score_full14_with_reference <- function(x, ref) {
  core <- score_with_reference(x, ref)
  out <- x[, c("SEQN", "PHDI", "NOVA-UPF", "FII", "KDR")]
  for (v in c("mAHEI2010", "HEI2020", "DASH", "aMED", "DII")) out[[v]] <- core[[v]]

  pcs <- as.data.frame(lapply(pdi_cols, function(v) pdi_apply(ref, x, v)))
  names(pcs) <- pdi_cols
  out$PDI <- rowSums(cbind(pcs[pdi_healthy], pcs[pdi_unhealthy], 6 - pcs[pdi_animal]))
  out$hPDI <- rowSums(cbind(pcs[pdi_healthy], 6 - pcs[pdi_unhealthy], 6 - pcs[pdi_animal]))
  out$uPDI <- rowSums(cbind(6 - pcs[pdi_healthy], pcs[pdi_unhealthy], 6 - pcs[pdi_animal]))

  out$CDAI <- 0
  for (v in cdai_cols) {
    mu <- mean(ref[[v]])
    s <- sd(ref[[v]])
    need(is.finite(s) && s > 0, paste("Invalid CDAI training SD", v))
    out$CDAI <- out$CDAI + (x[[v]] - mu) / s
  }

  out$`DI-GM` <- 0L
  for (v in digm_healthy) out$`DI-GM` <- out$`DI-GM` + digm_apply(ref, x, v, TRUE)
  out$`DI-GM` <- out$`DI-GM` + as.integer(x$total_fat_pct < 40)
  for (v in digm_unhealthy) out$`DI-GM` <- out$`DI-GM` + digm_apply(ref, x, v, FALSE)
  out <- out[, c("SEQN", full14)]
  need(all(complete.cases(out)), "Missing fold-specific FULL14 score")
  out
}

cv_preprocessing_audit <- list()
fold_diet_scores <- function(train, test) {
  tr <- score_full14_with_reference(train, train)
  te <- score_full14_with_reference(test, train)
  for (k in full14) { train[[k]] <- tr[[k]]; test[[k]] <- te[[k]] }
  list(train = train, test = test)
}

if (!identical(Sys.getenv("FULL14_DEFINITIONS_ONLY"), "1")) {
samples <- readRDS(file.path(formal_derived_dir, "FULL14_COMMON_SAMPLES.rds"))
universe <- bind_rows(samples$all_cause_prediction, samples$cvd_prediction)
universe <- universe[!duplicated(universe$SEQN), ]
set.seed(formal_seed)
fold_universe <- assign_folds(universe, K = 5L)
fold_map <- data.frame(SEQN = universe$SEQN, fold = fold_universe)
f14_write(fold_map, "FULL14_PSU_CV_FOLDS.csv")

results <- list(); fold_audit <- list(); leakage <- list(); preprocessing <- list()
for (outcome in c("all_death", "cvd_death")) {
  nm <- paste0(ifelse(outcome == "all_death", "all_cause", "cvd"), "_prediction")
  x <- samples[[nm]]
  fold <- fold_map$fold[match(x$SEQN, fold_map$SEQN)]
  stopifnot(!anyNA(fold))
  key <- interaction(x$cycle, x$SDMVSTRA, x$SDMVPSU, drop = TRUE)
  stopifnot(all(tapply(fold, key, function(z) length(unique(z))) == 1L))
  for (ff in 1:5) {
    tr <- x[fold != ff, ]; va <- x[fold == ff, ]
    tr_raw <- attach_diet_inputs(tr); va_raw <- attach_diet_inputs(va)
    scored <- fold_diet_scores(tr_raw, va_raw)
    fixed_indices <- c("HEI2020", "PHDI", "DII", "NOVA-UPF", "FII", "KDR")
    for (index in full14) {
      mu <- wmean(scored$train[[index]], scored$train$weight)
      s <- wsd(scored$train[[index]], scored$train$weight)
      frozen_delta <- max(abs(scored$test[[index]] - va[[index]]))
      preprocessing[[length(preprocessing) + 1L]] <- data.frame(
        outcome = outcome, fold = ff, index = index,
        empirical_score_reference = ifelse(index %in% fixed_indices, "fixed frozen algorithm", "training fold only"),
        standardization_reference = "training fold only", training_mean = mu, training_SD = s,
        validation_N_used_for_reference = 0L,
        fixed_score_max_abs_difference = ifelse(index %in% fixed_indices, frozen_delta, NA_real_),
        status = ifelse(is.finite(s) && s > 0 &&
                          (!(index %in% fixed_indices) || frozen_delta < 1e-12), "PASS", "FAIL")
      )
    }
    fold_audit[[length(fold_audit) + 1L]] <- data.frame(
      outcome = outcome, fold = ff, training_N = nrow(tr), validation_N = nrow(va),
      training_events = sum(tr[[outcome]]), validation_events = sum(va[[outcome]]),
      training_PSU = length(unique(interaction(tr$cycle, tr$SDMVSTRA, tr$SDMVPSU))),
      validation_PSU = length(unique(interaction(va$cycle, va$SDMVSTRA, va$SDMVPSU)))
    )
    leakage[[length(leakage) + 1L]] <- data.frame(
      outcome = outcome, fold = ff,
      PSU_overlap_N = length(intersect(unique(key[fold != ff]), unique(key[fold == ff]))),
      preprocessing_reference = "training fold only", status = "PASS"
    )
  }
  cat("Running prediction", outcome, "N", nrow(x), "\n")
  result <- cv_compare(x, fold = fold, outcomes = outcome, fold_se = TRUE)
  results[[outcome]] <- result
  saveRDS(result, file.path(formal_derived_dir, paste0("FULL14_CV_", outcome, ".rds")), version = 3)
}

metrics <- bind_rows(lapply(results, `[[`, "metrics"))
metrics$index <- ifelse(metrics$model == "Base", "Base", metrics$model)
metrics$index_label <- ifelse(metrics$model == "Base", "Base clinical model", full14_label[metrics$model])
metrics$N <- ifelse(metrics$outcome == "all_death", nrow(samples$all_cause_prediction), nrow(samples$cvd_prediction))
metrics$events <- ifelse(metrics$outcome == "all_death", sum(samples$all_cause_prediction$all_death), sum(samples$cvd_prediction$cvd_death))
metrics$absolute_risk_method <- ifelse(metrics$outcome == "cvd_death", "two-cause hazard integration to CIF", "Cox survival risk")
metrics$status <- "SUCCESS"
f14_write(metrics, "FULL14_PREDICTION_POINT_ESTIMATES.csv")
f14_write(bind_rows(fold_audit), "FULL14_CV_FOLD_AUDIT.csv")
f14_write(bind_rows(leakage), "FULL14_CV_LEAKAGE_AUDIT.csv")
f14_write(bind_rows(preprocessing), "FULL14_CV_PREPROCESSING_AUDIT.csv")
stopifnot(all(bind_rows(leakage)$PSU_overlap_N == 0L))
stopifnot(all(bind_rows(preprocessing)$status == "PASS"))
cat("FULL14 prediction complete\n")
print(metrics[, c("outcome", "model", "N", "events", "C_index", "delta_C_index", "AUC5", "delta_AUC5", "Brier5", "IBS", "relative_IBS_improvement", "calibration_intercept", "calibration_slope")])
}
