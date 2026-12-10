Sys.setenv(FULL14_DEFINITIONS_ONLY = "1")
source("analysis/full14_formal/03_prediction.R")
Sys.unsetenv("FULL14_DEFINITIONS_ONLY")

suppressPackageStartupMessages({
  library(dplyr)
  library(survey)
  library(survival)
})

sens_dir <- "results/final_sensitivity_lock"
sens_model_dir <- file.path(sens_dir, "models")
sens_data_dir <- "data/derived/final_sensitivity_lock"
sens_meta_dir <- "metadata/final_sensitivity_lock"
sens_log_dir <- "logs/final_sensitivity_lock"
for (p in c(sens_dir, sens_model_dir, sens_data_dir, sens_meta_dir, sens_log_dir))
  dir.create(p, recursive = TRUE, showWarnings = FALSE)

final_sensitivity_seed <- 20260905L
set.seed(final_sensitivity_seed)
frozen_leading_tier <- c("mAHEI2010", "uPDI", "PHDI")

sens_write <- function(x, name) {
  write.csv(x, file.path(sens_dir, name), row.names = FALSE, na = "")
}

sens_log <- function(step, status, message) {
  x <- data.frame(
    time = format(Sys.time(), tz = "UTC", usetz = TRUE),
    step = step, status = status,
    message = gsub("[\r\n]", " ", message)
  )
  path <- file.path(sens_log_dir, "FINAL_SENSITIVITY_RUN_LOG.csv")
  write.table(x, path, sep = ",", row.names = FALSE,
              col.names = !file.exists(path), append = file.exists(path), qmethod = "double")
  message(sprintf("[%s] %s: %s", status, step, x$message))
}

psu_key <- function(d) paste(d$cycle, d$SDMVSTRA, d$SDMVPSU, sep = ":")

primary_samples <- readRDS(file.path(formal_derived_dir, "FULL14_COMMON_SAMPLES.rds"))
primary_assoc <- read.csv(file.path(formal_dir, "FULL14_ASSOCIATION_POINT_ESTIMATES.csv"), check.names = FALSE)
primary_pred <- read.csv(file.path(formal_dir, "FULL14_PREDICTION_POINT_ESTIMATES.csv"), check.names = FALSE)
formal_fold_by_id <- read.csv(file.path(formal_dir, "FULL14_PSU_CV_FOLDS.csv"), check.names = FALSE)
formal_universe <- load_formal_data()
formal_fold_by_id$psu_key <- psu_key(formal_universe[match(formal_fold_by_id$SEQN, formal_universe$SEQN), ])
need(!anyNA(formal_fold_by_id$psu_key), "Frozen CV fold PSU mapping failed")
fold_psu <- formal_fold_by_id %>%
  group_by(psu_key) %>%
  summarise(fold = first(fold), n_fold = n_distinct(fold), .groups = "drop")
need(all(fold_psu$n_fold == 1L), "A frozen PSU crosses CV folds")

frozen_fold <- function(d) {
  out <- fold_psu$fold[match(psu_key(d), fold_psu$psu_key)]
  need(!anyNA(out), "Sensitivity sample contains a PSU absent from the frozen fold map")
  need(all(tapply(out, psu_key(d), function(z) length(unique(z))) == 1L),
       "Sensitivity fold assignment crosses a PSU")
  out
}

common_filter <- function(d, type = c("association", "prediction")) {
  type <- match.arg(type)
  base_ok <- is.finite(d$weight) & d$weight > 0 & !is.na(d$SDMVSTRA) & !is.na(d$SDMVPSU) &
    d$eligible == 1L & d$DR1DRSTZ == 1L & d$age >= 30 & d$age <= 79 &
    is.finite(d$followup_months) & d$followup_months > 0 & !is.na(d$all_death) & !is.na(d$cvd_death)
  req <- if (type == "association") c(association_terms, "ckm_stage", full14) else c(prediction_terms, full14)
  keep <- base_ok & complete.cases(d[, req, drop = FALSE])
  out <- factorize_formal(d[keep, , drop = FALSE])
  need(!anyDuplicated(out$SEQN), "Sensitivity common sample has duplicate SEQN")
  need(all(complete.cases(out[, full14, drop = FALSE])), "Sensitivity common sample has missing diet score")
  out
}

fit_survey_model_b <- function(x, scenario, population, outcome,
                               entry_months = NULL, include_ckm = TRUE,
                               data_version = "formal primary scores") {
  need(all(x[[outcome]] %in% 0:1), "Invalid event indicator")
  need(all(x$cvd_death <= x$all_death), "CVD death is not a subset of all-cause death")
  need(all(x$followup_months > 0), "Nonpositive follow-up")
  constants <- standardization_table(x, paste(scenario, population, outcome, sep = ":"))
  frame <- make_design_frame(x)
  frame <- add_z_to_frame(frame, constants)
  if (!is.null(entry_months)) frame$entry_months <- entry_months
  des <- make_domain_design(frame, x$SEQN)
  des$variables$ckm_stage <- droplevels(des$variables$ckm_stage)
  df_design <- survey::degf(des)
  need(is.finite(df_design) && df_design > 0, "Invalid survey design degrees of freedom")
  rows <- list()
  for (index in full14) {
    exposure <- full14_safe[[index]]
    covs <- association_terms
    if (include_ckm) covs <- c(covs, "ckm_stage")
    response <- if (is.null(entry_months)) {
      sprintf("survival::Surv(followup_months, %s)", outcome)
    } else {
      sprintf("survival::Surv(entry_months, followup_months, %s)", outcome)
    }
    form <- reformulate(c(exposure, covs), response = response)
    warnings <- character()
    fit <- tryCatch(
      withCallingHandlers(
        survey::svycoxph(form, design = des, ties = "efron", x = TRUE, y = TRUE,
                         model = TRUE, na.action = na.fail),
        warning = function(w) {
          warnings <<- c(warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) e
    )
    if (inherits(fit, "error")) {
      rows[[length(rows) + 1L]] <- data.frame(
        scenario = scenario, population = population, outcome = outcome,
        index = index, N = nrow(x), events = sum(x[[outcome]]), SD = constants$SD[constants$index == index],
        beta = NA_real_, SE = NA_real_, HR = NA_real_, CI_low = NA_real_, CI_high = NA_real_,
        p = NA_real_, q_BH = NA_real_, design_df = df_design,
        direction_consistent_with_primary = NA, frozen_leading_tier_member = index %in% frozen_leading_tier,
        association_rank = NA_integer_, data_version = data_version,
        warnings = paste(warnings, collapse = "; "), status = "FAILED",
        message = conditionMessage(fit), stringsAsFactors = FALSE
      )
      next
    }
    bad_warning <- any(grepl("infinite|converg", warnings, ignore.case = TRUE))
    if (bad_warning) {
      rows[[length(rows) + 1L]] <- data.frame(
        scenario = scenario, population = population, outcome = outcome,
        index = index, N = nrow(x), events = sum(x[[outcome]]), SD = constants$SD[constants$index == index],
        beta = NA_real_, SE = NA_real_, HR = NA_real_, CI_low = NA_real_, CI_high = NA_real_,
        p = NA_real_, q_BH = NA_real_, design_df = df_design,
        direction_consistent_with_primary = NA, frozen_leading_tier_member = index %in% frozen_leading_tier,
        association_rank = NA_integer_, data_version = data_version,
        warnings = paste(warnings, collapse = "; "), status = "FAILED",
        message = "Structural/nonestimable adjustment coefficient warning; frozen Model B retained without deletion or regrouping",
        stringsAsFactors = FALSE
      )
      next
    }
    b <- unname(coef(fit)[exposure])
    se <- unname(sqrt(diag(vcov(fit)))[exposure])
    if (!is.finite(b) || !is.finite(se) || se <= 0) {
      rows[[length(rows) + 1L]] <- data.frame(
        scenario = scenario, population = population, outcome = outcome,
        index = index, N = nrow(x), events = sum(x[[outcome]]), SD = constants$SD[constants$index == index],
        beta = NA_real_, SE = NA_real_, HR = NA_real_, CI_low = NA_real_, CI_high = NA_real_,
        p = NA_real_, q_BH = NA_real_, design_df = df_design,
        direction_consistent_with_primary = NA, frozen_leading_tier_member = index %in% frozen_leading_tier,
        association_rank = NA_integer_, data_version = data_version,
        warnings = paste(warnings, collapse = "; "), status = "FAILED",
        message = "Nonfinite diet coefficient or standard error", stringsAsFactors = FALSE
      )
      next
    }
    crit <- qt(.975, df_design)
    p <- 2 * pt(abs(b / se), df = df_design, lower.tail = FALSE)
    pb <- primary_assoc$beta[primary_assoc$outcome_variable == outcome &
                               primary_assoc$model == "B" & primary_assoc$index == index]
    need(length(pb) == 1L, "Primary Model B comparator missing")
    rows[[length(rows) + 1L]] <- data.frame(
      scenario = scenario, population = population, outcome = outcome,
      index = index, N = nrow(x), events = sum(x[[outcome]]), SD = constants$SD[constants$index == index],
      beta = b, SE = se, HR = exp(b), CI_low = exp(b - crit * se), CI_high = exp(b + crit * se),
      p = p, q_BH = NA_real_, design_df = df_design,
      direction_consistent_with_primary = sign(b) == sign(pb),
      frozen_leading_tier_member = index %in% frozen_leading_tier,
      association_rank = NA_integer_, data_version = data_version,
      warnings = paste(warnings, collapse = "; "), status = "SUCCESS", message = "",
      stringsAsFactors = FALSE
    )
    saveRDS(fit, file.path(sens_model_dir, paste0(
      gsub("[^A-Za-z0-9]+", "_", scenario), "_", gsub("[^A-Za-z0-9]+", "_", population), "_",
      outcome, "_", gsub("[^A-Za-z0-9]+", "_", index), ".rds")), version = 3)
  }
  out <- bind_rows(rows)
  ok <- out$status == "SUCCESS"
  if (sum(ok) == 14L) out$q_BH[ok] <- p.adjust(out$p[ok], "BH")
  out$association_rank[ok] <- rank(out$beta[ok], ties.method = "min")
  out
}

run_one_index_cv <- function(x, outcome, index, label) {
  old_indices <- config$indices
  old_direction <- config$direction
  on.exit({config$indices <<- old_indices; config$direction <<- old_direction}, add = TRUE)
  config$indices <<- index
  config$direction <<- full14_direction[index]
  fold <- frozen_fold(x)
  z <- cv_compare(x, fold = fold, outcomes = outcome, fold_se = TRUE)
  mm <- z$metrics
  mm$sensitivity <- label
  mm$N <- nrow(x)
  mm$events <- sum(x[[outcome]])
  mm$status <- "SUCCESS"
  mm
}

primary_metric <- function(outcome, index) {
  x <- primary_pred[primary_pred$outcome == outcome & primary_pred$model == index, , drop = FALSE]
  need(nrow(x) == 1L, "Primary prediction comparator missing")
  x
}

sha256_path <- function(path) {
  unname(strsplit(system2("shasum", c("-a", "256", shQuote(path)), stdout = TRUE), "\\s+")[[1]][1])
}
