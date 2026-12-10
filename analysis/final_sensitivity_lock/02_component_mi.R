source("analysis/final_sensitivity_lock/00_common.R")
need(requireNamespace("mice", quietly = TRUE), "mice is required for frozen component-MI pooling")

sens_log("component_mi", "START", "Full14 sensitivity using frozen 20-chain component MI")
checkpoint <- trimws(readLines("metadata/ckm_recovery/MI_FINAL_CHECKPOINT.txt", warn = FALSE)[1])
need(dir.exists(checkpoint), "Frozen component-MI checkpoint is missing")
scores <- readRDS("data/derived/FULL14_FINAL_SCORE_DATA_OUTCOME_BLIND.rds")
need(identical(names(scores), c("SEQN", full14)), "Frozen FULL14 score matrix changed")
score_complete_ids <- scores$SEQN[complete.cases(scores[, full14, drop = FALSE])]

load_mi_full14 <- function(fold, chain) {
  path <- file.path(checkpoint, sprintf("completed_fold_%d_chain_%d.rds", fold, chain))
  need(file.exists(path), paste("Frozen completed MI file missing:", path))
  d <- readRDS(path)
  d <- d[, setdiff(names(d), full14), drop = FALSE]
  d <- d %>% left_join(scores, by = "SEQN")
  need(nrow(d) == 19427L && !anyDuplicated(d$SEQN), "Completed MI row identity changed")
  factorize_formal(d)
}

fit_mi_association <- function(d, chain, outcome) {
  x <- common_filter(d, "association")
  constants <- standardization_table(x, paste0("component_MI_", chain, "_", outcome))
  frame <- add_z_to_frame(make_design_frame(d), constants)
  des <- make_domain_design(frame, x$SEQN)
  des$variables$ckm_stage <- droplevels(des$variables$ckm_stage)
  df_design <- survey::degf(des)
  rows <- vector("list", length(full14))
  for (i in seq_along(full14)) {
    index <- full14[i]
    exposure <- full14_safe[[index]]
    fit <- survey::svycoxph(
      formal_surv_formula(outcome, c(exposure, association_terms, "ckm_stage")),
      design = des, ties = "efron", x = TRUE, y = TRUE, model = TRUE, na.action = na.fail
    )
    b <- unname(coef(fit)[exposure])
    se <- unname(sqrt(diag(vcov(fit)))[exposure])
    need(is.finite(b) && is.finite(se) && se > 0, "Nonestimable component-MI association")
    rows[[i]] <- data.frame(
      chain = chain, outcome = outcome, index = index, N = nrow(x), events = sum(x[[outcome]]),
      SD = constants$SD[constants$index == index], beta = b, SE = se, design_df = df_design
    )
  }
  bind_rows(rows)
}

assoc_chain_path <- file.path(sens_data_dir, "FULL14_MI_ASSOCIATION_BY_CHAIN.rds")
if (!file.exists(assoc_chain_path)) {
  assoc_by_chain <- bind_rows(lapply(1:20, function(chain) {
    d <- load_mi_full14(0, chain)
    out <- bind_rows(lapply(c("all_death", "cvd_death"), function(o) fit_mi_association(d, chain, o)))
    sens_log("component_mi_association", "PROGRESS", paste("completed chain", chain, "of 20"))
    out
  }))
  saveRDS(assoc_by_chain, assoc_chain_path, version = 3)
} else {
  assoc_by_chain <- readRDS(assoc_chain_path)
}
need(nrow(assoc_by_chain) == 20L * 2L * 14L, "Incomplete component-MI association fits")

mi_assoc <- assoc_by_chain %>%
  group_by(outcome, index) %>%
  group_modify(function(.x, .y) {
    pp <- mice::pool.scalar(.x$beta, .x$SE^2, n = min(.x$design_df) + 1, k = 1)
    se <- sqrt(pp$t)
    crit <- qt(.975, pp$df)
    pb <- primary_assoc$beta[primary_assoc$outcome_variable == .y$outcome &
                               primary_assoc$model == "B" & primary_assoc$index == .y$index]
    data.frame(
      scenario = "component-MI sensitivity", population = "CKM 0-4", model = "B",
      N = first(.x$N), events = first(.x$events), SD = mean(.x$SD),
      beta = pp$qbar, SE = se, HR = exp(pp$qbar),
      CI_low = exp(pp$qbar - crit * se), CI_high = exp(pp$qbar + crit * se),
      p = 2 * pt(abs(pp$qbar / se), pp$df, lower.tail = FALSE), q_BH = NA_real_,
      df = pp$df, MCSE_beta = sqrt(var(.x$beta) / nrow(.x)), M = nrow(.x),
      direction_consistent_with_primary = sign(pp$qbar) == sign(pb),
      frozen_leading_tier_member = .y$index %in% frozen_leading_tier,
      status = "SUCCESS", warning = "Frozen MI mixing warning retained; point-estimate MCSE reported"
    )
  }) %>% ungroup()
for (o in unique(mi_assoc$outcome)) {
  ii <- mi_assoc$outcome == o
  mi_assoc$q_BH[ii] <- p.adjust(mi_assoc$p[ii], "BH")
}
mi_assoc$association_rank <- ave(mi_assoc$beta, mi_assoc$outcome, FUN = function(z) rank(z, ties.method = "min"))
sens_write(mi_assoc, "FINAL_SENS_CKM_COMPONENT_MI_ASSOCIATION.csv")

# Use the same prediction implementation as the primary FULL14 analysis, but
# provide each validation fold with its corresponding training-only imputed data.
source("analysis/ckm_recovery/cv_provider.R")
audit_context <- new.env(parent = emptyenv())
psukey <- psu_key
.sens_read_cache <- new.env(parent = emptyenv())
cached_input <- function(path) {
  if (!exists(path, .sens_read_cache, inherits = FALSE))
    assign(path, readRDS(path), .sens_read_cache)
  get(path, .sens_read_cache, inherits = FALSE)
}

config$indices <- full14
config$direction <- full14_direction
config$folds <- 5L
config$prediction_times <- seq(0, 60, 6)
config$horizon <- 60

chain_result_dir <- file.path(sens_data_dir, "mi_prediction_chains")
dir.create(chain_result_dir, recursive = TRUE, showWarnings = FALSE)

run_mi_prediction_chain <- function(chain) {
  out_path <- file.path(chain_result_dir, sprintf("chain_%02d.rds", chain))
  if (file.exists(out_path)) return(data.frame(chain = chain, status = "CACHED", message = ""))
  ans <- tryCatch({
    fd <- setNames(lapply(1:5, function(f) {
      d <- load_mi_full14(f, chain)
      d <- d[d$SEQN %in% score_complete_ids, , drop = FALSE]
      d <- d[match(score_complete_ids, d$SEQN), , drop = FALSE]
      need(!anyNA(d$SEQN), "MI prediction ID alignment failed")
      need(all(complete.cases(d[, prediction_terms, drop = FALSE])), "Residual prediction covariate missing after MI")
      d
    }), as.character(1:5))
    d <- fd[[1]]
    for (f in 2:5) need(identical(fd[[f]]$SEQN, d$SEQN), "MI fold-specific ID order differs")
    fold <- frozen_fold(d)
    z <- cv_compare_recovery(d, fold = fold, outcomes = c("all_death", "cvd_death"),
                             fold_se = FALSE, fold_data = fd, shared_preprocessing = NULL)
    saveRDS(list(predictions = z$predictions, observations = z$observations,
                 metrics = z$metrics, SEQN = d$SEQN, fold = fold), out_path,
            version = 3, compress = "gzip")
    data.frame(chain = chain, status = "SUCCESS", message = "")
  }, error = function(e) {
    data.frame(chain = chain, status = "FAILED", message = conditionMessage(e))
  })
  ans
}

status_path <- file.path(sens_data_dir, "FULL14_MI_PREDICTION_CHAIN_STATUS.rds")
status <- parallel::mclapply(1:20, run_mi_prediction_chain, mc.cores = min(4L, parallel::detectCores()))
status <- bind_rows(status)
saveRDS(status, status_path, version = 3)
sens_write(status, "FINAL_SENS_CKM_COMPONENT_MI_PREDICTION_STATUS.csv")
need(all(status$status %in% c("SUCCESS", "CACHED")),
     paste("Component-MI prediction failed:", paste(status$message[status$status == "FAILED"], collapse = "; ")))

acc <- NULL
reference <- NULL
observations <- NULL
fold_reference <- NULL
individual_metrics <- list()
for (chain in 1:20) {
  z <- readRDS(file.path(chain_result_dir, sprintf("chain_%02d.rds", chain)))
  individual_metrics[[chain]] <- transform(z$metrics, chain = chain)
  if (chain == 1L) {
    acc <- z$predictions
    observations <- z$observations
    fold_reference <- z$fold
    reference <- load_mi_full14(1, chain)
    reference <- reference[match(z$SEQN, reference$SEQN), , drop = FALSE]
    need(!anyNA(reference$SEQN), "MI prediction reference alignment failed")
  } else {
    need(identical(z$SEQN, reference$SEQN), "MI prediction IDs differ across chains")
    for (o in names(acc)) for (m in names(acc[[o]])) {
      acc[[o]][[m]]$risk <- acc[[o]][[m]]$risk + z$predictions[[o]][[m]]$risk
      acc[[o]][[m]]$score <- acc[[o]][[m]]$score + z$predictions[[o]][[m]]$score
    }
  }
}
for (o in names(acc)) for (m in names(acc[[o]])) {
  acc[[o]][[m]]$risk <- acc[[o]][[m]]$risk / 20
  acc[[o]][[m]]$score <- acc[[o]][[m]]$score / 20
}

metric_rows <- list()
for (o in c("all_death", "cvd_death")) {
  mm <- do.call(rbind, lapply(acc[[o]], function(p) evaluate_predictions(reference, p, observations[[o]], o)))
  base <- mm["Base", ]
  tab <- data.frame(model = rownames(mm), outcome = o, mm, row.names = NULL)
  tab$delta_C_index <- tab$C_index - base["C_index"]
  tab$delta_AUC5 <- tab$AUC5 - base["AUC5"]
  tab$delta_Brier5 <- base["Brier5"] - tab$Brier5
  tab$delta_IBS <- base["IBS"] - tab$IBS
  tab$relative_IBS_improvement <- (base["IBS"] - tab$IBS) / base["IBS"]
  # Descriptive paired fold SE, evaluated after risk averaging across imputations.
  fm <- lapply(sort(unique(fold_reference)), function(ff) {
    ix <- which(fold_reference == ff)
    oo <- lapply(observations[[o]], function(z) lapply(z, `[`, ix))
    zz <- do.call(rbind, lapply(acc[[o]], function(p) evaluate_predictions(
      reference[ix, ], list(risk = p$risk[ix, , drop = FALSE], score = p$score[ix]), oo, o)))
    zz[, c("C_index", "AUC5", "Brier5", "IBS"), drop = FALSE] -
      matrix(zz["Base", c("C_index", "AUC5", "Brier5", "IBS")], nrow(zz), 4, byrow = TRUE)
  })
  for (mt in c("C_index", "AUC5", "Brier5", "IBS"))
    tab[[paste0("CV_SE_", mt)]] <- vapply(tab$model, function(m)
      sd(vapply(fm, function(x) x[m, mt], numeric(1))) / sqrt(length(fm)), numeric(1))
  tab$scenario <- "component-MI sensitivity"
  tab$population <- "CKM 0-4"
  tab$N <- nrow(reference)
  tab$events <- sum(reference[[o]])
  tab$M <- 20L
  tab$validation <- "Frozen 5-fold PSU CV; training-only component MI; risks averaged over 20 imputations"
  tab$status <- "SUCCESS"
  tab$warning <- "Frozen MI mixing warning retained; primary complete-case analysis unchanged"
  metric_rows[[o]] <- tab
}
mi_pred <- bind_rows(metric_rows)
sens_write(mi_pred, "FINAL_SENS_CKM_COMPONENT_MI_PREDICTION.csv")
saveRDS(list(metrics = mi_pred, predictions = acc, observations = observations,
             fold = fold_reference, individual_metrics = bind_rows(individual_metrics)),
        file.path(sens_data_dir, "FULL14_COMPONENT_MI_PREDICTION_AVERAGED.rds"),
        version = 3, compress = "gzip")

ckm_cc <- read.csv(file.path(sens_dir, "FINAL_SENS_CKM_COMPLETE_CASE.csv"), check.names = FALSE)
ckm_combined <- bind_rows(
  ckm_cc %>% mutate(analysis_type = "association"),
  mi_assoc %>% mutate(analysis_type = "association"),
  mi_pred %>% mutate(index = model, analysis_type = "prediction")
)
sens_write(ckm_combined, "FINAL_SENS_CKM.csv")
sens_log("component_mi", "COMPLETE", paste("MI association rows", nrow(mi_assoc),
                                             "MI prediction rows", nrow(mi_pred)))
