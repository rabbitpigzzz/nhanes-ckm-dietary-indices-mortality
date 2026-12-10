source("analysis/full14_formal/00_common.R")

samples <- readRDS(file.path(formal_derived_dir, "FULL14_COMMON_SAMPLES.rds"))
design_frame0 <- readRDS(file.path(formal_derived_dir, "FULL_POSITIVE_WEIGHT_DESIGN_FRAME.rds"))
std <- read.csv(file.path(formal_dir, "FULL14_STANDARDIZATION.csv"), check.names = FALSE)

rows <- list(); failures <- list()
for (outcome in c("all_death", "cvd_death")) {
  sample_name <- paste0(ifelse(outcome == "all_death", "all_cause", "cvd"), "_association")
  x <- samples[[sample_name]]
  cc <- std[std$sample == sample_name, ]
  frame <- add_z_to_frame(design_frame0, cc)
  des <- make_domain_design(frame, x$SEQN)
  df_design <- survey::degf(des)
  stopifnot(df_design == 79L, nrow(des$variables) == nrow(x))
  for (model in c("A", "B")) {
    covs <- association_terms
    if (model == "B") covs <- c(covs, "ckm_stage")
    for (index in full14) {
      exposure <- full14_safe[[index]]
      fit <- tryCatch(
        survey::svycoxph(formal_surv_formula(outcome, c(exposure, covs)),
                         design = des, ties = "efron", x = TRUE, y = TRUE,
                         model = TRUE, na.action = na.fail),
        error = function(e) e
      )
      if (inherits(fit, "error")) {
        failures[[length(failures) + 1L]] <- data.frame(
          outcome = outcome, model = model, index = index,
          message = conditionMessage(fit), status = "FAIL"
        )
        next
      }
      beta <- unname(coef(fit)[exposure])
      se <- unname(sqrt(diag(vcov(fit)))[exposure])
      if (!is.finite(beta) || !is.finite(se) || se <= 0) {
        failures[[length(failures) + 1L]] <- data.frame(
          outcome = outcome, model = model, index = index,
          message = "Nonfinite exposure coefficient or SE", status = "FAIL"
        )
        next
      }
      crit <- qt(0.975, df_design)
      p <- 2 * pt(abs(beta / se), df = df_design, lower.tail = FALSE)
      sc <- cc[cc$index == index, ]
      rows[[length(rows) + 1L]] <- data.frame(
        outcome = ifelse(outcome == "all_death", "all-cause mortality", "CVD mortality"),
        outcome_variable = outcome, model = model, index = index,
        index_label = unname(full14_label[index]), direction = unname(full14_direction_label[index]),
        direction_multiplier = full14_direction[[index]], N = nrow(x),
        events = sum(x[[outcome]]), SD = sc$SD, beta = beta, SE = se,
        HR = exp(beta), CI_low = exp(beta - crit * se), CI_high = exp(beta + crit * se),
        p = p, q_BH = NA_real_, design_df = df_design,
        variance_method = "Taylor linearization", estimand = "cause-specific hazard ratio per directed 1 SD",
        status = "SUCCESS"
      )
      saveRDS(fit, file.path(formal_model_dir, paste0("association_", outcome, "_", model, "_", gsub("[^A-Za-z0-9]", "_", index), ".rds")), version = 3)
    }
  }
}

assoc <- bind_rows(rows)
fail <- if (length(failures)) bind_rows(failures) else data.frame(
  outcome = character(), model = character(), index = character(), message = character(), status = character())
f14_write(fail, "FULL14_ASSOCIATION_FAILURES.csv")
stopifnot(nrow(fail) == 0L, nrow(assoc) == 56L)
for (o in unique(assoc$outcome_variable)) for (m in c("A", "B")) {
  ii <- assoc$outcome_variable == o & assoc$model == m
  stopifnot(sum(ii) == 14L)
  assoc$q_BH[ii] <- p.adjust(assoc$p[ii], method = "BH")
}
f14_write(assoc, "FULL14_ASSOCIATION_POINT_ESTIMATES.csv")
saveRDS(assoc, file.path(formal_derived_dir, "FULL14_ASSOCIATION_POINT_ESTIMATES.rds"), version = 3)
cat("FULL14 association point estimates complete\n")
print(assoc[, c("outcome", "model", "index", "N", "events", "HR", "CI_low", "CI_high", "p", "q_BH")])
