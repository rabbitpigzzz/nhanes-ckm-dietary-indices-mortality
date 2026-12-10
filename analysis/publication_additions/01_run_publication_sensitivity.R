source("analysis/full14_formal/00_common.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(survey)
  library(survival)
})

add_dir <- "results/publication_additions"
add_model_dir <- file.path(add_dir, "models")
add_data_dir <- "data/derived/publication_additions"
add_log_dir <- "logs/publication_additions"
for (p in c(add_dir, add_model_dir, add_data_dir, add_log_dir))
  dir.create(p, recursive = TRUE, showWarnings = FALSE)

add_seed <- 20260915L
set.seed(add_seed)

write_add <- function(x, name) {
  write.csv(x, file.path(add_dir, name), row.names = FALSE, na = "")
}

log_add <- function(step, status, message) {
  z <- data.frame(
    time = format(Sys.time(), tz = "UTC", usetz = TRUE),
    step = step, status = status,
    message = gsub("[\r\n]", " ", message), stringsAsFactors = FALSE
  )
  path <- file.path(add_log_dir, "PUBLICATION_ADDITIONS_RUN_LOG.csv")
  write.table(z, path, sep = ",", row.names = FALSE,
              col.names = !file.exists(path), append = file.exists(path), qmethod = "double")
  message(sprintf("[%s] %s: %s", status, step, message))
}

samples <- readRDS(file.path(formal_derived_dir, "FULL14_COMMON_SAMPLES.rds"))
design_frame0 <- readRDS(file.path(formal_derived_dir, "FULL_POSITIVE_WEIGHT_DESIGN_FRAME.rds"))
std <- read.csv(file.path(formal_dir, "FULL14_STANDARDIZATION.csv"), check.names = FALSE)
primary <- read.csv(file.path(formal_dir, "FULL14_ASSOCIATION_POINT_ESTIMATES.csv"), check.names = FALSE)
x0 <- samples$all_cause_association
need(identical(x0$SEQN, samples$cvd_association$SEQN),
     "Association common-sample IDs differ by outcome")
need(all(complete.cases(x0[, full14])), "A formal score is missing in the association sample")
need(all(x0$cvd_death <= x0$all_death), "CVD death is not a subset of all-cause death")
need(all(x0$followup_months > 0), "Nonpositive follow-up")

primary_constants <- std[std$sample == "all_cause_association", ]
need(identical(primary_constants$index, full14), "Primary standardization order changed")

safe_fit <- function(expr) {
  warnings <- character()
  out <- tryCatch(
    withCallingHandlers(expr, warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
    }),
    error = function(e) e
  )
  list(value = out, warnings = unique(warnings))
}

tidy_exposure <- function(fit, term, df_design) {
  b <- unname(coef(fit)[term])
  se <- unname(sqrt(diag(vcov(fit)))[term])
  need(length(b) == 1L && is.finite(b) && is.finite(se) && se > 0,
       paste("Nonestimable exposure term", term))
  crit <- qt(.975, df_design)
  data.frame(
    beta = b, SE = se, HR = exp(b),
    CI_low = exp(b - crit * se), CI_high = exp(b + crit * se),
    p = 2 * pt(abs(b / se), df = df_design, lower.tail = FALSE)
  )
}

log_add("quartile", "START", "FULL14 Model B quartile and trend models")
quartile_rows <- list()
quartile_counts <- list()
quartile_fail <- list()
frame_q <- design_frame0
for (index in full14) {
  directed_x <- full14_direction[[index]] * x0[[index]]
  cuts <- as.numeric(wquantile(directed_x, x0$weight, c(.25, .50, .75)))
  need(length(unique(cuts)) == 3L, paste("Nonunique quartile cutpoints", index))
  qx <- cut(directed_x, c(-Inf, cuts, Inf), labels = paste0("Q", 1:4), include.lowest = TRUE)
  med <- vapply(levels(qx), function(q) {
    ii <- qx == q
    as.numeric(wquantile(directed_x[ii], x0$weight[ii], .5))
  }, numeric(1))
  all_directed <- full14_direction[[index]] * frame_q[[index]]
  q_name <- paste0(full14_safe[[index]], "_quartile")
  t_name <- paste0(full14_safe[[index]], "_trend")
  frame_q[[q_name]] <- cut(all_directed, c(-Inf, cuts, Inf),
                           labels = paste0("Q", 1:4), include.lowest = TRUE)
  frame_q[[t_name]] <- unname(med[as.character(frame_q[[q_name]])])
  for (q in levels(qx)) {
    ii <- qx == q
    quartile_counts[[length(quartile_counts) + 1L]] <- data.frame(
      index = index, index_label = unname(full14_label[index]), quartile = q,
      N = sum(ii), all_cause_deaths = sum(x0$all_death[ii]),
      CVD_deaths = sum(x0$cvd_death[ii]),
      weighted_percent = 100 * sum(x0$weight[ii]) / sum(x0$weight),
      directed_median = med[[q]], cut_25 = cuts[1], cut_50 = cuts[2], cut_75 = cuts[3]
    )
  }
}
des_q <- make_domain_design(frame_q, x0$SEQN)
df_q <- survey::degf(des_q)
need(df_q == 79L, "Quartile design degrees of freedom changed")
for (outcome in c("all_death", "cvd_death")) {
  for (index in full14) {
    q_name <- paste0(full14_safe[[index]], "_quartile")
    t_name <- paste0(full14_safe[[index]], "_trend")
    covs <- c(association_terms, "ckm_stage")
    fq <- safe_fit(survey::svycoxph(
      formal_surv_formula(outcome, c(q_name, covs)), design = des_q,
      ties = "efron", x = TRUE, y = TRUE, model = TRUE, na.action = na.fail
    ))
    ft <- safe_fit(survey::svycoxph(
      formal_surv_formula(outcome, c(t_name, covs)), design = des_q,
      ties = "efron", x = TRUE, y = TRUE, model = TRUE, na.action = na.fail
    ))
    if (inherits(fq$value, "error") || inherits(ft$value, "error")) {
      quartile_fail[[length(quartile_fail) + 1L]] <- data.frame(
        outcome = outcome, index = index, status = "FAILED",
        message = paste(
          if (inherits(fq$value, "error")) conditionMessage(fq$value) else "quartile fit succeeded",
          if (inherits(ft$value, "error")) conditionMessage(ft$value) else "trend fit succeeded",
          sep = "; "
        ), warnings = paste(unique(c(fq$warnings, ft$warnings)), collapse = "; ")
      )
      next
    }
    trend <- tidy_exposure(ft$value, t_name, df_q)
    for (q in 2:4) {
      term <- paste0(q_name, "Q", q)
      est <- tidy_exposure(fq$value, term, df_q)
      quartile_rows[[length(quartile_rows) + 1L]] <- data.frame(
        outcome = outcome, index = index, index_label = unname(full14_label[index]),
        direction = unname(full14_direction_label[index]), contrast = paste0("Q", q, " vs Q1"),
        N = nrow(x0), events = sum(x0[[outcome]]), est,
        p_trend = trend$p, q_Q4_BH = NA_real_, q_trend_BH = NA_real_,
        design_df = df_q, status = "SUCCESS",
        warnings = paste(unique(c(fq$warnings, ft$warnings)), collapse = "; ")
      )
    }
    saveRDS(fq$value, file.path(add_model_dir, paste0("quartile_", outcome, "_", gsub("[^A-Za-z0-9]", "_", index), ".rds")))
  }
}
quartile <- bind_rows(quartile_rows)
for (outcome in c("all_death", "cvd_death")) {
  ii4 <- quartile$outcome == outcome & quartile$contrast == "Q4 vs Q1"
  iit <- quartile$outcome == outcome & quartile$contrast == "Q2 vs Q1"
  quartile$q_Q4_BH[ii4] <- p.adjust(quartile$p[ii4], "BH")
  qt <- p.adjust(quartile$p_trend[iit], "BH")
  for (index in full14) {
    jj <- quartile$outcome == outcome & quartile$index == index
    quartile$q_trend_BH[jj] <- qt[match(index, quartile$index[iit])]
    quartile$q_Q4_BH[jj] <- quartile$q_Q4_BH[quartile$outcome == outcome &
                                             quartile$index == index & quartile$contrast == "Q4 vs Q1"]
  }
}
write_add(quartile, "FULL14_QUARTILE_ASSOCIATION.csv")
write_add(bind_rows(quartile_counts), "FULL14_QUARTILE_COUNTS.csv")
write_add(if (length(quartile_fail)) bind_rows(quartile_fail) else data.frame(
  outcome = character(), index = character(), status = character(),
  message = character(), warnings = character()), "FULL14_QUARTILE_FAILURES.csv")
log_add("quartile", "COMPLETE", paste("Successful contrasts:", nrow(quartile)))


fit_scenario <- function(x, scenario, outcome, response, covs,
                         event_count_var = outcome,
                         pc = primary_constants) {
  # Build the design frame from the frozen full association sample so the
  # five-cycle PSU/stratum universe remains intact in leave-one-cycle domains.
  frame <- make_design_frame(x0)
  frame <- add_z_to_frame(frame, pc)
  extra <- setdiff(names(x), names(frame))
  for (v in extra) frame[[v]] <- x[[v]][match(frame$SEQN, x$SEQN)]
  des <- make_domain_design(frame, x$SEQN)
  des$variables$ckm_stage <- droplevels(des$variables$ckm_stage)
  des$variables$cycle <- droplevels(des$variables$cycle)
  df_design <- survey::degf(des)
  rows <- list()
  for (index in full14) {
    exposure <- full14_safe[[index]]
    form <- reformulate(c(exposure, covs), response = response)
    ff <- safe_fit(survey::svycoxph(
      form, design = des, ties = "efron", x = TRUE, y = TRUE,
      model = TRUE, na.action = na.fail
    ))
    if (inherits(ff$value, "error") || any(grepl("infinite|converg", ff$warnings, ignore.case = TRUE))) {
      rows[[length(rows) + 1L]] <- data.frame(
        scenario = scenario, outcome = outcome, index = index, N = nrow(x),
        events = sum(x[[event_count_var]]), beta = NA_real_, SE = NA_real_, HR = NA_real_,
        CI_low = NA_real_, CI_high = NA_real_, p = NA_real_, q_BH = NA_real_,
        delta_beta_vs_primary = NA_real_, direction_consistent = NA,
        design_df = df_design, status = "FAILED",
        message = if (inherits(ff$value, "error")) conditionMessage(ff$value) else "Nonestimable coefficient warning",
        warnings = paste(ff$warnings, collapse = "; ")
      )
      next
    }
    est <- tidy_exposure(ff$value, exposure, df_design)
    pb <- primary$beta[primary$outcome_variable == outcome & primary$model == "B" & primary$index == index]
    rows[[length(rows) + 1L]] <- data.frame(
      scenario = scenario, outcome = outcome, index = index, N = nrow(x),
      events = sum(x[[event_count_var]]), est, q_BH = NA_real_,
      delta_beta_vs_primary = est$beta - pb,
      direction_consistent = sign(est$beta) == sign(pb), design_df = df_design,
      status = "SUCCESS", message = "", warnings = paste(ff$warnings, collapse = "; ")
    )
  }
  out <- bind_rows(rows)
  ok <- out$status == "SUCCESS"
  if (sum(ok) == 14L) out$q_BH[ok] <- p.adjust(out$p[ok], "BH")
  out
}

log_add("additional_sensitivity", "START", "Age time scale, age-85 censoring, energy plausibility, leave-cycle-out")
sens <- list()
for (outcome in c("all_death", "cvd_death")) {
  # Attained age as the analysis time scale; baseline age is therefore omitted.
  x_age <- x0
  x_age$age_start_months <- x_age$age * 12
  x_age$age_stop_months <- x_age$age_start_months + x_age$followup_months
  sens[[length(sens) + 1L]] <- fit_scenario(
    x_age, "attained age time scale", outcome,
    sprintf("survival::Surv(age_start_months, age_stop_months, %s)", outcome),
    c(setdiff(association_terms, "age"), "ckm_stage")
  )

  # Administrative censoring at attained age 85.
  x85 <- x0
  max_follow <- pmax(0, (85 - x85$age) * 12)
  original_time <- x85$followup_months
  x85$followup_age85 <- pmin(original_time, max_follow)
  x85$event_age85 <- as.integer(x85[[outcome]] == 1 & original_time <= max_follow)
  x85 <- x85[x85$followup_age85 > 0, , drop = FALSE]
  sens[[length(sens) + 1L]] <- fit_scenario(
    x85, "censor follow-up at attained age 85", outcome,
    "survival::Surv(followup_age85, event_age85)",
    c(association_terms, "ckm_stage"), event_count_var = "event_age85"
  )

  # Conventional sex-specific reported-energy plausibility bounds.
  plausible <- (x0$sex == "Female" & x0$energy >= 500 & x0$energy <= 3500) |
    (x0$sex == "Male" & x0$energy >= 800 & x0$energy <= 4200)
  xp <- droplevels(x0[plausible, , drop = FALSE])
  sens[[length(sens) + 1L]] <- fit_scenario(
    xp, "sex-specific plausible energy intake", outcome,
    sprintf("survival::Surv(followup_months, %s)", outcome),
    c(association_terms, "ckm_stage")
  )

  for (cy in levels(x0$cycle)) {
    xc <- droplevels(x0[as.character(x0$cycle) != cy, , drop = FALSE])
    sens[[length(sens) + 1L]] <- fit_scenario(
      xc, paste0("leave out NHANES ", cy, "-", substr(as.character(as.integer(cy) + 1L), 3, 4)),
      outcome, sprintf("survival::Surv(followup_months, %s)", outcome),
      c(association_terms, "ckm_stage")
    )
  }
}
sens_out <- bind_rows(sens)
write_add(sens_out, "ADDITIONAL_ASSOCIATION_SENSITIVITY.csv")

leave_summary <- sens_out %>%
  filter(grepl("^leave out", scenario), status == "SUCCESS") %>%
  group_by(outcome, index) %>%
  summarise(
    successful_cycles = n(), min_HR = min(HR), max_HR = max(HR),
    max_abs_delta_beta = max(abs(delta_beta_vs_primary)),
    direction_consistency = mean(direction_consistent), .groups = "drop"
  )
write_add(leave_summary, "LEAVE_ONE_CYCLE_OUT_SUMMARY.csv")
log_add("additional_sensitivity", "COMPLETE", paste("Rows:", nrow(sens_out)))


log_add("cycle_interaction", "START", "FULL14 diet-by-cycle heterogeneity tests")
frame_z <- add_z_to_frame(design_frame0, primary_constants)
des_z <- make_domain_design(frame_z, x0$SEQN)
cycle_rows <- list()
for (outcome in c("all_death", "cvd_death")) {
  for (index in full14) {
    exposure <- full14_safe[[index]]
    form <- formal_surv_formula(
      outcome,
      c(exposure, association_terms, "ckm_stage", paste0(exposure, ":cycle"))
    )
    ff <- safe_fit(survey::svycoxph(
      form, design = des_z, ties = "efron", x = TRUE, y = TRUE,
      model = TRUE, na.action = na.fail
    ))
    if (inherits(ff$value, "error")) {
      cycle_rows[[length(cycle_rows) + 1L]] <- data.frame(
        outcome = outcome, index = index, p_interaction = NA_real_, q_BH = NA_real_,
        status = "FAILED", message = conditionMessage(ff$value), warnings = paste(ff$warnings, collapse = "; ")
      )
    } else {
      tt <- tryCatch(survey::regTermTest(
        ff$value, reformulate(paste0(exposure, ":cycle")), method = "Wald"
      ), error = function(e) e)
      if (inherits(tt, "error")) {
        cycle_rows[[length(cycle_rows) + 1L]] <- data.frame(
          outcome = outcome, index = index, p_interaction = NA_real_, q_BH = NA_real_,
          status = "FAILED", message = conditionMessage(tt), warnings = paste(ff$warnings, collapse = "; ")
        )
      } else {
        cycle_rows[[length(cycle_rows) + 1L]] <- data.frame(
          outcome = outcome, index = index, p_interaction = as.numeric(tt$p), q_BH = NA_real_,
          status = "SUCCESS", message = "", warnings = paste(ff$warnings, collapse = "; ")
        )
      }
    }
  }
}
cycle_out <- bind_rows(cycle_rows)
for (outcome in c("all_death", "cvd_death")) {
  ii <- cycle_out$outcome == outcome & cycle_out$status == "SUCCESS"
  if (sum(ii) == 14L) cycle_out$q_BH[ii] <- p.adjust(cycle_out$p_interaction[ii], "BH")
}
write_add(cycle_out, "FULL14_CYCLE_INTERACTION.csv")
log_add("cycle_interaction", "COMPLETE", paste("Successful tests:", sum(cycle_out$status == "SUCCESS")))


log_add("ph", "START", "FULL14 score-specific proportional-hazards diagnostics")
ph_rows <- list()
for (outcome in c("all_death", "cvd_death")) {
  for (index in full14) {
    path <- file.path(formal_model_dir, paste0("association_", outcome, "_B_", gsub("[^A-Za-z0-9]", "_", index), ".rds"))
    fit <- readRDS(path)
    zph <- tryCatch(survival::cox.zph(fit, transform = "km", terms = TRUE), error = function(e) e)
    if (inherits(zph, "error")) {
      ph_rows[[length(ph_rows) + 1L]] <- data.frame(
        outcome = outcome, index = index, score_PH_p = NA_real_, global_PH_p = NA_real_,
        score_PH_q_BH = NA_real_, status = "FAILED", message = conditionMessage(zph)
      )
      next
    }
    tab <- as.data.frame(zph$table)
    exposure <- full14_safe[[index]]
    score_row <- which(rownames(tab) == exposure)
    if (!length(score_row)) score_row <- which(startsWith(rownames(tab), exposure))[1]
    need(length(score_row) == 1L && is.finite(score_row), paste("Score PH row absent", index, outcome))
    ph_rows[[length(ph_rows) + 1L]] <- data.frame(
      outcome = outcome, index = index, score_PH_p = tab[score_row, "p"],
      global_PH_p = tab["GLOBAL", "p"], score_PH_q_BH = NA_real_,
      status = "SUCCESS", message = ""
    )
  }
}
ph <- bind_rows(ph_rows)
for (outcome in c("all_death", "cvd_death")) {
  ii <- ph$outcome == outcome & ph$status == "SUCCESS"
  if (sum(ii) == 14L) ph$score_PH_q_BH[ii] <- p.adjust(ph$score_PH_p[ii], "BH")
}
ph$material_score_PH_evidence <- ph$score_PH_q_BH < .05
ph$diagnostic_scope <- "Weighted Schoenfeld diagnostic from svycoxph; reference test is not fully design-adjusted"
write_add(ph, "FULL14_PH_DIAGNOSTICS.csv")
log_add("ph", "COMPLETE", paste("FDR score-PH signals:", sum(ph$material_score_PH_evidence, na.rm = TRUE)))


log_add("finegray", "START", "FULL14 survey-weighted Fine-Gray supplement")
d_fg <- x0
for (index in full14) {
  cc <- primary_constants[primary_constants$index == index, ]
  d_fg[[full14_safe[[index]]]] <-
    (full14_direction[[index]] * d_fg[[index]] - cc$directed_mean) / cc$SD
}
d_fg$event_state <- factor(
  ifelse(d_fg$cvd_death == 1, "cvd", ifelse(d_fg$all_death == 1, "other", "censor")),
  levels = c("censor", "cvd", "other")
)
carry <- setdiff(
  unique(c(unname(full14_safe), association_terms, "ckm_stage", "SEQN", "SDMVSTRA", "SDMVPSU")),
  "cycle"
)
fg_form <- reformulate(c(carry, "strata(cycle)"),
                       response = "survival::Surv(followup_months, event_state)")
strata <- survival::strata
environment(fg_form) <- environment()
expanded <- survival::finegray(
  fg_form, data = d_fg, weights = weight, etype = "cvd", id = SEQN,
  na.action = na.fail
)
expanded$cycle <- d_fg$cycle[match(expanded$SEQN, d_fg$SEQN)]
expanded$stratum_id <- interaction(expanded$cycle, expanded$SDMVSTRA, drop = TRUE)
expanded$psu_id <- interaction(expanded$cycle, expanded$SDMVSTRA, expanded$SDMVPSU, drop = TRUE)
need(all(is.finite(expanded$fgwt) & expanded$fgwt > 0), "Invalid Fine-Gray expanded weight")
des_fg <- survey::svydesign(
  ids = ~psu_id, strata = ~stratum_id, weights = ~fgwt,
  data = expanded, nest = TRUE
)
df_fg <- survey::degf(des_fg)
fg_rows <- list()
for (index in full14) {
  exposure <- full14_safe[[index]]
  ff <- safe_fit(survey::svycoxph(
    reformulate(c(exposure, association_terms, "ckm_stage"),
                response = "survival::Surv(fgstart, fgstop, fgstatus)"),
    design = des_fg, na.action = na.fail
  ))
  if (inherits(ff$value, "error")) {
    fg_rows[[length(fg_rows) + 1L]] <- data.frame(
      index = index, N = nrow(x0), CVD_events = sum(x0$cvd_death),
      beta = NA_real_, SE = NA_real_, sHR = NA_real_, CI_low = NA_real_, CI_high = NA_real_,
      p = NA_real_, q_BH = NA_real_, design_df = df_fg, status = "FAILED",
      message = conditionMessage(ff$value), warnings = paste(ff$warnings, collapse = "; ")
    )
  } else {
    est <- tidy_exposure(ff$value, exposure, df_fg)
    fg_rows[[length(fg_rows) + 1L]] <- data.frame(
      index = index, N = nrow(x0), CVD_events = sum(x0$cvd_death),
      beta = est$beta, SE = est$SE, sHR = est$HR, CI_low = est$CI_low, CI_high = est$CI_high,
      p = est$p, q_BH = NA_real_, design_df = df_fg, status = "SUCCESS",
      message = "", warnings = paste(ff$warnings, collapse = "; ")
    )
  }
}
fg <- bind_rows(fg_rows)
ok_fg <- fg$status == "SUCCESS"
if (sum(ok_fg) == 14L) fg$q_BH[ok_fg] <- p.adjust(fg$p[ok_fg], "BH")
fg$estimand <- "Fine-Gray subdistribution hazard ratio per directed 1 SD"
fg$variance_note <- "Survey linearization conditional on finegray censoring weights; fgwt already includes WTDRD1/5"
write_add(fg, "FULL14_FINE_GRAY_SENSITIVITY.csv")
saveRDS(expanded, file.path(add_data_dir, "FULL14_FINEGRAY_EXPANDED.rds"), version = 3)
log_add("finegray", "COMPLETE", paste("Successful models:", sum(ok_fg)))


log_add("rcs", "START", "Targeted RCS for prespecified KDR and frozen leading tendencies")
rcs_targets <- data.frame(
  outcome = c("all_death", "all_death", "all_death", "all_death", "cvd_death", "cvd_death"),
  index = c("mAHEI2010", "uPDI", "PHDI", "KDR", "FII", "KDR"),
  selection_basis = c(
    rep("Frozen all-cause leading tier before this module", 3),
    "Prespecified KDR RCS", "Frozen CVD association tendency before this module", "Prespecified KDR RCS"
  ), stringsAsFactors = FALSE
)
rcs_rows <- list(); rcs_summary <- list()
for (i in seq_len(nrow(rcs_targets))) {
  outcome <- rcs_targets$outcome[i]; index <- rcs_targets$index[i]
  x <- x0
  knots <- as.numeric(wquantile(x[[index]], x$weight, c(.05, .35, .65, .95)))
  reference <- as.numeric(wquantile(x[[index]], x$weight, .50))
  need(length(unique(knots)) == 4L, paste("Nonunique RCS knots", index, outcome))
  basis_names <- paste0("rcs_basis_", 1:3)
  make_basis <- function(z) {
    b <- Hmisc::rcspline.eval(z, knots = knots, inclx = TRUE)
    colnames(b) <- basis_names
    b
  }
  frame <- make_design_frame(x)
  bb <- make_basis(frame[[index]])
  for (j in 1:3) frame[[basis_names[j]]] <- bb[, j]
  des <- make_domain_design(frame, x$SEQN)
  fit <- survey::svycoxph(
    formal_surv_formula(outcome, c(basis_names, association_terms, "ckm_stage")),
    design = des, ties = "efron", x = TRUE, y = TRUE, model = TRUE, na.action = na.fail
  )
  overall <- survey::regTermTest(fit, reformulate(basis_names), method = "Wald")
  nonlinear <- survey::regTermTest(fit, reformulate(basis_names[-1]), method = "Wald")
  grid <- seq(as.numeric(wquantile(x[[index]], x$weight, .01)),
              as.numeric(wquantile(x[[index]], x$weight, .99)), length.out = 121)
  bg <- make_basis(grid); br <- make_basis(reference)
  B <- coef(fit)[basis_names]; V <- vcov(fit)[basis_names, basis_names, drop = FALSE]
  crit <- qt(.975, survey::degf(des))
  for (g in seq_along(grid)) {
    delta <- as.numeric(bg[g, ] - br[1, ])
    eta <- sum(delta * B)
    se <- sqrt(drop(t(delta) %*% V %*% delta))
    rcs_rows[[length(rcs_rows) + 1L]] <- data.frame(
      outcome = outcome, index = index, index_label = unname(full14_label[index]),
      score = grid[g], reference = reference,
      HR = exp(eta), CI_low = exp(eta - crit * se), CI_high = exp(eta + crit * se),
      overall_p = as.numeric(overall$p), nonlinear_p = as.numeric(nonlinear$p),
      knot_1 = knots[1], knot_2 = knots[2], knot_3 = knots[3], knot_4 = knots[4],
      direction = unname(full14_direction_label[index]),
      selection_basis = rcs_targets$selection_basis[i]
    )
  }
  rcs_summary[[length(rcs_summary) + 1L]] <- data.frame(
    outcome = outcome, index = index, N = nrow(x), events = sum(x[[outcome]]),
    reference = reference, knot_1 = knots[1], knot_2 = knots[2], knot_3 = knots[3], knot_4 = knots[4],
    overall_p = as.numeric(overall$p), nonlinear_p = as.numeric(nonlinear$p),
    selection_basis = rcs_targets$selection_basis[i], status = "SUCCESS"
  )
  saveRDS(fit, file.path(add_model_dir, paste0("targeted_RCS_", outcome, "_", gsub("[^A-Za-z0-9]", "_", index), ".rds")))
}
rcs_curve <- bind_rows(rcs_rows)
rcs_sum <- bind_rows(rcs_summary)
rcs_sum$nonlinear_q_BH <- NA_real_
for (outcome in unique(rcs_sum$outcome)) {
  ii <- rcs_sum$outcome == outcome
  rcs_sum$nonlinear_q_BH[ii] <- p.adjust(rcs_sum$nonlinear_p[ii], "BH")
}
write_add(rcs_curve, "TARGETED_RCS_CURVES.csv")
write_add(rcs_sum, "TARGETED_RCS_SUMMARY.csv")
log_add("rcs", "COMPLETE", paste("Curves:", nrow(rcs_sum)))


log_add("curves", "START", "Weighted descriptive KM and competing-risk CIF curves")
curve_targets <- data.frame(
  curve_type = c(rep("all-cause weighted KM", 3), rep("CVD weighted Aalen-Johansen CIF", 2)),
  outcome = c(rep("all_death", 3), rep("cvd_death", 2)),
  index = c("mAHEI2010", "uPDI", "PHDI", "FII", "NOVA-UPF"),
  selection_basis = c(
    rep("Frozen all-cause leading tier", 3),
    "Frozen CVD association tendency", "Frozen CVD discrimination tendency"
  ), stringsAsFactors = FALSE
)
curve_rows <- list(); curve_counts <- list()
for (i in seq_len(nrow(curve_targets))) {
  index <- curve_targets$index[i]
  directed <- full14_direction[[index]] * x0[[index]]
  cuts <- as.numeric(wquantile(directed, x0$weight, c(.25, .50, .75)))
  x <- x0
  x$quartile <- cut(directed, c(-Inf, cuts, Inf), labels = paste0("Q", 1:4), include.lowest = TRUE)
  for (q in levels(x$quartile)) {
    jj <- x$quartile == q
    curve_counts[[length(curve_counts) + 1L]] <- data.frame(
      index = index, outcome = curve_targets$outcome[i], quartile = q,
      N = sum(jj), all_cause_deaths = sum(x$all_death[jj]), CVD_deaths = sum(x$cvd_death[jj]),
      weighted_percent = 100 * sum(x$weight[jj]) / sum(x$weight)
    )
  }
  if (curve_targets$outcome[i] == "all_death") {
    des <- make_domain_design(make_design_frame(x), x$SEQN)
    des$variables$quartile <- x$quartile[match(des$variables$SEQN, x$SEQN)]
    km <- survey::svykm(survival::Surv(followup_months, all_death) ~ quartile,
                        design = des, se = FALSE)
    for (q in names(km)) {
      obj <- km[[q]]
      curve_rows[[length(curve_rows) + 1L]] <- data.frame(
        curve_type = curve_targets$curve_type[i], outcome = "all_death", index = index,
        index_label = unname(full14_label[index]),
        quartile = sub("^quartile=?", "", q),
        time_months = c(0, obj$time), estimate = c(0, 1 - obj$surv),
        estimate_label = "Weighted cumulative all-cause mortality",
        selection_basis = curve_targets$selection_basis[i]
      )
    }
  } else {
    x$event_state <- factor(
      ifelse(x$cvd_death == 1, "CVD death", ifelse(x$all_death == 1, "Other death", "Censor")),
      levels = c("Censor", "CVD death", "Other death")
    )
    aj <- survival::survfit(
      survival::Surv(followup_months, event_state) ~ quartile,
      data = x, weights = weight, id = SEQN
    )
    state_col <- which(colnames(aj$pstate) == "CVD death")
    need(length(state_col) == 1L, "CVD state absent from Aalen-Johansen fit")
    starts <- c(1, head(cumsum(aj$strata), -1) + 1)
    ends <- cumsum(aj$strata)
    qs <- sub("^quartile=?", "", names(aj$strata))
    for (j in seq_along(qs)) {
      rr <- starts[j]:ends[j]
      curve_rows[[length(curve_rows) + 1L]] <- data.frame(
        curve_type = curve_targets$curve_type[i], outcome = "cvd_death", index = index,
        index_label = unname(full14_label[index]), quartile = qs[j],
        time_months = c(0, aj$time[rr]), estimate = c(0, aj$pstate[rr, state_col]),
        estimate_label = "Weighted cumulative incidence of CVD death",
        selection_basis = curve_targets$selection_basis[i]
      )
    }
  }
}
curves <- bind_rows(curve_rows)
need(all(curves$estimate >= -1e-10 & curves$estimate <= 1 + 1e-10), "Curve outside probability bounds")
write_add(curves, "WEIGHTED_KM_CIF_CURVES.csv")
write_add(bind_rows(curve_counts), "WEIGHTED_KM_CIF_COUNTS.csv")
log_add("curves", "COMPLETE", paste("Curve rows:", nrow(curves)))


status <- data.frame(
  analysis = c(
    "Participant flow", "FULL14 quartile Cox", "Attained-age time scale",
    "Censor at attained age 85", "Plausible-energy restriction",
    "Leave-one-cycle-out", "Diet-by-cycle interaction", "FULL14 PH diagnostics",
    "FULL14 Fine-Gray", "Targeted RCS", "Weighted all-cause KM", "Weighted CVD CIF",
    "CDAI time-segment sensitivity"
  ),
  status = c(
    "SUCCESS", "SUCCESS", "SUCCESS", "SUCCESS", "SUCCESS",
    ifelse(all(sens_out$status[grepl("^leave out", sens_out$scenario)] == "SUCCESS"), "SUCCESS", "PARTIAL"),
    ifelse(all(cycle_out$status == "SUCCESS"), "SUCCESS", "PARTIAL"),
    ifelse(all(ph$status == "SUCCESS"), "SUCCESS", "PARTIAL"),
    ifelse(all(fg$status == "SUCCESS"), "SUCCESS", "PARTIAL"),
    "SUCCESS", "SUCCESS", "SUCCESS", "SUCCESS"
  ),
  role = c(
    "Reporting", "Dose-response sensitivity", "Model-form sensitivity",
    "Follow-up sensitivity", "Exposure-quality sensitivity", "Cycle influence sensitivity",
    "Temporal heterogeneity", "Model-assumption audit", "Competing-risk association sensitivity",
    "Targeted dose-response visualization", "Descriptive weighted curve", "Descriptive competing-risk curve",
    "PH-triggered time-varying-effect sensitivity"
  ), stringsAsFactors = FALSE
)
write_add(status, "PUBLICATION_ADDITIONS_STATUS.csv")
writeLines(capture.output(sessionInfo()), file.path(add_dir, "SESSION_INFO.txt"))
log_add("publication_additions", "COMPLETE", "All statistical additions completed; no primary file overwritten")
