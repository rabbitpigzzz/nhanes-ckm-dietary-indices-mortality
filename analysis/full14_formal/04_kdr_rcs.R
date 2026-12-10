source("analysis/full14_formal/00_common.R")

samples <- readRDS(file.path(formal_derived_dir, "FULL14_COMMON_SAMPLES.rds"))
frame0 <- readRDS(file.path(formal_derived_dir, "FULL_POSITIVE_WEIGHT_DESIGN_FRAME.rds"))

rcs_rows <- list()
for (outcome in c("all_death", "cvd_death")) {
  nm <- paste0(ifelse(outcome == "all_death", "all_cause", "cvd"), "_association")
  x <- samples[[nm]]
  knots <- as.numeric(wquantile(x$KDR, x$weight, c(.05, .35, .65, .95)))
  reference <- as.numeric(wquantile(x$KDR, x$weight, .50))
  need(length(unique(knots)) == 4L, "KDR RCS knots are not unique")
  basis_name <- paste0("KDR_rcs", 1:3)
  make_basis <- function(z) {
    b <- Hmisc::rcspline.eval(z, knots = knots, inclx = TRUE)
    colnames(b) <- basis_name
    b
  }
  all_basis <- make_basis(frame0$KDR)
  for (j in seq_len(ncol(all_basis))) frame0[[basis_name[j]]] <- all_basis[, j]
  des <- make_domain_design(frame0, x$SEQN)
  covs <- c(association_terms, "ckm_stage")
  fit <- survey::svycoxph(formal_surv_formula(outcome, c(basis_name, covs)),
                          design = des, ties = "efron", x = TRUE, y = TRUE,
                          model = TRUE, na.action = na.fail)
  linear_fit <- survey::svycoxph(formal_surv_formula(outcome, c("KDR", covs)),
                                 design = des, ties = "efron", x = TRUE, y = TRUE,
                                 model = TRUE, na.action = na.fail)
  overall <- survey::regTermTest(fit, reformulate(basis_name), method = "Wald")
  nonlinear <- survey::regTermTest(fit, reformulate(basis_name[-1]), method = "Wald")
  bl <- unname(coef(linear_fit)["KDR"]); sl <- unname(sqrt(diag(vcov(linear_fit)))["KDR"])
  df <- survey::degf(des); crit <- qt(.975, df)
  summary_row <- data.frame(
    row_type = "SUMMARY", outcome = outcome, model = "B", N = nrow(x), events = sum(x[[outcome]]),
    KDR = reference, reference_value = reference,
    knot_1 = knots[1], knot_2 = knots[2], knot_3 = knots[3], knot_4 = knots[4],
    knot_percentiles = "weighted 5th, 35th, 65th, 95th",
    HR = 1, CI_low = 1, CI_high = 1,
    overall_p = as.numeric(overall$p), linear_component_beta = bl,
    linear_component_SE = sl, linear_component_p = 2 * pt(abs(bl / sl), df, lower.tail = FALSE),
    nonlinear_p = as.numeric(nonlinear$p), design_df = df,
    direction = "+1 raw KDR = more ketogenic", status = "SUCCESS"
  )
  grid <- seq(as.numeric(wquantile(x$KDR, x$weight, .01)),
              as.numeric(wquantile(x$KDR, x$weight, .99)), length.out = 101)
  bg <- make_basis(grid); br <- make_basis(reference)
  B <- coef(fit)[basis_name]; V <- vcov(fit)[basis_name, basis_name, drop = FALSE]
  curve <- bind_rows(lapply(seq_along(grid), function(i) {
    delta <- as.numeric(bg[i, ] - br[1, ])
    eta <- sum(delta * B); se <- sqrt(drop(t(delta) %*% V %*% delta))
    data.frame(
      row_type = "CURVE", outcome = outcome, model = "B", N = nrow(x), events = sum(x[[outcome]]),
      KDR = grid[i], reference_value = reference,
      knot_1 = knots[1], knot_2 = knots[2], knot_3 = knots[3], knot_4 = knots[4],
      knot_percentiles = "weighted 5th, 35th, 65th, 95th",
      HR = exp(eta), CI_low = exp(eta - crit * se), CI_high = exp(eta + crit * se),
      overall_p = as.numeric(overall$p), linear_component_beta = bl,
      linear_component_SE = sl, linear_component_p = 2 * pt(abs(bl / sl), df, lower.tail = FALSE),
      nonlinear_p = as.numeric(nonlinear$p), design_df = df,
      direction = "+1 raw KDR = more ketogenic", status = "SUCCESS"
    )
  }))
  rcs_rows[[outcome]] <- bind_rows(summary_row, curve)
  saveRDS(fit, file.path(formal_model_dir, paste0("KDR_RCS_", outcome, "_ModelB.rds")), version = 3)
}

rcs <- bind_rows(rcs_rows)
f14_write(rcs, "FULL14_KDR_RCS.csv")
cat("KDR RCS complete\n")
print(rcs[rcs$row_type == "SUMMARY", c("outcome", "N", "events", "reference_value", "knot_1", "knot_2", "knot_3", "knot_4", "overall_p", "linear_component_p", "nonlinear_p")])
