args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1]] else stop("Output directory required")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

project <- normalizePath(getwd(), mustWork = TRUE)
samples <- readRDS(file.path(project, "data/derived/full14_formal/FULL14_COMMON_SAMPLES.rds"))
x <- samples$all_cause_association
stopifnot(nrow(x) == 13691L, !anyDuplicated(x$SEQN), all(x$weight > 0))

fmt_num <- function(z, digits = 1) formatC(z, format = "f", digits = digits, big.mark = ",")
fmt_n <- function(z) formatC(as.integer(z), format = "d", big.mark = ",")
wmean <- function(z, w) sum(z * w) / sum(w)
wsd <- function(z, w) sqrt(sum(w * (z - wmean(z, w))^2) / sum(w))
wquant <- function(z, w, p = c(.25, .5, .75)) {
  o <- order(z); z <- z[o]; w <- w[o]
  vapply(p, function(q) z[which(cumsum(w) / sum(w) >= q)[1]], numeric(1))
}

rows <- list()
add <- function(characteristic, available_n = "", unweighted = "", weighted = "") {
  rows[[length(rows) + 1L]] <<- data.frame(
    Characteristic = characteristic, `Available n` = available_n,
    `Unweighted value` = unweighted, `Survey-weighted value` = weighted,
    check.names = FALSE, stringsAsFactors = FALSE
  )
}
add_cont <- function(label, v, type = c("mean", "median"), digits = 1, scale = 1) {
  type <- match.arg(type); z <- x[[v]] / scale; ok <- is.finite(z); w <- x$weight[ok]; z <- z[ok]
  if (type == "mean") {
    u <- sprintf("%s (%s)", fmt_num(mean(z), digits), fmt_num(sd(z), digits))
    s <- sprintf("%s (%s)", fmt_num(wmean(z, w), digits), fmt_num(wsd(z, w), digits))
  } else {
    uq <- quantile(z, c(.25, .5, .75), na.rm = TRUE, type = 7)
    wq <- wquant(z, w)
    u <- sprintf("%s [%s, %s]", fmt_num(uq[2], digits), fmt_num(uq[1], digits), fmt_num(uq[3], digits))
    s <- sprintf("%s [%s, %s]", fmt_num(wq[2], digits), fmt_num(wq[1], digits), fmt_num(wq[3], digits))
  }
  add(label, fmt_n(sum(ok)), u, s)
}
add_cat <- function(label, v, value) {
  z <- x[[v]]; ok <- !is.na(z); hit <- ok & as.character(z) == as.character(value)
  n <- sum(hit); den <- sum(ok); p <- 100 * n / den
  wp <- 100 * sum(x$weight[hit]) / sum(x$weight[ok])
  add(label, fmt_n(den), sprintf("%s/%s (%.1f%%)", fmt_n(n), fmt_n(den), p), sprintf("%.1f%%", wp))
}

add("Participants", fmt_n(nrow(x)), fmt_n(nrow(x)), "100.0%")
add_cont("Follow-up time, years, median [IQR]", "followup_months", "median", 1, 12)
add_cat("All-cause deaths, n/N (%)", "all_death", 1)
add_cat("CVD deaths, n/N (%)", "cvd_death", 1)
add_cont("Age, years, mean (SD)", "age", "mean", 1)
add_cat("Female, n/N (%)", "sex", "Female")
for (p in list(c("Mexican American, n/N (%)", "1"), c("Other Hispanic, n/N (%)", "2"),
               c("Non-Hispanic White, n/N (%)", "3"), c("Non-Hispanic Black, n/N (%)", "4"),
               c("Other race or multiracial, n/N (%)", "5"))) add_cat(p[1], "race", p[2])
for (p in list(c("Education below grade 9, n/N (%)", "1"), c("Education grade 9–11, n/N (%)", "2"),
               c("High school or GED, n/N (%)", "3"), c("Some college or associate degree, n/N (%)", "4"),
               c("College graduate or above, n/N (%)", "5"))) add_cat(p[1], "education", p[2])
add_cont("Poverty-income ratio, mean (SD)", "pir", "mean", 2)
add_cat("Current smoking, n/N (%)", "smoking", "Current")
add_cat("Current moderate alcohol intake, n/N (%)", "alcohol", "Current_moderate")
add_cat("Any leisure MVPA, n/N (%)", "physical_activity", "Any_leisure_MVPA")
add_cont("Total energy intake, kcal/day, mean (SD)", "energy", "mean", 0)
for (v in 0:4) add_cat(sprintf("CKM stage %d, n/N (%%)", v), "ckm_stage", as.character(v))
add_cont("Body mass index, kg/m², mean (SD)", "bmi", "mean", 1)
add_cont("Waist circumference, cm, mean (SD)", "waist", "mean", 1)
add_cont("Systolic blood pressure, mmHg, mean (SD)", "sbp", "mean", 1)
add_cont("HbA1c, %, mean (SD)", "hba1c", "mean", 2)
add_cat("Diabetes, n/N (%)", "diabetes", "TRUE")
add_cont("Non-HDL-C, mg/dL, mean (SD)", "non_hdl", "mean", 1)
add_cont("eGFR, mL/min/1.73 m², mean (SD)", "egfr", "mean", 1)
add_cont("UACR, mg/g, median [IQR]", "uacr", "median", 1)
add_cat("Antihypertensive medication, n/N (%)", "antihypertensive", "TRUE")
add_cat("Lipid-lowering medication, n/N (%)", "lipid_lowering", "TRUE")
add_cat("Glucose-lowering medication, n/N (%)", "glucose_lowering", "TRUE")

baseline <- do.call(rbind, rows)
write.csv(baseline, file.path(out_dir, "table1_baseline.csv"), row.names = FALSE, na = "")

# Compact comparison tables used in Supplementary Table 4.
primary_a <- read.csv(file.path(project, "results/full14_formal/FULL14_ASSOCIATION_POINT_ESTIMATES.csv"), check.names = FALSE)
primary_p <- read.csv(file.path(project, "results/full14_formal/FULL14_PREDICTION_POINT_ESTIMATES.csv"), check.names = FALSE)
nova <- readRDS(file.path(project, "data/derived/final_sensitivity_lock/FINAL_SENS_NOVA.rds"))
fii <- readRDS(file.path(project, "data/derived/final_sensitivity_lock/FINAL_SENS_FII.rds"))
lmf <- read.csv(file.path(project, "results/final_sensitivity_lock/FINAL_SENS_LMF.csv"), check.names = FALSE)

nova_rows <- do.call(rbind, lapply(c("all_death", "cvd_death"), function(o) {
  pa <- primary_a[primary_a$outcome_variable == o & primary_a$model == "B" & primary_a$index == "NOVA-UPF", ]
  sa <- nova$association[nova$association$outcome == o & nova$association$index == "NOVA-UPF", ]
  pp <- primary_p[primary_p$outcome == o & primary_p$model == "NOVA-UPF", ]
  sp <- nova$prediction[nova$prediction$outcome == o & nova$prediction$model == "NOVA-UPF", ]
  data.frame(Outcome = o, `Primary N` = pa$N, `Sensitivity N` = sa$N,
             `Primary HR` = pa$HR, `Sensitivity HR` = sa$HR,
             `Primary delta C` = pp$delta_C_index, `Sensitivity delta C` = sp$delta_C_index,
             `Primary delta AUC` = pp$delta_AUC5, `Sensitivity delta AUC` = sp$delta_AUC5,
             `Sensitivity C rank` = sp$delta_C_rank, check.names = FALSE)
}))
write.csv(nova_rows, file.path(out_dir, "tableS4_nova.csv"), row.names = FALSE, na = "")

fii_rows <- do.call(rbind, lapply(c("all_death", "cvd_death"), function(o) {
  a <- fii$association[fii$association$outcome == o, ]
  p <- fii$prediction[fii$prediction$outcome == o, ]
  data.frame(Outcome = o, `Primary N` = a$source_primary_N,
             `Reconstructed N` = a$N, `Missing reconstructed` = a$reconstruction_missing_excluded_N,
             `Primary HR` = a$primary_HR, `Reconstructed HR` = a$HR,
             `Primary delta C` = p$primary_delta_C_index, `Reconstructed delta C` = p$delta_C_index,
             `Primary delta AUC` = p$primary_delta_AUC5, `Reconstructed delta AUC` = p$delta_AUC5,
             check.names = FALSE)
}))
write.csv(fii_rows, file.path(out_dir, "tableS4_fii.csv"), row.names = FALSE, na = "")

lmf_summary <- aggregate(cbind(beta_difference, delta_C_difference, delta_AUC_difference) ~ analysis_type + outcome,
                         data = transform(lmf,
                                          beta_difference = abs(beta_difference),
                                          delta_C_difference = abs(delta_C_difference),
                                          delta_AUC_difference = abs(delta_AUC_difference)),
                         FUN = function(z) if (all(is.na(z))) NA_real_ else max(z, na.rm = TRUE), na.action = na.pass)
names(lmf_summary) <- c("Analysis", "Outcome", "Max abs beta difference", "Max abs delta C difference", "Max abs delta AUC difference")
write.csv(lmf_summary, file.path(out_dir, "tableS4_lmf.csv"), row.names = FALSE, na = "")

cat("Prepared delivery table sources in", out_dir, "\n")
