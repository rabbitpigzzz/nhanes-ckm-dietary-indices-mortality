source("analysis/full14_formal/00_common.R")
suppressPackageStartupMessages({library(survey); library(survival)})

out_dir <- "results/publication_additions"
model_dir <- file.path(out_dir, "models")
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
samples <- readRDS(file.path(formal_derived_dir, "FULL14_COMMON_SAMPLES.rds"))
design_frame0 <- readRDS(file.path(formal_derived_dir, "FULL_POSITIVE_WEIGHT_DESIGN_FRAME.rds"))
std <- read.csv(file.path(formal_dir, "FULL14_STANDARDIZATION.csv"), check.names = FALSE)
x0 <- samples$all_cause_association
cc <- std[std$sample == "all_cause_association" & std$index == "CDAI", ]
stopifnot(nrow(cc) == 1L)
frame <- design_frame0
frame$CDAI_z <- (frame$CDAI - cc$directed_mean) / cc$SD
frame$event_0_5y <- as.integer(frame$all_death == 1 & frame$followup_months <= 60)
frame$time_0_5y <- pmin(frame$followup_months, 60)
frame$eligible_after_5y <- !is.na(frame$followup_months) & frame$followup_months > 60
frame$entry_5y <- 60

fit_one <- function(period) {
  if (period == "0-5 years") {
    ids <- x0$SEQN
    response <- "survival::Surv(time_0_5y, event_0_5y)"
    events <- sum(x0$all_death == 1 & x0$followup_months <= 60)
  } else {
    ids <- x0$SEQN[x0$followup_months > 60]
    response <- "survival::Surv(entry_5y, followup_months, all_death)"
    events <- sum(x0$all_death == 1 & x0$followup_months > 60)
  }
  des <- make_domain_design(frame, ids)
  des$variables$cycle <- droplevels(des$variables$cycle)
  des$variables$ckm_stage <- droplevels(des$variables$ckm_stage)
  f <- survey::svycoxph(
    reformulate(c("CDAI_z", association_terms, "ckm_stage"), response = response),
    design = des, ties = "efron", x = TRUE, y = TRUE, model = TRUE, na.action = na.fail
  )
  b <- unname(coef(f)["CDAI_z"])
  se <- unname(sqrt(diag(vcov(f)))["CDAI_z"])
  df <- survey::degf(des); crit <- qt(.975, df)
  data.frame(
    outcome = "all_death", index = "CDAI", period = period,
    N_at_risk = length(ids), events = events, beta = b, SE = se,
    HR = exp(b), CI_low = exp(b - crit * se), CI_high = exp(b + crit * se),
    p = 2 * pt(abs(b / se), df = df, lower.tail = FALSE), design_df = df,
    estimand = "Survey-weighted Model B HR per primary-sample 1 SD CDAI within fixed follow-up segment",
    selection_basis = "Triggered by FDR-significant score-specific PH diagnostic; 5-year split fixed to the study prediction horizon",
    status = "SUCCESS"
  )
}
res <- rbind(fit_one("0-5 years"), fit_one(">5 years"))
write.csv(res, file.path(out_dir, "CDAI_TIME_SEGMENT_SENSITIVITY.csv"), row.names = FALSE)
saveRDS(res, file.path(model_dir, "CDAI_TIME_SEGMENT_SENSITIVITY.rds"), version = 3)
cat("CDAI time-segment sensitivity complete\n")
print(res)
