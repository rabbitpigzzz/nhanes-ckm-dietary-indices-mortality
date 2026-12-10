#!/usr/bin/env Rscript

# Outcome-blind descriptive support audit for the frozen targeted RCS curves.
# This script reads the already frozen common sample and does not fit a model.

source("R/core.R")

root <- "."
sample_path <- file.path(root, "data/derived/full14_formal/FULL14_COMMON_SAMPLES.rds")
curve_path <- file.path(root, "results/publication_additions/TARGETED_RCS_CURVES.csv")
out_path <- file.path(root, "results/publication_additions/RCS_EXPOSURE_SUPPORT_AUDIT.csv")

stopifnot(file.exists(sample_path), file.exists(curve_path))
samples <- readRDS(sample_path)
x <- samples$all_cause_association
curves <- read.csv(curve_path, check.names = FALSE, stringsAsFactors = FALSE)

targets <- unique(curves[c("outcome", "index", "index_label")])
targets <- targets[match(
  paste(c("all_death", "all_death", "all_death", "all_death", "cvd_death", "cvd_death"),
        c("mAHEI2010", "uPDI", "PHDI", "KDR", "FII", "KDR")),
  paste(targets$outcome, targets$index)
), , drop = FALSE]
stopifnot(nrow(targets) == 6L, !anyNA(targets$outcome))

probs <- c(.01, .05, .25, .50, .75, .95, .99)
rows <- vector("list", nrow(targets))
for (i in seq_len(nrow(targets))) {
  outcome <- targets$outcome[i]
  index <- targets$index[i]
  stopifnot(index %in% names(x), outcome %in% names(x))
  score <- x[[index]]
  stopifnot(all(is.finite(score)), all(is.finite(x$weight) & x$weight > 0))
  q <- wquantile(score, x$weight, probs)
  names(q) <- paste0("P", probs * 100)
  lower_1 <- score <= q["P1"]
  lower_5 <- score <= q["P5"]
  upper_95 <- score >= q["P95"]
  upper_99 <- score >= q["P99"]
  z <- curves[curves$outcome == outcome & curves$index == index, , drop = FALSE]
  stopifnot(nrow(z) == 121L)
  stopifnot(abs(min(z$score) - q["P1"]) < 1e-10)
  stopifnot(abs(max(z$score) - q["P99"]) < 1e-10)
  rows[[i]] <- data.frame(
    panel_group = ifelse(outcome == "all_death", "Supplementary Figure S1", "Supplementary Figure S2"),
    outcome = outcome,
    index = index,
    index_label = targets$index_label[i],
    N = nrow(x),
    events = sum(x[[outcome]]),
    P1 = unname(q["P1"]),
    P5 = unname(q["P5"]),
    P25 = unname(q["P25"]),
    median = unname(q["P50"]),
    P75 = unname(q["P75"]),
    P95 = unname(q["P95"]),
    P99 = unname(q["P99"]),
    N_at_or_below_P1 = sum(lower_1),
    events_at_or_below_P1 = sum(x[[outcome]][lower_1]),
    N_at_or_below_P5 = sum(lower_5),
    events_at_or_below_P5 = sum(x[[outcome]][lower_5]),
    N_at_or_above_P95 = sum(upper_95),
    events_at_or_above_P95 = sum(x[[outcome]][upper_95]),
    N_at_or_above_P99 = sum(upper_99),
    events_at_or_above_P99 = sum(x[[outcome]][upper_99]),
    plotting_min = min(z$score),
    plotting_max = max(z$score),
    quantile_method = "WTDRD1/5 weighted empirical quantile",
    source_sample = "data/derived/full14_formal/FULL14_COMMON_SAMPLES.rds: all_cause_association",
    validation_status = "PASS",
    stringsAsFactors = FALSE
  )
}

out <- do.call(rbind, rows)
write.csv(out, out_path, row.names = FALSE, na = "")
message(sprintf("Wrote %s (%d rows)", out_path, nrow(out)))
