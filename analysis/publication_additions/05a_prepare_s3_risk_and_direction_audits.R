#!/usr/bin/env Rscript

# Prepare outcome-blind metadata used by Supplementary Figure S3.
# This script does not fit survival, Cox, prediction, RCS, or bootstrap models.

source("analysis/full14_formal/00_common.R")

out_dir <- "results/publication_additions"
samples <- readRDS(file.path(formal_derived_dir, "FULL14_COMMON_SAMPLES.rds"))
x <- samples$all_cause_association
stopifnot(identical(x$SEQN, samples$cvd_association$SEQN))
stopifnot(nrow(x) == 13691L, all(x$followup_months > 0))

targets <- data.frame(
  outcome = c("all_death", "all_death", "all_death", "cvd_death", "cvd_death"),
  index = c("mAHEI2010", "uPDI", "PHDI", "FII", "NOVA-UPF"),
  index_label = c("modified AHEI-2010", "uPDI", "PHDI", "FII", "NOVA-UPF"),
  stringsAsFactors = FALSE
)

raw_direction <- c(
  mAHEI2010 = "Higher raw score is healthier",
  uPDI = "Higher raw score is less healthy",
  PHDI = "Higher raw score is healthier",
  FII = "Higher raw score is more inflammatory",
  `NOVA-UPF` = "Higher raw score is greater ultra-processed-food energy share"
)
quartile_colors <- c(Q1 = "#B7C6D0", Q2 = "#6FA0BD", Q3 = "#337DA8", Q4 = "#0B4F78")

direction_rows <- list()
risk_rows <- list()
for (i in seq_len(nrow(targets))) {
  outcome <- targets$outcome[i]
  index <- targets$index[i]
  multiplier <- unname(full14_direction[index])
  raw <- x[[index]]
  directed <- multiplier * raw
  cuts <- as.numeric(wquantile(directed, x$weight, c(.25, .50, .75)))
  quartile <- cut(directed, c(-Inf, cuts, Inf), labels = paste0("Q", 1:4),
                  include.lowest = TRUE)
  stopifnot(!anyNA(quartile))

  for (q in levels(quartile)) {
    keep <- quartile == q
    direction_rows[[length(direction_rows) + 1L]] <- data.frame(
      outcome = outcome,
      index = index,
      index_label = targets$index_label[i],
      raw_score_definition = raw_direction[[index]],
      direction_multiplier = multiplier,
      direction_conversion = if (multiplier == 1) "directed score = raw score" else "directed score = -1 x raw score",
      quartile_basis = "Prespecified direction-oriented quartiles",
      quartile = q,
      legend_label = q,
      curve_color_hex = unname(quartile_colors[q]),
      N = sum(keep),
      raw_score_min = min(raw[keep]),
      raw_score_max = max(raw[keep]),
      directed_score_min = min(directed[keep]),
      directed_score_max = max(directed[keep]),
      directed_cut_25 = cuts[1],
      directed_cut_50 = cuts[2],
      directed_cut_75 = cuts[3],
      stringsAsFactors = FALSE
    )
    for (year in c(0, 5, 10, 15)) {
      at_risk <- keep & x$followup_months >= 12 * year
      risk_rows[[length(risk_rows) + 1L]] <- data.frame(
        outcome = outcome,
        index = index,
        index_label = targets$index_label[i],
        quartile = q,
        time_years = year,
        number_at_risk = sum(at_risk),
        definition = "Unweighted participants with observed follow-up >= landmark time",
        stringsAsFactors = FALSE
      )
    }
  }
}

direction_audit <- do.call(rbind, direction_rows)
risk <- do.call(rbind, risk_rows)

# Exact parity with the quartile counts used to generate the frozen curves.
frozen_counts <- read.csv(file.path(out_dir, "WEIGHTED_KM_CIF_COUNTS.csv"), check.names = FALSE)
check <- merge(
  direction_audit[, c("outcome", "index", "quartile", "N")],
  frozen_counts[, c("outcome", "index", "quartile", "N")],
  by = c("outcome", "index", "quartile"), suffixes = c("_audit", "_frozen"), all = TRUE
)
stopifnot(nrow(check) == 20L, all(check$N_audit == check$N_frozen))

risk0 <- risk[risk$time_years == 0, c("outcome", "index", "quartile", "number_at_risk")]
check0 <- merge(risk0, frozen_counts[, c("outcome", "index", "quartile", "N")],
                by = c("outcome", "index", "quartile"), all = TRUE)
stopifnot(all(check0$number_at_risk == check0$N))
for (key in unique(interaction(risk$outcome, risk$index, risk$quartile, drop = TRUE))) {
  z <- risk[interaction(risk$outcome, risk$index, risk$quartile, drop = TRUE) == key, ]
  stopifnot(all(diff(z$number_at_risk[order(z$time_years)]) <= 0))
}

write.csv(direction_audit, file.path(out_dir, "S3_QUARTILE_DIRECTION_AUDIT.csv"), row.names = FALSE, na = "")
write.csv(risk, file.path(out_dir, "S3_NUMBER_AT_RISK.csv"), row.names = FALSE, na = "")

cat("S3 metadata prepared; models fitted = NO\n")
cat("direction rows:", nrow(direction_audit), "\n")
cat("risk rows:", nrow(risk), "\n")
