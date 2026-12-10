source("analysis/full14_formal/00_common.R")

d <- load_formal_data()
design_frame <- make_design_frame(d)

# Machine-readable input freeze.
input_paths <- c(
  "data/derived/FULL14_FINAL_SCORE_DATA_OUTCOME_BLIND.csv",
  "data/derived/FULL14_FINAL_SCORE_DATA_OUTCOME_BLIND.rds",
  "metadata/external_data_authentication/FULL14_FINAL_INDEX_REGISTRY.csv",
  "metadata/external_data_authentication/FULL14_FINAL_METHOD_AND_SOFTWARE_FREEZE.csv",
  "results/final_method_freeze/official_prevent_rescued_eligible.rds",
  "metadata/final_method_freeze/METHOD_FREEZE.yaml",
  "reports/final_method_freeze/PROTOCOL_AMENDMENT_01.md",
  "results/full14_resource_rescue/PHDI_IMPLEMENTATION_CORRECTION_AUDIT.csv"
)
input_hashes <- data.frame(path = input_paths,
                           SHA256 = vapply(input_paths, sha256_file, character(1)),
                           bytes = file.info(input_paths)$size)
f14_write(input_hashes, "FINAL_FULL14_INPUT_HASHES.csv")

registry <- read.csv("metadata/external_data_authentication/FULL14_FINAL_INDEX_REGISTRY.csv",
                     check.names = FALSE)
registry$analysis_variable <- names(full14_label)[match(registry$index_name, full14_label)]
registry$analysis_direction_multiplier <- full14_direction[registry$analysis_variable]
registry$analysis_direction <- full14_direction_label[registry$analysis_variable]
# Correct a legacy metadata label without changing the frozen uPDI values or
# scoring algorithm: higher raw uPDI denotes a less-healthful plant pattern.
registry$direction[registry$index_name == "uPDI"] <-
  "higher=less healthy plant-based pattern; analysis health-direction multiplier=-1"
registry$formal_point_estimate_role <- "PRIMARY"
registry$formal_point_estimate_role[registry$index_name == "FII"] <- "PRIMARY_EXTERNAL_AUTHOR_TEAM"
registry$formal_point_estimate_role[registry$index_name == "NOVA-UPF"] <- "PRIMARY_NCI_USP_CONSERVATIVE_NA"
stopifnot(nrow(registry) == 14L, !anyNA(registry$analysis_direction_multiplier))
f14_write(registry, "FINAL_FULL14_INDEX_REGISTRY.csv")

score_missing <- bind_rows(lapply(c("OVERALL", levels(d$cycle)), function(cy) {
  z <- if (cy == "OVERALL") d else d[as.character(d$cycle) == cy, ]
  bind_rows(lapply(full14, function(v) data.frame(
    cycle = cy, index = v, label = unname(full14_label[v]), eligible_N = nrow(z),
    available_N = sum(is.finite(z[[v]])), missing_N = sum(!is.finite(z[[v]])),
    missing_fraction = mean(!is.finite(z[[v]]))
  )))
}))
f14_write(score_missing, "FULL14_SCORE_MISSINGNESS.csv")

base_ok <- is.finite(d$weight) & d$weight > 0 & !is.na(d$SDMVSTRA) & !is.na(d$SDMVPSU) &
  d$eligible == 1L & d$DR1DRSTZ == 1L & d$age >= 30 & d$age <= 79 & d$followup_months > 0
ckm_ok <- !is.na(d$ckm_stage)
scores_ok <- complete.cases(d[, full14])

sample_specs <- list(
  all_cause_association = list(outcome = "all_death", covs = c(association_terms, "ckm_stage"), kind = "association"),
  cvd_association = list(outcome = "cvd_death", covs = c(association_terms, "ckm_stage", "all_death"), kind = "association"),
  all_cause_prediction = list(outcome = "all_death", covs = prediction_terms, kind = "prediction"),
  cvd_prediction = list(outcome = "cvd_death", covs = c(prediction_terms, "all_death"), kind = "prediction")
)

samples <- list(); flows <- list(); audits <- list(); constants <- list()
for (nm in names(sample_specs)) {
  sp <- sample_specs[[nm]]
  keep <- rep(TRUE, nrow(d))
  rows <- list()
  add <- function(step, ok) {
    keep <<- keep & !is.na(ok) & ok
    ss <- support_stats(d[keep, ])
    rows[[length(rows) + 1L]] <<- data.frame(
      analysis = nm, step = step, N = sum(keep), excluded_from_previous = NA_integer_,
      all_cause_deaths = sum(d$all_death[keep]), CVD_deaths = sum(d$cvd_death[keep]),
      strata = ss[["strata"]], PSU = ss[["PSU"]], design_df_support = ss[["df"]]
    )
  }
  add("eligible dietary + mortality cohort", base_ok)
  add("official CKM available", ckm_ok)
  add("all 14 formal scores available", scores_ok)
  cov_ok <- complete.cases(d[, unique(sp$covs), drop = FALSE])
  add(paste(sp$kind, "covariates available"), cov_ok)
  add(paste(sp$outcome, "available"), !is.na(d[[sp$outcome]]))
  nseq <- vapply(rows, function(x) x$N, integer(1))
  excl <- c(nrow(d) - nseq[1], head(nseq, -1) - tail(nseq, -1))
  for (j in seq_along(rows)) rows[[j]]$excluded_from_previous <- excl[j]
  x <- factorize_formal(d[keep, ])
  stopifnot(nrow(x) > 0L, all(complete.cases(x[, full14])), !anyDuplicated(x$SEQN))
  ss <- support_stats(x)
  des0 <- make_domain_design(design_frame, x$SEQN)
  stopifnot(survey::degf(des0) == 79L)
  samples[[nm]] <- x
  flows[[nm]] <- bind_rows(rows)
  constants[[nm]] <- standardization_table(x, nm)
  audits[[nm]] <- data.frame(
    analysis = nm, outcome = sp$outcome, kind = sp$kind, N = nrow(x),
    all_cause_deaths = sum(x$all_death), CVD_deaths = sum(x$cvd_death),
    strata = ss[["strata"]], PSU = ss[["PSU"]], design_df_support = ss[["df"]],
    survey_design_df = survey::degf(des0), sorted_ID_SHA256 = {
      p <- file.path(formal_meta_dir, paste0(nm, "_SEQN.txt"));
      writeLines(as.character(sort(x$SEQN)), p); sha256_file(p)
    }, status = "PASS"
  )
}

flow <- bind_rows(flows)
audit <- bind_rows(audits)
std <- bind_rows(constants)
f14_write(flow, "FULL14_SAMPLE_FLOW.csv")
f14_write(audit, "FULL14_COMMON_SAMPLE_AUDIT.csv")
f14_write(std, "FULL14_STANDARDIZATION.csv")
saveRDS(samples, file.path(formal_derived_dir, "FULL14_COMMON_SAMPLES.rds"), version = 3)
saveRDS(design_frame, file.path(formal_derived_dir, "FULL_POSITIVE_WEIGHT_DESIGN_FRAME.rds"), version = 3)

# Freeze report: contains no outcome estimates.
freeze_lines <- c(
  "# Final FULL14 score freeze", "",
  "The formal score matrix is `data/derived/FULL14_FINAL_SCORE_DATA_OUTCOME_BLIND.rds`.", "",
  sprintf("- Matrix rows: %d", nrow(d)),
  sprintf("- Complete 14-score rows before clinical/covariate exclusions: %d", sum(scores_ok)),
  "- FII primary: external author/team participant-level 39-component FII/FISI1.",
  "- Independent reconstructed FII: validation only; not used here.",
  "- NOVA primary: `100 * ultra_processed.kcal / official DR1TKCAL`; category NA remains missing.",
  "- NOVA NA-to-zero version: sensitivity only; not used here.",
  "- PHDI: corrected numeric sex coding version from the frozen matrix.",
  "- uPDI, DII, NOVA-UPF and FII use multiplier -1 for health-direction association/prediction standardization.",
  "- KDR uses multiplier +1 and retains the original more-ketogenic direction.",
  sprintf("- Random seed: %d", formal_seed), "",
  "Exact file hashes are in `results/full14_formal/FINAL_FULL14_INPUT_HASHES.csv`; the analysis registry is `results/full14_formal/FINAL_FULL14_INDEX_REGISTRY.csv`."
)
writeLines(freeze_lines, "FINAL_FULL14_SCORE_FREEZE.md")

cat("FULL14 input freeze and common samples complete\n")
print(audit)
