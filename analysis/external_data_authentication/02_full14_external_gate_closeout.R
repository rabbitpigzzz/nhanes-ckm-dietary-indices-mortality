options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
})

out_dir <- "results/external_data_authentication"
meta_dir <- "metadata/external_data_authentication"
derived_dir <- "data/derived"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(meta_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)

fii_path <- "data/raw/external_authentication/FII(1).csv"
nova_path <- "data/raw/external_authentication/nova.csv"
base_scores_path <- "data/derived/full14_scores_gate.rds"
registry_path <- "results/full14/FULL14_INDEX_REGISTRY.csv"
component_spec_path <- "metadata/full14_resource_rescue/FII_39_COMPONENT_SPEC.csv"
closeout_seed <- 20260903L
set.seed(closeout_seed)

sha256 <- function(path) {
  out <- system2("shasum", c("-a", "256", shQuote(path)), stdout = TRUE)
  stopifnot(length(out) == 1L)
  unname(strsplit(out, "\\s+")[[1]][1])
}

safe_quantile <- function(x, p) {
  if (!any(is.finite(x))) return(NA_real_)
  unname(quantile(x[is.finite(x)], p, names = FALSE))
}

icc_a1 <- function(a, b) {
  ok <- is.finite(a) & is.finite(b)
  a <- a[ok]; b <- b[ok]
  n <- length(a); k <- 2L; x <- cbind(a, b)
  if (n < 3L) return(NA_real_)
  gm <- mean(x); rm <- rowMeans(x); cm <- colMeans(x)
  msr <- k * sum((rm - gm)^2) / (n - 1L)
  msc <- n * sum((cm - gm)^2) / (k - 1L)
  mse <- (sum((x - rm)^2) - n * sum((cm - gm)^2)) / ((n - 1L) * (k - 1L))
  (msr - mse) / (msr + (k - 1L) * mse + k * (msc - mse) / n)
}

# Obtain the eligible ID list from the previously created outcome-blind score gate.
# Cycle and total day-1 energy are re-read from official CDC DR1TOT files.
scores <- readRDS(base_scores_path)
stopifnot(!any(grepl("death|mort|follow|outcome|ucod", names(scores), ignore.case = TRUE)))
stopifnot(nrow(scores) == 19427L, n_distinct(scores$SEQN) == nrow(scores))
eligible_ids <- scores$SEQN
cycle_files <- data.frame(
  cycle = c("2005-2006", "2007-2008", "2009-2010", "2011-2012", "2013-2014"),
  year = c(2005, 2007, 2009, 2011, 2013),
  suffix = c("D", "E", "F", "G", "H")
)
target <- bind_rows(lapply(seq_len(nrow(cycle_files)), function(i) {
  cc <- cycle_files[i, ]
  read_xpt(sprintf("data/raw/%s/DR1TOT_%s.xpt", cc$year, cc$suffix)) %>%
    filter(SEQN %in% eligible_ids) %>%
    transmute(SEQN = as.numeric(SEQN), cycle = cc$cycle, DR1TKCAL = as.numeric(DR1TKCAL))
}))
stopifnot(nrow(target) == 19427L, n_distinct(target$SEQN) == nrow(target))
stopifnot(all(is.finite(target$DR1TKCAL)), all(target$DR1TKCAL > 0))

fii_component_spec <- read.csv(component_spec_path, check.names = FALSE)
stopifnot(nrow(fii_component_spec) == 39L)
stopifnot(all(c("component", "unit", "TIS", "NRV") %in% names(fii_component_spec)))
stopifnot(!anyNA(fii_component_spec[, c("component", "unit", "TIS", "NRV")]))
stopifnot(n_distinct(fii_component_spec$component) == 39L)
stopifnot(all(is.finite(fii_component_spec$TIS)), all(is.finite(fii_component_spec$NRV)))
stopifnot(all(fii_component_spec$NRV > 0))

# ---------------- FII: author/team supplied formal implementation ----------------
fii_raw <- read.csv(fii_path, check.names = FALSE)
stopifnot(all(c("Year", "seqn", "fii") %in% names(fii_raw)))
fii <- fii_raw %>%
  transmute(Year = as.character(Year), SEQN = as.numeric(seqn), FII = as.numeric(fii))
stopifnot(n_distinct(fii$SEQN) == nrow(fii), !anyNA(fii$SEQN), !anyNA(fii$FII))

fii_formal <- target %>%
  select(SEQN, cycle) %>%
  left_join(fii, by = "SEQN") %>%
  mutate(
    cycle_agreement = is.na(Year) | Year == cycle,
    implementation_role = "PRIMARY_FORMAL_AUTHOR_TEAM_SUPPLIED",
    estimand = "daily participant-level 39-component FII/FISI1",
    unit = "signed FII units/day",
    direction = "higher=more inflammatory"
  )
stopifnot(all(fii_formal$cycle_agreement), sum(is.na(fii_formal$FII)) == 5L)
write.csv(fii_formal,
          file.path(out_dir, "FII_FORMAL_AUTHOR_TEAM_PARTICIPANT_SCORES.csv"),
          row.names = FALSE, na = "")

fii_cov <- fii_formal %>%
  group_by(cycle) %>%
  summarise(
    eligible_N = n(), matched_N = sum(!is.na(FII)),
    match_fraction = matched_N / eligible_N,
    missing_N = eligible_N - matched_N,
    cycle_mismatch_N = sum(!cycle_agreement), .groups = "drop"
  ) %>%
  mutate(coverage_threshold = 0.95,
         coverage_status = ifelse(match_fraction >= coverage_threshold & cycle_mismatch_N == 0,
                                  "COVERAGE_PASS", "COVERAGE_FAIL"))
write.csv(fii_cov, file.path(out_dir, "FII_FINAL_COVERAGE.csv"), row.names = FALSE)

fii_dist <- fii_formal %>%
  group_by(cycle) %>%
  summarise(
    eligible_N = n(), N = sum(is.finite(FII)), missing_N = eligible_N - N,
    mean = mean(FII, na.rm = TRUE), SD = sd(FII, na.rm = TRUE),
    median = median(FII, na.rm = TRUE), Q1 = safe_quantile(FII, 0.25),
    Q3 = safe_quantile(FII, 0.75), min = min(FII, na.rm = TRUE),
    max = max(FII, na.rm = TRUE), .groups = "drop"
  )
write.csv(fii_dist, file.path(out_dir, "FII_FINAL_DISTRIBUTION_BY_CYCLE.csv"), row.names = FALSE)

candidate <- read.csv("results/full14_resource_rescue/FII_PARTICIPANT_SCORES_OUTCOME_BLIND_CANDIDATE.csv") %>%
  transmute(SEQN = as.numeric(SEQN), candidate_FII = as.numeric(FII))
fii_cmp <- fii_formal %>%
  select(SEQN, cycle, external_FII = FII) %>%
  inner_join(candidate, by = "SEQN") %>%
  filter(is.finite(external_FII), is.finite(candidate_FII)) %>%
  mutate(difference = external_FII - candidate_FII,
         average = (external_FII + candidate_FII) / 2)
cmp_summary <- function(z) data.frame(
  N = nrow(z),
  Pearson = cor(z$external_FII, z$candidate_FII),
  Spearman = cor(z$external_FII, z$candidate_FII, method = "spearman"),
  ICC_A1 = icc_a1(z$external_FII, z$candidate_FII),
  mean_absolute_difference = mean(abs(z$difference)),
  mean_difference = mean(z$difference),
  median_difference = median(z$difference),
  SD_difference = sd(z$difference),
  BA_lower = mean(z$difference) - 1.96 * sd(z$difference),
  BA_upper = mean(z$difference) + 1.96 * sd(z$difference)
)
fii_cmp_overall <- cmp_summary(fii_cmp) %>% mutate(scope = "overall", .before = 1)
fii_cmp_cycle <- fii_cmp %>% group_by(cycle) %>% group_modify(~cmp_summary(.x)) %>% ungroup()
write.csv(fii_cmp_overall, file.path(out_dir, "FII_FINAL_COMPARISON_OVERALL.csv"), row.names = FALSE)
write.csv(fii_cmp_cycle, file.path(out_dir, "FII_FINAL_COMPARISON_BY_CYCLE.csv"), row.names = FALSE)

# ---------------- NOVA: official NCI/USP respondent product ----------------
nova_raw <- read.csv(nova_path, check.names = FALSE)
required_nova <- c(
  "seqn", "ingredients.grams", "processed.grams", "ultra_processed.grams",
  "unprocessed_minimal.grams", "ingredients.kcal", "processed.kcal",
  "ultra_processed.kcal", "unprocessed_minimal.kcal"
)
stopifnot(all(required_nova %in% names(nova_raw)))
nova <- nova_raw %>%
  transmute(SEQN = as.numeric(seqn), across(all_of(required_nova[-1]), as.numeric))
stopifnot(n_distinct(nova$SEQN) == nrow(nova), !anyNA(nova$SEQN))

gram_vars <- c("ingredients.grams", "processed.grams", "ultra_processed.grams", "unprocessed_minimal.grams")
kcal_vars <- c("ingredients.kcal", "processed.kcal", "ultra_processed.kcal", "unprocessed_minimal.kcal")
allvars <- c(gram_vars, kcal_vars)
stopifnot(!any(vapply(nova[allvars], function(x) any(x < 0, na.rm = TRUE), logical(1))))

nova_joined <- target %>% left_join(nova, by = "SEQN")
nova_formal <- nova_joined %>%
  transmute(
    SEQN, cycle, DR1TKCAL,
    source_matched = rowSums(!is.na(across(all_of(allvars)))) > 0,
    ultra_processed_kcal_original = ultra_processed.kcal,
    ultra_processed_grams_original = ultra_processed.grams,
    UPF_kcal_missing_original = is.na(ultra_processed.kcal),
    NOVA_UPF_energy_share = ifelse(
      is.finite(ultra_processed.kcal) & is.finite(DR1TKCAL) & DR1TKCAL > 0,
      100 * ultra_processed.kcal / DR1TKCAL, NA_real_
    ),
    denominator = "official NHANES day-1 total energy DR1TKCAL",
    version = "CONSERVATIVE_CATEGORY_NA_RETAINED"
  )

nova_sensitivity <- nova_joined %>%
  transmute(
    SEQN, cycle, DR1TKCAL,
    ultra_processed_kcal_original = ultra_processed.kcal,
    ultra_processed_grams_original = ultra_processed.grams,
    NA_to_zero_flag = is.na(ultra_processed.kcal) & is.na(ultra_processed.grams),
    structural_absence_pattern = is.na(ultra_processed.kcal) & is.na(ultra_processed.grams),
    ultra_processed_kcal_sensitivity = ifelse(NA_to_zero_flag, 0, ultra_processed.kcal),
    NOVA_UPF_energy_share_sensitivity = ifelse(
      is.finite(ultra_processed_kcal_sensitivity) & is.finite(DR1TKCAL) & DR1TKCAL > 0,
      100 * ultra_processed_kcal_sensitivity / DR1TKCAL, NA_real_
    ),
    denominator = "official NHANES day-1 total energy DR1TKCAL",
    version = "SEMANTIC_SENSITIVITY_PAIRED_NA_TO_ZERO"
  )

write.csv(nova_formal, file.path(out_dir, "NOVA_UPF_FORMAL_CONSERVATIVE.csv"), row.names = FALSE, na = "")
write.csv(nova_sensitivity, file.path(out_dir, "NOVA_UPF_SEMANTIC_SENSITIVITY.csv"), row.names = FALSE, na = "")

nova_cov <- nova_formal %>%
  group_by(cycle) %>%
  summarise(
    eligible_N = n(), source_matched_N = sum(source_matched),
    formal_nonmissing_N = sum(is.finite(NOVA_UPF_energy_share)),
    formal_missing_N = eligible_N - formal_nonmissing_N,
    formal_coverage_fraction = formal_nonmissing_N / eligible_N,
    .groups = "drop"
  ) %>%
  mutate(coverage_threshold = 0.95,
         coverage_status = ifelse(formal_coverage_fraction >= coverage_threshold,
                                  "COVERAGE_PASS", "COVERAGE_FAIL"))
write.csv(nova_cov, file.path(out_dir, "NOVA_FORMAL_COVERAGE.csv"), row.names = FALSE)

nova_dist <- nova_formal %>%
  group_by(cycle) %>%
  summarise(
    eligible_N = n(), N = sum(is.finite(NOVA_UPF_energy_share)),
    missing_N = eligible_N - N,
    mean = mean(NOVA_UPF_energy_share, na.rm = TRUE),
    SD = sd(NOVA_UPF_energy_share, na.rm = TRUE),
    median = median(NOVA_UPF_energy_share, na.rm = TRUE),
    Q1 = safe_quantile(NOVA_UPF_energy_share, 0.25),
    Q3 = safe_quantile(NOVA_UPF_energy_share, 0.75),
    min = min(NOVA_UPF_energy_share, na.rm = TRUE),
    max = max(NOVA_UPF_energy_share, na.rm = TRUE),
    below_0_N = sum(NOVA_UPF_energy_share < 0, na.rm = TRUE),
    above_100_N = sum(NOVA_UPF_energy_share > 100, na.rm = TRUE),
    exact_0_N = sum(NOVA_UPF_energy_share == 0, na.rm = TRUE),
    exact_100_N = sum(NOVA_UPF_energy_share == 100, na.rm = TRUE),
    below_1_N = sum(NOVA_UPF_energy_share < 1, na.rm = TRUE),
    above_99_N = sum(NOVA_UPF_energy_share > 99, na.rm = TRUE),
    .groups = "drop"
  )
write.csv(nova_dist, file.path(out_dir, "NOVA_FORMAL_DISTRIBUTION_BY_CYCLE.csv"), row.names = FALSE)

sens_summary <- nova_sensitivity %>%
  group_by(cycle) %>%
  summarise(
    eligible_N = n(), converted_N = sum(NA_to_zero_flag),
    valid_N = sum(is.finite(NOVA_UPF_energy_share_sensitivity)),
    mean = mean(NOVA_UPF_energy_share_sensitivity, na.rm = TRUE),
    SD = sd(NOVA_UPF_energy_share_sensitivity, na.rm = TRUE),
    median = median(NOVA_UPF_energy_share_sensitivity, na.rm = TRUE),
    Q1 = safe_quantile(NOVA_UPF_energy_share_sensitivity, 0.25),
    Q3 = safe_quantile(NOVA_UPF_energy_share_sensitivity, 0.75),
    min = min(NOVA_UPF_energy_share_sensitivity, na.rm = TRUE),
    max = max(NOVA_UPF_energy_share_sensitivity, na.rm = TRUE),
    .groups = "drop"
  )
write.csv(sens_summary, file.path(out_dir, "NOVA_SEMANTIC_SENSITIVITY_SUMMARY.csv"), row.names = FALSE)

# Source reconciliation only. The four-group sum is deliberately not the formal denominator.
recon <- nova_joined
for (v in kcal_vars) recon[[paste0(v, "_zero_for_reconciliation")]] <- ifelse(is.na(recon[[v]]), 0, recon[[v]])
recon$total_four_group_kcal <- rowSums(recon[paste0(kcal_vars, "_zero_for_reconciliation")])
recon$group_sum_minus_DR1TKCAL <- recon$total_four_group_kcal - recon$DR1TKCAL
recon$relative_difference <- recon$group_sum_minus_DR1TKCAL / recon$DR1TKCAL
recon_summary <- function(z, scope) data.frame(
  scope = scope, N = nrow(z),
  Pearson = cor(z$total_four_group_kcal, z$DR1TKCAL),
  mean_absolute_difference_kcal = mean(abs(z$group_sum_minus_DR1TKCAL)),
  mean_difference_kcal = mean(z$group_sum_minus_DR1TKCAL),
  median_difference_kcal = median(z$group_sum_minus_DR1TKCAL),
  mean_absolute_relative_difference = mean(abs(z$relative_difference)),
  exact_0_01_fraction = mean(abs(z$group_sum_minus_DR1TKCAL) <= 0.01),
  near_1kcal_fraction = mean(abs(z$group_sum_minus_DR1TKCAL) <= 1),
  interpretation = "SOURCE_RECONCILIATION_ONLY_NOT_FORMAL_DENOMINATOR"
)
recon_overall <- recon_summary(recon, "overall")
recon_cycle <- recon %>% group_by(cycle) %>% group_modify(~recon_summary(.x, .y$cycle)) %>% ungroup() %>% select(-cycle)
write.csv(recon_overall, file.path(out_dir, "NOVA_SOURCE_RECONCILIATION_OVERALL.csv"), row.names = FALSE)
write.csv(recon_cycle, file.path(out_dir, "NOVA_SOURCE_RECONCILIATION_BY_CYCLE.csv"), row.names = FALSE)

official_prop_compare <- data.frame(
  comparison = "derived share versus official UPF energy proportion field",
  status = "NOT_AVAILABLE",
  reason = "The supplied nova.csv has absolute group gram and kcal fields but no official proportion field.",
  N = NA_integer_, Pearson = NA_real_, ICC_A1 = NA_real_,
  mean_absolute_difference = NA_real_, max_absolute_difference = NA_real_
)
write.csv(official_prop_compare, file.path(out_dir, "NOVA_OFFICIAL_PROPORTION_PARITY.csv"), row.names = FALSE)

stopifnot(all(fii_cov$coverage_status == "COVERAGE_PASS"))
stopifnot(all(nova_cov$coverage_status == "COVERAGE_PASS"))
stopifnot(all(nova_dist$below_0_N == 0L), all(nova_dist$above_100_N == 0L))
stopifnot(!any(grepl("death|mort|followup|outcome", names(fii_raw), ignore.case = TRUE)))
stopifnot(!any(grepl("death|mort|followup|outcome", names(nova_raw), ignore.case = TRUE)))

# Freeze the outcome-blind 14-score matrix. Existing 12 scores are retained exactly;
# only the gated FII and NOVA-UPF columns are replaced by authenticated external values.
stopifnot(setequal(scores$SEQN, target$SEQN))
scores_final <- scores %>%
  select(-FII, -`NOVA-UPF`) %>%
  left_join(fii_formal %>% select(SEQN, FII), by = "SEQN") %>%
  left_join(nova_formal %>% select(SEQN, `NOVA-UPF` = NOVA_UPF_energy_share), by = "SEQN")
score_order <- c("SEQN", "mAHEI2010", "HEI2020", "DASH", "aMED", "PDI", "hPDI", "uPDI",
                 "PHDI", "DII", "CDAI", "DI-GM", "NOVA-UPF", "FII", "KDR")
scores_final <- scores_final[, score_order]
stopifnot(nrow(scores_final) == 19427L, n_distinct(scores_final$SEQN) == nrow(scores_final))
stopifnot(identical(scores_final$SEQN, scores$SEQN))
unchanged_cols <- setdiff(names(scores), c("FII", "NOVA-UPF"))
stopifnot(all(vapply(unchanged_cols, function(v) identical(scores_final[[v]], scores[[v]]), logical(1))))
stopifnot(sum(is.na(scores_final$FII)) == 5L)
stopifnot(sum(is.na(scores_final$`NOVA-UPF`)) == sum(nova_formal$UPF_kcal_missing_original))

final_csv <- file.path(derived_dir, "FULL14_FINAL_SCORE_DATA_OUTCOME_BLIND.csv")
final_rds <- file.path(derived_dir, "FULL14_FINAL_SCORE_DATA_OUTCOME_BLIND.rds")
write.csv(scores_final, final_csv, row.names = FALSE, na = "")
saveRDS(scores_final, final_rds, version = 3)

prior_audit <- read.csv("results/full14/FULL14_SCORE_AUDIT.csv", check.names = FALSE)
score_label <- c(
  mAHEI2010 = "modified AHEI-2010", HEI2020 = "HEI-2020", DASH = "DASH", aMED = "aMED",
  PDI = "PDI", hPDI = "hPDI", uPDI = "uPDI", PHDI = "PHDI", DII = "DII", CDAI = "CDAI",
  `DI-GM` = "DI-GM", `NOVA-UPF` = "NOVA-UPF", FII = "FII", KDR = "KDR"
)
final_score_audit <- bind_rows(lapply(names(score_label), function(v) {
  z <- scores_final[[v]]
  old <- prior_audit[prior_audit$score == unname(score_label[v]), , drop = FALSE]
  status <- if (v == "FII") "PASS" else if (v == "NOVA-UPF") "PASS_WITH_DOCUMENTED_NA_LIMITATION" else old$status[1]
  note <- if (v == "FII") {
    "Primary author/team-supplied participant-level 39-component FII/FISI1"
  } else if (v == "NOVA-UPF") {
    "Official NCI/USP UPF kcal divided by official NHANES DR1TKCAL; category NA retained as missing"
  } else old$note[1]
  data.frame(
    score = unname(score_label[v]), N_available = sum(is.finite(z)), missing_N = sum(!is.finite(z)),
    mean = mean(z, na.rm = TRUE), SD = sd(z, na.rm = TRUE), median = median(z, na.rm = TRUE),
    IQR = IQR(z, na.rm = TRUE), min = min(z, na.rm = TRUE), max = max(z, na.rm = TRUE),
    status = status, note = note
  )
}))
write.csv(final_score_audit, file.path(out_dir, "FULL14_FINAL_SCORE_RESOURCE_AUDIT.csv"), row.names = FALSE)

# Freeze a final registry without rewriting the earlier gate-era registry. Only the
# two resource-gated rows are updated; their prespecified estimands are unchanged.
final_registry <- read.csv(registry_path, check.names = FALSE)
stopifnot(nrow(final_registry) == 14L, n_distinct(final_registry$index_name) == 14L)
fii_row <- final_registry$index_name == "FII"
nova_row <- final_registry$index_name == "NOVA-UPF"
stopifnot(sum(fii_row) == 1L, sum(nova_row) == 1L)
final_registry$version[fii_row] <- "Author/team-supplied participant-level 39-component FII/FISI1; frozen 2026-09-06"
final_registry$reference[fii_row] <- paste(
  "Li et al. J Adv Res 2025, doi:10.1016/j.jare.2024.10.010;",
  "Li, Yu & Zhou. Sci Rep 2026, doi:10.1038/s41598-026-56498-2"
)
final_registry$components[fii_row] <- "39 nutrient components with frozen TIS and NRV specification"
final_registry$component_definition[fii_row] <- paste(
  "Primary formal value is the signed participant day-1 FII/FISI1 supplied by the author/research team;",
  "food-level definition is sum(TIS_i * nutrient_i / NRV_i) per 100 g before intake aggregation"
)
final_registry$NHANES_source[fii_row] <- "Author/team-supplied SEQN-level day-1 score for historical NHANES/FNDDS cycles"
final_registry$FNDDS_source[fii_row] <- "Author/team historical FNDDS implementation; internal construction script not supplied"
final_registry$units[fii_row] <- "signed FII units/day"
final_registry$cutpoints[fii_row] <- "none; continuous signed score"
final_registry$weighting[fii_row] <- "author/team participant-level day-1 intake aggregation"
final_registry$direction[fii_row] <- "higher=more inflammatory; stored raw; any health-direction transform must be explicit"
final_registry$cross_cycle_mapping[fii_row] <- "author/team implementation with verified SEQN-cycle agreement and >=95% coverage in all five cycles"
final_registry$missing_rule[fii_row] <- "missing author/team participant score remains missing; no substitution from reconstruction"

final_registry$version[nova_row] <- "Official NCI/USP respondent-level NOVA energy; conservative category-NA rule; frozen 2026-09-06"
final_registry$reference[nova_row] <- paste(
  "NCI NOVA for NHANES, https://epi.grants.cancer.gov/nova/;",
  "Martinez Steele et al. J Nutr 2023, doi:10.1016/j.tjnut.2022.09.001"
)
final_registry$components[nova_row] <- "NOVA group 4 ultra-processed food energy"
final_registry$component_definition[nova_row] <- "100 * official NCI/USP ultra_processed.kcal / official NHANES day-1 DR1TKCAL"
final_registry$NHANES_source[nova_row] <- "Cycle-specific official CDC DR1TOT DR1TKCAL denominator joined by SEQN"
final_registry$FNDDS_source[nova_row] <- "Official NCI/University of Sao Paulo respondent-level NOVA release"
final_registry$FPED_source[nova_row] <- "not used"
final_registry$units[nova_row] <- "percent of official day-1 total energy"
final_registry$cutpoints[nova_row] <- "none; continuous energy share"
final_registry$weighting[nova_row] <- "energy share using official DR1TKCAL denominator"
final_registry$direction[nova_row] <- "higher=more ultra-processed energy; stored raw; any health-direction transform must be explicit"
final_registry$cross_cycle_mapping[nova_row] <- "official NCI/USP SEQN-level data with official cycle-specific DR1TOT denominator"
final_registry$missing_rule[nova_row] <- paste(
  "formal: ultra_processed.kcal NA remains missing; sensitivity only:",
  "paired UPF gram/kcal NA converted to zero with NA_to_zero_flag"
)
final_registry_path <- file.path(meta_dir, "FULL14_FINAL_INDEX_REGISTRY.csv")
write.csv(final_registry, final_registry_path, row.names = FALSE, na = "")

index_cols <- setdiff(names(scores_final), "SEQN")
index_hash_dir <- file.path(meta_dir, "index_hash_inputs")
dir.create(index_hash_dir, recursive = TRUE, showWarnings = FALSE)
index_manifest <- bind_rows(lapply(index_cols, function(v) {
  p <- file.path(index_hash_dir, paste0(gsub("[^A-Za-z0-9]+", "_", v), ".csv"))
  write.csv(scores_final[, c("SEQN", v)], p, row.names = FALSE, na = "")
  data.frame(index_name = v, rows = nrow(scores_final), nonmissing_N = sum(!is.na(scores_final[[v]])),
             missing_N = sum(is.na(scores_final[[v]])), SHA256 = sha256(p), canonical_hash_input = p)
}))
write.csv(index_manifest, file.path(meta_dir, "FULL14_INDEX_DATA_HASHES.csv"), row.names = FALSE)

hash_manifest <- data.frame(
  artifact = c("FII external raw", "NOVA external raw", "Frozen 14-score CSV", "Frozen 14-score RDS",
               "Final 14-index registry", "Frozen FII 39-component specification",
               "Outcome-blind base score gate", "Closeout implementation script", "Project config",
               "NCI NOVA resource-page snapshot", "NOVA method publication snapshot",
               "FII method publication snapshot", "FII CKM application supplement text"),
  path = c(fii_path, nova_path, final_csv, final_rds, final_registry_path,
           component_spec_path, base_scores_path,
           "analysis/external_data_authentication/02_full14_external_gate_closeout.R", "config.R",
           "metadata/full14_resource_rescue/source_snapshots/NCI_NOVA_2026-09-05.html",
           "metadata/full14_resource_rescue/source_snapshots/NOVA_JNUT_2023.xml",
           "metadata/full14_resource_rescue/source_snapshots/FII_original_PMC12302825.xml",
           "metadata/full14_resource_rescue/FII_CKM_2026_SI.txt"),
  SHA256 = vapply(c(fii_path, nova_path, final_csv, final_rds, final_registry_path,
                    component_spec_path, base_scores_path,
                    "analysis/external_data_authentication/02_full14_external_gate_closeout.R", "config.R",
                    "metadata/full14_resource_rescue/source_snapshots/NCI_NOVA_2026-09-05.html",
                    "metadata/full14_resource_rescue/source_snapshots/NOVA_JNUT_2023.xml",
                    "metadata/full14_resource_rescue/source_snapshots/FII_original_PMC12302825.xml",
                    "metadata/full14_resource_rescue/FII_CKM_2026_SI.txt"),
                  sha256, character(1)),
  role = c("primary formal FII source", "official NCI/USP NOVA source",
           "canonical outcome-blind analysis input", "binary R snapshot of canonical input",
           "canonical algorithm/data-source registry", "frozen 39-component TIS/NRV specification",
           "outcome-blind source for eligible IDs and the existing 12 scores",
           "executable resource-gate implementation", "project protocol/configuration snapshot",
           "official public provenance/method page snapshot", "official-method article snapshot",
           "FII method article snapshot", "FII CKM application supplement snapshot")
)
write.csv(hash_manifest, file.path(meta_dir, "FULL14_FINAL_DATA_HASHES.csv"), row.names = FALSE)

documentation_inventory <- data.frame(
  resource = c("FII", "FII", "FII", "FII", "FII", "NOVA", "NOVA", "NOVA", "NOVA", "NOVA"),
  artifact = c(
    "author/team participant file", "39-component specification", "method article snapshot",
    "CKM application supplement", "original email/license/version manifest",
    "official NCI/USP participant file", "NCI resource-page snapshot", "method article snapshot",
    "README/data dictionary/release email", "license/use terms"
  ),
  status = c("PRESENT", "PRESENT", "PRESENT", "PRESENT", "UNKNOWN_NOT_ATTACHED",
             "PRESENT", "PRESENT", "PRESENT", "UNKNOWN_NOT_ATTACHED", "UNKNOWN_NOT_ATTACHED"),
  path = c(
    fii_path, component_spec_path,
    "metadata/full14_resource_rescue/source_snapshots/FII_original_PMC12302825.xml",
    "metadata/full14_resource_rescue/FII_CKM_2026_SI.txt", "",
    nova_path, "metadata/full14_resource_rescue/source_snapshots/NCI_NOVA_2026-09-05.html",
    "metadata/full14_resource_rescue/source_snapshots/NOVA_JNUT_2023.xml", "", ""
  ),
  note = c(
    "USER-CONFIRMED AUTHOR/TEAM SOURCE", "exactly 39 unique TIS/NRV component rows",
    "public method record", "public application supplement record",
    "not present in received directory or project; no value inferred",
    "USER-CONFIRMED NCI/USP OFFICIAL SOURCE", "official public NCI page",
    "official method publication record", "not present in received directory or project",
    "not present in received directory or project"
  )
)
documentation_inventory$SHA256 <- NA_character_
documented <- nzchar(documentation_inventory$path)
documentation_inventory$SHA256[documented] <- vapply(
  documentation_inventory$path[documented], sha256, character(1)
)
write.csv(documentation_inventory,
          file.path(meta_dir, "FULL14_EXTERNAL_DOCUMENTATION_INVENTORY.csv"),
          row.names = FALSE, na = "")

freeze_manifest <- data.frame(
  item = c(
    "freeze_date", "random_seed", "FII_algorithm_version", "FII_component_count",
    "FII_component_spec_SHA256", "NOVA_algorithm_version", "NOVA_formula",
    "NOVA_formal_NA_rule", "NOVA_sensitivity_NA_rule", "NOVA_denominator_source",
    "R_version", "haven_version", "dplyr_version", "closeout_script_SHA256",
    "final_registry_SHA256", "final_score_CSV_SHA256", "final_score_RDS_SHA256"
  ),
  value = c(
    "2026-09-06", as.character(closeout_seed),
    "FII_AUTHOR_TEAM_PARTICIPANT_39C_V1", "39", sha256(component_spec_path),
    "NOVA_NCI_USP_D1_TOTAL_ENERGY_SHARE_CONSERVATIVE_V1",
    "100 * ultra_processed.kcal / official cycle-specific DR1TKCAL",
    "ultra_processed.kcal NA remains missing",
    "paired UPF gram/kcal NA -> 0 with NA_to_zero_flag",
    "official CDC NHANES DR1TOT day-1 DR1TKCAL",
    as.character(getRversion()), as.character(packageVersion("haven")),
    as.character(packageVersion("dplyr")),
    sha256("analysis/external_data_authentication/02_full14_external_gate_closeout.R"),
    sha256(final_registry_path), sha256(final_csv), sha256(final_rds)
  )
)
write.csv(freeze_manifest, file.path(meta_dir, "FULL14_FINAL_METHOD_AND_SOFTWARE_FREEZE.csv"), row.names = FALSE)

source_freeze <- data.frame(
  resource = c("FII", "NOVA-UPF"),
  primary_source_file = c(fii_path, nova_path),
  primary_source_SHA256 = c(sha256(fii_path), sha256(nova_path)),
  provider = c("FII author/research team", "NCI/University of Sao Paulo"),
  provenance_basis = c("USER-CONFIRMED PROVENANCE", "USER-CONFIRMED PROVENANCE"),
  received_date = c("2026-09-06", "2026-09-06"),
  delivery_route = c("Baidu Netdisk; supported by quarantine metadata on original received file",
                     "Baidu Netdisk; supported by quarantine metadata on original received file"),
  publication_or_team = c(
    "FII method team; method doi:10.1016/j.jare.2024.10.010; CKM application doi:10.1038/s41598-026-56498-2; exact sender UNKNOWN",
    "NCI/University of Sao Paulo NHANES NOVA collaboration; doi:10.1016/j.tjnut.2022.09.001"
  ),
  frozen_score_definition = c(
    "author/team-supplied participant day-1 39-component FII/FISI1; signed raw scale",
    "100 * ultra_processed.kcal / official NHANES day-1 DR1TKCAL"
  ),
  formal_missing_rule = c("missing external FII remains missing",
                          "missing ultra_processed.kcal remains missing"),
  analysis_direction = c("raw higher=more inflammatory; later health-direction transform must be explicit",
                         "raw higher=more ultra-processed energy; later health-direction transform must be explicit"),
  administrative_limitations = c(
    "exact sender, release version, creation script, and license not attached",
    "release email, data dictionary, version manifest, and license not attached; category NA semantics undocumented"
  ),
  license_or_use_terms = c("UNKNOWN", "UNKNOWN")
)
write.csv(source_freeze, file.path(meta_dir, "FULL14_EXTERNAL_SOURCE_FREEZE.csv"), row.names = FALSE)

gate_summary <- data.frame(
  resource = c("FII", "NOVA"),
  final_status = c("PASS", "PASS_WITH_DOCUMENTED_NA_LIMITATION"),
  formal_implementation = c("author/team-supplied participant-level 39-component FII/FISI1",
                            "100 * official NCI/USP UPF kcal / official NHANES DR1TKCAL"),
  minimum_cycle_coverage = c(min(fii_cov$match_fraction), min(nova_cov$formal_coverage_fraction)),
  provenance = c("USER-CONFIRMED: FII author/research team supplied",
                 "USER-CONFIRMED: official NCI/University of Sao Paulo supplied"),
  resource_gate_resolved = TRUE
)
write.csv(gate_summary, file.path(out_dir, "FULL14_FINAL_RESOURCE_GATE_SUMMARY.csv"), row.names = FALSE)

# Supersede the earlier pending authentication summary with the closed gate while
# keeping its original machine-readable schema for downstream checks.
legacy_gate_summary <- data.frame(
  file = c("FII(1).csv", "nova.csv"),
  index = c("FII", "NOVA-UPF"),
  numeric_coverage_status = c("COVERAGE_PASS", "COVERAGE_PASS"),
  identifier_status = c("PASS", "PASS"),
  algorithm_or_semantic_status = c("PASS_FROZEN_39_COMPONENT_FII_FISI1",
                                   "FORMAL_CONSERVATIVE_CATEGORY_NA_RETAINED"),
  provenance_status = c("USER_CONFIRMED_AUTHOR_TEAM", "USER_CONFIRMED_OFFICIAL_NCI_USP"),
  final_index_status = c("PASS", "PASS_WITH_DOCUMENTED_NA_LIMITATION")
)
write.csv(legacy_gate_summary, file.path(out_dir, "EXTERNAL_DATA_GATE_SUMMARY.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(meta_dir, "FULL14_EXTERNAL_GATE_CLOSEOUT_SESSION_INFO.txt"))

cat("FII coverage\n"); print(fii_cov)
cat("FII comparison\n"); print(fii_cmp_overall)
cat("NOVA conservative coverage\n"); print(nova_cov)
cat("NOVA conservative distribution\n"); print(nova_dist)
cat("NOVA semantic sensitivity\n"); print(sens_summary)
cat("NOVA source reconciliation\n"); print(recon_overall)
cat("Final gate\n"); print(gate_summary)
cat("Final data hashes\n"); print(hash_manifest)
