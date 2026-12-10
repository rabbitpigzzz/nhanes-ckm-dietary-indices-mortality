source("R/core.R")
suppressPackageStartupMessages({
  library(dplyr)
  library(survey)
  library(survival)
})

formal_dir <- "results/full14_formal"
formal_model_dir <- file.path(formal_dir, "models")
formal_meta_dir <- "metadata/full14_formal"
formal_derived_dir <- "data/derived/full14_formal"
formal_log_dir <- "logs/full14_formal"
for (p in c(formal_dir, formal_model_dir, formal_meta_dir, formal_derived_dir, formal_log_dir))
  dir.create(p, recursive = TRUE, showWarnings = FALSE)

formal_seed <- 20260903L
set.seed(formal_seed)

full14 <- c("mAHEI2010", "HEI2020", "DASH", "aMED", "PDI", "hPDI", "uPDI",
            "PHDI", "DII", "CDAI", "DI-GM", "NOVA-UPF", "FII", "KDR")
full14_safe <- setNames(paste0("diet_index_", seq_along(full14)), full14)
full14_label <- c(
  mAHEI2010 = "modified AHEI-2010", HEI2020 = "HEI-2020", DASH = "DASH",
  aMED = "aMED", PDI = "PDI", hPDI = "hPDI", uPDI = "uPDI", PHDI = "PHDI",
  DII = "DII", CDAI = "CDAI", `DI-GM` = "DI-GM", `NOVA-UPF` = "NOVA-UPF",
  FII = "FII", KDR = "KDR"
)
# Frozen analysis directions. KDR is deliberately retained in its original
# ketogenic direction rather than being relabelled as healthy.
full14_direction <- c(
  mAHEI2010 = 1, HEI2020 = 1, DASH = 1, aMED = 1, PDI = 1, hPDI = 1,
  uPDI = -1, PHDI = 1, DII = -1, CDAI = 1, `DI-GM` = 1,
  `NOVA-UPF` = -1, FII = -1, KDR = 1
)
full14_direction_label <- c(
  mAHEI2010 = "+1 SD healthier", HEI2020 = "+1 SD healthier",
  DASH = "+1 SD healthier", aMED = "+1 SD healthier",
  PDI = "+1 SD more plant-directed", hPDI = "+1 SD healthier",
  uPDI = "+1 SD healthier (lower raw uPDI)", PHDI = "+1 SD healthier",
  DII = "+1 SD healthier (lower raw DII)", CDAI = "+1 SD higher antioxidant intake",
  `DI-GM` = "+1 SD healthier gut-microbiota pattern",
  `NOVA-UPF` = "+1 SD healthier (lower raw UPF energy share)",
  FII = "+1 SD healthier (lower raw FII)", KDR = "+1 SD more ketogenic (raw direction)"
)
stopifnot(identical(names(full14_direction), full14))

association_terms <- c("age", "sex", "race", "education", "pir", "smoking",
                       "alcohol", "physical_activity", "energy", "cycle")
prediction_terms <- c("age", "sex", "race", "ckm_stage", "sbp", "hba1c",
                      "diabetes", "non_hdl", "egfr", "log_uacr", "smoking",
                      "antihypertensive", "lipid_lowering", "glucose_lowering")

sha256_file <- function(path) {
  stopifnot(file.exists(path))
  unname(strsplit(system2("shasum", c("-a", "256", shQuote(path)), stdout = TRUE), "\\s+")[[1]][1])
}

f14_write <- function(x, name, dir = formal_dir) {
  write.csv(x, file.path(dir, name), row.names = FALSE, na = "")
}

factorize_formal <- function(d) {
  fac <- intersect(c("sex", "race", "education", "smoking", "alcohol",
                     "physical_activity", "cycle", "ckm_stage"), names(d))
  d[fac] <- lapply(d[fac], droplevels)
  d
}

load_formal_data <- function() {
  clinical_path <- "results/final_method_freeze/official_prevent_rescued_eligible.rds"
  score_path <- "data/derived/FULL14_FINAL_SCORE_DATA_OUTCOME_BLIND.rds"
  clinical <- readRDS(clinical_path)
  scores <- readRDS(score_path)
  stopifnot(nrow(clinical) == 19427L, nrow(scores) == 19427L)
  stopifnot(!anyDuplicated(clinical$SEQN), !anyDuplicated(scores$SEQN))
  stopifnot(setequal(clinical$SEQN, scores$SEQN))
  stopifnot(identical(names(scores), c("SEQN", full14)))
  clinical <- clinical[, setdiff(names(clinical), intersect(full14, names(clinical))), drop = FALSE]
  d <- clinical %>% left_join(scores, by = "SEQN")
  stopifnot(nrow(d) == 19427L, !anyDuplicated(d$SEQN))
  stopifnot(max(abs(d$weight - d$WTDRD1 / 5), na.rm = TRUE) < 1e-10)
  stopifnot(all(d$eligible == 1L), all(d$DR1DRSTZ == 1L), all(d$age >= 30 & d$age <= 79))
  stopifnot(all(d$followup_months > 0), all(d$cvd_death <= d$all_death))
  factorize_formal(d)
}

make_design_frame <- function(d) {
  merged <- readRDS("data/derived/01_merged.rds")
  keep <- is.finite(merged$WTDRD1) & merged$WTDRD1 > 0 &
    !is.na(merged$SDMVSTRA) & !is.na(merged$SDMVPSU)
  base <- merged[keep, c("SEQN", "cycle", "SDMVSTRA", "SDMVPSU", "WTDRD1", "weight"), drop = FALSE]
  vars <- unique(c("all_death", "cvd_death", "followup_months", association_terms,
                   "ckm_stage", prediction_terms, full14))
  vars <- setdiff(vars, c("cycle", "SEQN", "SDMVSTRA", "SDMVPSU", "WTDRD1", "weight"))
  ii <- match(base$SEQN, d$SEQN)
  for (v in vars) base[[v]] <- d[[v]][ii]
  base$cycle <- factor(as.character(base$cycle), levels = levels(d$cycle))
  base$stratum_id <- interaction(base$cycle, base$SDMVSTRA, drop = TRUE)
  base$psu_id <- interaction(base$cycle, base$SDMVSTRA, base$SDMVPSU, drop = TRUE)
  stopifnot(max(abs(base$weight - base$WTDRD1 / 5), na.rm = TRUE) < 1e-10)
  stopifnot(length(unique(base$psu_id)) == 154L, length(unique(base$stratum_id)) == 75L)
  base
}

make_domain_design <- function(frame, ids, weight_name = "weight") {
  frame$formal_domain <- frame$SEQN %in% ids
  f <- as.formula(sprintf("~%s", weight_name))
  des <- survey::svydesign(ids = ~psu_id, strata = ~stratum_id, weights = f,
                           data = frame, nest = TRUE)
  out <- subset(des, formal_domain)
  stopifnot(nrow(out$variables) == length(ids))
  out
}

support_stats <- function(x) {
  st <- interaction(x$cycle, x$SDMVSTRA, drop = TRUE)
  ps <- interaction(x$cycle, x$SDMVSTRA, x$SDMVPSU, drop = TRUE)
  c(strata = length(unique(st)), PSU = length(unique(ps)), df = length(unique(ps)) - length(unique(st)))
}

weighted_sd <- function(x, w) {
  m <- sum(x * w) / sum(w)
  sqrt(sum(w * (x - m)^2) / sum(w))
}

standardization_table <- function(d, sample_name) {
  bind_rows(lapply(full14, function(v) {
    raw <- d[[v]]
    directed <- full14_direction[[v]] * raw
    mu <- sum(directed * d$weight) / sum(d$weight)
    s <- weighted_sd(directed, d$weight)
    stopifnot(is.finite(s), s > 0)
    data.frame(sample = sample_name, index = v, label = unname(full14_label[v]),
               direction_multiplier = full14_direction[[v]],
               direction = unname(full14_direction_label[v]), directed_mean = mu, SD = s)
  }))
}

add_z_to_frame <- function(frame, constants) {
  for (v in full14) {
    cc <- constants[constants$index == v, ]
    frame[[full14_safe[[v]]]] <- (full14_direction[[v]] * frame[[v]] - cc$directed_mean) / cc$SD
  }
  frame
}

formal_surv_formula <- function(outcome, terms) {
  reformulate(terms, response = sprintf("survival::Surv(followup_months, %s)", outcome))
}
