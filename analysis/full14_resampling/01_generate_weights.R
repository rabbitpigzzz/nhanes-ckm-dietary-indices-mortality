source("analysis/full14_resampling/00_common.R")
set.seed(resampling_seed)

samples <- readRDS(file.path(formal_derived_dir, "FULL14_COMMON_SAMPLES.rds"))
universe <- bind_rows(samples$all_cause_association, samples$all_cause_prediction,
                      samples$cvd_association, samples$cvd_prediction)
universe <- universe[!duplicated(universe$SEQN), ]
universe$stratum_id <- stratum_key(universe)
universe$psu_id <- psu_key(universe)

psu <- unique(universe[, c("cycle", "SDMVSTRA", "SDMVPSU", "stratum_id", "psu_id")])
psu <- psu[order(psu$stratum_id, psu$psu_id), ]
stopifnot(nrow(psu) == 154L, length(unique(psu$stratum_id)) == 75L,
          all(table(psu$stratum_id) >= 2L))

rw_mult <- matrix(0, nrow(psu), rw_attempts,
                  dimnames = list(as.character(psu$psu_id), paste0("rep", seq_len(rw_attempts))))
rw_rows <- vector("list", rw_attempts)
for (b in seq_len(rw_attempts)) {
  out <- vector("list", length(unique(psu$stratum_id)))
  for (j in seq_along(unique(psu$stratum_id))) {
    s <- unique(psu$stratum_id)[j]
    ii <- which(psu$stratum_id == s)
    m <- length(ii)
    draw <- sample.int(m, m - 1L, replace = TRUE)
    count <- tabulate(draw, nbins = m)
    multiplier <- count * m / (m - 1)
    rw_mult[ii, b] <- multiplier
    out[[j]] <- transform(psu[ii, ], replicate = b, draw_count = count,
                          replicate_multiplier = multiplier,
                          analysis_status = "GENERATED_SHARED_ALLCAUSE")
  }
  rw_rows[[b]] <- bind_rows(out)
}
rw_table <- bind_rows(rw_rows) %>%
  select(replicate, cycle, stratum = SDMVSTRA, PSU = SDMVPSU,
         stratum_id, psu_id, draw_count, replicate_multiplier, analysis_status)
stopifnot(nrow(rw_table) == rw_attempts * nrow(psu),
          all(colSums(rw_mult > 0) >= 75L),
          all(rw_table$draw_count >= 0),
          all(abs(rw_table$replicate_multiplier -
                    rw_table$draw_count * as.numeric(table(psu$stratum_id)[as.character(rw_table$stratum_id)]) /
                    (as.numeric(table(psu$stratum_id)[as.character(rw_table$stratum_id)]) - 1)) < 1e-12))
res_write(rw_table, "FULL14_ALLCAUSE_RAO_WU_REPLICATE_WEIGHTS.csv")

# The same balanced generalized Fay replicate family is generated once on the
# union of formal association/prediction participants, then mapped by original
# PSU to both analyses. All multipliers remain positive.
des <- survey::svydesign(ids = ~psu_id, strata = ~stratum_id, weights = ~weight,
                         data = universe, nest = TRUE)
set.seed(resampling_seed)
fay <- svrep::as_fays_gen_rep_design(
  des, variance_estimator = "Ultimate Cluster", max_replicates = 200,
  balanced = TRUE, mse = TRUE
)
fay_analysis <- weights(fay, type = "analysis")
fay_sampling <- weights(fay, type = "sampling")
fay_person_mult <- fay_analysis / fay_sampling
stopifnot(ncol(fay_person_mult) == fay_attempts, all(is.finite(fay_person_mult)),
          all(fay_person_mult > 0))
fay_mult <- matrix(NA_real_, nrow(psu), fay_attempts,
                   dimnames = list(as.character(psu$psu_id), paste0("rep", seq_len(fay_attempts))))
for (i in seq_len(nrow(psu))) {
  ii <- which(as.character(universe$psu_id) == as.character(psu$psu_id[i]))
  stopifnot(length(ii) > 0L)
  z <- fay_person_mult[ii, , drop = FALSE]
  stopifnot(max(apply(z, 2, function(v) diff(range(v)))) < 1e-10)
  fay_mult[i, ] <- z[1, ]
}
fay_table <- bind_rows(lapply(seq_len(fay_attempts), function(b) transform(
  psu, replicate = b, replicate_multiplier = fay_mult[, b],
  analysis_status = "GENERATED_SHARED_CVD_BALANCED_FAY"))) %>%
  select(replicate, cycle, stratum = SDMVSTRA, PSU = SDMVPSU,
         stratum_id, psu_id, replicate_multiplier, analysis_status)
res_write(fay_table, "FULL14_CVD_FAY_REPLICATE_WEIGHTS.csv")

bundle <- list(
  seed = resampling_seed,
  psu = psu,
  rao_wu = rw_mult,
  fay = fay_mult,
  fay_scale = fay$scale,
  fay_rscales = fay$rscales,
  fay_mse = fay$mse,
  definitions = list(
    rao_wu = "within each cycle-nested stratum sample m_h-1 original PSUs with replacement; multiplier m_h/(m_h-1) times draw count",
    fay = "svrep 0.9.1 balanced generalized Fay, Ultimate Cluster, MSE, 80 positive-weight replicates"
  )
)
saveRDS(bundle, file.path(resampling_meta_dir, "FULL14_SHARED_REPLICATE_MULTIPLIERS.rds"), version = 3)

input_paths <- c(
  "FINAL_FULL14_INPUT_HASHES.csv", "FINAL_FULL14_INDEX_REGISTRY.csv",
  "FINAL_FULL14_SCORE_FREEZE.md", "FULL14_COMMON_SAMPLE_AUDIT.csv",
  "FULL14_ASSOCIATION_POINT_ESTIMATES.csv", "FULL14_PREDICTION_POINT_ESTIMATES.csv",
  "data/derived/full14_formal/FULL14_COMMON_SAMPLES.rds",
  "data/derived/full14_formal/FULL_POSITIVE_WEIGHT_DESIGN_FRAME.rds",
  "metadata/final_method_freeze/METHOD_FREEZE.yaml"
)
hashes <- data.frame(path = input_paths,
                     SHA256 = vapply(input_paths, sha256_file, character(1)),
                     bytes = file.info(input_paths)$size)
res_write(hashes, "FULL14_RESAMPLING_INPUT_HASHES.csv")

cat("Shared replicate weights frozen:", rw_attempts, "Rao-Wu and", fay_attempts, "Fay replicates\n")
