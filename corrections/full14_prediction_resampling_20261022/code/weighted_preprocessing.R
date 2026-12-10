# Replicate-aware, training-fold-only empirical score preprocessing.
#
# The frozen full-sample score algorithms use the unweighted empirical
# participant distribution.  In a replicate, `preprocess_weight` represents
# that replicate's perturbation of the empirical distribution:
#   * Rao-Wu: integer original-PSU draw count (not the m/(m-1) model-weight
#     rescaling factor);
#   * generalized Fay: the positive person-level replicate multiplier.
# The NHANES analysis weight remains in `weight` and is used separately for
# model fitting, standardization, IPCW, and prediction metrics.

preprocess_weight <- function(ref) {
  w <- if ("preprocess_weight" %in% names(ref)) ref$preprocess_weight else rep(1, nrow(ref))
  need(length(w) == nrow(ref) && all(is.finite(w)) && all(w > 0),
       "Invalid replicate preprocessing weights")
  as.numeric(w)
}

weighted_quantile_type7 <- function(x, w, probs) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  need(any(ok), "No finite support for weighted empirical quantile")
  if (max(abs(w[ok] - round(w[ok]))) < 1e-12) {
    return(as.numeric(stats::quantile(rep(x[ok], as.integer(round(w[ok]))),
                                      probs = probs, type = 7, na.rm = TRUE)))
  }
  # Hmisc type='quantile' is exactly R quantile(type=7) for unit weights and
  # exactly matches literal row expansion for integer frequency weights.
  as.numeric(Hmisc::wtd.quantile(x[ok], weights = w[ok], probs = probs,
                                 type = "quantile", normwt = FALSE, na.rm = TRUE))
}

frequency_mean_sd <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  x <- x[ok]; w <- w[ok]
  need(length(x) > 1L && sum(w) > 1, "Insufficient support for replicate mean/SD")
  if (max(abs(w - round(w))) < 1e-12) {
    expanded <- rep(x, as.integer(round(w)))
    ans <- c(mean = mean(expanded), SD = stats::sd(expanded))
    need(all(is.finite(ans)) && ans[["SD"]] > 0, "Invalid integer-frequency empirical SD")
    return(ans)
  }
  mu <- sum(w * x) / sum(w)
  # Frequency-weighted sample SD.  This equals stats::sd(x) for unit weights
  # and stats::sd(rep(x, integer_frequency)) for Rao-Wu draw counts.
  s <- sqrt(sum(w * (x - mu)^2) / (sum(w) - 1))
  need(is.finite(s) && s > 0, "Invalid replicate empirical SD")
  c(mean = mu, SD = s)
}

estimate_full14_empirical_parameters <- function(ref) {
  w <- preprocess_weight(ref)

  core <- list()
  core$sodium <- weighted_quantile_type7(ref$AH_SODIUM_SERV, w, seq(0, 1, 1 / 11))
  dc <- c("FRT_FRTJ_SERV", "VEG_SERV", "NUTSLEG_SERV", "WGRAIN_SERV",
          "LOWF_DAIRY_SERV", "SODIUM_SERV", "REDPROC_MEAT_SERV", "SSB_FRTJ_SERV")
  core$dash <- setNames(lapply(dc, function(v) {
    weighted_quantile_type7(ref[[paste0("DA_", v)]], w, seq(0, 1, .2))
  }), dc)
  mc <- c("FRT_FRTJ_SERV", "VEG_SERV", "WGRAIN_SERV", "LEGUMES_SERV",
          "NUTS_SERV", "FISH_SERV", "REDPROC_MEAT_SERV", "MONSATFAT_SERV")
  core$amed <- setNames(lapply(mc, function(v) {
    weighted_quantile_type7(ref[[paste0("ME_", v)]], w, .5)
  }), mc)

  pdi <- list()
  for (v in pdi_cols) {
    pdi[[v]] <- list()
    for (g in unique(as.character(ref$sex))) {
      ii <- as.character(ref$sex) == g & is.finite(ref[[v]]) & ref[[v]] > 0
      need(sum(ii) > 10, paste("Insufficient PDI training support", v, g))
      pdi[[v]][[g]] <- weighted_quantile_type7(ref[[v]][ii], w[ii], c(.25, .5, .75))
    }
  }

  cdai <- setNames(lapply(cdai_cols, function(v) frequency_mean_sd(ref[[v]], w)), cdai_cols)

  digm <- list()
  for (v in c(digm_healthy, digm_unhealthy)) {
    digm[[v]] <- list()
    for (g in unique(as.character(ref$sex))) {
      ii <- as.character(ref$sex) == g
      digm[[v]][[g]] <- weighted_quantile_type7(ref[[v]][ii], w[ii], .5)
    }
  }

  list(core = core, pdi = pdi, cdai = cdai, digm = digm)
}

apply_core_parameters <- function(x, pars) {
  out <- x[c("SEQN", "HEI2020", "DII")]
  sod <- 10 - findInterval(x$AH_SODIUM_SERV, pars$sodium[2:11])
  sod <- pmax(0, pmin(10, sod))
  out$mAHEI2010 <- x$AH_FIXED + sod

  dc <- names(pars$dash)
  ds <- sapply(seq_along(dc), function(i) {
    v <- paste0("DA_", dc[i]); q <- pars$dash[[dc[i]]]
    z <- 1 + findInterval(x[[v]], q[2:5])
    z[x[[v]] == 0] <- 1
    if (i > 5) 6 - z else z
  })
  out$DASH <- rowSums(ds)

  mc <- names(pars$amed)
  ms <- sapply(seq_along(mc), function(i) {
    v <- paste0("ME_", mc[i]); med <- pars$amed[[mc[i]]]
    z <- as.integer(x[[v]] >= med & x[[v]] != 0)
    if (i == 7) 1 - z else z
  })
  out$aMED <- rowSums(ms) + as.integer(x$ME_ALCOHOL_SERV >= 10 & x$ME_ALCOHOL_SERV <= 25)
  need(all(complete.cases(out)), "Missing training-only core diet score")
  out
}

apply_pdi_parameter <- function(x, pars, v) {
  out <- integer(nrow(x))
  for (g in names(pars[[v]])) {
    ii <- which(as.character(x$sex) == g)
    cuts <- pars[[v]][[g]]
    out[ii] <- ifelse(x[[v]][ii] == 0, 1L, 2L + findInterval(x[[v]][ii], cuts))
  }
  out
}

apply_digm_parameter <- function(x, pars, v, healthy = TRUE) {
  out <- integer(nrow(x))
  for (g in names(pars[[v]])) {
    ii <- which(as.character(x$sex) == g)
    med <- pars[[v]][[g]]
    if (healthy) out[ii] <- as.integer(x[[v]][ii] >= med & x[[v]][ii] != 0)
    else out[ii] <- as.integer(!(x[[v]][ii] >= med & x[[v]][ii] != 0))
  }
  out
}

score_full14_with_parameters <- function(x, pars) {
  core <- apply_core_parameters(x, pars$core)
  out <- x[, c("SEQN", "PHDI", "NOVA-UPF", "FII", "KDR")]
  for (v in c("mAHEI2010", "HEI2020", "DASH", "aMED", "DII")) out[[v]] <- core[[v]]

  pcs <- as.data.frame(lapply(pdi_cols, function(v) apply_pdi_parameter(x, pars$pdi, v)))
  names(pcs) <- pdi_cols
  out$PDI <- rowSums(cbind(pcs[pdi_healthy], pcs[pdi_unhealthy], 6 - pcs[pdi_animal]))
  out$hPDI <- rowSums(cbind(pcs[pdi_healthy], 6 - pcs[pdi_unhealthy], 6 - pcs[pdi_animal]))
  out$uPDI <- rowSums(cbind(6 - pcs[pdi_healthy], pcs[pdi_unhealthy], 6 - pcs[pdi_animal]))

  out$CDAI <- 0
  for (v in cdai_cols) out$CDAI <- out$CDAI + (x[[v]] - pars$cdai[[v]][["mean"]]) / pars$cdai[[v]][["SD"]]

  out$`DI-GM` <- 0L
  for (v in digm_healthy) out$`DI-GM` <- out$`DI-GM` + apply_digm_parameter(x, pars$digm, v, TRUE)
  out$`DI-GM` <- out$`DI-GM` + as.integer(x$total_fat_pct < 40)
  for (v in digm_unhealthy) out$`DI-GM` <- out$`DI-GM` + apply_digm_parameter(x, pars$digm, v, FALSE)
  out <- out[, c("SEQN", full14)]
  need(all(complete.cases(out)), "Missing fold-specific FULL14 score")
  out
}

fold_diet_scores <- function(train, test) {
  pars <- estimate_full14_empirical_parameters(train)
  tr <- score_full14_with_parameters(train, pars)
  te <- score_full14_with_parameters(test, pars)
  for (k in full14) { train[[k]] <- tr[[k]]; test[[k]] <- te[[k]] }

  if (exists(".correction_audit", envir = .GlobalEnv, inherits = FALSE)) {
    env <- get(".correction_audit", envir = .GlobalEnv)
    env$fold <- env$fold + 1L
    pw <- preprocess_weight(train)
    env$rows[[length(env$rows) + 1L]] <- data.frame(
      replicate = env$replicate, outcome = env$outcome, method = env$method,
      fold = env$fold, training_N = nrow(train), validation_N = nrow(test),
      validation_N_used_for_reference = 0L,
      preprocess_weight_sum = sum(pw), preprocess_weight_min = min(pw),
      preprocess_weight_max = max(pw),
      preprocess_weight_hash = digest::digest(data.frame(SEQN = train$SEQN, w = pw), algo = "sha256"),
      parameter_hash = digest::digest(pars, algo = "sha256"),
      stringsAsFactors = FALSE)
  }
  list(train = train, test = test)
}
