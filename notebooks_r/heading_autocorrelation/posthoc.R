# Serial dependence between steps: the statistics of the appendix.
#
# Sourced by notebooks_r/heading_autocorrelation/heading_autocorrelation.ipynb.
# R twin of notebooks/heading_autocorrelation/posthoc.py:
#
# * residual autocorrelation (hac_residual_acf): for step t the residual
#   e_t = u_t - E[u_t] of the unit vector u_t = exp(i y_t) under the fit,
#   with E[u_t] = A1(kappa_t) exp(i mu_t) (summed over a mixture's
#   components, the uniform component adding nothing), and at lag k
#   rho_k = sum_t Re(e_t conj(e_{t+k})) / sum_t |e_t|^2 over the pairs of
#   steps k apart along a run; for HAC_N_DRAWS posterior draws, against a
#   null in which each animal's steps are permuted;
# * heading autocorrelation (hac_heading_acf): the same ratio for the
#   headings centred on each animal's mean resultant vector, with a
#   bootstrap over animals;
# * the estimates on all and on thinned steps (hac_effect_table), the
#   density-order ranking (loio_comparison of locust_alignment/posthoc.R)
#   and the step-level PSIS-LOO SE recomputed with the animal as the unit.

HAC_N_DRAWS <- 300L
HAC_N_PERMUTATIONS <- 200L
HAC_N_BOOT <- 1000L
HAC_PROB <- 0.90
HAC_SEED <- 2026L
HAC_LAGS <- list(locust_alignment = 1:10, locust_decision = 1:10, bat_homing = 1:30,
                 zebra_group_escape = 1:10, beetle_light_pollution = 1:5)

hac_A1 <- function(kappa) besselI(kappa, 1, expon.scaled = TRUE) /
  besselI(kappa, 0, expon.scaled = TRUE)

hac_draw_ids <- function(fit, n = HAC_N_DRAWS) {
  total <- posterior::ndraws(fit)
  unique(round(seq(1, total, length.out = min(n, total))))
}

hac_dpar <- function(fit, df, dpar, ids) {
  brms::posterior_linpred(fit, newdata = df, dpar = dpar, transform = TRUE,
                          draw_ids = ids)
}

# E[u_t] as a complex matrix (draws x steps) under `fit` on table `df`.
hac_expected_vectors <- function(study, fit, df, n_draws = HAC_N_DRAWS) {
  ids <- hac_draw_ids(fit, n_draws)
  g <- function(dpar) hac_dpar(fit, df, dpar, ids)
  if (study == "locust_decision") {
    w <- plogis(g("eta"))
    return(w * hac_A1(g("kappa")) * exp(1i * g("mu")) +
             (1 - w) * hac_A1(g("kappatwo")) * exp(1i * g("mutwo")))
  }
  e <- hac_A1(g("kappa")) * exp(1i * g("mu"))
  if (study == "bat_homing") e <- g("pgoal") * e
  e
}

hac_acf_from_residuals <- function(e, df, lags) {
  if (is.null(dim(e))) e <- matrix(e, nrow = 1L)
  den <- rowSums(Mod(e)^2)
  sapply(lags, function(k) {
    p <- hac_lag_pairs(df, k)
    rowSums(Re(e[, p$i, drop = FALSE] * Conj(e[, p$j, drop = FALSE]))) / den
  })
}

hac_permute_within <- function(groups) {
  perm <- seq_along(groups)
  for (rows in split(seq_along(groups), groups))
    perm[rows] <- rows[sample.int(length(rows))]
  perm
}

hac_quantiles <- function(x, prob = HAC_PROB) {
  a <- (1 - prob) / 2
  t(apply(x, 2, quantile, probs = c(a, 1 - a), names = FALSE))
}

# Residual autocorrelation of `fit` and its permutation null, one row per lag.
hac_residual_acf <- function(study, fit, df, lags = HAC_LAGS[[study]],
                             n_perm = HAC_N_PERMUTATIONS, seed = HAC_SEED) {
  u <- exp(1i * df[[HAC_STUDIES[study, "heading"]]])
  ev <- hac_expected_vectors(study, fit, df)
  e <- matrix(u, nrow(ev), length(u), byrow = TRUE) - ev
  rho <- matrix(hac_acf_from_residuals(e, df, lags), ncol = length(lags))
  set.seed(seed)
  groups <- hac_unit(df)
  null <- t(sapply(seq_len(n_perm), function(p) {
    perm <- hac_permute_within(groups)
    hac_acf_from_residuals(e[(p - 1L) %% nrow(e) + 1L, perm], df, lags)
  }))
  if (length(lags) == 1L) null <- t(null)
  q <- hac_quantiles(rho)
  qn <- hac_quantiles(null)
  data.frame(lag = lags, separation = lags * HAC_STUDIES[study, "spacing"],
             mean = colMeans(rho), lo = q[, 1], hi = q[, 2],
             null_mean = colMeans(null), null_lo = qn[, 1], null_hi = qn[, 2])
}

# Heading autocorrelation centred on each animal's mean resultant vector,
# with a bootstrap over animals.
hac_heading_acf <- function(study, df, lags = HAC_LAGS[[study]],
                            n_boot = HAC_N_BOOT, seed = HAC_SEED) {
  u <- exp(1i * df[[HAC_STUDIES[study, "heading"]]])
  unit <- hac_unit(df)
  animal <- match(unit, unique(unit))
  n_animal <- max(animal)
  centre <- as.vector(tapply(u, animal, mean))
  e <- u - centre[animal]
  den <- as.vector(tapply(Mod(e)^2, animal, sum))
  num <- t(sapply(lags, function(k) {
    p <- hac_lag_pairs(df, k)
    s <- numeric(n_animal)
    v <- tapply(Re(e[p$i] * Conj(e[p$j])), animal[p$i], sum)
    s[as.integer(names(v))] <- v
    s
  }))
  if (length(lags) == 1L) num <- matrix(num, nrow = 1L)
  point <- rowSums(num) / sum(den)
  set.seed(seed)
  boot <- sapply(seq_len(n_boot), function(b) {
    pick <- sample.int(n_animal, n_animal, replace = TRUE)
    rowSums(num[, pick, drop = FALSE]) / sum(den[pick])
  })
  if (length(lags) == 1L) boot <- matrix(boot, nrow = 1L)
  q <- hac_quantiles(t(boot))
  data.frame(lag = lags, separation = lags * HAC_STUDIES[study, "spacing"],
             mean = point, lo = q[, 1], hi = q[, 2])
}

# 1 + 2 sum_k rho_k over the lags given, and its square root.
hac_design_effect <- function(rho) {
  d <- 1 + 2 * sum(rho)
  c(design_effect = d, interval_factor = sqrt(d))
}

# ----------------------------------------------------------------------
# Estimates on all steps and on thinned steps
# ----------------------------------------------------------------------
HAC_BAT_LABELS <- c("eye cover", "+ magnet", "+ anosmia")
HAC_ZEBRA_KAPPA_TERMS <- c(Approach = "approach", SpeedZ = "speed",
  NeighborSpeedZ = "neighbor speed", DistanceZ = "distance", AlignmentZ = "alignment",
  "Approach:SpeedZ" = "approach × speed",
  "Approach:NeighborSpeedZ" = "appr. × nbr speed",
  "Approach:DistanceZ" = "appr. × distance",
  "Approach:AlignmentZ" = "appr. × alignment")

hac_deg <- function(x) wrap(x) * 180 / pi

# The effects of the thinning figure: a list of (label, kind, draws); kind
# is "kappa" (link scale), "mu" (degrees) or "sd".
hac_effects <- function(study, fit) {
  d <- as.data.frame(posterior::as_draws_df(fit))
  out <- list()
  add <- function(label, kind, x) out[[length(out) + 1L]] <<- list(label = label, kind = kind,
                                                                   draws = as.numeric(x))
  if (study == "locust_alignment") {
    for (t in list(c("order", "t_order"), c("density", "t_density"),
                   c("density × order", "t_density:t_order"))) {
      add(paste0("κ: ", t[1]), "kappa", d[[paste0("b_kappa_", t[2])]])
      add(paste0("μ: ", t[1]), "mu", hac_deg(d[[paste0("b_", t[2])]]))
    }
    add("σ: individual κ", "sd", d[["sd_animal_id__kappa_Intercept"]])
  } else if (study == "locust_decision") {
    # mode 1 is the component whose population direction is smaller (the
    # model's own ordering, first_component)
    m1 <- wrap(d$b_popone_Intercept)
    m2 <- wrap(d$b_poptwo_Intercept)
    first <- m1 <= m2
    pick <- function(a, b, mode) if (mode == 1) ifelse(first, a, b) else ifelse(first, b, a)
    for (m in 1:2) add(sprintf("κ, mode %d", m), "kappa",
                       pick(d$b_kappa_Intercept, d$b_kappatwo_Intercept, m))
    for (m in 1:2) add(sprintf("κ SD, mode %d", m), "kappa",
                       pick(d$sd_animal__kappa_Intercept, d$sd_animal__kappatwo_Intercept, m))
    for (m in 1:2) add(sprintf("μ, mode %d", m), "mu", hac_deg(pick(m1, m2, m)))
  } else if (study == "bat_homing") {
    for (c in 1:3) add(paste0("κ: ", HAC_BAT_LABELS[c]), "kappa",
                       d[[paste0("b_kappa_treat", c + 1L)]])
    for (c in 1:3) add(paste0("p(oriented): ", HAC_BAT_LABELS[c]), "kappa",
                       d[[paste0("b_pgoal_treat", c + 1L)]])
    for (c in 1:3) add(paste0("μ: ", HAC_BAT_LABELS[c]), "mu",
                       hac_deg(d[[paste0("b_mutreat_treat", c + 1L)]]))
    add("σ: tag κ", "sd", d[["sd_tag__kappa_Intercept"]])
    add("σ: tag p", "sd", d[["sd_tag__pgoal_Intercept"]])
  } else if (study == "zebra_group_escape") {
    for (t in names(HAC_ZEBRA_KAPPA_TERMS))
      add(paste0("κ: ", HAC_ZEBRA_KAPPA_TERMS[[t]]), "kappa", d[[paste0("b_kappa_", t)]])
    add("μ: approach", "mu", hac_deg(d[["b_beta0_Approach"]]))
  } else {
    stop("no effects for ", study)
  }
  out
}

hac_summary <- function(draws, kind, prob = HAC_PROB) {
  a <- (1 - prob) / 2
  if (kind == "mu") {
    centre <- atan2(mean(sin(draws * pi / 180)), mean(cos(draws * pi / 180))) * 180 / pi
    rel <- wrap((draws - centre) * pi / 180) * 180 / pi
    q <- quantile(rel, c(a, 1 - a), names = FALSE)
    return(c(mean = centre, lo = centre + q[1], hi = centre + q[2], sd = sqrt(mean((rel - mean(rel))^2))))
  }
  q <- quantile(draws, c(a, 1 - a), names = FALSE)
  c(mean = mean(draws), lo = q[1], hi = q[2], sd = sqrt(mean((draws - mean(draws))^2)))
}

# Mean, interval and SD of every effect in each fit of `fits` (a named list:
# "All steps", "Every 2nd step", ...), one row per effect and fit.
hac_effect_table <- function(study, fits) {
  do.call(rbind, lapply(names(fits), function(f) {
    do.call(rbind, lapply(hac_effects(study, fits[[f]]), function(e) {
      s <- hac_summary(e$draws, e$kind)
      data.frame(study = study, fit = f, effect = e$label, kind = e$kind,
                 mean = s[["mean"]], lo = s[["lo"]], hi = s[["hi"]], sd = s[["sd"]])
    }))
  }))
}

# Posterior SD of each thinned fit over the full fit's, per effect.
hac_sd_ratios <- function(table, full = "All steps") {
  base <- table[table$fit == full, c("study", "effect", "kind", "sd")]
  names(base)[4] <- "sd_full"
  out <- merge(table[table$fit != full, ], base, by = c("study", "effect", "kind"))
  out$ratio <- out$sd / out$sd_full
  out[, c("study", "effect", "kind", "fit", "ratio")]
}

# ----------------------------------------------------------------------
# Model comparisons
# ----------------------------------------------------------------------
# Delta ELPD = sum(a - b) with its SE over steps (the usual PSIS-LOO SE)
# and over animals (pointwise differences summed within each animal first).
hac_se_by_animal <- function(elpd_a, elpd_b, animal) {
  d <- elpd_a - elpd_b
  per_animal <- as.vector(tapply(d, as.character(animal), sum))
  n <- length(d)
  m <- length(per_animal)
  data.frame(animals = m, delta_elpd = sum(d), se_step = sqrt(n * var(d)),
             se_animal = sqrt(m * var(per_animal)))
}

# The study notebooks' own pointwise PSIS-LOO (explicit_loo in
# locust_decision/posthoc.R and bat_homing/posthoc.R), each sourced into its
# own environment because the two helpers share a name.
hac_study_env <- function(file) {
  env <- new.env(parent = globalenv())
  sys.source(file, envir = env)
  env
}

hac_mixture_se_rows <- function(df, bimodal, unimodal, repo_root) {
  env <- hac_study_env(file.path(repo_root, "notebooks_r", "locust_decision", "posthoc.R"))
  env$df <- df
  env$animal_grid <- data.frame(animal = factor(levels(df$animal), levels = levels(df$animal)))
  env$num_individuals <- nlevels(df$animal)
  bi <- env$explicit_loo(env$extract_state(bimodal), bimodal = TRUE)
  uni <- env$explicit_loo(env$extract_state(unimodal, bimodal = FALSE), bimodal = FALSE)
  cbind(data = "Locust mixture", subset = "Bimodal vs unimodal",
        hac_se_by_animal(bi$pointwise[, "elpd_loo"], uni$pointwise[, "elpd_loo"],
                         hac_unit(df)))
}

HAC_BAT_TREATMENTS <- c("Control", "Eye cover", "+ Magnet", "+ Anosmia")

hac_bat_se_rows <- function(df, vmu, vm, repo_root) {
  env <- hac_study_env(file.path(repo_root, "notebooks_r", "bat_homing", "posthoc.R"))
  env$df_track <- df
  a <- env$explicit_loo(vmu, mixture = TRUE)$pointwise[, "elpd_loo"]
  b <- env$explicit_loo(vm)$pointwise[, "elpd_loo"]
  unit <- hac_unit(df)
  rows <- list(cbind(data = "Bats", subset = "Total", hac_se_by_animal(a, b, unit)))
  for (c in seq_along(HAC_BAT_TREATMENTS)) {
    keep <- as.integer(df$treatment) == c
    rows[[c + 1L]] <- cbind(data = "Bats", subset = HAC_BAT_TREATMENTS[c],
                            hac_se_by_animal(a[keep], b[keep], unit[keep]))
  }
  do.call(rbind, rows)
}

hac_se_table <- function(rows) {
  rows$ratio <- rows$delta_elpd / rows$se_animal
  rows$inflation <- rows$se_animal / rows$se_step
  rows
}
