# Correlated steps: the statistics of the appendix.
#
# Sourced by notebooks_r/correlated_steps/correlated_steps.ipynb.
# R twin of notebooks/correlated_steps/posthoc.py:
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
#   density-order ranking (direction_agreement_comparison of
#   locust_marching/direction_agreement.R)
#   and the step-level PSIS-LOO SE recomputed with the animal as the unit;
# * turning-angle correlation: the Pearson correlation between the sines of
#   successive turns, along a step-length sweep against shuffled turns
#   (hac_step_length_sweep), and side by side with the other measures against
#   shuffled turns and headings (hac_metric_comparison).

HAC_N_DRAWS <- 300L
HAC_N_PERMUTATIONS <- 200L
HAC_N_BOOT <- 1000L
HAC_PROB <- 0.90
HAC_SEED <- 2026L
HAC_LAGS <- list(locust_marching = 1:10, locust_decision = 1:10, bat_homing = 1:30,
                 zebra_group_escape = 1:10, beetle_light_pollution = 1:5)

hac_draw_ids <- function(fit, n = HAC_N_DRAWS) {
  total <- posterior::ndraws(if (is.null(fit$draws)) fit else fit$draws)
  unique(round(seq(1, total, length.out = min(n, total))))
}

hac_dpar <- function(fit, df, dpar, ids) {
  brms::posterior_linpred(fit, newdata = df, dpar = dpar, transform = TRUE,
                          draw_ids = ids)
}

# E[u_t] as a complex matrix (draws x steps) under `fit` on table `df`.
hac_expected_vectors <- function(study, fit, df, n_draws = HAC_N_DRAWS) {
  ids <- hac_draw_ids(fit, n_draws)
  if (study == "locust_marching") {
    # each locust's own mean direction and concentration
    p <- direction_agreement_fitted(fit, df, ids)
    return(resultant_length_from_concentration(p$kappa) * exp(1i * p$mu))
  }
  g <- function(dpar) hac_dpar(fit, df, dpar, ids)
  if (study == "locust_decision") {
    w <- plogis(g("eta"))
    return(w * resultant_length_from_concentration(g("kappa")) * exp(1i * g("mu")) +
             (1 - w) * resultant_length_from_concentration(g("kappatwo")) * exp(1i * g("mutwo")))
  }
  e <- resultant_length_from_concentration(g("kappa")) * exp(1i * g("mu"))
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
# The coefficients of the full zebra model: the name in brms and the label.
HAC_ZEBRA_COEFFICIENTS <- c(
  logKappaNeighbor_Approach = "κ_neighbor: approach",
  logKappaNeighbor_FocalSpeed = "κ_neighbor: focal speed",
  logKappaNeighbor_NeighborAlignment = "κ_neighbor: neighbor alignment",
  logKappaNeighbor_NeighborSpeed = "κ_neighbor: neighbor speed",
  logKappaNeighbor_NeighborDistance = "κ_neighbor: neighbor distance",
  "logKappaNeighbor_Approach:FocalSpeed" = "κ_neighbor: approach × focal speed",
  "logKappaNeighbor_Approach:NeighborAlignment" = "κ_neighbor: approach × alignment",
  "logKappaNeighbor_Approach:NeighborSpeed" = "κ_neighbor: approach × neighbor speed",
  "logKappaNeighbor_Approach:NeighborDistance" = "κ_neighbor: approach × distance",
  logKappaPrevious_Approach = "κ_previous: approach",
  logKappaPrevious_FocalSpeed = "κ_previous: focal speed",
  "logKappaPrevious_Approach:FocalSpeed" = "κ_previous: approach × focal speed",
  logKappaGroup_FocalSpeed = "κ_group: focal speed")

hac_deg <- function(x) wrap_pi(x) * 180 / pi

# The effects of the thinning figure: a list of (label, kind, draws); kind
# is "kappa" (link scale), "mu" (degrees) or "sd".
hac_effects <- function(study, fit) {
  d <- as.data.frame(posterior::as_draws_df(if (study == "locust_marching") fit$draws else fit))
  out <- list()
  add <- function(label, kind, x) out[[length(out) + 1L]] <<- list(label = label, kind = kind,
                                                                   draws = as.numeric(x))
  if (study == "locust_marching") {
    # kappa: the concentration of a locust's headings around its own mean
    # direction; kappa_mu: the between-individual concentration
    labels <- c(t_order = "order", t_density = "density", "t_density:t_order" = "density × order")
    for (s in list(c("κ", "kappa_slope"), c("κ_μ", "kmu_slope")))
      for (t in names(labels))
        add(paste0(s[1], ": ", labels[[t]]), "kappa",
            d[[sprintf("%s[%d]", s[2], match(t, fit$data$terms))]])
    add("μ: population", "mu", hac_deg(d[["mu"]]))
    add("σ: individual κ", "sd", d[["sigma"]])
  } else if (study == "locust_decision") {
    # component 1 is the one whose population direction is smaller (the
    # model's own ordering, first_component)
    m1 <- wrap_pi(d$b_popone_Intercept)
    m2 <- wrap_pi(d$b_poptwo_Intercept)
    first <- m1 <= m2
    pick <- function(a, b, mode) if (mode == 1) ifelse(first, a, b) else ifelse(first, b, a)
    for (m in 1:2) add(sprintf("κ, component %d", m), "kappa",
                       pick(d$b_kappa_Intercept, d$b_kappatwo_Intercept, m))
    for (m in 1:2) add(sprintf("κ SD, component %d", m), "kappa",
                       pick(d$sd_animal__kappa_Intercept, d$sd_animal__kappatwo_Intercept, m))
    for (m in 1:2) add(sprintf("μ, component %d", m), "mu", hac_deg(pick(m1, m2, m)))
  } else if (study == "bat_homing") {
    for (c in 1:3) add(paste0("κ: ", HAC_BAT_LABELS[c]), "kappa",
                       d[[paste0("b_kappa_treat", c + 1L)]])
    for (c in 1:3) add(paste0("p(directed): ", HAC_BAT_LABELS[c]), "kappa",
                       d[[paste0("b_pgoal_treat", c + 1L)]])
    for (c in 1:3) add(paste0("μ: ", HAC_BAT_LABELS[c]), "mu",
                       hac_deg(d[[paste0("b_mutreat_treat", c + 1L)]]))
    add("σ: tag κ", "sd", d[["sd_tag__kappa_Intercept"]])
    add("σ: tag p", "sd", d[["sd_tag__pgoal_Intercept"]])
  } else if (study == "zebra_group_escape") {
    for (t in names(HAC_ZEBRA_COEFFICIENTS))
      add(HAC_ZEBRA_COEFFICIENTS[[t]], "kappa", d[[paste0("b_", t)]])
  } else {
    stop("no effects for ", study)
  }
  out
}

hac_summary <- function(draws, kind, prob = HAC_PROB) {
  a <- (1 - prob) / 2
  if (kind == "mu") {
    centre <- atan2(mean(sin(draws * pi / 180)), mean(cos(draws * pi / 180))) * 180 / pi
    rel <- wrap_pi((draws - centre) * pi / 180) * 180 / pi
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

# The parameters of hac_effects() in words, by study and start of the name.
HAC_PARAMETER_GROUPS <- list(
  locust_marching = c("κ_μ:" = "Effects of order and density on κ_μ, between individuals",
                      "κ:" = "Effects of order and density on κ, within individuals",
                      "μ:" = "Mean direction of the population",
                      "σ:" = "Differences between individuals in κ (SD)"),
  locust_decision = c("κ SD" = "Differences between individuals in κ (SD)",
                      "κ," = "Concentration κ of each component",
                      "μ," = "Mean direction of each component"),
  bat_homing = c("κ:" = "Effects of the treatments on κ",
                 "p(directed):" = "Effects of the treatments on the mixture weight, p(directed)",
                 "μ:" = "Effects of the treatments on the mean direction",
                 "σ:" = "Differences between individuals (SD)"),
  zebra_group_escape = c(
    "κ_neighbor:" = "Effects of the approach and the other predictors on κ_neighbor",
    "κ_previous:" = "Effects of the approach and the other predictors on κ_previous",
    "κ_group:" = "Effects of the approach and the other predictors on κ_group"))

hac_parameter_group <- function(study, effect) {
  groups <- HAC_PARAMETER_GROUPS[[study]]
  unname(groups[startsWith(effect, names(groups))][1])
}

# hac_sd_ratios() of one thinned fit, as the smallest and largest ratio in each
# group of parameters.
hac_sd_ratio_table <- function(table, fit = "Every 2nd step") {
  ratios <- hac_sd_ratios(table)
  ratios <- ratios[ratios$fit == fit, ]
  ratios$study <- as.character(ratios$study)
  ratios$parameters <- mapply(hac_parameter_group, ratios$study, as.character(ratios$effect))
  rows <- split(ratios, list(ratios$parameters, factor(ratios$study, names(HAC_PARAMETER_GROUPS))),
                drop = TRUE)
  out <- do.call(rbind, lapply(rows, function(r)
    data.frame(study = HAC_STUDIES[r$study[1], "title"], parameters = r$parameters[1],
               "smallest ratio" = round(min(r$ratio), 2),
               "largest ratio" = round(max(r$ratio), 2), check.names = FALSE)))
  rownames(out) <- NULL
  out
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
  cbind(data = "Locust mixture", subset = "Total",
        hac_se_by_animal(bi$pointwise[, "elpd_loo"], uni$pointwise[, "elpd_loo"], hac_unit(df)))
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

# ----------------------------------------------------------------------
# Turning-angle correlation, its two nulls, the step-length sweep and the
# comparison of the measures (posthoc.py: turning_angle_correlation,
# shuffle_headings, shuffle_turns, turning_nulls, step_length_sweep,
# metric_comparison).
# ----------------------------------------------------------------------

# Step lengths of the sweep, in each study's unit.
HAC_STEP_LENGTHS <- list(
  locust_marching = 1:15, locust_decision = 1:15,
  zebra_group_escape = c(1, 2, 3, 4, 5, 6, 7.5, 10, 15),
  bat_homing = c(10, 15, 20, 25, 30, 40, 50, 60, 80, 100, 120, 150, 200))
HAC_SWEEP_STUDIES <- c("locust_marching", "locust_decision", "zebra_group_escape",
                       "bat_homing")
# Density (animals per m^2) of the comparison across the order treatments.
HAC_COMPARISON_DENSITY <- 64
HAC_METRICS <- c(resultant = "Mean resultant length",
                 plain = "Heading correlation",
                 centred = "Heading autocorrelation (centered per individual)",
                 turning = "Turning-angle correlation")

# Each step's direction of travel in a fixed frame (radians): the
# rediscretized direction for the locusts, the compass heading for the
# zebras and the step bearing for the bats (their model response is
# goal-relative, which would add the change in the goal bearing to every turn).
hac_step_headings <- function(study, df) {
  switch(study,
         locust_marching = , locust_decision = df$direction,
         zebra_group_escape = df$Heading,
         bat_homing = df$step_bearing,
         stop("no step headings for ", study))
}

hac_animal_index <- function(df) {
  unit <- hac_unit(df)
  match(unit, unique(unit))
}

# A turn is the wrapped difference between the headings of two successive
# steps of a run; two turns are successive when they share their middle step.
# Returns the pairs (a, b) of rows whose turns are successive, and the turns.
hac_turn_pairs <- function(df, h) {
  p <- hac_lag_pairs(df, 1)
  turn <- rep(NA_real_, nrow(df))
  turn[p$j] <- wrap_pi(h[p$j] - h[p$i])
  keep <- is.finite(turn[p$i]) & is.finite(turn[p$j])
  list(a = p$i[keep], b = p$j[keep], turn = turn)
}

hac_pearson <- function(n, sx, sy, sxx, syy, sxy) {
  (sxy - sx * sy / n) / sqrt((sxx - sx^2 / n) * (syy - sy^2 / n))
}

# Per-animal sums of the Pearson correlation of the sines of successive turns.
hac_turning_sums <- function(df, h, animal = hac_animal_index(df)) {
  tp <- hac_turn_pairs(df, h)
  x <- sin(tp$turn[tp$a])
  y <- sin(tp$turn[tp$b])
  m <- max(animal)
  a <- animal[tp$a]
  sapply(list(rep(1, length(x)), x, y, x * x, y * y, x * y),
         function(w) tabulate_sum(a, w, m))
}

tabulate_sum <- function(index, w, m) {
  out <- numeric(m)
  v <- rowsum(w, index)
  out[as.integer(rownames(v))] <- v[, 1]
  out
}

hac_turning_r <- function(df, h) {
  tp <- hac_turn_pairs(df, h)
  stats::cor(sin(tp$turn[tp$a]), sin(tp$turn[tp$b]))
}

# Each animal's headings permuted among its own steps: every animal keeps
# its headings, and so how directed it is, but loses any order among them.
hac_shuffle_headings <- function(df, h, animal = hac_animal_index(df)) {
  out <- h
  out[order(animal)] <- h[order(animal, stats::runif(length(h)))]
  out
}

# Headings rebuilt from each animal's turns permuted among its own steps:
# every chain of successive steps keeps its first heading and the animal
# keeps its turns, but successive turns are independent.
hac_shuffle_turns <- function(df, h, animal = hac_animal_index(df)) {
  n <- length(h)
  p <- hac_lag_pairs(df, 1)
  turn <- numeric(n)
  has <- logical(n)
  turn[p$j] <- wrap_pi(h[p$j] - h[p$i])
  has[p$j] <- TRUE
  idx <- which(has)
  turn[idx[order(animal[idx])]] <- turn[idx[order(animal[idx], stats::runif(length(idx)))]]
  seq_rows <- order(df$run, df$pos)
  chain <- cumsum(!has[seq_rows])
  start <- h[seq_rows][!has[seq_rows]]
  steps <- ifelse(has[seq_rows], turn[seq_rows], 0)
  out <- numeric(n)
  out[seq_rows] <- wrap_pi(start[chain] + ave(steps, chain, FUN = cumsum))
  out
}

# The turning-angle correlation of `study` at each step length, averaged over
# ten starting points of every track (step_length_correlation() in
# R/autocorrelation.R), with the null in which each animal's turns are shuffled.
# No model. The step lengths run in forked workers (hac_lapply), and each sets
# its own seed.
hac_step_length_sweep <- function(study, lengths = HAC_STEP_LENGTHS[[study]]) {
  rows <- hac_lapply(lengths, function(length) {
    t <- hac_trajectories(study, length)
    r <- step_length_correlation(t$tracks, t$step_length, n_draws = HAC_N_BOOT, prob = HAC_PROB,
                                 seed = HAC_SEED)
    data.frame(study = study, step_length = length, turning = r$r, turning_lo = r$lo,
               turning_hi = r$hi, turn_pairs = round(r$pairs), animals = r$individuals,
               turns_null = r$null_mean, turns_null_lo = r$null_lo, turns_null_hi = r$null_hi)
  }, cores = min(hac_cores(), length(lengths)), preschedule = FALSE)
  do.call(rbind, rows)
}

# Per-animal sums from which the four HAC_METRICS at lag 1 are computed.
hac_metric_sums <- function(df, h, animal = hac_animal_index(df)) {
  m <- max(animal)
  u <- exp(1i * h)
  centre <- complex(real = tabulate_sum(animal, Re(u), m),
                    imaginary = tabulate_sum(animal, Im(u), m)) / tabulate(animal, m)
  p <- hac_lag_pairs(df, 1)
  e <- u - centre[animal]
  list(resultant = Mod(centre), count = rep(1, m),
       plain_num = tabulate_sum(animal[p$i], cos(h[p$i] - h[p$j]), m),
       plain_den = tabulate(animal[p$i], m),
       centred_num = tabulate_sum(animal[p$i], Re(e[p$i] * Conj(e[p$j])), m),
       centred_den = tabulate_sum(animal, Mod(e)^2, m),
       turning = hac_turning_sums(df, h, animal))
}

hac_metrics_from <- function(s, pick = seq_along(s$count)) {
  c(resultant = sum(s$resultant[pick]) / sum(s$count[pick]),
    plain = sum(s$plain_num[pick]) / sum(s$plain_den[pick]),
    centred = sum(s$centred_num[pick]) / sum(s$centred_den[pick]),
    turning = do.call(hac_pearson, as.list(colSums(s$turning[pick, , drop = FALSE]))))
}

# Within-animal concentration and three measures of the correlation between successive
# steps (HAC_METRICS, lag 1) for each group of `df` by `by`, with a HAC_PROB
# bootstrap interval over animals and the mean and HAC_PROB range of a null
# in which each animal's headings are permuted among its steps (and, for
# the turning-angle correlation, one in which its turns are, turns_null_*).
hac_metric_comparison <- function(df, heading = "direction", by = "order",
                                  n_perm = HAC_N_PERMUTATIONS, n_boot = HAC_N_BOOT,
                                  seed = HAC_SEED) {
  set.seed(seed)
  a <- (1 - HAC_PROB) / 2
  q <- function(x) quantile(x, c(a, 1 - a), names = FALSE)
  do.call(rbind, lapply(sort(unique(df[[by]])), function(level) {
    g <- df[df[[by]] == level, , drop = FALSE]
    rownames(g) <- NULL
    h <- g[[heading]]
    animal <- hac_animal_index(g)
    s <- hac_metric_sums(g, h, animal)
    point <- hac_metrics_from(s)
    m <- max(animal)
    boot <- sapply(seq_len(n_boot), function(b)
      hac_metrics_from(s, sample.int(m, m, replace = TRUE)))
    null <- sapply(seq_len(n_perm), function(p)
      hac_metrics_from(hac_metric_sums(g, hac_shuffle_headings(g, h, animal), animal)))
    turns <- vapply(seq_len(n_perm), function(p)
      hac_turning_r(g, hac_shuffle_turns(g, h, animal)), numeric(1))
    out <- data.frame(level = level, metric = names(HAC_METRICS), label = unname(HAC_METRICS),
                      value = point, lo = apply(boot, 1, q)[1, ], hi = apply(boot, 1, q)[2, ],
                      null_mean = rowMeans(null), null_lo = apply(null, 1, q)[1, ],
                      null_hi = apply(null, 1, q)[2, ], animals = m, steps = nrow(g),
                      turns_null_mean = NA_real_, turns_null_lo = NA_real_,
                      turns_null_hi = NA_real_, row.names = NULL)
    tr <- out$metric == "turning"
    out[tr, c("turns_null_mean", "turns_null_lo", "turns_null_hi")] <-
      as.list(c(mean(turns), q(turns)))
    names(out)[1] <- by
    out
  }))
}

# ---------------------------------------------------------------------
# Notebook tables
# ---------------------------------------------------------------------

# One row per study: the distance between successive steps, the steps, animals
# and unbroken runs of steps, and the pairs of successive steps.
hac_study_table <- function(tables) {
  do.call(rbind, lapply(names(tables), function(k) {
    df <- tables[[k]]
    spacing <- paste(HAC_STUDIES[k, "spacing"], HAC_STUDIES[k, "unit"])
    data.frame(study = HAC_STUDIES[k, "title"],
               "distance between steps" = sub("^1 trials$", "1 trial", spacing),
               steps = nrow(df), animals = length(unique(hac_unit(df))),
               runs = length(unique(df$run)),
               "pairs of successive steps" = length(hac_lag_pairs(df, 1)$i),
               check.names = FALSE)
  }))
}

# hac_metric_comparison() as text, one row per order treatment: each
# correlation with its headings-shuffled null mean (and the turns-shuffled
# one for the turning-angle correlation).
hac_metric_comparison_table <- function(comparison) {
  cell <- ifelse(comparison$metric == "resultant", sprintf("%.2f", comparison$value),
    paste0(sprintf("%.2f (shuffled headings %.2f", comparison$value, comparison$null_mean),
           ifelse(comparison$metric == "turning",
                  sprintf(", turns %.2f", comparison$turns_null_mean), ""), ")"))
  wide <- reshape(data.frame(order = comparison$order, label = comparison$label, cell = cell),
                  idvar = "order", timevar = "label", direction = "wide")
  names(wide) <- sub("^cell[.]", "", names(wide))
  wide[, c("order", unname(HAC_METRICS))]
}

# Each study's step length and the turning-angle correlation at this length (90%
# interval), against the shortest step in the range of shuffled turns.
hac_first_null_step_table <- function(sweeps) {
  do.call(rbind, lapply(names(sweeps), function(k) {
    t <- sweeps[[k]]
    unit <- HAC_STUDIES[k, "unit"]
    used <- t[t$step_length == HAC_STUDIES[k, "spacing"], ]
    data.frame(study = HAC_STUDIES[k, "title"],
               "step length in the study" = paste(used$step_length, unit),
               "turning-angle correlation at this length" =
                 hac_interval_text(used$turning, used$turning_lo, used$turning_hi),
               "shortest step in the range of shuffled turns" =
                 paste(min(t$step_length[t$turning <= t$turns_null_hi]), unit),
               check.names = FALSE)
  }))
}

hac_interval_text <- function(m, lo, hi) sprintf("%.2f [%.2f, %.2f]", m, lo, hi)

# Autocorrelation of successive steps in every study, with 90% intervals: what
# the model leaves, its range for shuffled steps, and the headings around each
# animal's mean direction.
hac_lag1_table <- function(acf) {
  do.call(rbind, lapply(names(acf), function(k) {
    r <- acf[[k]]$residual[1, ]
    h <- acf[[k]]$heading[1, ]
    data.frame(study = HAC_STUDIES[k, "title"],
               "left by the model" = hac_interval_text(r$mean, r$lo, r$hi),
               "left by the model, steps shuffled" =
                 hac_interval_text(r$null_mean, r$null_lo, r$null_hi),
               "headings around each animal's mean" = hac_interval_text(h$mean, h$lo, h$hi),
               check.names = FALSE)
  }))
}

# hac_gates() of several fits, with the columns in words.
hac_sampling_table <- function(gates) {
  data.frame(fit = gates$fit, divergences = gates$divergences,
             "highest R-hat" = round(gates$max_rhat, 4),
             "lowest bulk ESS" = round(gates$min_ess_bulk),
             "lowest tail ESS" = round(gates$min_ess_tail), check.names = FALSE)
}

# hac_se_table() with its columns in words.
hac_standard_error_table <- function(se) {
  data.frame(data = se$data, subset = se$subset, animals = se$animals,
             "ELPD difference" = round(se$delta_elpd, 1),
             "SE across steps" = round(se$se_step, 1),
             "SE across animals" = round(se$se_animal, 1),
             "difference / SE across animals" = round(se$ratio, 1),
             "SE across animals / SE across steps" = round(se$inflation, 1),
             check.names = FALSE)
}

# The ELPD differences of the density-order models, one column per fit of
# `group_loo` (a named list of direction_agreement_comparison()$table).
hac_group_loo_table <- function(group_loo) {
  models <- group_loo[[1]]$model
  out <- data.frame(model = unname(HAC_MODEL_LABELS[models]))
  for (fit in names(group_loo)) {
    t <- group_loo[[fit]][match(models, group_loo[[fit]]$model), ]
    out[[paste0(fit, ": ELPD difference")]] <- round(t$delta_elpd, 1)
    out[[paste0(fit, ": SE")]] <- round(t$se_delta_elpd, 1)
  }
  out
}
