# Bats (Goldshtein): post-fit computation.
#
# Sourced by notebooks_r/bat_homing/bat_homing.ipynb. The parameter tables and
# predictive densities of the four models, their comparisons, the summaries of
# the mixture, the simulated bearings of the model checks, and the directedness
# along the flights. data.R makes the table of steps, models.R has the priors
# and loads the fits, and plots.R draws the figures.

# NUTS divergences, then circular R-hat for the angular parameters and
# linear R-hat for the rest, all below 1.01, and bulk and tail ESS above 400 (the
# quick budget relaxes ESS on per-animal offsets); stops if a gate fails.
bat_diagnose_fit <- function(fit, angular = character(), parameters = NULL,
  quick = Sys.getenv("UNWRAP_R_QUICK") == "1") {
  summary_frame <- diagnose_fit(fit, angular, parameters)
  stopifnot(isTRUE(attr(summary_frame, "divergences") == 0))
  stopifnot(all(is.finite(summary_frame$rhat)), all(summary_frame$rhat < 1.01),
    all(is.finite(summary_frame$ess_bulk)), all(is.finite(summary_frame$ess_tail)))
  ess <- pmin(summary_frame$ess_bulk, summary_frame$ess_tail)
  if (quick) {
    # Smoke gate for the quick budget: the population-level
    # parameters (b_*, sd_*, kmu_*) keep the strict ESS > 400
    # standard, while per-animal offsets (r_*) may sit as low as ~100
    # ESS per chain for small tags; a shortfall that spreads beyond a
    # handful of animals still fails. The full budget keeps the strict
    # standard on every parameter.
    population <- !grepl("^r_", summary_frame$parameter)
    stopifnot(all(ess[population] > 400),
      all(ess[!population] > 200),
      sum(ess < 400) <= 5L)
  } else {
    stopifnot(all(ess > 400))
  }
  summary_frame
}

theta_grid <- seq(0, 2 * pi, length.out = 360)
KAPPA_UNIFORM <- 1e-6
# Preserve the source post-hoc helpers' near-uniform proxy in display/PPC
# summaries. The fitted mixture likelihood and responsibilities use the
# exact uniform-circle density, as in Python c53 and the responsibility helper.

kde_vm <- function(y, theta = theta_grid, kappa = 30) {
  # Matrix form of the grid-point averages: exp(vonmises_logpdf(t, y, kappa))
  # = exp(kappa*cos(t - y)) / (2*pi*I0(kappa)); rowMeans takes the mean
  # over the observations at each grid point, as the vapply did.
  rowMeans(exp(kappa * cos(outer(theta, y, `-`))) /
    (2 * pi * besselI(kappa, 0, expon.scaled = FALSE)))
}

response_parameters <- function(fit, newdata, mixture = FALSE,
                                population = FALSE, draw_ids = NULL) {
  # brms returns [draws x grid]; transpose explicitly to [grid x draws].
  get_lp <- function(dpar = NULL, nlpar = NULL, transform = FALSE) {
    t(posterior_linpred(fit, newdata = newdata, dpar = dpar, nlpar = nlpar,
      transform = transform, re_formula = if (population) NA else NULL,
      draw_ids = draw_ids))
  }
  if (population) {
    # Circular tag vectors are nonlinear population coefficients, so a
    # re_formula alone cannot exclude them. Evaluate the relevant nlpars.
    mu <- if (mixture) get_lp(nlpar = "mu0") + get_lp(nlpar = "mutreat") else get_lp(nlpar = "beta0")
  } else {
    mu <- get_lp(dpar = "mu")
  }
  kappa <- get_lp(dpar = "kappa", transform = TRUE)
  p <- if (mixture) get_lp(dpar = "pgoal", transform = TRUE) else matrix(1, nrow(mu), ncol(mu))
  stopifnot(nrow(mu) == nrow(newdata), identical(dim(mu), dim(kappa)),
            identical(dim(mu), dim(p)), all(kappa > 0), all(p >= 0 & p <= 1))
  list(mu = wrap_pi(mu), kappa = kappa, p = p)
}

explicit_loo <- function(fit, mixture = FALSE) {
  d <- posterior::as_draws_df(fit)
  ll <- matrix(0, nrow = nrow(d), ncol = nrow(df_track))
  for (start in seq.int(1L, nrow(df_track), by = 128L)) {
    ii <- seq.int(start, min(start + 127L, nrow(df_track)))
    block <- df_track[ii, , drop = FALSE]
    par <- response_parameters(fit, block, mixture = mixture)
    y <- matrix(rep(block$HeadingRadians, ncol(par$mu)), nrow = length(ii))
    log_goal <- vonmises_logpdf(y, par$mu, par$kappa)
    if (mixture) {
      a <- log(par$p) + log_goal
      b <- log1p(-par$p) - log(2 * pi)
      maximum <- pmax(a, b)
      log_density <- maximum + log(exp(a - maximum) + exp(b - maximum))
    } else {
      log_density <- log_goal
    }
    ll[, ii] <- t(log_density)
  }
  # Scale each likelihood column before exponentiating; relative_eff is
  # invariant to this scaling. Preserve chain IDs rather than flattening.
  likelihood <- exp(sweep(ll, 2, apply(ll, 2, max), "-"))
  r_eff <- loo::relative_eff(likelihood, chain_id = d[[".chain"]])
  loo::loo(ll, r_eff = r_eff)
}

# The difference in ELPD between two loo objects, with its standard error, in
# total and for each value of `by`.
elpd_difference_by <- function(loo_a, loo_b, by) {
  delta <- loo_a$pointwise[, "elpd_loo"] - loo_b$pointwise[, "elpd_loo"]
  k <- pmax(loo_a$diagnostics$pareto_k, loo_b$diagnostics$pareto_k)
  row <- function(ii, label) data.frame(label = label, n = length(ii),
    delta_elpd = sum(delta[ii]), se_delta_elpd = sqrt(length(ii) * var(delta[ii])),
    pareto_k_max = max(k[ii]))
  groups <- split(seq_along(delta), by)
  do.call(rbind, c(list(row(seq_along(delta), "Total")),
                   Map(row, groups, names(groups)))) |> `rownames<-`(NULL)
}

# Directed-component probability within +/- half_width of the goal (0):
# the shared sector_probability() from R/vonmises.R.
mass_vm <- function(mu, kappa, half_width) sector_probability(mu, kappa, half_width)

# Response quantities of grid row j, one value per posterior draw.
parameter_values <- function(par, j) {
  mu <- par$mu[j, ]
  k <- par$kappa[j, ]
  p <- par$p[j, ]
  f_dir <- exp(vonmises_logpdf(0, mu, k))
  f_unif <- exp(vonmises_logpdf(0, 0, KAPPA_UNIFORM))
  list(mu = mu, p = p, kappa = k, mrl = resultant_length_from_concentration(k),
    dens0_dir = f_dir, dens0_mix = p * f_dir + (1 - p) * f_unif,
    # Goalward probability: the directed component's mass within
    # +/-30 and +/-90 deg of the goal (no mixture weight, no uniform part).
    goal30 = mass_vm(mu, k, half_width = pi / 6),
    goal90 = mass_vm(mu, k, half_width = pi / 2),
    align0 = p * resultant_length_from_concentration(k) * cos(mu) + (1 - p) * resultant_length_from_concentration(KAPPA_UNIFORM))
}

parameter_summary <- function(par, grid) {
  do.call(rbind, lapply(seq_len(nrow(grid)), function(j) {
    values <- parameter_values(par, j)
    do.call(rbind, lapply(names(values), function(q) {
      data.frame(grid[j, , drop = FALSE], quantity = q,
        as.list(interval_row(values[[q]], angular = q == "mu", prob = 0.90)))
    }))
  }))
}

# von Mises(0, kappa) draws by Best and Fisher's (1979) rejection sampler,
# vectorised over n draws that share one kappa.
rvm0 <- function(n, kappa) {
  if (kappa < 1e-8) return(runif(n, -pi, pi))
  tau <- 1 + sqrt(1 + 4 * kappa^2)
  rho <- (tau - sqrt(2 * tau)) / (2 * kappa)
  r <- (1 + rho^2) / (2 * rho)
  out <- numeric(n)
  todo <- seq_len(n)
  while (length(todo)) {
    m <- length(todo)
    z <- cos(pi * runif(m))
    f <- (1 + r * z) / (r + z)
    cc <- kappa * (r - f)
    u2 <- runif(m)
    ok <- (cc * (2 - cc) - u2 > 0) | (log(cc / u2) + 1 - cc >= 0)
    out[todo[ok]] <- sign(runif(sum(ok)) - 0.5) * acos(f[ok])
    todo <- todo[!ok]
  }
  out
}

# Per treatment, the expected value of each quantity for a new bat, with a
# 90% HDI. In each posterior draw, n_new bat offsets are drawn from that
# draw's fitted between-bat distributions (direction offset von Mises with
# concentration kmu_tag, concentration and weight offsets Normal with SDs
# sd_tag__kappa_Intercept and sd_tag__pgoal_Intercept) and the quantity is
# averaged over them, so the interval carries both the uncertainty in the
# treatment terms and the spread between bats: the question a treatment
# comparison asks and leave-one-individual-out scores. The population row
# of parameter_summary() instead sets every bat offset to zero (one bat
# heading straight for the goal, above nearly every real bat), and an
# average over the observed bats describes only those bats, with an
# interval far narrower than any treatment difference the data support.
new_individual_summary <- function(fit, grid, draw_ids, n_new = 500L, prob = 0.90,
                            seed = 123) {
  lp <- function(...) t(posterior_linpred(fit, newdata = grid, re_formula = NA,
    draw_ids = draw_ids, ...))
  mu_pop <- lp(nlpar = "mu0") + lp(nlpar = "mutreat")
  eta_k <- lp(dpar = "kappa")
  eta_p <- lp(dpar = "pgoal")
  d <- posterior::as_draws_df(fit)
  hyper <- as.data.frame(d)[draw_ids, c("kmu_tag", "sd_tag__kappa_Intercept",
    "sd_tag__pgoal_Intercept")]
  set.seed(seed)
  S <- length(draw_ids)
  # One set of new bats per draw, shared by every treatment.
  mu_new <- t(vapply(hyper$kmu_tag, function(k) rvm0(n_new, k), numeric(n_new)))
  zk <- matrix(rnorm(S * n_new), S) * hyper$sd_tag__kappa_Intercept
  zp <- matrix(rnorm(S * n_new), S) * hyper$sd_tag__pgoal_Intercept
  f_unif <- exp(vonmises_logpdf(0, 0, KAPPA_UNIFORM))
  do.call(rbind, lapply(seq_len(nrow(grid)), function(j) {
    mu <- mu_pop[j, ] + mu_new
    k <- softplus(eta_k[j, ] + zk)
    p <- plogis(eta_p[j, ] + zp)
    f_dir <- exp(vonmises_logpdf(0, mu, k))
    values <- list(p = p, kappa = k, mrl = resultant_length_from_concentration(k),
      dens0_dir = f_dir, dens0_mix = p * f_dir + (1 - p) * f_unif,
      align0 = p * resultant_length_from_concentration(k) * cos(mu) + (1 - p) * resultant_length_from_concentration(KAPPA_UNIFORM))
    do.call(rbind, lapply(names(values), function(q) {
      data.frame(treatment = grid$treatment[j], quantity = q,
        as.list(interval_row(rowMeans(values[[q]]), prob = prob)))
    }))
  }))
}

# Posterior directedness with the EXACT uniform-circle background: its
# -log(2*pi) cancels the von Mises density constant, so
# logB = kappa*(cos(y - mu) - 1) - log(besselI(kappa, 0,
# expon.scaled = TRUE)), the same stable log-I0 form as vonmises_logpdf
# (finite at any kappa).
log_evid_ratio <- function(y, mu, kappa) {
  kappa * (cos(y - mu) - 1) - log(besselI(kappa, 0, expon.scaled = TRUE))
}

hist_pdf <- function(y) hist(wrap_pi(y), breaks = bins, plot = FALSE)$density

sim_one_tag <- function(j, d) {
  n <- length(tag_rows[[j]])
  goal <- runif(n) < ppc_par$p[j, d]
  # One n-draw call per component: the draw stream of each call matches
  # the n-scalar-call stream exactly (probed), at a large constant-factor
  # speedup. The two pools are drawn separately rather than interleaved
  # row by row, so replicated steps here are stream-different (though
  # distribution-identical) to the earlier interleaved version.
  gd <- as.numeric(circular::rvonmises(n, vmu(ppc_par$mu[j, d]),
    ppc_par$kappa[j, d], control.circular = vm_ctrl))
  fd <- as.numeric(circular::rvonmises(n, vmu(0), KAPPA_UNIFORM,
    control.circular = vm_ctrl))
  wrap_pi(ifelse(goal, gd, fd))
}

hier_y <- function(ys) {
  selected <- sample.int(length(ys), length(ys), replace = TRUE)
  unlist(lapply(selected, function(j) {
    y <- ys[[j]]
    y[sample.int(length(y), length(y), replace = TRUE)]
  }), use.names = FALSE)
}

band_table <- function(draws, x, treatment, source, kind, equal_tail = FALSE) {
  # draws are [grid x draws]; summarize each grid row independently.
  # Pointwise 90% HDI bands, matching the paper. equal_tail is kept for the
  # notebook's existing calls and no longer switches to quantile bands.
  bounds <- t(apply(draws, 1, linear_hdi, prob = 0.90))
  data.frame(x = x, median = apply(draws, 1, median), low = bounds[, 1],
    high = bounds[, 2], treatment = treatment, source = source, kind = kind)
}
# Panel settings as distances, matching notebooks/bat_homing/figure_core.py.
STEP_LENGTH_M <- 20
LAST_N_STEPS <- as.integer(round(6600 / STEP_LENGTH_M))  # last 6.6 km of path (330 steps)
RECENT_WINDOW <- as.integer(round(600 / STEP_LENGTH_M))  # trailing window W: 600 m (30 steps)

summarize_curve <- function(curve, grid, treatment, tag = NA_character_, hdi_prob = 0.90) {
  valid <- rowSums(is.finite(curve)) == ncol(curve)
  if (!any(valid)) return(NULL)
  z <- curve[valid, , drop = FALSE]
  bounds <- t(apply(z, 1, linear_hdi, hdi_prob))
  data.frame(x = grid[valid], mean = rowMeans(z), low = bounds[, 1], high = bounds[, 2],
    treatment = treatment, tag = tag)
}

# Curves for one view (issue #142). draws is [nrow(df_track) x draws]: the
# per-step posterior directedness, one row per recorded step.
#
# The trailing exponential filter smooth_scores() is the ONLY smoother:
# it runs per animal along RECORDED steps over the animal's full sequence
# (missing rows and tracking gaps reset the history; gap-crossing headings
# keep their raw score but never enter a window). Only then are the
# already-smoothed step scores mapped onto the plotting grid by equal-width
# binning: each joint draw's value in a bin is the plain mean of that
# animal's smoothed steps whose x falls in the bin. Binning is aggregation
# over repeated / nonmonotone x values at the SAME x -- not a decay
# smoother: it fills no bin an animal has no steps in, so unsupported
# ranges and tracking gaps are never bridged and nothing is extrapolated.
# Equal-animal averaging happens per joint draw; grid cells with fewer than
# two contributing animals are dropped; means and intervals are computed
# ACROSS the smoothed joint draws (never of interval endpoints). W defaults
# to RECENT_WINDOW (600 m); window = 1L plots the raw step scores.
make_curves <- function(kind, draws, hdi_prob = 0.90, window = RECENT_WINDOW, bin_width = NULL,
                        min_tags_at_x = 2L) {
  x <- df_track$dist_to_dest_grad_m
  in_window <- rep(TRUE, nrow(df_track))
  if (kind == "steps_from_end") {
    x <- ave(seq_len(nrow(df_track)), df_track$tag,
      FUN = function(ii) (seq_along(ii) - length(ii)) * STEP_LENGTH_M)
    in_window <- x >= -LAST_N_STEPS * STEP_LENGTH_M & x <= 0
  } else if (kind != "distance") {
    stop("kind must be 'distance' or 'steps_from_end'")
  }
  if (is.null(bin_width)) bin_width <- if (kind == "steps_from_end") STEP_LENGTH_M else 250
  if (!(bin_width > 0)) stop("bin_width must be positive")
  gap <- !is.na(df_track$gap_before) & as.logical(df_track$gap_before)
  eligible <- in_window & is.finite(x)
  population <- individual <- list()

  # Per-treatment bin grids (bin centres are the plotting grid), built from
  # eligible rows; smoothing itself ignores the plotting range entirely.
  grids <- list()
  for (t in levels(df_track$treatment)) {
    xs <- x[eligible & df_track$treatment == t]
    if (!length(xs)) next
    lo_edge <- floor(min(xs) / bin_width) * bin_width
    n_bins <- ceiling((max(xs) - lo_edge) / bin_width) + 1L
    grids[[t]] <- list(lo = lo_edge, n = n_bins,
      x_mid = lo_edge + bin_width * (seq_len(n_bins) - 1L),  # bin-start labels
      tot = matrix(0, n_bins, ncol(draws)), cnt = numeric(n_bins))
  }

  # One pass per animal: smooth in recorded-step order, then bin.
  tag_rows <- split(seq_len(nrow(df_track)), droplevels(df_track$tag))
  for (tag in names(tag_rows)) {
    ii <- tag_rows[[tag]]
    t <- as.character(df_track$treatment[ii[1]])
    g <- grids[[t]]
    if (is.null(g)) next
    xs <- x[ii]
    valid <- is.finite(xs) & rowSums(is.finite(draws[ii, , drop = FALSE])) == ncol(draws)
    sm <- smooth_scores(draws[ii, , drop = FALSE], valid, gap[ii], window)
    b <- floor((xs - g$lo) / bin_width) + 1L
    keep <- which(eligible[ii] & valid & b >= 1L & b <= g$n)
    if (!length(keep)) next
    bg <- factor(b[keep], levels = seq_len(g$n))
    cnt <- as.numeric(table(bg))
    rs <- rowsum(sm[keep, , drop = FALSE], group = bg)
    sums <- matrix(0, g$n, ncol(draws))
    sums[match(rownames(rs), as.character(seq_len(g$n))), ] <- as.matrix(rs)
    have <- cnt > 0
    tag_curve <- matrix(NA_real_, g$n, ncol(draws))
    tag_curve[have, ] <- sums[have, , drop = FALSE] / cnt[have]

    individual[[paste(t, tag)]] <- summarize_curve(tag_curve, g$x_mid, t, tag, hdi_prob)
    g$tot[have, ] <- g$tot[have, , drop = FALSE] + tag_curve[have, , drop = FALSE]
    g$cnt[have] <- g$cnt[have] + 1
    grids[[t]] <- g
  }

  # Equal-animal average per joint draw; minimum-two-animal population rule;
  # intervals across draws.
  for (t in names(grids)) {
    g <- grids[[t]]
    if (!any(g$cnt > 0)) next
    curve <- matrix(NA_real_, g$n, ncol(draws))
    have <- g$cnt > 0
    curve[have, ] <- g$tot[have, , drop = FALSE] / g$cnt[have]
    curve[g$cnt < min_tags_at_x, ] <- NA_real_
    population[[t]] <- summarize_curve(curve, g$x_mid, t, hdi_prob = hdi_prob)
  }
  list(population = do.call(rbind, population), individual = do.call(rbind, individual))
}

# --- the four models ----------------------------------------------------
# Every function below takes the fit of any of the four models.

bat_draw <- function(fit, name)
  as.numeric(posterior::extract_variable(posterior::as_draws_array(fit), name))

# Posterior draws of the population parameters: mu, eta_kappa and logit_w are
# [draws x 4], one column per treatment and before the inverse links. An effect
# that treatments share is repeated in their columns, and an effect that the
# model leaves out is zero. logit_w is NULL without a uniform component. The
# names in the fit are in `names`.
bat_population_draws <- function(fit, max_draws = NULL) {
  available <- posterior::variables(posterior::as_draws_array(fit))
  S <- posterior::ndraws(posterior::as_draws_array(fit))
  idx <- if (is.null(max_draws) || S <= max_draws) seq_len(S)
    else round(seq(1, S, length.out = max_draws))
  read <- function(name) if (name %in% available) bat_draw(fit, name)[idx] else NULL
  by_treatment <- function(intercept, effect) {
    draws <- matrix(read(intercept), length(idx), 4L)
    used <- intercept
    for (t in 2:4) {
      name <- intersect(paste0(effect, c(paste0("treat", t), "covered")), available)
      if (length(name)) draws[, t] <- draws[, t] + read(name)
      used <- union(used, name)
    }
    list(draws = draws, names = if (length(used) == 4L)
      c(used[1], paste0(effect, "treat2..4")) else used)
  }
  mixture <- "kmu_tag" %in% available
  mu <- if (!mixture) by_treatment("b_beta0_Intercept", "b_beta0_") else
    if ("mu_pop" %in% available) by_treatment("mu_pop", "none") else
      by_treatment("b_mu0_Intercept",
                   if ("b_mueffect_covered" %in% available) "b_mueffect_" else "b_mutreat_")
  kappa <- by_treatment("b_kappa_Intercept", "b_kappa_")
  w <- if (mixture) by_treatment("b_pgoal_Intercept", "b_pgoal_")
  list(idx = idx, mu = mu$draws, eta_kappa = kappa$draws, logit_w = w$draws,
       direction_sd = read("sd_tag__tagshift_Intercept"), direction_kappa = read("kmu_tag"),
       kappa_sd = read("sd_tag__kappa_Intercept"), w_sd = read("sd_tag__pgoal_Intercept"),
       names = lapply(list(mu = mu, kappa = kappa, w = w), `[[`, "names"))
}

# The population parameters of a model, one row each, as the posterior mean and
# 90% HDI: the parameters of a typical bat (its own offsets at zero) under each
# treatment, and the parameters for the differences between bats, which all
# treatments share. The direction and its SD are in degrees.
bat_population_table <- function(fit, prob = 0.90) {
  draws <- bat_population_draws(fit)
  text <- function(v, digits) sprintf("%.*f (%.*f to %.*f)", digits, v[["mean"]], digits,
                                      v[["low"]], digits, v[["high"]])
  linear <- function(x, digits = 1) text(interval_row(x, prob = prob), digits)
  degrees <- function(x) text(interval_row(x, angular = TRUE, prob = prob) * 180 / pi, 0)
  row <- function(label, values, names) c(label, values, "", paste(names, collapse = " + "))
  shared <- function(label, value, name) c(label, rep("", 4), value, name)
  rows <- list(
    row("Direction relative to the goal, \u03bc (\u00b0)", apply(draws$mu, 2, degrees), draws$names$mu),
    row("Concentration within a bat, \u03ba", apply(softplus(draws$eta_kappa), 2, linear),
        draws$names$kappa),
    if (!is.null(draws$logit_w)) row("Share of directed bearings, \u03c9",
        apply(plogis(draws$logit_w), 2, linear, digits = 2), draws$names$w),
    if (!is.null(draws$direction_sd)) shared("Between bats: SD of the mean directions (\u00b0)",
        linear(draws$direction_sd * 180 / pi, 0), "sd_tag__tagshift_Intercept"),
    if (!is.null(draws$direction_kappa)) shared(
        "Between bats: concentration of the mean directions, \u03ba_\u03bc",
        linear(draws$direction_kappa), "kmu_tag"),
    shared("Between bats: SD of \u03ba, before softplus", linear(draws$kappa_sd),
           "sd_tag__kappa_Intercept"),
    if (!is.null(draws$w_sd)) shared("Between bats: SD of \u03c9, on the logit scale",
        linear(draws$w_sd), "sd_tag__pgoal_Intercept"))
  out <- as.data.frame(do.call(rbind, rows))
  setNames(out, c("Parameter", treatment_names, "All treatments", "Name in the code"))
}

# The convergence checks of a fit in one row, over every parameter (R-hat and
# ESS on the circle for the directions).
bat_sampling_checks <- function(fit) {
  checks <- attr(fit, "checks")
  data.frame(divergences = attr(checks, "divergences"),
             "highest R-hat" = sprintf("%.3f", max(checks$rhat)),
             "lowest bulk ESS" = floor(min(checks$ess_bulk)),
             "lowest tail ESS" = floor(min(checks$ess_tail)), check.names = FALSE)
}

# The posterior predictive density of a new bat at the angles `theta`: of its
# bearings (kind 1) and of its mean direction (kind 2), as the posterior mean
# and pointwise 90% HDI. In each posterior draw, the first is the average over
# n_individuals simulated bats, whose directions, concentrations and shares of
# directed bearings are drawn from the fitted differences between bats.
bat_new_individual_density <- function(fit, theta, n_draws = 500L, n_individuals = 200L,
                                       prob = 0.90, seed = 123) {
  set.seed(seed)
  draws <- bat_population_draws(fit, n_draws)
  S <- length(draws$idx)
  normal <- function(sd) matrix(rnorm(S * n_individuals), S) * sd
  offset <- if (is.null(draws$direction_kappa)) normal(draws$direction_sd) else
    t(vapply(draws$direction_kappa, function(k) rvm0(n_individuals, k), numeric(n_individuals)))
  z_kappa <- normal(draws$kappa_sd)
  z_w <- if (!is.null(draws$w_sd)) normal(draws$w_sd)
  do.call(rbind, lapply(1:4, function(t) {
    mu <- draws$mu[, t] + offset
    kappa <- softplus(draws$eta_kappa[, t] + z_kappa)
    w <- if (is.null(z_w)) 1 else plogis(draws$logit_w[, t] + z_w)
    log_norm <- log(2 * pi) + log_i0(kappa)
    bearings <- vapply(theta, function(a)
      rowMeans(w * exp(kappa * cos(a - mu) - log_norm) + (1 - w) / (2 * pi)), numeric(S))
    directions <- vapply(theta, function(a) {
      away <- a - draws$mu[, t]
      if (!is.null(draws$direction_kappa)) return(vonmises_pdf(away, 0, draws$direction_kappa))
      rowSums(vapply(-2:2, function(turn)  # a Normal distribution wrapped around the circle
        dnorm(away + 2 * pi * turn, 0, draws$direction_sd), numeric(S)))
    }, numeric(S))
    do.call(rbind, lapply(1:2, function(kind) {
      d <- list(bearings, directions)[[kind]]
      data.frame(treatment = factor(t, levels = 1:4), kind = kind, theta = theta,
                 t(apply(d, 2, interval_row, prob = prob)))
    }))
  }))
}

# The density of the bearings of the observed bats `tags` at the angles `theta`,
# from their own direction, concentration and share of directed bearings.
bat_individual_density <- function(fit, df_track, tags, theta, n_draws = 500L, prob = 0.90) {
  draws <- bat_population_draws(fit, n_draws)
  offset <- function(name) bat_draw(fit, name)[draws$idx]
  mixture <- !is.null(draws$logit_w)
  names_in_fit <- posterior::variables(posterior::as_draws_array(fit))
  do.call(rbind, lapply(as.character(tags), function(tag) {
    t <- as.integer(df_track$treatment[match(tag, df_track$tag)])
    direct <- paste0("b_individualdirection_tag", tag)
    mu <- if (direct %in% names_in_fit) offset(direct) else draws$mu[, t] +
      offset(if (mixture) paste0("b_mutag_tag", tag) else
        sprintf("r_tag__tagshift[%s,Intercept]", tag))
    kappa <- softplus(draws$eta_kappa[, t] + offset(sprintf("r_tag__kappa[%s,Intercept]", tag)))
    w <- if (mixture) plogis(draws$logit_w[, t] +
      offset(sprintf("r_tag__pgoal[%s,Intercept]", tag))) else 1
    d <- vapply(theta, function(a) w * vonmises_pdf(a, mu, kappa) + (1 - w) / (2 * pi),
                numeric(length(mu)))
    data.frame(tag = tag, theta = theta, t(apply(d, 2, interval_row, prob = prob)))
  }))
}

# The observed density of bearings in the bins between `edges` (radians),
# averaged over the bats of each treatment, so that every bat counts equally.
bat_observed_density <- function(df_track, edges) {
  do.call(rbind, lapply(split(df_track, df_track$treatment), function(d) {
    by_bat <- vapply(split(d$HeadingRadians, droplevels(d$tag)), function(y)
      hist(pmin(pmax(y, edges[1]), edges[length(edges)]), breaks = edges, plot = FALSE)$density,
      numeric(length(edges) - 1L))
    data.frame(treatment = d$treatment[1], theta = (head(edges, -1) + tail(edges, -1)) / 2,
               density = rowMeans(by_bat))
  }))
}

# The density of directed bearings of a typical bat in each treatment, and the
# difference from the control in the density at the goal, calculated within
# each posterior draw.
bat_directed_density <- function(fit, theta = seq(-pi, pi, length.out = 361), n_draws = 2000L) {
  draws <- bat_population_draws(fit, n_draws)
  density <- function(a, t) vonmises_pdf(a, draws$mu[, t], softplus(draws$eta_kappa[, t]))
  levels <- names(treatment_names)
  list(
    density = do.call(rbind, lapply(1:4, function(t) data.frame(
      treatment = factor(t, levels = levels), theta = theta,
      t(vapply(theta, function(a) interval_row(density(a, t), prob = 0.90),
               interval_row(density(0, 1))))))),
    difference = do.call(rbind, lapply(1:4, function(t) data.frame(
      treatment = factor(t, levels = levels),
      as.list(interval_row(density(0, t) - density(0, 1), prob = 0.90))))))
}
