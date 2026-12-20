# Bats (Goldshtein): post-fit computation.
#
# Sourced by notebooks_r/bat_homing/bat_homing.ipynb (no standalone output). R
# twin of the Python notebook's local posthoc code: the KDE and kappa
# helpers, the response/likelihood matrices, the summary tables, the PPC
# simulation helpers and the curve-smoothing machinery. The notebook
# keeps both models, the seeds and printed diagnostics, and calls the
# figure builders from plots.R; data.R holds the step table and models.R
# the fit plumbing.

# Small numerical helpers and the hard diagnostic gate of both fits.
softplus_stable <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))
log1p_exp <- softplus_stable
interval <- function(x, angular = FALSE, prob = 0.95) {
  m <- if (angular) circ_mean(x) else mean(x)
  z <- if (angular) m + wrap(x - m) else x
  c(mean = m, hdi(z, prob))
}
vm_ctrl <- list(units = "radians", template = "none", modulo = "2pi")
draw_vm <- function(mu, kappa) {
  wrap(as.numeric(circular::rvonmises(1, mu = vmu(mu), kappa = kappa,
                                     control.circular = vm_ctrl)))
}
draw_matrix <- function(fit, parameters) {
  as.data.frame(posterior::as_draws_df(posterior::subset_draws(
    posterior::as_draws_array(fit), variable = parameters)))
}

# NUTS divergences, then circular R-hat for the angular parameters and
# linear R-hat for the rest, all below 1.01, and bulk ESS above 400 (the
# quick budget relaxes ESS on per-animal offsets); stops if a gate fails.
bat_diagnose_fit <- function(fit, angular = character(), parameters = NULL,
  quick = Sys.getenv("UNWRAP_R_QUICK") == "1") {
  # NUTS divergences, from the sampler parameters (count_divergences).
  divergences <- count_divergences(fit)
  cat("Divergences:", divergences, "\n")
  stopifnot(!is.na(divergences), divergences == 0)
  a <- posterior::as_draws_array(fit)
  if (is.null(parameters)) {
    parameters <- posterior::variables(a)
    parameters <- parameters[grepl("^(b_|sd_|r_|kmu_)", parameters)]
  }
  stopifnot(length(parameters) > 0L)
  summary_frame <- do.call(rbind, lapply(parameters, function(p) {
    x <- posterior::extract_variable_matrix(a, p)
    # Keep the iteration x chain shape: as.matrix() on the 3-D draws_array
    # slice would flatten the chains and hide between-chain disagreement.
    stopifnot(all(is.finite(x)))
    is_angle <- p %in% angular
    z <- if (is_angle) wrap(x - circ_mean(x)) else x
    data.frame(parameter = p,
      mean = if (is_angle) circ_mean(x) else mean(x),
      sd = if (is_angle) sqrt(-2 * log(min(1, resultant(x)))) else sd(as.numeric(x)),
      rhat = if (is_angle) circular_rhat(x) else posterior::rhat(x),
      ess_bulk = posterior::ess_bulk(z), row.names = NULL)
  }))
  # Population-level rows in full; the per-tag offsets (r_*, and the
  # mixture's per-tag direction effects b_mutag_tag*) as their worst case
  # per term (the offsets themselves are drawn in the figures).
  individual <- grepl("^(r_|b_mutag_)", summary_frame$parameter)
  print(summary_frame[!individual, ], row.names = FALSE)
  if (any(individual)) {
    term <- sub("_tag[0-9]+$", "",
      sub("\\[.*\\]$", "", summary_frame$parameter[individual]))
    by_term <- split(summary_frame[individual, ], factor(term, levels = unique(term)))
    print(data.frame(term = names(by_term),
      n = vapply(by_term, nrow, integer(1)),
      max_rhat = vapply(by_term, function(g) max(g$rhat), numeric(1)),
      min_ess_bulk = vapply(by_term, function(g) min(g$ess_bulk), numeric(1)),
      row.names = NULL), row.names = FALSE)
  }
  stopifnot(all(is.finite(summary_frame$rhat)), all(summary_frame$rhat < 1.01),
    all(is.finite(summary_frame$ess_bulk)))
  if (quick) {
    # Smoke gate for the quick budget: the population-level
    # parameters (b_*, sd_*, kmu_*) keep the strict bulk-ESS > 400
    # standard, while per-animal offsets (r_*) may sit as low as ~100
    # ESS per chain for small tags; a shortfall that spreads beyond a
    # handful of animals still fails. The full budget keeps the strict
    # standard on every parameter.
    population <- !grepl("^r_", summary_frame$parameter)
    stopifnot(all(summary_frame$ess_bulk[population] > 400),
      all(summary_frame$ess_bulk[!population] > 200),
      sum(summary_frame$ess_bulk < 400) <= 5L)
  } else {
    stopifnot(all(summary_frame$ess_bulk > 400))
  }
  summary_frame
}

theta_grid <- seq(0, 2 * pi, length.out = 360)
KAPPA_UNIFORM <- 1e-6
# Preserve the source post-hoc helpers' near-uniform proxy in display/PPC
# summaries. The fitted mixture likelihood and responsibilities use the
# exact uniform-circle density, as in Python c53 and the responsibility helper.

kde_vm <- function(y, theta = theta_grid, kappa = 30) {
  # Matrix form of the grid-point averages: exp(vm_logpdf(t, y, kappa))
  # = exp(kappa*cos(t - y)) / (2*pi*I0(kappa)); rowMeans takes the mean
  # over the observations at each grid point, as the vapply did.
  rowMeans(exp(kappa * cos(outer(theta, y, `-`))) /
    (2 * pi * besselI(kappa, 0, expon.scaled = FALSE)))
}

estimate_kappa <- function(rbar, n) {
  rbar <- min(max(rbar, 0), 0.999999999)
  if (rbar < 0.53) {
    k <- 2 * rbar + rbar^3 + (5 / 6) * rbar^5
  } else if (rbar < 0.85) {
    k <- -0.4 + 1.39 * rbar + 0.43 / (1 - rbar)
  } else {
    k <- 1 / (rbar^3 - 4 * rbar^2 + 3 * rbar)
  }
  if (n > 1L) {
    if (k < 2) {
      k <- if (k > 0) max(k - 2 / (n * k), 0) else 0
    } else {
      k <- (n - 1)^3 * k / (n^3 + n)
    }
  }
  k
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
  list(mu = wrap(mu), kappa = kappa, p = p)
}

explicit_loo <- function(fit, mixture = FALSE) {
  d <- posterior::as_draws_df(fit)
  ll <- matrix(0, nrow = nrow(d), ncol = nrow(df_track))
  for (start in seq.int(1L, nrow(df_track), by = 128L)) {
    ii <- seq.int(start, min(start + 127L, nrow(df_track)))
    block <- df_track[ii, , drop = FALSE]
    par <- response_parameters(fit, block, mixture = mixture)
    y <- matrix(rep(block$HeadingRadians, ncol(par$mu)), nrow = length(ii))
    log_goal <- vm_logpdf(y, par$mu, par$kappa)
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

delta_row <- function(ii, label) {
  delta <- pointwise_delta[ii]
  data.frame(label = label, n = length(ii), delta_elpd = sum(delta),
    se_delta_elpd = if (length(ii) > 1L) sqrt(length(ii) * var(delta)) else NA_real_)
}

# Directed-component probability within +/- half_width of the goal (0):
# the shared sector_probability() from R/unwrap_helpers.R.
mass_vm <- function(mu, kappa, half_width) sector_probability(mu, kappa, half_width)

# Response quantities of grid row j, one value per posterior draw.
parameter_values <- function(par, j) {
  mu <- par$mu[j, ]
  k <- par$kappa[j, ]
  p <- par$p[j, ]
  f_dir <- exp(vm_logpdf(0, mu, k))
  f_unif <- exp(vm_logpdf(0, 0, KAPPA_UNIFORM))
  list(mu = mu, p = p, kappa = k, mrl = A1_safe(k),
    dens0_dir = f_dir, dens0_mix = p * f_dir + (1 - p) * f_unif,
    # Goalward probability: the directed component's mass within
    # +/-30 and +/-90 deg of the goal (no mixture weight, no uniform part).
    goal30 = mass_vm(mu, k, half_width = pi / 6),
    goal90 = mass_vm(mu, k, half_width = pi / 2),
    align0 = p * A1_safe(k) * cos(mu) + (1 - p) * A1_safe(KAPPA_UNIFORM))
}

parameter_summary <- function(par, grid) {
  do.call(rbind, lapply(seq_len(nrow(grid)), function(j) {
    values <- parameter_values(par, j)
    do.call(rbind, lapply(names(values), function(q) {
      data.frame(grid[j, , drop = FALSE], quantity = q,
        as.list(interval(values[[q]], angular = q == "mu")))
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
new_bat_summary <- function(fit, grid, draw_ids, n_new = 500L, prob = 0.90,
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
  f_unif <- exp(vm_logpdf(0, 0, KAPPA_UNIFORM))
  do.call(rbind, lapply(seq_len(nrow(grid)), function(j) {
    mu <- mu_pop[j, ] + mu_new
    k <- softplus(eta_k[j, ] + zk)
    p <- plogis(eta_p[j, ] + zp)
    f_dir <- exp(vm_logpdf(0, mu, k))
    values <- list(p = p, kappa = k, mrl = A1_safe(k),
      dens0_dir = f_dir, dens0_mix = p * f_dir + (1 - p) * f_unif,
      align0 = p * A1_safe(k) * cos(mu) + (1 - p) * A1_safe(KAPPA_UNIFORM))
    do.call(rbind, lapply(names(values), function(q) {
      data.frame(treatment = grid$treatment[j], quantity = q,
        as.list(interval(rowMeans(values[[q]]), prob = prob)))
    }))
  }))
}

# Posterior directedness with the EXACT uniform-circle background: its
# -log(2*pi) cancels the von Mises density constant, so
# logB = kappa*(cos(y - mu) - 1) - log(besselI(kappa, 0,
# expon.scaled = TRUE)), the same stable log-I0 form as vm_logpdf
# (finite at any kappa).
log_evid_ratio <- function(y, mu, kappa) {
  kappa * (cos(y - mu) - 1) - log(besselI(kappa, 0, expon.scaled = TRUE))
}

hist_pdf <- function(y) hist(wrap(y), breaks = bins, plot = FALSE)$density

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
  wrap(ifelse(goal, gd, fd))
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
  bounds <- t(apply(draws, 1, hdi, prob = 0.90))
  data.frame(x = x, median = apply(draws, 1, median), low = bounds[, 1],
    high = bounds[, 2], treatment = treatment, source = source, kind = kind)
}
# Panel settings as distances, matching notebooks/bat_homing/figure_core.py.
STEP_LENGTH_M <- 20
LAST_N_STEPS <- as.integer(round(6600 / STEP_LENGTH_M))  # last 6.6 km of path (330 steps)
RECENT_WINDOW <- as.integer(round(600 / STEP_LENGTH_M))  # trailing window W: 600 m (30 steps)

# Recency-weighted trailing directedness smoother (issue #142).
# R twin of smooth_directedness() in notebooks/bat_homing/posthoc.py.
#
# scores: [steps x draws] matrix for ONE animal in recorded-step order.
# valid: per-step logical, FALSE = missing/unusable heading (the row keeps
#   its values and resets the trailing history).
# gap_before: per-step logical, TRUE = heading crosses a tracking gap (the
#   row keeps its raw score but never enters the history, and history
#   restarts at the following step).
#
# alpha = 2 / (1 + sqrt(W)); decay = 1 - alpha; a finite trailing
# exponential window with normalized partial weights at segment starts --
# NOT an infinite recursive EMA. window = 1L returns the input exactly.
# Never apply this in order of a plotted coordinate (distance to the
# destination is not monotone in time) and never backward.
smooth_directedness <- function(scores, valid, gap_before, window = RECENT_WINDOW) {
  if (is.logical(window)) stop("window must be an integer in 1..30")
  window <- as.integer(window)
  if (length(window) != 1L || is.na(window) || window < 1L || window > 30L) {
    stop("window must be an integer in 1..30")
  }
  if (!is.matrix(scores)) stop("scores must be a [steps x draws] matrix")
  if (length(valid) != nrow(scores) || length(gap_before) != nrow(scores)) {
    stop("expected scores[steps, draws] and aligned step masks")
  }
  valid <- as.logical(valid)
  gap_before <- as.logical(gap_before)
  vs <- scores[valid, , drop = FALSE]
  if (nrow(vs) > 0L && (any(!is.finite(vs)) || any(vs < 0) || any(vs > 1))) {
    stop("valid steps must have finite scores in [0, 1]")
  }

  out <- scores
  if (window == 1L) return(out)

  alpha <- 2 / (1 + sqrt(window))
  decay <- 1 - alpha
  history <- integer(0)
  for (i in seq_len(nrow(scores))) {
    if (!valid[i] || gap_before[i]) {
      # Missing rows retain their missing values; valid gap-crossing rows
      # retain their raw scores, but never enter the history.
      history <- integer(0)
      next
    }
    history <- c(history, i)
    if (length(history) > window) {
      history <- history[seq.int(length(history) - window + 1L, length(history))]
    }
    w <- decay ^ rev(seq_along(history) - 1L)
    out[i, ] <- colSums(scores[history, , drop = FALSE] * (w / sum(w)))
  }
  out
}

summarize_curve <- function(curve, grid, treatment, tag = NA_character_, hdi_prob = 0.95) {
  valid <- rowSums(is.finite(curve)) == ncol(curve)
  if (!any(valid)) return(NULL)
  z <- curve[valid, , drop = FALSE]
  bounds <- t(apply(z, 1, hdi, hdi_prob))
  data.frame(x = grid[valid], mean = rowMeans(z), low = bounds[, 1], high = bounds[, 2],
    treatment = treatment, tag = tag)
}

# Curves for one view (issue #142). draws is [nrow(df_track) x draws]: the
# per-step posterior directedness, one row per recorded step.
#
# The trailing exponential filter smooth_directedness() is the ONLY smoother:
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
    sm <- smooth_directedness(draws[ii, , drop = FALSE], valid, gap[ii], window)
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

# The vM baseline's coefficients for the coefficient panel: the control
# intercept and the treatment contrasts of mu (circular mean and HDI) and
# kappa (pre-softplus), one row per treatment and component.
bat_base_coefficients <- function(fit_vm, treatments, labels) {
  base_draws <- as.data.frame(posterior::as_draws_df(fit_vm))
  do.call(rbind, lapply(seq_along(treatments), function(i) {
    mn <- paste0("b_beta0_", c("Intercept", paste0("treat", 2:4))[i])
    kn <- paste0("b_kappa_", c("Intercept", paste0("treat", 2:4))[i])
    mid <- as.list(interval(base_draws[[mn]], angular = TRUE))
    kid <- as.list(interval(base_draws[[kn]]))
    rbind(data.frame(label = labels[i], treatment = treatments[i],
        comp = "mu", x = mid$mean, low = mid$low, high = mid$high, y = i - 0.16),
      data.frame(label = labels[i], treatment = treatments[i],
        comp = "kappa", x = kid$mean, low = kid$low, high = kid$high, y = i + 0.16))
  }))
}

# The population-level vMU heading density by treatment on a 361-point
# circle: per-draw mixture density, then its median and HDI across draws.
bat_polar_pdf <- function(pop_mix, population_grid) {
  theta <- seq(0, 2 * pi, length.out = 361)
  do.call(rbind, lapply(seq_len(nrow(population_grid)), function(j) {
    do.call(rbind, lapply(theta, function(t) {
      pdf <- pop_mix$p[j, ] * exp(vm_logpdf(t, pop_mix$mu[j, ], pop_mix$kappa[j, ])) +
        (1 - pop_mix$p[j, ]) * exp(vm_logpdf(t, 0, KAPPA_UNIFORM))
      data.frame(treatment = population_grid$treatment[j], theta = t,
        median = median(pdf), as.list(hdi(pdf)))
    }))
  }))
}

# The directed component's mean angle by treatment in degrees (circular
# mean and HDI in radians, scaled for display).
bat_mu_degrees <- function(pop_mix, population_grid) {
  do.call(rbind, lapply(seq_len(nrow(population_grid)), function(j) {
    md <- as.list(interval(pop_mix$mu[j, ], angular = TRUE))
    data.frame(treatment = population_grid$treatment[j], quantity = "mu_deg",
      mean = md$mean * 180 / pi, low = md$low * 180 / pi, high = md$high * 180 / pi)
  }))
}
