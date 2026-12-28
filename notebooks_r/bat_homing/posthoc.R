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

KAPPA_UNIFORM <- 1e-6
# Preserve the source post-hoc helpers' near-uniform proxy in display/PPC
# summaries. The fitted mixture likelihood and the posterior component
# probabilities use the exact uniform-circle density, as in Python.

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

# Probability of the von Mises component within +/- half_width of the goal (0):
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
    # Goalward probability: the von Mises component's mass within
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

# Per treatment, the population-level value of each quantity, with a
# 90% HDI. In each posterior draw, n_new bat offsets are drawn from that
# draw's fitted between-individual distributions (direction offset von Mises with
# concentration kmu_tag, concentration and weight offsets Normal with SDs
# sd_tag__kappa_Intercept and sd_tag__pgoal_Intercept) and the quantity is
# averaged over them, so the interval carries both the uncertainty in the
# treatment terms and the spread between individuals: the question a treatment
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
  # One set of simulated bats per draw, shared by every treatment.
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

# The mean directedness of each bat in bins of the distance to its destination.
# steps has one row per step, with tag, treatment and dist_to_dest_grad_m (m), and
# directedness is [steps x draws]. In each draw, the steps of a bat that fall in a
# bin are averaged. mean, low and high are the mean and HDI over the draws, and
# distance is where the bin starts. A bat has one row for every bin from its nearest
# to its farthest step. A bin without steps is NA, so a line has a gap there.
individual_curves <- function(steps, directedness, bin_width = 250, hdi_prob = 0.90) {
  bin_start <- floor(steps$dist_to_dest_grad_m / bin_width) * bin_width
  usable <- is.finite(bin_start) & rowSums(!is.finite(directedness)) == 0
  curves <- lapply(split(which(usable), steps$tag[usable], drop = TRUE), function(rows) {
    starts <- seq(min(bin_start[rows]), max(bin_start[rows]), by = bin_width)
    curve <- t(vapply(starts, function(start) {
      in_bin <- rows[bin_start[rows] == start]
      if (!length(in_bin)) return(c(NA, NA, NA))
      draws <- colMeans(directedness[in_bin, , drop = FALSE])
      c(mean(draws), linear_hdi(draws, hdi_prob))
    }, numeric(3)))
    data.frame(treatment = steps$treatment[rows[1]], tag = steps$tag[rows[1]], distance = starts,
      mean = curve[, 1], low = curve[, 2], high = curve[, 3])
  })
  do.call(rbind, unname(curves))
}

# --- the onset of directed flight ----------------------------------------

# Posterior probability that directed flight starts at each step of a flight, and
# that it never starts (the last value), as onset_probability() of
# notebooks/bat_homing/directedness.py. log_ratio is [steps x draws], the log odds of
# the directedness of each step (log_evid_ratio) in recorded order. A step that is not
# usable (across a tracking gap) counts as no evidence and cannot be an onset. In
# each draw, the log likelihood of an onset, relative to "never directed", is the sum of
# log_ratio from that step to the end of the flight.
onset_probability <- function(log_ratio, usable) {
  log_ratio[!usable, ] <- 0
  last_first <- rev(seq_len(nrow(log_ratio)))
  from_step <- apply(log_ratio[last_first, , drop = FALSE], 2, cumsum)[last_first, , drop = FALSE]
  from_step[!usable, ] <- -Inf
  options <- rbind(from_step, 0)
  highest <- apply(options, 2, max)
  weights <- exp(sweep(options, 2, highest))
  rowMeans(sweep(weights, 2, colSums(weights), "/"))
}

# The peaks of an onset posterior, each with its part of the highest density region.
# The region holds the most probable steps, added in order of their probability
# until they reach prob. Parts with fewer than min_gap steps between them count as
# one peak. Returns one row per peak: the most probable step, the first and the last step,
# and the probability of the peak, given that the flight becomes directed. There
# are no rows if "never directed" has a probability above 0.5.
onset_peaks <- function(probability, prob = 0.90, min_gap = 5L) {
  never <- length(probability)
  if (probability[never] > 0.5)
    return(data.frame(step = integer(), first = integer(), last = integer(),
      probability = numeric()))
  steps <- probability[-never] / sum(probability[-never])
  ranked <- order(-steps)
  region <- sort(ranked[seq_len(which(cumsum(steps[ranked]) >= prob - 1e-12)[1])])
  part <- cumsum(c(TRUE, diff(region) > min_gap))
  do.call(rbind, lapply(unname(split(region, part)), function(x) {
    first <- min(x)
    inside <- steps[first:max(x)]
    data.frame(step = first + which.max(inside) - 1L, first = first, last = max(x),
      probability = sum(inside))
  }))
}

# What onset_plot() draws for one flight: its steps, the posterior mean directedness of
# each step, the cumulative directedness (the running sum of log_ratio, mean and
# pointwise HDI), the path distance that remains after each step (km), and the
# results of onset_probability() and onset_peaks().
describe_onset <- function(steps, usable, log_ratio, probability, peaks, step_length = 20,
                           hdi_prob = 0.90) {
  used <- log_ratio
  used[!usable, ] <- 0
  cumulative <- apply(used, 2, cumsum)
  steps$directedness <- ifelse(usable, rowMeans(plogis(log_ratio)), NA_real_)
  steps$cumulative <- rowMeans(cumulative)
  steps[c("cumulative_low", "cumulative_high")] <-
    t(apply(cumulative, 1, linear_hdi, prob = hdi_prob))
  steps$remaining <- rev(seq_len(nrow(steps)) - 1) * step_length / 1000
  steps$onset_probability <- probability[-length(probability)]
  list(steps = steps, peaks = peaks, first_usable = which(usable)[1])
}

# One row per peak of each flight's onset, from the results of describe_onset() by tag:
# its probability, and the path distance (km) that remains at its most probable step
# and at the ends of its HDI.
onset_table <- function(onsets, treatment_names) {
  do.call(rbind, unname(Map(function(tag, flight) {
    remaining <- flight$steps$remaining
    peaks <- flight$peaks
    if (!nrow(peaks)) return(NULL)
    data.frame(Bat = tag,
      Treatment = treatment_names[[as.character(flight$steps$treatment[1])]],
      `Flight (km)` = remaining[1], Probability = round(peaks$probability, 2),
      `Onset (km remaining)` = remaining[peaks$step],
      `90% HDI (km remaining)` = sprintf("%.2f to %.2f", remaining[peaks$first], remaining[peaks$last]),
      check.names = FALSE)
  }, names(onsets), onsets)))
}

# The onsets of all flights in each treatment. The distance flown before the onset is
# that of the most probable peak.
onset_summary <- function(onsets, treatment_names) {
  flights <- do.call(rbind, lapply(onsets, function(flight) {
    if (!nrow(flight$peaks)) return(NULL)
    main <- flight$peaks$step[which.max(flight$peaks$probability)]
    remaining <- flight$steps$remaining
    data.frame(treatment = as.character(flight$steps$treatment[1]),
      several = nrow(flight$peaks) > 1, start = main == flight$first_usable,
      before = remaining[1] - remaining[main])
  }))
  do.call(rbind, lapply(names(treatment_names), function(t) {
    x <- flights[flights$treatment == t, ]
    data.frame(Treatment = treatment_names[[t]], Bats = nrow(x),
      `Bats with more than one peak` = sum(x$several),
      `Directed from the first step` = sum(x$start),
      `Flown before the onset (km): median` = round(median(x$before), 2),
      Lowest = min(x$before), Highest = max(x$before), check.names = FALSE)
  }))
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
# treatment, and the parameters for the differences between individuals, which all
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
    row("Mean direction relative to the goal, \u03bc (\u00b0)", apply(draws$mu, 2, degrees), draws$names$mu),
    row("Within-individual concentration, \u03ba", apply(softplus(draws$eta_kappa), 2, linear),
        draws$names$kappa),
    if (!is.null(draws$logit_w)) row("Mixture weight, p(directed), \u03c9",
        apply(plogis(draws$logit_w), 2, linear, digits = 2), draws$names$w),
    if (!is.null(draws$direction_sd)) shared("Between individuals: SD of the mean directions (\u00b0)",
        linear(draws$direction_sd * 180 / pi, 0), "sd_tag__tagshift_Intercept"),
    if (!is.null(draws$direction_kappa)) shared(
        "Between-individual concentration, \u03ba_\u03bc",
        linear(draws$direction_kappa), "kmu_tag"),
    shared("Between individuals: SD of \u03ba, before softplus", linear(draws$kappa_sd),
           "sd_tag__kappa_Intercept"),
    if (!is.null(draws$w_sd)) shared("Between individuals: SD of \u03c9, on the logit scale",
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

# Nodes and weights of Gauss-Hermite quadrature for the average over a standard Normal
# distribution, from the eigenvalues of the Jacobi matrix.
normal_quadrature <- function(n) {
  jacobi <- matrix(0, n, n)
  jacobi[cbind(1:(n - 1), 2:n)] <- jacobi[cbind(2:n, 1:(n - 1))] <- sqrt(1:(n - 1))
  e <- eigen(jacobi, symmetric = TRUE)
  list(z = e$values, weight = e$vectors[1, ]^2)
}

# Harmonics of the Fourier series of the predicted densities.
HARMONICS <- 1:40

# Fourier coefficients of a von Mises density [length(kappa) x harmonics]. besselI() warns
# of lost precision for concentrations near 0, where the high harmonics are 0.
von_mises_harmonics <- function(kappa) matrix(suppressWarnings(vapply(HARMONICS, function(m)
  besselI(kappa, m, expon.scaled = TRUE) / besselI(kappa, 0, expon.scaled = TRUE),
  numeric(length(kappa)))), length(kappa))

# The densities [draws x theta] with the Fourier `coefficients` [draws x harmonics]
# around the directions `mu`.
fourier_density <- function(mu, coefficients, theta) (1 + 2 * (
  (coefficients * cos(outer(mu, HARMONICS))) %*% cos(outer(HARMONICS, theta)) +
  (coefficients * sin(outer(mu, HARMONICS))) %*% sin(outer(HARMONICS, theta)))) / (2 * pi)

# The population-level posterior predictive density at the angles `theta`: of the
# bearings (kind 1) and of the mean directions (kind 2), as the posterior mean
# and pointwise 90% HDI. In each posterior draw, the first is the average over the
# fitted population of bats, who differ in direction, concentration and mixture weight.
# It is calculated without simulation: as a Fourier series over the angle, in which the
# average over the directions is a product, and with Gauss-Hermite quadrature over the
# concentrations and weights. With `kernel`, the concentration of a von Mises kernel, the
# density of the bearings is smoothed with it, for a comparison with a kernel density of
# the data.
bat_new_individual_density <- function(fit, theta, n_draws = 4000L, prob = 0.90,
                                       n_nodes = 20L, kernel = NULL) {
  draws <- bat_population_draws(fit, n_draws)
  nodes <- normal_quadrature(n_nodes)
  smoothing <- if (is.null(kernel)) rep(1, length(HARMONICS)) else von_mises_harmonics(kernel)
  # Without a uniform component, the directions have a Normal distribution wrapped
  # around the circle.
  spread <- if (is.null(draws$direction_kappa))
    exp(-0.5 * outer(draws$direction_sd, HARMONICS)^2) else von_mises_harmonics(draws$direction_kappa)
  do.call(rbind, lapply(1:4, function(t) {
    mu <- draws$mu[, t]
    coefficients <- Reduce(`+`, lapply(seq_len(n_nodes), function(k)
      nodes$weight[k] * von_mises_harmonics(softplus(draws$eta_kappa[, t] + draws$kappa_sd * nodes$z[k]))))
    if (!is.null(draws$w_sd))
      coefficients <- coefficients *
        as.numeric(plogis(draws$logit_w[, t] + outer(draws$w_sd, nodes$z)) %*% nodes$weight)
    do.call(rbind, lapply(1:2, function(kind) {
      d <- fourier_density(mu, if (kind == 1) sweep(coefficients * spread, 2, smoothing, `*`) else
        spread, theta)
      data.frame(treatment = factor(t, levels = 1:4), kind = kind, theta = theta,
                 t(apply(d, 2, interval_row, prob = prob)))
    }))
  }))
}

# Mean direction, concentration and mixture weight [bats x draws] of as many bats
# as observed. `treatment` is the treatment of each bat, and the differences between
# bats are drawn from their fitted distributions.
bat_new_individuals <- function(fit, treatment, n_draws) {
  draws <- bat_population_draws(fit, n_draws)
  S <- length(draws$idx)
  G <- length(treatment)
  normal <- function(sd) t(matrix(rnorm(S * G), S) * sd)
  list(mu = t(draws$mu[, treatment]) + vapply(draws$direction_kappa, function(k) rvm0(G, k), numeric(G)),
       kappa = softplus(t(draws$eta_kappa[, treatment]) + normal(draws$kappa_sd)),
       p = plogis(t(draws$logit_w[, treatment]) + normal(draws$w_sd)))
}

# The kernel density of the bearings beside those of bearings simulated from the
# mixture, with the same numbers of bats and steps: per treatment for bats
# drawn from the population
# (level = "population", every bat with the same weight), or for each observed bat
# (level = "individual"). One row per angle and treatment or bat, with the observed
# density and the median and 90% HDI of the simulated ones.
bat_ppc <- function(fit, df_track, tag_grid, level, n_draws = 4000L, seed = 123) {
  set.seed(seed)
  theta <- seq(-pi, pi, length.out = 181L)
  treatment <- as.integer(tag_grid$treatment)
  bearings <- split(df_track$HeadingRadians, df_track$tag)[as.character(tag_grid$tag)]
  parameters <- if (level == "population") bat_new_individuals(fit, treatment, n_draws) else {
    idx <- bat_population_draws(fit, n_draws)$idx
    response_parameters(fit, tag_grid, mixture = TRUE, draw_ids = idx)
  }
  # Bearings are counted in bins of 1 degree, so that one matrix product gives the
  # densities of all simulations of a bat. The kernels are more than 10 degrees wide.
  edges <- seq(-180, 180) * pi / 180
  mids <- (edges[-1] + edges[-361]) / 2
  kernels <- lapply(bearings, function(y) {
    bw <- if (level == "population") KAPPA_KDE_POPULATION else kde_concentration(length(y))
    exp(bw * (cos(outer(theta, mids, "-")) - 1)) / (2 * pi * besselI(bw, 0, expon.scaled = TRUE))
  })
  density <- function(y, kernel)
    kernel %*% tabulate(findInterval(wrap_pi(y), edges, all.inside = TRUE), 360L) / length(y)
  observed <- vapply(seq_along(bearings), function(j) density(bearings[[j]], kernels[[j]]),
                     numeric(length(theta)))
  simulated <- lapply(seq_along(bearings), function(j) {
    n <- length(bearings[[j]])
    vapply(seq_len(ncol(parameters$mu)), function(d) {
      directed <- runif(n) < parameters$p[j, d]
      y <- runif(n, -pi, pi)
      y[directed] <- parameters$mu[j, d] + rvm0(sum(directed), parameters$kappa[j, d])
      density(y, kernels[[j]])
    }, numeric(length(theta)))
  })
  compare <- function(rows, tag) {
    average <- Reduce(`+`, simulated[rows]) / length(rows)
    bounds <- t(apply(average, 1, function(x) c(median(x), linear_hdi(x, 0.90))))
    data.frame(theta = theta, treatment = tag_grid$treatment[rows[1]], tag = tag,
               observed = rowMeans(observed[, rows, drop = FALSE]), median = bounds[, 1],
               low = bounds[, 2], high = bounds[, 3])
  }
  if (level == "population")
    do.call(rbind, lapply(sort(unique(treatment)), function(t) compare(which(treatment == t), NA)))
  else
    do.call(rbind, lapply(seq_along(bearings), function(j) compare(j, names(bearings)[j])))
}

# The density of the bearings of the observed bats `tags` at the angles `theta`,
# from their own direction, concentration and mixture weight, smoothed with a von Mises
# `kernel` as in bat_new_individual_density(), or with the concentration that the function
# `kernel` gives for the number of bearings of the bat.
bat_individual_density <- function(fit, df_track, tags, theta, n_draws = 4000L, prob = 0.90,
                                   kernel = NULL) {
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
    width <- if (is.function(kernel)) kernel(sum(df_track$tag == tag)) else kernel
    directed <- if (is.null(kernel))
      vapply(theta, function(a) vonmises_pdf(a, mu, kappa), numeric(length(mu))) else
      fourier_density(mu, sweep(von_mises_harmonics(kappa), 2, von_mises_harmonics(width), `*`), theta)
    d <- w * directed + (1 - w) / (2 * pi)
    data.frame(tag = tag, theta = theta, t(apply(d, 2, interval_row, prob = prob)))
  }))
}

# Concentration of the von Mises kernel of the kernel densities of a treatment, from
# leave-one-individual-out cross-validation.
KAPPA_KDE_POPULATION <- 10

# Kernel density of the angles `y` at the angles `theta`.
vonmises_kde <- function(y, theta, kappa)
  vapply(theta, function(a) mean(vonmises_pdf(a, y, kappa)), numeric(1))

# The von Mises component of a typical bat in each treatment, and the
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
