# Beetles (security light): post-fit computation.
#
# Sourced by notebooks_r/beetle_light_pollution/beetle_light_pollution.ipynb (no standalone output). R twin of
# the Python notebook's local posthoc code: the per-draw direction posteriors
# and the posterior predictive check. The circular and interval math and the
# convergence diagnostics are in the package (R/). The notebook keeps the
# fit, prints the
# returned summary table and the seeds, and calls the figure builders from
# plots.R.

# Predictive mass within +/- halfwidth of flood_dir, from the package's
# sector_probability. Matrix inputs are draws x unit and the result keeps
# that shape (as typical_mass in notebooks/beetle_light_pollution/plots.py).
# `n` is kept for callers and no longer changes the result.
sector_mass <- function(mu, kappa, flood_dir, halfwidth, n = 181L) {
  sector_probability(mu, kappa, halfwidth, center = flood_dir)
}

# Per-draw individual-condition direction posteriors: the mu/kappa draw
# matrices over the per-individual x 2 conditions grid, the
# between-individual concentration and the individual summary table.
posterior_directions <- function(fit, data, condition_labels) {
  ids <- levels(data$Individual)
  prediction_data <- expand.grid(Individual = ids, Light = c(0, 1),
                                 KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  prediction_data$Individual <- factor(prediction_data$Individual, levels = ids)
  prediction_data$condition <- factor(prediction_data$Light,
                                       levels = c(0, 1), labels = condition_labels)
  # Draw x individual-condition matrices. Evaluate each fitted distributional
  # predictor explicitly; no arithmetic averaging across the angular seam.
  mu <- wrap_pi(posterior_linpred(fit, newdata = prediction_data,
                                       transform = FALSE, dpar = "mu"))
  kappa <- posterior_linpred(fit, newdata = prediction_data,
                             transform = TRUE, dpar = "kappa")
  stopifnot(identical(dim(mu), dim(kappa)), all(kappa > 0))
  J <- length(ids)
  pre <- seq_len(J)
  post <- J + pre
  group_alignment <- cbind(
    Mod(rowMeans(exp(1i * mu[, pre, drop = FALSE]))),
    Mod(rowMeans(exp(1i * mu[, post, drop = FALSE]))))
  individual_summary <- do.call(rbind, lapply(seq_len(nrow(prediction_data)), function(j) {
    rbind(data.frame(id = as.character(prediction_data$Individual[j]),
      condition = prediction_data$condition[j], quantity = "mean direction (rad)",
      # Python twin reports the per-individual intervals at 90% HDI.
      as.list(interval_row(mu[, j], angular = TRUE, prob = 0.90))),
      data.frame(id = as.character(prediction_data$Individual[j]),
      condition = prediction_data$condition[j], quantity = "within-individual R(kappa)",
      as.list(interval_row(resultant_length_from_concentration(kappa[, j]), prob = 0.90))))
  }))
  list(ids = ids, prediction_data = prediction_data, mu = mu,
    kappa = kappa, J = J, pre = pre, post = post,
    group_alignment = group_alignment,
    individual_summary = individual_summary)
}

# --- Posterior predictive check ------------------------------------------------
# Mean direction and concentration of as many beetles as in the data, drawn
# from the population of each posterior draw in `draw_ids`: draws x (beetle,
# condition) matrices with the columns of posterior_directions(). With the light
# off, the directions of these beetles are uniform.
new_individuals <- function(fit, J, draw_ids) {
  fixed <- function(name) beetle_draw(fit, name)[draw_ids]
  S <- length(draw_ids)
  normal <- function(name) matrix(rnorm(S * J, 0, rep(fixed(name), J)), S)
  off <- matrix(runif(S * J, -pi, pi), S)
  on <- wrap_pi(fixed("b_betaon_Intercept") +
    matrix(brms::rvon_mises(S * J, 0, rep(fixed("kmu_on"), J)), S))
  eta <- fixed("b_kappa_Intercept") + normal("sd_Individual__kappa_Intercept")
  change <- fixed("b_kappa_Light") + normal("sd_Individual__kappa_Light")
  list(mu = cbind(off, on), kappa = softplus(cbind(eta, eta + change)))
}

# The mean vector of the headings simulated for each beetle and condition, as many
# as observed (`n`): a complex draws x (beetle, condition) matrix.
simulated_vectors <- function(mu, kappa, n) {
  vapply(seq_along(n), function(j) {
    shape <- function(x) matrix(x, length(x), n[j])
    rowMeans(exp(1i * simulate_angles(shape(mu[, j]), shape(kappa[, j]))))
  }, complex(nrow(mu)))
}

# Posterior predictive check at both levels (twin of Python's ppc_stats). `between`
# compares the mean directions of the beetles with those of beetles drawn from the
# population, and `within` the headings of each beetle with simulated headings of it. One row
# per level, condition, beetle and quantity ("mu", the mean direction, or "R", the
# mean resultant length): the observed value, and the mean and HDI of the
# simulations.
ppc_stats <- function(fit, posterior, ys, n_draws = 1000L, prob = 0.90) {
  J <- posterior$J
  condition <- posterior$prediction_data$condition
  draw_ids <- sample.int(nrow(posterior$mu), min(n_draws, nrow(posterior$mu)))
  observed <- vapply(ys, function(y) mean(exp(1i * y)), complex(1))
  row <- function(level, condition, beetle, observed, simulated) rbind(
    data.frame(level, condition, beetle, quantity = "mu", observed = Arg(observed),
      as.list(interval_row(Arg(simulated), angular = TRUE, prob = prob))),
    data.frame(level, condition, beetle, quantity = "R", observed = Mod(observed),
      as.list(interval_row(Mod(simulated), prob = prob))))
  same <- simulated_vectors(posterior$mu[draw_ids, ], posterior$kappa[draw_ids, ], lengths(ys))
  within <- lapply(seq_along(ys), function(j) row("within", condition[j],
    as.character(posterior$prediction_data$Individual[j]), observed[j], same[, j]))
  new <- new_individuals(fit, J, draw_ids)
  new <- simulated_vectors(new$mu, new$kappa, lengths(ys))
  between <- lapply(list(posterior$pre, posterior$post), function(j) row("between",
    condition[j[1]], "", mean(observed[j] / Mod(observed[j])),
    rowMeans(new[, j] / Mod(new[, j]))))
  do.call(rbind, c(between, within))
}

# How many of the observed values of ppc_stats() lie inside the HDI of the
# simulations, by level and quantity. Directions are compared on the circle.
beetle_checks_inside <- function(check) {
  angular <- check$quantity == "mu"
  distance <- check$observed - check$mean
  distance[angular] <- wrap_pi(distance[angular])
  check$inside <- distance >= check$low - check$mean & distance <= check$high - check$mean
  check$quantity <- ifelse(angular, "mean direction", "mean resultant length")
  aggregate(cbind(inside, values = 1) ~ level + quantity, check, sum)
}

# --- Leave-one-beetle-out: light model vs baseline ---------------------------
# As the group_loo_* functions in
# notebooks/beetle_light_pollution/posthoc.py. Each beetle is
# scored as a held-out beetle, with all of its own offsets integrated over their
# population distributions, and PSIS reweights the full-data posterior
# towards the fit without it (group_marginal_log_likelihood / loo_group_marginal in
# R/loo.R).

beetle_draw <- function(fit, name) {
  as.numeric(posterior::extract_variable(posterior::as_draws_array(fit), name))
}

beetle_chain_id <- function(fit) {
  d <- posterior::as_draws_array(fit)
  rep(seq_len(posterior::nchains(d)), each = posterior::niterations(d))
}

# Baseline model: direction offset (von Mises, kmu_intercept) in closed form,
# concentration offset (Normal) by adaptive quadrature.
group_loo_baseline <- function(fit_base, data, cores = 1L) {
  # S x n predictor matrices: every observation shares the population
  # intercepts, so each draw's value is repeated across the n columns.
  ones <- rep(1, nrow(data))
  loo_group_marginal(
    data$HeadingRadians, as.character(data$Individual),
    mu = outer(beetle_draw(fit_base, "b_beta0_Intercept"), ones),
    eta = outer(beetle_draw(fit_base, "b_kappa_Intercept"), ones),
    chain_id = beetle_chain_id(fit_base),
    direction_kappa = beetle_draw(fit_base, "kmu_intercept"),
    concentration_sigma = beetle_draw(fit_base, "sd_Individual__kappa_Intercept"),
    cores = cores)
}

# "Pooled light-on only" and "Pooled per treatment": S x G log-likelihood with
# all of a beetle's own terms integrated out (twin of Python's
# condition_group_log_likelihood). Given its two concentration offsets, the
# held-out beetle's direction in each condition returns to that condition's
# von Mises population (centre m, concentration kmu), in closed form:
#   int prod_j VM(y_j | m + b, k) VM(b | 0, kmu) db =
#     I0(|kmu + k sum_j e^{i (y_j - m)}|) / (I0(kmu) (2 pi I0(k))^n).
# With no shared light-off direction, kmu is 0 and the population is uniform.
# The concentration predictor is the same for every exit of a beetle in one
# condition, so each block needs only the sums of cos and sin of its exits.
# The two concentration offsets, Normal(0, sd), are integrated by tensor
# Gauss-Hermite quadrature with n_nodes per dimension (48, as in Python:
# on the baseline model 48 nodes agree with the library's adaptive rule to
# 0.014 ELPD; jgraving/unwrap#523).
light_group_log_lik <- function(fit, data, n_nodes = 48L, chunk = 1000L) {
  y <- data$HeadingRadians
  x <- data$Light
  g <- as.character(data$Individual)
  labels <- sort(unique(g))
  kmu <- beetle_draw(fit, "kmu_on")
  if ("kmu_off" %in% posterior::variables(posterior::as_draws_array(fit))) {
    off <- beetle_draw(fit, "b_beta0_Intercept")
    on <- off + beetle_draw(fit, "b_beta1_Intercept")
    kmu_off <- beetle_draw(fit, "kmu_off")
  } else {
    on <- beetle_draw(fit, "b_betaon_Intercept")
    off <- kmu_off <- 0 * on
  }
  e_off <- beetle_draw(fit, "b_kappa_Intercept")
  e_on <- e_off + beetle_draw(fit, "b_kappa_Light")
  sd0 <- beetle_draw(fit, "sd_Individual__kappa_Intercept")
  sd1 <- beetle_draw(fit, "sd_Individual__kappa_Light")
  S <- length(on)
  gh <- gauss_hermite_normal(n_nodes)
  Q <- length(gh$z)
  # Node pairs (z0 slow, z1 fast): z0 shifts both conditions, z1 light on.
  z0 <- rep(gh$z, each = Q)
  z1 <- rep(gh$z, times = Q)
  logw <- rep(gh$logw, each = Q) + rep(gh$logw, times = Q)
  log_2pi <- log(2 * pi)
  block <- function(y, centre, kmu, k) {
    C <- kmu + k * colSums(cos(outer(y, centre, "-")))
    Sn <- k * colSums(sin(outer(y, centre, "-")))
    log_i0(sqrt(C * C + Sn * Sn)) - log_i0(kmu) - length(y) * (log_2pi + log_i0(k))
  }
  out <- matrix(NA_real_, S, length(labels), dimnames = list(NULL, labels))
  for (j in seq_along(labels)) {
    yo <- y[g == labels[j] & x == 0]
    yn <- y[g == labels[j] & x == 1]
    for (s0 in seq(1L, S, by = chunk)) {
      s <- s0:min(S, s0 + chunk - 1L)
      # The light-off block depends on z0 only: draws x Q, then repeated
      # over z1 to draws x node pairs.
      ll <- block(yo, off[s], kmu_off[s], softplus(e_off[s] + outer(sd0[s], gh$z)))
      ll <- ll[, rep(seq_len(Q), each = Q), drop = FALSE]
      if (length(yn))
        ll <- ll + block(yn, on[s], kmu[s],
          softplus(e_on[s] + outer(sd0[s], z0) + outer(sd1[s], z1)))
      out[s, j] <- log_sum_exp_rows(sweep(ll, 2, logw, "+"))
    }
  }
  out
}

# "Pooled contrast": the rotation of the held-out beetle, VM(0, kmu_turn), acts on
# its light-on exits only and is integrated by the trapezoid rule on n_grid
# angles (exponentially accurate for a smooth periodic integrand). At each
# angle group_marginal_log_likelihood integrates the rest (twin of Python's
# light_group_log_likelihood).
turn_group_log_lik <- function(fit, data, n_grid = 32L, n_nodes = 8L, cores = 1L) {
  x <- data$Light
  mu <- outer(beetle_draw(fit, "b_beta0_Intercept"), rep(1, length(x))) +
    outer(beetle_draw(fit, "b_beta1_Intercept"), x)
  eta <- outer(beetle_draw(fit, "b_kappa_Intercept"), rep(1, length(x))) +
    outer(beetle_draw(fit, "b_kappa_Light"), x)
  kmu_turn <- beetle_draw(fit, "kmu_turn")
  log_norm <- log(2 * pi) + log_i0(kmu_turn)
  total <- NULL
  for (turn in seq(-pi, pi, length.out = n_grid + 1L)[-(n_grid + 1L)]) {
    ll <- group_marginal_log_likelihood(
      data$HeadingRadians, as.character(data$Individual),
      sweep(mu, 2, turn * x, "+"), eta,
      direction_kappa = beetle_draw(fit, "kmu_intercept"),
      concentration_sigma = beetle_draw(fit, "sd_Individual__kappa_Intercept"),
      concentration_slopes = list(list(
        sigma = beetle_draw(fit, "sd_Individual__kappa_Light"), x = x)),
      n_nodes = n_nodes, cores = cores) + kmu_turn * cos(turn) - log_norm
    if (is.null(total)) total <- ll else {
      top <- pmax(total, ll)
      total[] <- top + log1p(exp(pmin(total, ll) - top))
    }
  }
  total + log(2 * pi / n_grid)
}

# Leave-one-beetle-out ELPD of the three models with the light.
group_loo_light <- function(fit, data, threshold = 0.7, cores = 1L) {
  turns <- "kmu_turn" %in% posterior::variables(posterior::as_draws_array(fit))
  ll <- if (turns) turn_group_log_lik(fit, data, cores = cores) else
    light_group_log_lik(fit, data)
  r_eff <- loo::relative_eff(exp(ll), chain_id = beetle_chain_id(fit))
  res <- loo::loo(ll, r_eff = r_eff)
  group_loo_totals(list(elpd_i = res$pointwise[, "elpd_loo"],
                        pareto_k = res$diagnostics$pareto_k,
                        groups = colnames(ll), threshold = threshold,
                        log_lik = ll, loo = res))
}

group_loo_by_individual <- function(results) {
  nm <- names(results)
  out <- data.frame(beetle = results[[1]]$groups)
  for (m in nm) {
    out[[paste("elpd", m)]] <- round(results[[m]]$elpd_i, 2)
    out[[paste("k", m)]] <- round(results[[m]]$pareto_k, 2)
  }
  out[["elpd difference"]] <- round(results[[1]]$elpd_i - results[[2]]$elpd_i, 2)
  out[order(as.numeric(out$beetle)), , drop = FALSE]
}

# ---------------------------------------------------------------------
# Tables and predictions of the four models
# ---------------------------------------------------------------------

# The convergence checks of a fit in one row: divergences, the highest R-hat
# and the lowest bulk and tail ESS over every parameter (circular for the
# directions).
beetle_sampling_checks <- function(fit) {
  draws <- posterior::as_draws_array(fit)
  parameters <- grep("^(b_|sd_|r_|kmu_)", posterior::variables(draws), value = TRUE)
  directions <- grep("^b_(beta0|bias0|beta1|turn|boff|bon|thetaoff|betaon)_", parameters,
                     value = TRUE)
  checks <- do.call(rbind, lapply(parameters, function(p) parameter_diagnostics(
    p, posterior::extract_variable_matrix(draws, p), p %in% directions)))
  data.frame(divergences = count_divergences(fit),
             "highest R-hat" = sprintf("%.3f", max(checks$rhat)),
             "lowest bulk ESS" = floor(min(checks$ess_bulk)),
             "lowest tail ESS" = floor(min(checks$ess_tail)), check.names = FALSE)
}

# The population parameters of a model, one row each: what the parameter
# describes, its posterior mean and 90% HDI on a readable scale (directions in
# degrees clockwise from north, concentrations as kappa), and its names in the
# code. Parameters that add up are added draw by draw.
beetle_population_table <- function(fit, prob = 0.9) {
  available <- posterior::variables(posterior::as_draws_array(fit))
  has_light <- "b_kappa_Light" %in% available
  condition <- if (has_light) "light off" else "both conditions"
  row <- function(label, names, scale = "value") list(label = label, names = names, scale = scale)
  between <- "Between-individual concentration, \u03ba_\u03bc: "
  within <- "Within-individual concentration of a typical individual, \u03ba: "
  rows <- list(
    row(paste0("Mean direction of the population, ", condition), "b_beta0_Intercept", "direction"),
    row("Mean direction of the population, light on",
        c("b_beta0_Intercept", "b_beta1_Intercept"), "direction"),
    row("Mean direction of the population, light on", "b_betaon_Intercept", "direction"),
    row(paste0(between, condition), "kmu_intercept"),
    row("Concentration of the individuals' rotations, \u03ba_rot", "kmu_turn"),
    row(paste0(between, "light off"), "kmu_off"),
    row(paste0(between, "light on"), "kmu_on"),
    row(paste0(within, condition), "b_kappa_Intercept", "softplus"),
    row(paste0(within, "light on"), c("b_kappa_Intercept", "b_kappa_Light"), "softplus"),
    row("Differences between individuals in \u03ba, before softplus (SD)",
        "sd_Individual__kappa_Intercept"),
    row("Differences between individuals in the change of \u03ba with the light, before softplus (SD)",
        "sd_Individual__kappa_Light"))
  rows <- Filter(function(r) all(r$names %in% available), rows)
  out <- do.call(rbind, lapply(rows, function(r) {
    draws <- Reduce(`+`, lapply(r$names, function(name) beetle_draw(fit, name)))
    if (r$scale == "softplus") draws <- softplus(draws)
    v <- interval_row(draws, r$scale == "direction", prob)[c("mean", "low", "high")]
    if (r$scale == "direction") {
      v <- v * 180 / pi
      v <- sprintf("%.0f\u00b0", v - 360 * floor(v[["mean"]] / 360))
    } else v <- sprintf("%.1f", v)
    data.frame(Parameter = r$label, Mean = v[1], HDI = paste(v[2], "to", v[3]),
               name = paste(r$names, collapse = " + "))
  }))
  setNames(out, c("Parameter", "Mean", sprintf("%.0f%% HDI", 100 * prob), "Name in the code"))
}

# The population-level predictive density of the bearings at the angles `theta`,
# for any of the four models (twin of Python's new_individual_density): per posterior
# draw, the average over n_individuals simulated beetles of their von Mises
# densities, with their offsets drawn from the fitted distributions. With no
# shared light-off direction it is exactly 1 / (2 pi). Returns the mean and
# the pointwise HDI per condition.
beetle_new_individual_density <- function(fit, theta, n_draws = 1000L, n_individuals = 200L,
                                      prob = 0.9, seed = 20261220) {
  set.seed(seed)
  available <- posterior::variables(posterior::as_draws_array(fit))
  S <- length(beetle_draw(fit, "b_kappa_Intercept"))
  idx <- round(seq(1, S, length.out = min(n_draws, S)))
  has <- function(name) name %in% available
  fixed <- function(name) beetle_draw(fit, name)[idx]
  size <- length(idx) * n_individuals
  offsets <- function(name) matrix(brms::rvon_mises(size, 0, rep(fixed(name), n_individuals)),
                                   length(idx))
  normal <- function(name) matrix(rnorm(size, 0, rep(fixed(name), n_individuals)), length(idx))
  z0 <- normal("sd_Individual__kappa_Intercept")
  kappa <- list(softplus(fixed("b_kappa_Intercept") + z0))
  if (has("b_kappa_Light"))
    kappa[[2]] <- softplus(fixed("b_kappa_Intercept") + fixed("b_kappa_Light") + z0 +
                             normal("sd_Individual__kappa_Light"))
  mu <- if (!has("b_kappa_Light")) list(fixed("b_beta0_Intercept") + offsets("kmu_intercept"))
    else if (has("kmu_turn")) {
      base <- fixed("b_beta0_Intercept") + offsets("kmu_intercept")
      list(base, base + fixed("b_beta1_Intercept") + offsets("kmu_turn"))
    } else if (has("kmu_off")) {
      list(fixed("b_beta0_Intercept") + offsets("kmu_off"),
           fixed("b_beta0_Intercept") + fixed("b_beta1_Intercept") + offsets("kmu_on"))
    } else list(NULL, fixed("b_betaon_Intercept") + offsets("kmu_on"))
  curves <- lapply(seq_along(mu), function(c) {
    if (is.null(mu[[c]]))
      return(data.frame(theta = theta, mean = 1 / (2 * pi), low = 1 / (2 * pi),
                        high = 1 / (2 * pi)))
    log_norm <- log(2 * pi) + log_i0(kappa[[c]])
    d <- vapply(theta, function(t)
      rowMeans(exp(kappa[[c]] * cos(t - mu[[c]]) - log_norm)), numeric(length(idx)))
    data.frame(theta = theta, t(apply(d, 2, interval_row, prob = prob)))
  })
  if (length(curves) == 1L) curves[[2]] <- curves[[1]]
  do.call(rbind, lapply(1:2, function(c) cbind(curves[[c]],
    condition = factor(condition_labels[c], levels = condition_labels))))
}

# ---------------------------------------------------------------------
# Floodlight summaries of the treatment fit
# ---------------------------------------------------------------------

# Draws x condition matrices of the population (fixed-effect, zero
# individual deviation) mean direction and concentration, light off and on
# (twin of Python's population_directions). With the light off the
# beetles' directions have no shared mean (a circular-uniform population),
# so the light-off direction column is NA. The main figure uses these, not
# an average over the observed individuals.
beetle_population_draws <- function(fit) {
  fixed <- as.data.frame(posterior::as_draws_df(fit))
  list(mu = cbind(NA_real_, wrap_pi(fixed$b_betaon_Intercept)),
       kappa = cbind(softplus(fixed$b_kappa_Intercept),
                     softplus(fixed$b_kappa_Intercept + fixed$b_kappa_Light)))
}

# A typical beetle's (offsets at zero) sector mass and density at the lamp
# bearing, draws x condition (twin of Python's typical_mass and
# typical_density). A condition whose direction is NA has no mean
# direction: averaged over its circular-uniform population, the mass is the
# sector's share of the circle and the density 1 / (2 pi), whatever the
# concentration.
typical_mass <- function(mu, kappa, sector) {
  out <- matrix(2 * sector$halfwidth / (2 * pi), nrow(kappa), ncol(kappa))
  for (c in which(!is.na(mu[1, ])))
    out[, c] <- sector_mass(mu[, c], kappa[, c], sector$center, sector$halfwidth)
  out
}
typical_density <- function(mu, kappa, at) {
  out <- matrix(1 / (2 * pi), nrow(kappa), ncol(kappa))
  for (c in which(!is.na(mu[1, ])))
    out[, c] <- exp(vonmises_logpdf(at, mu[, c], kappa[, c]))
  out
}

# The agreement between beetles of the population, draws x condition (twin of
# Python's new_beetle_agreement): the mean resultant length of each
# condition's population of directions, 0 with the light off (circular
# uniform) and A(kmu_on) with it on. The between-individual panel shows the
# agreement of the ten fitted beetles (posterior_directions()'s
# group_alignment) with these as open points.
beetle_new_agreement <- function(fit) {
  a_on <- resultant_length_from_concentration(beetle_draw(fit, "kmu_on"))
  cbind(0 * a_on, a_on)
}

# The probability of an exit within the floodlight sector: at the
# population level (draws x condition) and for each beetle, from its fitted
# direction and concentration (twin of Python's
# floodlight_estimands()["mass_individual"]). `posterior` is
# posterior_directions()'s result and `sector` beetle_floodlight_sector()'s.
beetle_floodlight_mass <- function(population, posterior, sector) {
  with(posterior, list(
    population = typical_mass(population$mu, population$kappa, sector),
    individual = list(
      off = sector_mass(mu[, pre], kappa[, pre], sector$center, sector$halfwidth),
      on = sector_mass(mu[, post], kappa[, post], sector$center, sector$halfwidth))))
}

# The predictive density at the lamp bearing (per radian), at the
# population level and for each beetle (twin of the Python density
# supplement, plot_floodlight_density).
beetle_floodlight_density <- function(population, posterior, sector) {
  at <- sector$center
  with(posterior, list(
    population = typical_density(population$mu, population$kappa, at),
    individual = list(off = exp(vonmises_logpdf(at, mu[, pre], kappa[, pre])),
                      on = exp(vonmises_logpdf(at, mu[, post], kappa[, post])))))
}

# The observed headings of each beetle and condition, in the row order of
# posterior_directions()'s prediction_data.
beetle_observed_by_cell <- function(data, prediction_data) {
  ys <- lapply(seq_len(nrow(prediction_data)), function(j) {
    data$HeadingRadians[as.character(data$Individual) ==
      as.character(prediction_data$Individual[j]) &
      data$Light == prediction_data$Light[j]]
  })
  stopifnot(all(lengths(ys) > 0L))
  ys
}
