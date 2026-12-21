# Beetles (security light): post-fit computation.
#
# Sourced by notebooks_r/beetle_light_pollution/beetle_light_pollution.ipynb (no standalone output). R twin of
# the Python notebook's local posthoc code: the circular and interval math,
# the convergence diagnostic gate, the per-draw direction posteriors and
# the data-bootstrap PPC tables. The notebook keeps the fit, prints the
# returned summary table and the seeds, and calls the figure builders from
# plots.R.

circ_mean <- function(a) atan2(mean(sin(a)), mean(cos(a)))
resultant <- function(a) Mod(mean(exp(1i * a)))
circ_sd <- function(a, m = circ_mean(a)) {
  sqrt(-2 * log(min(1, Mod(mean(exp(1i * (a - m)))))))
}
# Scaled Bessel functions avoid overflow when concentrations are large.
A1_safe <- function(k) {
  out <- besselI(k, 1, expon.scaled = TRUE) /
    besselI(k, 0, expon.scaled = TRUE)
  if (is.matrix(k)) dim(out) <- dim(k)
  out
}
vm_logpdf <- function(y, mu, kappa) {
  kappa * (cos(y - mu) - 1) - log(2 * pi) -
    log(besselI(kappa, 0, expon.scaled = TRUE))
}
hdi <- function(x, prob = 0.95) {
  x <- sort(as.numeric(x))
  stopifnot(length(x) > 1L, all(is.finite(x)))
  gap <- min(length(x) - 1L, floor(prob * length(x)))
  starts <- seq_len(length(x) - gap)
  j <- starts[which.min(x[starts + gap] - x[starts])]
  c(low = x[j], high = x[j + gap])
}
interval_row <- function(x, angular = FALSE, prob = 0.95) {
  m <- if (angular) circ_mean(x) else mean(x)
  # Unwrap angular intervals around their circular mean before drawing;
  # display endpoints can lie just beyond +/-pi to avoid a false long arc.
  z <- if (angular) m + mod_circular(x - m) else x
  c(mean = m, hdi(z, prob))
}
inverse_A1 <- function(r) {
  if (r <= 0) {
    return(0)
  }
  if (r >= 1) {
    return(Inf)
  }
  upper <- max(2, 1 / (1 - r))
  uniroot(function(k) A1_safe(k) - r, c(0, upper), tol = 1e-9)$root
}
# Exact tutorial sampler convention: scalar mu/kappa, then wrap the draw.
vmu <- function(m) circular::circular(
    m, units = "radians", template = "none", modulo = "2pi")
vm_ctrl <- list(units = "radians", template = "none", modulo = "2pi")
simulate_angles <- function(mu, kappa) {
  stopifnot(is.matrix(mu), identical(dim(mu), dim(kappa)))
  replicated <- matrix(0, nrow = nrow(mu), ncol = ncol(mu))
  for (d in seq_len(nrow(mu))) {
    for (i in seq_len(ncol(mu))) {
      replicated[d, i] <- as.numeric(circular::rvonmises(1,
        mu = vmu(mu[d, i]), kappa = kappa[d, i],
        control.circular = vm_ctrl))
    }
  }
  mod_circular(replicated)
}

diagnose_fit <- function(fit, circular_parameters = character()) {
  # NUTS divergences from the sampler parameters (count_divergences).
  divergences <- count_divergences(fit)
  if (is.na(divergences)) {
      cat("Divergences: no sampler parameters in this fit object.\n")
  } else {
      cat("Divergences:", divergences, "\n")
  }
  available <- posterior::variables(posterior::as_draws_array(fit))
  parameters <- available[grepl("^(b_|sd_|r_|kmu_)", available)]
  draws_array <- posterior::subset_draws(posterior::as_draws_array(fit),
                                         variable = parameters)
  out <- do.call(rbind, lapply(parameters, function(p) {
    # Preserve iteration x chain shape: flattening loses between-chain
    # information and would make the R-hat/ESS checks misleading.
    x <- posterior::extract_variable_matrix(draws_array, p)
    angular <- p %in% circular_parameters
    z <- if (angular) mod_circular(x - circ_mean(x)) else x
    stopifnot(all(is.finite(x)))
    data.frame(parameter = p,
      mean = if (angular) circ_mean(x) else mean(x),
      sd = if (angular) circ_sd(x) else sd(as.numeric(x)),
      rhat = if (angular) circular_rhat(x) else posterior::rhat(x),
      ess_bulk = posterior::ess_bulk(z),
      row.names = NULL, check.names = FALSE)
  }))
  out$rhat <- round(out$rhat, 4)
  out$ess_bulk <- round(out$ess_bulk, 1)
  out
}

# Predictive mass within +/- halfwidth of flood_dir, from the package's
# sector_probability. Matrix inputs are draws x unit and the result keeps
# that shape (twin of Python's _vonmises_interval_mass). `n` is kept for
# callers and no longer changes the result.
sector_mass <- function(mu, kappa, flood_dir, halfwidth, n = 181L) {
  sector_probability(mu, kappa, halfwidth, center = flood_dir)
}

# Per-draw individual-condition direction posteriors: the mu/kappa draw
# matrices over the per-individual x 2 conditions grid, the
# between-individual alignment and the individual summary table.
posterior_directions <- function(fit, data, condition_labels) {
  ids <- levels(data$Individual)
  prediction_data <- expand.grid(Individual = ids, Light = c(0, 1),
                                 KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  prediction_data$Individual <- factor(prediction_data$Individual, levels = ids)
  prediction_data$condition <- factor(prediction_data$Light,
                                       levels = c(0, 1), labels = condition_labels)
  # Draw x individual-condition matrices. Evaluate each fitted distributional
  # predictor explicitly; no arithmetic averaging across the angular seam.
  mu <- mod_circular(posterior_linpred(fit, newdata = prediction_data,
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
      as.list(interval_row(A1_safe(kappa[, j]), prob = 0.90))))
  }))
  list(ids = ids, prediction_data = prediction_data, mu = mu,
    kappa = kappa, J = J, pre = pre, post = post,
    group_alignment = group_alignment,
    individual_summary = individual_summary)
}

# Supplemental PPC: data bootstraps (group and per-individual) and the
# posterior group mean direction of the fitted beetles that the twin
# figure compares against. `mu` is posterior_directions()'s draws x
# (beetle, condition) matrix.
ppc_bootstrap_stats <- function(mu, prediction_data, ys, J,
  B_group, B_indiv, condition_labels, group_alignment) {
  bootstrap_pair <- function(y, B) {
    z <- replicate(B, mean(exp(1i * y[sample.int(length(y), length(y), replace = TRUE)])))
    list(mu = Arg(z), R = Mod(z))
  }
  boot_individual <- lapply(ys, bootstrap_pair, B = B_indiv)
  boot_group_mu <- boot_group_R <- matrix(0, nrow = B_group, ncol = 2)
  for (b in seq_len(B_group)) {
    selected <- sample.int(J, J, replace = TRUE)
    for (c in 1:2) {
      jj <- selected + (c - 1L) * J
      directions <- vapply(jj, function(j) {
        y <- ys[[j]]
        circ_mean(y[sample.int(length(y), length(y), replace = TRUE)])
      }, numeric(1))
      boot_group_mu[b, c] <- circ_mean(directions)
      boot_group_R[b, c] <- resultant(directions)
    }
  }
  # The group mean direction of the fitted beetles per draw, comparable
  # with the bootstrap's group mean (the light-off population has no mean
  # direction; twin of Python's mu_pop_off_draw / mu_pop_on_draw).
  population_mu <- cbind(Arg(rowMeans(exp(1i * mu[, seq_len(J), drop = FALSE]))),
    Arg(rowMeans(exp(1i * mu[, J + seq_len(J), drop = FALSE]))))
  list(boot_individual = boot_individual, boot_group_mu = boot_group_mu,
    boot_group_R = boot_group_R, population_mu = population_mu)
}

# Conventional replicated-data check: each individual's own conditional
# likelihood resampled on the observed sample size, summarised as the
# replicated mean resultant length next to the observed one.
replicated_stats <- function(mu, kappa, ys, draw_ids, prediction_data) {
  rep_stats <- do.call(rbind, lapply(seq_along(ys), function(j) {
    rep_mu <- matrix(mu[draw_ids, j], nrow = length(draw_ids), ncol = length(ys[[j]]))
    rep_kappa <- matrix(kappa[draw_ids, j], nrow = length(draw_ids), ncol = length(ys[[j]]))
    yrep <- simulate_angles(rep_mu, rep_kappa)
    data.frame(id = as.character(prediction_data$Individual[j]),
      condition = prediction_data$condition[j],
      as.list(interval_row(apply(yrep, 1, resultant), prob = 0.90)),
      observed = resultant(ys[[j]]))
  }))
}

# --- Leave-one-beetle-out: light model vs baseline ---------------------------
# R twin of the Python notebook's posthoc.loio_* functions. Each beetle is
# scored as a new beetle, with all of its own offsets integrated over their
# population distributions, and PSIS reweights the full-data posterior
# towards the fit without it (group_marginal_log_lik / loo_group_marginal in
# R/unwrap_helpers.R).

beetle_draw <- function(fit, name) {
  as.numeric(posterior::extract_variable(posterior::as_draws_array(fit), name))
}

beetle_chain_id <- function(fit) {
  d <- posterior::as_draws_array(fit)
  rep(seq_len(posterior::nchains(d)), each = posterior::niterations(d))
}

# Baseline model: direction offset (von Mises, kmu_intercept) in closed form,
# concentration offset (Normal) by adaptive quadrature.
loio_baseline <- function(fit_base, data, cores = 1L) {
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

# Treatment model: S x G log-likelihood with all of a beetle's own terms
# integrated out (twin of Python's condition_group_log_likelihood). Given
# its two concentration offsets, the held-out beetle's light-off direction
# returns to its circular-uniform prior and its light-on offset to the von
# Mises population around betaon (concentration kmu_on), both in closed
# form:
#   int prod_j VM(y_j | u, k) du / (2 pi) = I0(k |sum_j e^{i y_j}|) /
#     (2 pi I0(k))^n_off,
#   int prod_j VM(y_j | betaon + b, k) VM(b | 0, kmu) db =
#     I0(|kmu + k sum_j e^{i (y_j - betaon)}|) / (I0(kmu) (2 pi I0(k))^n_on).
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
  on <- beetle_draw(fit, "b_betaon_Intercept")
  kmu <- beetle_draw(fit, "kmu_on")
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
  out <- matrix(NA_real_, S, length(labels), dimnames = list(NULL, labels))
  for (j in seq_along(labels)) {
    yo <- y[g == labels[j] & x == 0]
    yn <- y[g == labels[j] & x == 1]
    r_off <- Mod(sum(exp(1i * yo)))
    for (s0 in seq(1L, S, by = chunk)) {
      s <- s0:min(S, s0 + chunk - 1L)
      # The light-off block depends on z0 only: draws x Q, then repeated
      # over z1 to draws x node pairs.
      k_off <- softplus(e_off[s] + outer(sd0[s], gh$z))
      ll <- (log_i0(k_off * r_off) -
        length(yo) * (log_2pi + log_i0(k_off)))[, rep(seq_len(Q), each = Q), drop = FALSE]
      if (length(yn)) {
        k_on <- softplus(e_on[s] + outer(sd0[s], z0) + outer(sd1[s], z1))
        cn <- colSums(cos(outer(yn, on[s], "-")))
        sn <- colSums(sin(outer(yn, on[s], "-")))
        C <- kmu[s] + k_on * cn
        Sn <- k_on * sn
        ll <- ll + log_i0(sqrt(C * C + Sn * Sn)) - log_i0(kmu[s]) -
          length(yn) * (log_2pi + log_i0(k_on))
      }
      out[s, j] <- log_sum_exp_rows(sweep(ll, 2, logw, "+"))
    }
  }
  out
}

loio_light <- function(fit, data, n_nodes = 48L, threshold = 0.7) {
  ll <- light_group_log_lik(fit, data, n_nodes)
  r_eff <- loo::relative_eff(exp(ll), chain_id = beetle_chain_id(fit))
  res <- loo::loo(ll, r_eff = r_eff)
  group_loo_totals(list(elpd_i = res$pointwise[, "elpd_loo"],
                        pareto_k = res$diagnostics$pareto_k,
                        groups = colnames(ll), threshold = threshold,
                        log_lik = ll, loo = res))
}

loio_by_beetle <- function(results) {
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
# Model plumbing of the notebook's two brms fits
# ---------------------------------------------------------------------

# The Stan pieces the direction priors need: a positive concentration
# parameter for each direction-offset vector (`kmu`, e.g. "kmu_intercept")
# and the vectorised von Mises log density those priors use.
beetle_direction_stanvars <- function(kmu) {
  stanvar(scode = paste0(paste0("  real<lower=0> ", kmu, ";", collapse = "\n"), "\n"),
          block = "parameters") + stanvar(scode = "
  real unwrap_von_mises_vect_lpdf(vector y, real mu, real kappa) {
    real lp = 0;
    for (i in 1:num_elements(y)) {
      lp += unwrap_von_mises_lpdf(y[i] | mu, kappa);
    }
    return lp;
  }
", block = "functions")
}

# Checks the generated Stan of the treatment model before sampling: every
# direction coefficient is an unconstrained real (the identity-link geometry
# of the Python twin: periodic von Mises priors, no +-pi bounds), no uniform
# box prior is used, and the direction priors appear as target terms.
beetle_check_stancode <- function(formula, data, prior, stanvars) {
  code <- make_stancode(formula, data = data, prior = prior, stanvars = stanvars)
  stopifnot(grepl("vector[K_thetaoff] b_thetaoff;", code, fixed = TRUE),
            grepl("vector[K_betaon] b_betaon;", code, fixed = TRUE),
            grepl("vector[K_bon] b_bon;", code, fixed = TRUE),
            !grepl("uniform_lpdf", code, fixed = TRUE),
            grepl("real<lower=0> kmu_on;", code, fixed = TRUE),
            grepl("unwrap_von_mises_vect_lpdf(b_thetaoff | 0, 1e-6)", code, fixed = TRUE),
            grepl("unwrap_von_mises_vect_lpdf(b_bon | 0, kmu_on)", code, fixed = TRUE))
  invisible(code)
}

# Initial values that start every chain in one 2*pi class of the direction
# coefficients. The priors and the likelihood depend on them only modulo
# 2*pi, so the posterior is a countable family of equivalent classes
# separated by high barriers, and chains in different classes fail sine
# R-hat/ESS although each is converged. The anchors come from the data:
# each beetle's light-off direction = its light-off circular mean, the
# light-on population direction = the light-on circular mean, and each
# beetle's light-on offset = its wrapped light-on mean minus that, with
# jitter too small to cross a seam. `light = FALSE` gives the baseline
# model's (no light terms). Initial values change only the sampler's path,
# never the posterior.
beetle_inits <- function(data, chains, seed, light = TRUE) {
  if (!light) {
    mu_ind <- as.numeric(tapply(data$HeadingRadians, data$Individual, circ_mean))
    anchor <- as.numeric(circ_mean(data$HeadingRadians))
    return(lapply(seq_len(chains), function(k) {
      set.seed(seed + k)
      j <- function(n) runif(n, -0.08, 0.08)
      list(b_beta0 = as.numeric(anchor + j(1)),
        b_bias0 = as.numeric(mod_circular(mu_ind - anchor) + j(length(mu_ind))),
        kmu_intercept = 30)
    }))
  }
  off <- data$Light == 0
  on <- data$Light == 1
  g_off_ind <- as.numeric(tapply(data$HeadingRadians[off], data$Individual[off], circ_mean))
  g_on_ind <- as.numeric(tapply(data$HeadingRadians[on], data$Individual[on], circ_mean))
  on_anchor <- as.numeric(circ_mean(data$HeadingRadians[on]))
  stopifnot(length(g_off_ind) == length(levels(data$Individual)),
    length(g_on_ind) == length(levels(data$Individual)),
    abs(on_anchor) < pi - 0.2)
  lapply(seq_len(chains), function(k) {
    set.seed(seed + k)
    j <- function(n) runif(n, -0.08, 0.08)
    list(b_thetaoff = as.numeric(g_off_ind + j(length(g_off_ind))),
      b_betaon = as.numeric(on_anchor + j(1)),
      b_bon = as.numeric(mod_circular(g_on_ind - on_anchor) + j(length(g_on_ind))),
      kmu_on = 30)
  })
}

# The 40 per-beetle offsets of a diagnose_fit summary (four terms x ten
# beetles), worst case per term: the number of offsets, the highest R-hat
# and the lowest bulk ESS. Returns the table and the rows that are not
# per-beetle offsets.
beetle_offset_diagnostics <- function(summary_frame) {
  term <- sub("\\[[0-9]+,", "[", sub("Individual[0-9]+$", "Individual",
                                      summary_frame$parameter))
  per_beetle <- term != summary_frame$parameter
  by_term <- split(summary_frame[per_beetle, ],
                   factor(term[per_beetle], levels = unique(term[per_beetle])))
  list(offsets = data.frame(term = names(by_term),
         n = vapply(by_term, nrow, integer(1)),
         max_rhat = vapply(by_term, function(g) max(g$rhat), numeric(1)),
         min_ess_bulk = vapply(by_term, function(g) min(g$ess_bulk), numeric(1)),
         row.names = NULL),
       population = summary_frame[!per_beetle, ])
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
  list(mu = cbind(NA_real_, mod_circular(fixed$b_betaon_Intercept)),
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
    out[, c] <- exp(vm_logpdf(at, mu[, c], kappa[, c]))
  out
}

# The agreement expected for a new beetle, draws x condition (twin of
# Python's new_beetle_agreement): the mean resultant length of each
# condition's population of directions, 0 with the light off (circular
# uniform) and A(kmu_on) with it on. The between-beetle panel shows the
# agreement of the ten fitted beetles (posterior_directions()'s
# group_alignment) with these as open points.
beetle_new_agreement <- function(fit) {
  a_on <- A1_safe(beetle_draw(fit, "kmu_on"))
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
    individual = list(off = exp(vm_logpdf(at, mu[, pre], kappa[, pre])),
                      on = exp(vm_logpdf(at, mu[, post], kappa[, post])))))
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
