# The full locust model in Stan (own_direction.stan, this folder): a mean
# direction for each locust, with density and order on the concentration of a
# locust's headings (kappa) and on the agreement between the locusts' mean
# directions (kappa_mu). R version of own_direction_model(integrate=True),
# own_direction_log_lik and own_direction_loio in notebooks/locust_marching.
#
# Needs R/unwrap_helpers.R and notebooks_r/locust_marching/posthoc.R (the
# candidates candidate_rhs and rhs_terms, and the gates LOIO_GATES).

OWN_DIRECTION <- list(seed = 123L, chains = 4L, warmup = 2000L, sampling = 4000L,
                      adapt_delta = 0.95)

# Priors on the linear predictors, for the link of kappa and of kappa_mu: mean
# and SD of the normal priors, and the SD of the half-normal prior on sigma.
# Each intercept is centred where the concentration is 2. With a log link the
# SDs are the softplus ones ("wide"), or those times d log(kappa) / d eta of
# softplus at kappa = 2 ("matched"), as in own_direction_link.py. "medium"
# keeps the intercept's SD and halves those of the slopes and of sigma. The
# defaults are the study's model: a log link and medium priors on kappa, and
# softplus on kappa_mu.
own_direction_priors <- function(kappa_link = "log", kmu_link = "softplus",
                                 log_priors = c("medium", "matched", "wide")) {
  log_priors <- match.arg(log_priors)
  prior <- function(link, intercept_sd) {
    link <- match.arg(link, c("softplus", "log"))
    f <- c(intercept = 1, other = 1)
    if (link == "log") {
      m <- (1 - exp(-2)) / 2
      f[] <- switch(log_priors, matched = c(m, m), wide = c(1, 1), medium = c(1, 0.5))
    }
    list(intercept = c(if (link == "log") log(2) else log(expm1(2)), f[["intercept"]] * intercept_sd),
         slope = c(0, f[["other"]] * 2), sigma = f[["other"]] * 2)
  }
  kappa <- prior(kappa_link, 0.5)
  kmu <- prior(kmu_link, 1)
  list(kappa_log = as.integer(kappa_link == "log"), kmu_log = as.integer(kmu_link == "log"),
       kappa_intercept_prior = kappa$intercept, kappa_slope_prior = kappa$slope,
       kmu_intercept_prior = kmu$intercept, kmu_slope_prior = kmu$slope,
       sigma_prior = kappa$sigma)
}

# One row per locust: its number of headings n and the sums C and S of their
# cosines and sines, with density, order and their product centred on their
# means over the headings, as brms and Bambi centre them.
own_direction_data <- function(df, rhs = "t_density * t_order") {
  ids <- droplevels(factor(df$animal_id))
  first <- df[!duplicated(ids), ]
  first <- first[match(levels(ids), as.character(first$animal_id)), ]
  n <- as.vector(table(ids))
  X <- cbind(t_density = first$t_density, t_order = first$t_order,
             "t_density:t_order" = first$t_density * first$t_order)
  X <- X[, rhs_terms(rhs), drop = FALSE]
  X <- sweep(X, 2, colSums(X * n) / sum(n))
  list(I = nlevels(ids), K = ncol(X), X = X, n = n,
       C = as.vector(rowsum(cos(df$y), ids)), S = as.vector(rowsum(sin(df$y), ids)),
       terms = colnames(X), ids = levels(ids))
}

own_direction_stan_data <- function(d, priors = own_direction_priors()) {
  c(d[c("I", "K", "X", "n", "C", "S")], priors)
}

# Samples the model and returns a list with the draws (iteration x chain x
# variable) and the sampler diagnostics. `priors` also sets the links.
# The program is compiled in `dir`.
fit_own_direction <- function(data, stan_file, priors = own_direction_priors(),
                              settings = OWN_DIRECTION, dir = tempdir(), ...) {
  model <- cmdstanr::cmdstan_model(stan_file, dir = dir, ...)
  fit <- model$sample(data = own_direction_stan_data(data, priors), seed = settings$seed,
    chains = settings$chains, parallel_chains = settings$chains,
    iter_warmup = settings$warmup, iter_sampling = settings$sampling,
    adapt_delta = settings$adapt_delta, refresh = 500)
  keep <- c("lp__", "mu", "kappa_intercept", if (data$K) "kappa_slope", "sigma", "z",
            "kmu_intercept", if (data$K) "kmu_slope", "direction")
  list(draws = fit$draws(keep), sampler = fit$sampler_diagnostics(), data = data,
       priors = priors, settings = settings, cmdstan = as.character(cmdstanr::cmdstan_version()))
}

# R-hat, bulk and tail ESS of every parameter, and the divergences. Angles are
# centred on their circular mean first, because some locusts walk against the
# march, where the angle wraps.
own_direction_gates <- function(fit) {
  d <- fit$draws
  d <- posterior::subset_draws(d, variable = setdiff(posterior::variables(d), "lp__"))
  for (v in grep("^(mu$|direction)", posterior::variables(d), value = TRUE)) {
    x <- d[, , v]
    d[, , v] <- mod_circular(x - circ_mean(as.numeric(x)))
  }
  s <- posterior::summarise_draws(d, "rhat", "ess_bulk", "ess_tail")
  divergences <- sum(fit$sampler[, , "divergent__"])
  data.frame(n_params = nrow(s),
    max_rhat = max(s$rhat), max_rhat_param = s$variable[which.max(s$rhat)],
    min_ess_bulk = min(s$ess_bulk), min_ess_bulk_param = s$variable[which.min(s$ess_bulk)],
    min_ess_tail = min(s$ess_tail), min_ess_tail_param = s$variable[which.min(s$ess_tail)],
    divergences = divergences,
    passed = max(s$rhat) <= LOIO_GATES$max_rhat &&
      min(s$ess_bulk, s$ess_tail) >= LOIO_GATES$min_ess &&
      divergences <= LOIO_GATES$max_divergences)
}

# log I0(x) for x >= 0. besselI() returns 0 above 1e5, and the grid below needs
# larger values, so x above 50 uses the asymptotic series (error below 1e-13).
log_i0_wide <- function(x) {
  large <- x > 50
  out <- x
  out[!large] <- log_i0(x[!large])
  y <- 1 / (8 * x[large])
  out[large] <- x[large] - 0.5 * log(2 * pi * x[large]) +
    log1p(y * (1 + y * (9 / 2 + y * (75 / 2 + y * (3675 / 8 + y * (59535 / 8 + y * 2401245 / 16))))))
  out
}

# Log likelihood of each locust's headings as a new locust (draw x locust).
# The mean direction integrates out exactly and the concentration offset on a
# grid of the linear predictor with spacing `step`, finer with a log link,
# where sigma is smaller.
own_direction_log_lik <- function(fit, step = NULL, cores = getOption("mc.cores", 1L)) {
  data <- fit$data
  if (is.null(step)) step <- if (fit$priors$kappa_log) 0.04 else 0.125
  inverse_link <- function(eta, log_link) if (log_link) exp(eta) else log1p(exp(eta))
  m <- posterior::as_draws_matrix(fit$draws)
  linear <- function(name) {
    eta <- matrix(m[, paste0(name, "_intercept")], nrow(m), data$I)
    if (data$K) eta <- eta + m[, sprintf("%s_slope[%d]", name, seq_len(data$K))] %*% t(data$X)
    unclass(eta)
  }
  sigma <- as.vector(m[, "sigma"])
  if (min(sigma) < step) stop("the smallest sigma is below the grid spacing; use a smaller step")
  mu <- as.vector(m[, "mu"])
  eta <- linear("kappa")
  kappa_mu <- inverse_link(linear("kmu"), fit$priors$kmu_log)
  grid <- if (fit$priors$kappa_log) seq(-12, 12, by = step) else seq(-15, 60, by = step)
  kappa <- inverse_link(grid, fit$priors$kappa_log)
  log_i0_kappa <- log_i0_wide(kappa) + log(2 * pi)
  one <- function(i) {
    ll <- vapply(seq_along(grid), function(g) {
      a <- kappa[g] * data$C[i] + kappa_mu[, i] * cos(mu)
      b <- kappa[g] * data$S[i] + kappa_mu[, i] * sin(mu)
      log_i0_wide(sqrt(a^2 + b^2)) - data$n[i] * log_i0_kappa[g] +
        stats::dnorm(grid[g], eta[, i], sigma, log = TRUE)
    }, numeric(nrow(m)))
    top <- apply(ll, 1, max)
    top + log(rowSums(exp(ll - top))) + log(step) - log_i0_wide(kappa_mu[, i])
  }
  parts <- parallel::mclapply(seq_len(data$I), one, mc.cores = cores)
  lost <- !vapply(parts, is.numeric, logical(1))
  if (any(lost)) stop(sum(lost), " of ", length(parts), " locusts have no result ",
    "(a parallel worker failed or died, often for lack of memory); rerun with fewer cores")
  out <- simplify2array(parts)
  colnames(out) <- data$ids
  out
}

# PSIS leave-one-individual-out: elpd and Pareto k of each locust, from
# `n_draws` evenly spaced draws per chain.
own_direction_loio <- function(fit, n_draws = 1000L, cores = getOption("mc.cores", 1L)) {
  per_chain <- posterior::niterations(fit$draws)
  keep <- unique(round(seq(1, per_chain, length.out = min(n_draws, per_chain))))
  fit$draws <- posterior::subset_draws(fit$draws, iteration = keep)
  ll <- own_direction_log_lik(fit, cores = cores)
  chain <- rep(seq_len(posterior::nchains(fit$draws)), each = posterior::niterations(fit$draws))
  r_eff <- loo::relative_eff(exp(ll - rep(apply(ll, 2, max), each = nrow(ll))), chain_id = chain)
  x <- loo::loo(ll, r_eff = r_eff)
  data.frame(id = colnames(ll), elpd = x$pointwise[, "elpd_loo"],
             pareto_k = x$diagnostics$pareto_k)
}

# ---------------------------------------------------------------------
# The five candidates
# ---------------------------------------------------------------------
own_direction_cache_name <- function(name) {
  paste0("locust_d_own_direction_log_kappa_", gsub("[^A-Za-z]+", "_", name))
}

# Loads the five candidates from the fit cache, or samples and saves them, and
# checks each one's sampling. Stops on a failed check after printing it.
fit_own_direction_candidates <- function(df, stan_file, settings = OWN_DIRECTION) {
  fits <- list()
  gates <- list()
  for (name in names(candidate_rhs)) {
    data <- own_direction_data(df, candidate_rhs[[name]])
    cache <- own_direction_cache_name(name)
    iter <- settings$warmup + settings$sampling
    # Quiet: the fit holds its data, which is compared with the current data here.
    fit <- suppressMessages(unwrap_load_fit_cache(cache, settings$seed, iter, settings$warmup))
    if (!is.null(fit) && !(isTRUE(all.equal(fit$data, data)) &&
                           isTRUE(all.equal(fit$priors, own_direction_priors())))) {
      message("The saved fit ", cache, " has other data, links or priors; refitting.")
      fit <- NULL
    }
    if (is.null(fit)) {
      fit <- fit_own_direction(data, stan_file, settings = settings)
      unwrap_save_fit_cache(cache, fit, settings$seed, iter, settings$warmup)
    }
    gates[[name]] <- cbind(model = name, own_direction_gates(fit))
    if (!gates[[name]]$passed) {
      print(gates[[name]])
      stop(name, " failed the sampling checks; see the numbers above")
    }
    fits[[name]] <- fit
  }
  list(fits = fits, gates = do.call(rbind, unname(gates)))
}

# Leave-one-individual-out scores of every candidate, ranked by ELPD, with
# differences paired across individuals (compare_group_loo).
own_direction_comparison <- function(fits, ...) {
  results <- lapply(fits, function(fit) {
    r <- own_direction_loio(fit, ...)
    list(groups = r$id, elpd_i = r$elpd, pareto_k = r$pareto_k, elpd = sum(r$elpd),
         se = sqrt(nrow(r) * stats::var(r$elpd)), threshold = 0.7)
  })
  table <- compare_group_loo(results)
  names(table)[names(table) == "se_delta"] <- "se_delta_elpd"
  rownames(table) <- NULL
  list(table = table, results = results)
}

# Mean and 90% HDI, R-hat and ESS of the population parameters.
own_direction_summary <- function(fit) {
  d <- posterior::subset_draws(fit$draws, variable = setdiff(
    c("mu", "kappa_intercept", "kappa_slope", "sigma", "kmu_intercept", "kmu_slope"),
    if (!fit$data$K) c("kappa_slope", "kmu_slope")))
  out <- do.call(rbind, lapply(posterior::variables(d), function(v) {
    x <- posterior::extract_variable_matrix(d, v)
    angular <- v == "mu"
    z <- if (angular) mod_circular(x - circ_mean(x)) else x
    data.frame(parameter = v, as.list(interval_row(as.numeric(x), angular, 0.9)),
      rhat = posterior::rhat(z), ess_bulk = posterior::ess_bulk(z),
      ess_tail = posterior::ess_tail(z))
  }))
  i <- match(sub(".*\\[(\\d+)\\]", "\\1", out$parameter), seq_len(fit$data$K))
  out$parameter <- ifelse(is.na(i), out$parameter,
    paste0(sub("_slope.*", "", out$parameter), " ", fit$data$terms[i]))
  out
}

# ---------------------------------------------------------------------
# Predictions
# ---------------------------------------------------------------------
# Draws for a new locust at the rows of `grid` (order, density): the population
# mean direction mu, the linear predictor eta of kappa without an offset, the
# agreement kappa_mu (draw x row) and sigma. `n_draws` evenly spaced draws.
own_direction_population <- function(fit, df, grid, n_draws = 2000L) {
  m <- posterior::as_draws_matrix(fit$draws)
  m <- m[unique(round(seq(1, nrow(m), length.out = min(n_draws, nrow(m))))), ]
  d <- 2 * log2(grid$density) / log2(64) - 1
  o <- 2 * grid$order - 1
  centre <- c(mean(df$t_density), mean(df$t_order), mean(df$t_density * df$t_order))
  X <- sweep(cbind("t_density" = d, "t_order" = o, "t_density:t_order" = d * o), 2, centre)
  X <- X[, fit$data$terms, drop = FALSE]
  linear <- function(name) unclass(as.vector(m[, paste0(name, "_intercept")]) +
    m[, sprintf("%s_slope[%d]", name, seq_len(ncol(X))), drop = FALSE] %*% t(X))
  inverse <- function(eta, log_link) if (log_link) exp(eta) else log1p(exp(eta))
  list(mu = as.vector(m[, "mu"]), eta = linear("kappa"), sigma = as.vector(m[, "sigma"]),
       kappa_mu = inverse(linear("kmu"), fit$priors$kmu_log),
       inverse_kappa = function(eta) inverse(eta, fit$priors$kappa_log))
}

# E[cos y] of a new locust (draw x row): the mean resultant length of its
# headings, averaged over the concentration offset, times that of the
# locusts' mean directions, times cos(mu).
new_locust_alignment <- function(pop, nodes = gauss_hermite_normal(21L)) {
  within <- 0
  for (j in seq_along(nodes$z))
    within <- within + exp(nodes$logw[j]) * A1_safe(pop$inverse_kappa(pop$eta + pop$sigma * nodes$z[j]))
  within * A1_safe(pop$kappa_mu) * cos(pop$mu)
}

# Density of a heading of a new locust at the angles theta, for one row of the
# grid (draw x angle). The mean direction integrates out exactly.
new_locust_pdf <- function(theta, pop, row, nodes = gauss_hermite_normal(21L)) {
  q <- pop$kappa_mu[, row]
  cosine <- cos(outer(-pop$mu, theta, "+"))
  out <- 0
  for (j in seq_along(nodes$z)) {
    k <- as.vector(pop$inverse_kappa(pop$eta[, row] + pop$sigma * nodes$z[j]))
    out <- out + exp(nodes$logw[j] - log_i0_wide(k) - log_i0_wide(q) +
      log_i0_wide(sqrt(pmax(k^2 + q^2 + 2 * k * q * cosine, 0))))
  }
  out / (2 * pi)
}

# Mean and 90% HDI of a new locust's alignment along order at each density, and
# along density at each order.
own_direction_alignment <- function(fit, df, n_grid = 50L) {
  summary_of <- function(grid) {
    a <- new_locust_alignment(own_direction_population(fit, df, grid))
    cbind(grid, do.call(rbind, lapply(seq_len(nrow(grid)), function(j)
      as.data.frame(as.list(interval_row(a[, j], prob = 0.9))))))
  }
  list(order = summary_of(expand.grid(order = seq(0, 1, length.out = n_grid),
                                      density = density_levels)),
       density = summary_of(expand.grid(density = 2^seq(0, 6, length.out = n_grid),
                                        order = order_levels)))
}

# Median and 90% HDI of the density of a new locust's heading in each condition.
own_direction_polar <- function(fit, df, n_theta = 361L, n_draws = 1000L) {
  grid <- expand.grid(order = order_levels, density = density_levels)
  pop <- own_direction_population(fit, df, grid, n_draws)
  theta <- seq(-pi, pi, length.out = n_theta)
  pdf_summary <- do.call(rbind, lapply(seq_len(nrow(grid)), function(row) {
    p <- new_locust_pdf(theta, pop, row)
    h <- apply(p, 2, hdi, prob = 0.9)
    data.frame(order = grid$order[row], density = grid$density[row], theta = theta %% (2 * pi),
               median = apply(p, 2, stats::median), low = h[1, ], high = h[2, ])
  }))
  list(theta = theta, pdf_summary = pdf_summary)
}

# Mean resultant lengths by order, at the mean density over the headings: of a
# typical locust's headings (concentration) and of the locusts' mean
# directions (agreement). Mean and 90% HDI.
own_direction_order_effects <- function(fit, df) {
  # The mean of t_density, written back as a density.
  grid <- data.frame(order = order_levels, density = 2^(3 * (mean(df$t_density) + 1)))
  pop <- own_direction_population(fit, df, grid, Inf)
  parts <- list(concentration = A1_safe(pop$inverse_kappa(pop$eta)),
                agreement = A1_safe(pop$kappa_mu))
  do.call(rbind, lapply(names(parts), function(q) do.call(rbind, lapply(seq_along(order_levels),
    function(j) data.frame(quantity = q, order = order_levels[j],
      as.list(interval_row(parts[[q]][, j], prob = 0.9)))))))
}

# Each fitted locust's mean direction and concentration (draw x heading), for
# simulating its headings.
own_direction_fitted <- function(fit, df, rows) {
  m <- posterior::as_draws_matrix(fit$draws)[rows, ]
  data <- fit$data
  eta <- as.vector(m[, "kappa_intercept"]) +
    m[, sprintf("kappa_slope[%d]", seq_len(data$K)), drop = FALSE] %*% t(data$X) +
    as.vector(m[, "sigma"]) * m[, sprintf("z[%d]", seq_len(data$I))]
  locust <- match(as.character(df$animal_id), data$ids)
  kappa <- if (fit$priors$kappa_log) exp(eta) else log1p(exp(eta))
  list(mu = matrix(m[, sprintf("direction[%d]", locust)], length(rows)),
       kappa = matrix(kappa[, locust], length(rows)))
}
