# The full locust model in Stan (own_direction.stan, this folder): a mean
# direction for each locust, with density and order on the concentration of a
# locust's headings (kappa) and on the agreement between the locusts' mean
# directions (kappa_mu). R version of own_direction_model(integrate=True),
# own_direction_log_lik and own_direction_loio in notebooks/locust_marching.
#
# Needs R/unwrap_helpers.R and notebooks_r/locust_marching/posthoc.R (the
# candidates candidate_rhs and rhs_terms, and the gates LOIO_GATES).

OWN_DIRECTION <- list(seed = 123L, chains = 4L, warmup = 2000L, sampling = 2000L,
                      adapt_delta = 0.95)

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

own_direction_stan_data <- function(d) d[c("I", "K", "X", "n", "C", "S")]

# Samples the model and returns a list with the draws (iteration x chain x
# variable) and the sampler diagnostics.
fit_own_direction <- function(data, stan_file, settings = OWN_DIRECTION, ...) {
  model <- cmdstanr::cmdstan_model(stan_file, ...)
  fit <- model$sample(data = own_direction_stan_data(data), seed = settings$seed,
    chains = settings$chains, parallel_chains = settings$chains,
    iter_warmup = settings$warmup, iter_sampling = settings$sampling,
    adapt_delta = settings$adapt_delta, refresh = 500)
  keep <- c("lp__", "mu", "kappa_intercept", if (data$K) "kappa_slope", "sigma", "z",
            "kmu_intercept", if (data$K) "kmu_slope", "direction")
  list(draws = fit$draws(keep), sampler = fit$sampler_diagnostics(), data = data,
       settings = settings, cmdstan = as.character(cmdstanr::cmdstan_version()))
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

# Log likelihood of each locust's headings as a new locust (draw x locust).
# The mean direction integrates out exactly and the concentration offset on a
# grid of the linear predictor with spacing `step`.
own_direction_log_lik <- function(fit, step = 0.125, cores = getOption("mc.cores", 1L)) {
  data <- fit$data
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
  kappa_mu <- log1p(exp(linear("kmu")))
  grid <- seq(-15, 60, by = step)
  kappa <- log1p(exp(grid))
  log_i0_kappa <- log_i0(kappa) + log(2 * pi)
  one <- function(i) {
    ll <- vapply(seq_along(grid), function(g) {
      a <- kappa[g] * data$C[i] + kappa_mu[, i] * cos(mu)
      b <- kappa[g] * data$S[i] + kappa_mu[, i] * sin(mu)
      log_i0(sqrt(a^2 + b^2)) - data$n[i] * log_i0_kappa[g] +
        stats::dnorm(grid[g], eta[, i], sigma, log = TRUE)
    }, numeric(nrow(m)))
    top <- apply(ll, 1, max)
    top + log(rowSums(exp(ll - top))) + log(step) - log_i0(kappa_mu[, i])
  }
  out <- simplify2array(parallel::mclapply(seq_len(data$I), one, mc.cores = cores))
  colnames(out) <- data$ids
  out
}

# PSIS leave-one-individual-out: elpd and Pareto k of each locust.
own_direction_loio <- function(fit, cores = getOption("mc.cores", 1L)) {
  ll <- own_direction_log_lik(fit, cores = cores)
  chain <- rep(seq_len(posterior::nchains(fit$draws)), each = posterior::niterations(fit$draws))
  r_eff <- loo::relative_eff(exp(ll - rep(apply(ll, 2, max), each = nrow(ll))), chain_id = chain)
  x <- loo::loo(ll, r_eff = r_eff)
  data.frame(id = colnames(ll), elpd = x$pointwise[, "elpd_loo"],
             pareto_k = x$diagnostics$pareto_k)
}
