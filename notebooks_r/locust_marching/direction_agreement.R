# The full locust model in Stan (direction_agreement.stan, this folder): a mean
# direction for each locust, with density and order on the concentration of a
# locust's headings (kappa) and on the agreement between the locusts' mean
# directions (kappa_mu). R version of direction_agreement_model(integrate=True),
# direction_agreement_log_lik and direction_agreement_group_loo in notebooks/locust_marching.
#
# Needs the package (R/) and notebooks_r/locust_marching/posthoc.R (the gates
# LOIO_GATES and gate_table).

# The five predictor sets of the full model, each used for both concentrations
# (R twin of locust_marching models.MODELS).
candidate_rhs <- c("Intercept-only" = "1", "Density" = "t_density",
  "Order" = "t_order", "Density + Order" = "t_density + t_order",
  "Density x Order" = "t_density * t_order")

rhs_terms <- function(rhs) {
  if (rhs == "1") return(character())
  c(if (grepl("t_density", rhs, fixed = TRUE)) "t_density",
    if (grepl("t_order", rhs, fixed = TRUE)) "t_order",
    if (grepl("*", rhs, fixed = TRUE)) "t_density:t_order")
}

DIRECTION_AGREEMENT <- list(seed = 123L, chains = 4L, warmup = 2000L, sampling = 4000L,
                      adapt_delta = 0.95)

# Priors on the linear predictors, for the link of kappa and of kappa_mu: mean
# and SD of the normal priors, and the SD of the half-normal prior on sigma.
# Each intercept is centred where the concentration is 2. With a log link the
# SDs are the softplus ones ("wide"), or those times d log(kappa) / d eta of
# softplus at kappa = 2 ("matched"), as in own_direction_link.py. "medium"
# keeps the intercept's SD and halves those of the slopes and of sigma. The
# defaults are the study's model: a log link and medium priors on kappa, and
# softplus on kappa_mu.
direction_agreement_priors <- function(kappa_link = "log", kmu_link = "softplus",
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
direction_agreement_data <- function(df, rhs = "t_density * t_order") {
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

direction_agreement_stan_data <- function(d, priors = direction_agreement_priors()) {
  c(d[c("I", "K", "X", "n", "C", "S")], priors)
}

# Samples the model and returns a list with the draws (iteration x chain x
# variable) and the sampler diagnostics. `priors` also sets the links.
# The program is compiled in `dir`.
fit_direction_agreement <- function(data, stan_file, priors = direction_agreement_priors(),
                              settings = DIRECTION_AGREEMENT, dir = tempdir(), ...) {
  model <- cmdstanr::cmdstan_model(stan_file, dir = dir, ...)
  fit <- model$sample(data = direction_agreement_stan_data(data, priors), seed = settings$seed,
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
direction_agreement_gates <- function(fit) {
  d <- fit$draws
  d <- posterior::subset_draws(d, variable = setdiff(posterior::variables(d), "lp__"))
  gate_table(d, grep("^(mu$|direction)", posterior::variables(d), value = TRUE),
             sum(fit$sampler[, , "divergent__"]))
}

# Log likelihood of each locust's headings as a new locust (draw x locust).
# The mean direction integrates out exactly and the concentration offset on a
# grid of the linear predictor with spacing `step`, finer with a log link,
# where sigma is smaller.
direction_agreement_log_lik <- function(fit, step = NULL, cores = getOption("mc.cores", 1L)) {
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
direction_agreement_group_loo <- function(fit, n_draws = 1000L, cores = getOption("mc.cores", 1L)) {
  per_chain <- posterior::niterations(fit$draws)
  keep <- unique(round(seq(1, per_chain, length.out = min(n_draws, per_chain))))
  fit$draws <- posterior::subset_draws(fit$draws, iteration = keep)
  ll <- direction_agreement_log_lik(fit, cores = cores)
  chain <- rep(seq_len(posterior::nchains(fit$draws)), each = posterior::niterations(fit$draws))
  r_eff <- loo::relative_eff(exp(ll - rep(apply(ll, 2, max), each = nrow(ll))), chain_id = chain)
  x <- loo::loo(ll, r_eff = r_eff)
  data.frame(id = colnames(ll), elpd = x$pointwise[, "elpd_loo"],
             pareto_k = x$diagnostics$pareto_k)
}

# ---------------------------------------------------------------------
# The five candidates
# ---------------------------------------------------------------------
direction_agreement_cache_name <- function(name) {
  paste0("locust_d_own_direction_log_kappa_", gsub("[^A-Za-z]+", "_", name))
}

# Loads the five candidates from the fit cache, or samples and saves them, and
# checks each one's sampling. Stops on a failed check after printing it.
fit_direction_agreement_candidates <- function(df, stan_file, settings = DIRECTION_AGREEMENT) {
  fits <- list()
  gates <- list()
  for (name in names(candidate_rhs)) {
    data <- direction_agreement_data(df, candidate_rhs[[name]])
    cache <- direction_agreement_cache_name(name)
    iter <- settings$warmup + settings$sampling
    # Quiet: the fit holds its data, which is compared with the current data here.
    fit <- suppressMessages(unwrap_load_fit_cache(cache, settings$seed, iter, settings$warmup))
    if (!is.null(fit) && !(isTRUE(all.equal(fit$data, data)) &&
                           isTRUE(all.equal(fit$priors, direction_agreement_priors())))) {
      message("The saved fit ", cache, " has other data, links or priors; refitting.")
      fit <- NULL
    }
    if (is.null(fit)) {
      fit <- fit_direction_agreement(data, stan_file, settings = settings)
      unwrap_save_fit_cache(cache, fit, settings$seed, iter, settings$warmup)
    }
    gates[[name]] <- cbind(model = name, direction_agreement_gates(fit))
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
direction_agreement_comparison <- function(fits, ...) {
  results <- lapply(fits, function(fit) {
    r <- direction_agreement_group_loo(fit, ...)
    list(groups = r$id, elpd_i = r$elpd, pareto_k = r$pareto_k, elpd = sum(r$elpd),
         se = sqrt(nrow(r) * stats::var(r$elpd)), threshold = 0.7)
  })
  table <- compare_group_loo(results)
  names(table)[names(table) == "se_delta"] <- "se_delta_elpd"
  rownames(table) <- NULL
  list(table = table, results = results)
}

# Population parameters of the full model (population_table, in posthoc.R).
direction_agreement_table <- function(fit) {
  d <- posterior::subset_draws(fit$draws, variable = setdiff(
    c("mu", "kmu_intercept", "kmu_slope", "kappa_intercept", "kappa_slope", "sigma"),
    if (!fit$data$K) c("kappa_slope", "kmu_slope")))
  names <- posterior::variables(d)
  slope <- grepl("[", names, fixed = TRUE)
  names[slope] <- paste0(sub("\\[.*", "", names[slope]), "[", fit$data$terms, "]")
  posterior::variables(d) <- names
  population_table(d, FULL_MODEL_PARAMETERS)
}

# ---------------------------------------------------------------------
# Predictions
# ---------------------------------------------------------------------
# Draws for a new locust at the rows of `grid` (order, density): the population
# mean direction mu, the linear predictor eta of kappa without an offset, the
# agreement kappa_mu (draw x row) and sigma. `n_draws` evenly spaced draws.
direction_agreement_population <- function(fit, df, grid, n_draws = 2000L) {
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

# Density of a heading of a new locust at the angles theta, for one row of the
# grid (draw x angle). The mean direction integrates out exactly.
new_individual_pdf <- function(theta, pop, row, nodes = gauss_hermite_normal(21L)) {
  q <- pop$kappa_mu[, row]
  cosine <- cos(outer(-pop$mu, theta, "+"))
  out <- 0
  for (j in seq_along(nodes$z)) {
    k <- as.vector(pop$inverse_kappa(pop$eta[, row] + pop$sigma * nodes$z[j]))
    out <- out + exp(nodes$logw[j] - log_i0(k) - log_i0(q) +
      log_i0(sqrt(pmax(k^2 + q^2 + 2 * k * q * cosine, 0))))
  }
  out / (2 * pi)
}

# Posterior predictive density in the marching direction (mean and 90% HDI)
# along order at each density and along density at each order: of the locusts'
# mean directions (`between`) and of the headings of a locust with a typical
# concentration whose mean direction is the population's (`within`).
direction_agreement_predictive_density <- function(fit, df, n_grid = 50L) {
  summary_of <- function(grid) {
    pop <- direction_agreement_population(fit, df, grid, Inf)
    kappas <- list(between = pop$kappa_mu, within = pop$inverse_kappa(pop$eta))
    do.call(rbind, lapply(names(kappas), function(level) {
      k <- kappas[[level]]
      p <- exp(k * cos(pop$mu) - log_i0(k)) / (2 * pi)
      data.frame(level = level, grid, do.call(rbind, lapply(seq_len(nrow(grid)), function(j)
        as.data.frame(as.list(interval_row(p[, j], prob = 0.9))))))
    }))
  }
  list(order = summary_of(expand.grid(order = seq(0, 1, length.out = n_grid),
                                      density = density_levels)),
       density = summary_of(expand.grid(density = 2^seq(0, 6, length.out = n_grid),
                                        order = order_levels)))
}

# Median and 90% HDI of the density of a new locust's heading in each condition.
direction_agreement_polar <- function(fit, df, n_theta = 361L, n_draws = 1000L) {
  grid <- expand.grid(order = order_levels, density = density_levels)
  pop <- direction_agreement_population(fit, df, grid, n_draws)
  theta <- seq(-pi, pi, length.out = n_theta)
  pdf_summary <- do.call(rbind, lapply(seq_len(nrow(grid)), function(row) {
    p <- new_individual_pdf(theta, pop, row)
    h <- apply(p, 2, linear_hdi, prob = 0.9)
    data.frame(order = grid$order[row], density = grid$density[row], theta = theta %% (2 * pi),
               median = apply(p, 2, stats::median), low = h[1, ], high = h[2, ])
  }))
  list(theta = theta, pdf_summary = pdf_summary)
}

# Mean resultant lengths by order, at the mean density over the headings: of a
# typical locust's headings (within) and of the locusts' mean directions
# (between). Mean and 90% HDI.
direction_agreement_order_effects <- function(fit, df) {
  # The mean of t_density, written back as a density.
  grid <- data.frame(order = order_levels, density = 2^(3 * (mean(df$t_density) + 1)))
  pop <- direction_agreement_population(fit, df, grid, Inf)
  parts <- list(within = resultant_length_from_concentration(pop$inverse_kappa(pop$eta)),
                between = resultant_length_from_concentration(pop$kappa_mu))
  do.call(rbind, lapply(names(parts), function(q) do.call(rbind, lapply(seq_along(order_levels),
    function(j) data.frame(level = q, order = order_levels[j],
      as.list(interval_row(parts[[q]][, j], prob = 0.9)))))))
}

# Linear predictor of "kappa" (without the locusts' offsets) or "kmu" for every
# fitted locust, at the draws `m` (draw x locust).
fitted_predictor <- function(m, name, data) {
  as.vector(m[, paste0(name, "_intercept")]) +
    unclass(m[, sprintf("%s_slope[%d]", name, seq_len(data$K)), drop = FALSE]) %*% t(data$X)
}

# Each fitted locust's mean direction and concentration (draw x heading), for
# simulating its headings.
direction_agreement_fitted <- function(fit, df, rows) {
  m <- posterior::as_draws_matrix(fit$draws)[rows, ]
  data <- fit$data
  eta <- fitted_predictor(m, "kappa", data) +
    as.vector(m[, "sigma"]) * m[, sprintf("z[%d]", seq_len(data$I))]
  locust <- match(as.character(df$animal_id), data$ids)
  kappa <- if (fit$priors$kappa_log) exp(eta) else log1p(exp(eta))
  list(mu = matrix(m[, sprintf("direction[%d]", locust)], length(rows)),
       kappa = matrix(kappa[, locust], length(rows)))
}

# A new experiment for each of the draws `rows`: as many locusts and headings
# as in the data, every locust with a new mean direction and concentration.
# Returns the mean vector of each locust's headings (complex, draw x locust).
simulate_new_individuals <- function(fit, rows) {
  data <- fit$data
  m <- posterior::as_draws_matrix(fit$draws)[rows, ]
  noise <- matrix(stats::rnorm(length(rows) * data$I), length(rows))
  eta <- fitted_predictor(m, "kappa", data) + as.vector(m[, "sigma"]) * noise
  kappa <- if (fit$priors$kappa_log) exp(eta) else log1p(exp(eta))
  eta_mu <- fitted_predictor(m, "kmu", data)
  kappa_mu <- if (fit$priors$kmu_log) exp(eta_mu) else log1p(exp(eta_mu))
  direction <- draw_von_mises(matrix(m[, "mu"], length(rows), data$I), kappa_mu)
  locust <- rep(seq_len(data$I), data$n)
  t(vapply(seq_along(rows), function(s) {
    y <- draw_von_mises(direction[s, locust], kappa[s, locust])
    complex(real = rowsum(cos(y), locust), imaginary = rowsum(sin(y), locust)) / data$n
  }, complex(data$I)))
}
