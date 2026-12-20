# Locust density/order: post-fit computation.
#
# Sourced by notebooks_r/locust_marching/locust_marching.ipynb (no standalone
# output). R twin of notebooks/locust_marching/posthoc.py: the five
# hierarchical candidates with their sampling gates and the PSIS
# leave-one-individual-out comparison,
# the final-fit grid/polar/elpd0/coefficient summaries and the
# bootstrap + posterior predictive simulation helpers. The notebook
# keeps the data, the preprocessing, the seeds and the printed
# diagnostics, and calls the figure builders from
# plots.R (this folder).


# Convergence summary of a fit (this study's version of diagnose_fit):
# prints the divergences and returns the mean, SD, R-hat and bulk ESS of
# every b_, sd_, r_ and kmu_ parameter (circular for the direction
# intercept). The iteration x chain shape is kept: flattening loses the
# between-chain information R-hat needs.
locust_diagnose_fit <- function(fit, circular_parameters = character()) {
  # NUTS divergences, from the sampler parameters (count_divergences).
  cat("Divergences:", count_divergences(fit), "\n")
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


# ---------------------------------------------------------------------
# The five hierarchical candidates and their PSIS leave-one-individual-out
# (R twin of locust_marching models.MODELS / hierarchical_model /
# fit_candidates / loio_comparison).
# ---------------------------------------------------------------------
candidate_rhs <- c("Intercept-only" = "1", "Density" = "t_density",
  "Order" = "t_order", "Density + Order" = "t_density + t_order",
  "Density x Order" = "t_density * t_order")

# Slope priors (direction, concentration) of each population-level term.
slope_priors <- list(
  "t_density" = c("normal(0, pi()/2)", "normal(0, 0.6)"),
  "t_order" = c("normal(0, pi()/2)", "normal(0, 0.6)"),
  "t_density:t_order" = c("normal(0, pi()/4)", "normal(0, 0.4)"))

rhs_terms <- function(rhs) {
  if (rhs == "1") return(character())
  c(if (grepl("t_density", rhs, fixed = TRUE)) "t_density",
    if (grepl("t_order", rhs, fixed = TRUE)) "t_order",
    if (grepl("*", rhs, fixed = TRUE)) "t_density:t_order")
}

hier_formula <- function(rhs = "t_density * t_order") {
  bf(as.formula(paste("y ~", rhs)),
     as.formula(paste("kappa ~", rhs, "+ (1 | animal_id)")),
     family = unwrap_von_mises)
}

hier_priors <- function(rhs = "t_density * t_order") {
  p <- prior("unwrap_von_mises(0, 3)", class = "Intercept") +
    prior("normal(log(exp(2) - 1), 0.5)", class = "Intercept", dpar = "kappa") +
    prior("normal(log(exp(1) - 1), 0.3)", class = "sd", dpar = "kappa")
  for (term in rhs_terms(rhs)) {
    p <- p + set_prior(slope_priors[[term]][1], class = "b", coef = term) +
      set_prior(slope_priors[[term]][2], class = "b", coef = term, dpar = "kappa")
  }
  p
}

# Hard gates on every population, group-level and sd parameter: R-hat,
# bulk ESS and tail ESS (posterior package definitions) and the number of
# divergent transitions. The circular direction intercept is summarised
# after centring on its circular mean and wrapping.
LOIO_GATES <- list(max_rhat = 1.01, min_ess = 400, max_divergences = 0)

sampling_gates <- function(fit) {
  d <- posterior::as_draws_array(fit)
  vars <- posterior::variables(d)
  vars <- vars[grepl("^(b_|sd_|r_)", vars)]
  d <- posterior::subset_draws(d, variable = vars)
  x <- d[, , "b_Intercept"]
  d[, , "b_Intercept"] <- mod_circular(x - circ_mean(as.numeric(x)))
  s <- posterior::summarise_draws(d, "rhat", "ess_bulk", "ess_tail")
  np <- brms::nuts_params(fit)
  div <- sum(np$Value[np$Parameter == "divergent__"])
  out <- data.frame(n_params = nrow(s),
    max_rhat = max(s$rhat), max_rhat_param = s$variable[which.max(s$rhat)],
    min_ess_bulk = min(s$ess_bulk), min_ess_bulk_param = s$variable[which.min(s$ess_bulk)],
    min_ess_tail = min(s$ess_tail), min_ess_tail_param = s$variable[which.min(s$ess_tail)],
    divergences = div)
  out$passed <- out$max_rhat <= LOIO_GATES$max_rhat &&
    min(out$min_ess_bulk, out$min_ess_tail) >= LOIO_GATES$min_ess &&
    out$divergences <= LOIO_GATES$max_divergences
  out
}

# What varies between the five candidates: the population terms (in both
# the mean direction and the concentration) and their slope priors. Every
# candidate also has a concentration intercept per animal.
candidate_table <- function() {
  do.call(rbind, lapply(names(candidate_rhs), function(name) {
    terms <- rhs_terms(candidate_rhs[[name]])
    data.frame(model = name,
      population_terms = if (length(terms)) candidate_rhs[[name]] else "intercept only",
      slope_priors_mu_kappa = if (length(terms)) paste(vapply(terms, function(t)
        paste0(t, ": ", paste(slope_priors[[t]], collapse = "; ")), character(1)),
        collapse = " | ") else "-")
  }))
}

# Fit-cache name of a candidate (the Density x Order candidate is the final
# fit and keeps its fit-cache name).
candidate_cache_name <- function(name) {
  if (name == "Density x Order") "locust_d_final" else
    paste0("locust_d_hier_", gsub("[^A-Za-z]+", "_", name))
}

# The final fit for a formula and priors written out in the notebook. Their
# Stan code must equal that of hier_formula() and hier_priors() for the
# Density x Order candidate (the model the saved fit was sampled from), or
# this stops. The fit is then read from the fit cache "locust_d_final", or
# `fit_call` samples it and it is saved.
load_final_fit <- function(formula, prior, data, seed, iter, warmup, fit_call) {
  stanvars <- stan_unwrap_fun + modulo_circular_fun
  code <- make_stancode(formula, data = data, prior = prior, stanvars = stanvars)
  expected <- make_stancode(hier_formula("t_density * t_order"), data = data,
    prior = hier_priors("t_density * t_order"), stanvars = stanvars)
  if (!identical(code, expected))
    stop("The formula and priors differ from hier_formula() and hier_priors() ",
         "for Density x Order, which the saved fit locust_d_final was sampled from.")
  unwrap_brms_fit("locust_d_final", seed, iter, warmup, fit_call)
}

# Fit the five candidates and gate each. Stops on a failed gate after
# printing the numbers.
fit_candidates <- function(data, seed, iter, warmup, adapt_delta, chains) {
  fits <- vector("list", length(candidate_rhs))
  names(fits) <- names(candidate_rhs)
  gates <- list()
  for (name in names(candidate_rhs)) {
    rhs <- candidate_rhs[[name]]
    cache <- candidate_cache_name(name)
    fit <- unwrap_load_fit_cache(cache, seed, iter, warmup)
    if (is.null(fit)) {
      fit <- brm(hier_formula(rhs), data = data, prior = hier_priors(rhs),
        stanvars = stan_unwrap_fun + modulo_circular_fun, backend = "cmdstanr",
        chains = chains, iter = iter, warmup = warmup, cores = chains,
        seed = seed, control = list(adapt_delta = adapt_delta))
      unwrap_save_fit_cache(cache, fit, seed, iter, warmup)
    }
    g <- sampling_gates(fit)
    g <- cbind(model = name, g)
    print(g)
    if (!g$passed) stop(name, " failed the sampling gates; see the numbers above")
    fits[[name]] <- fit
    gates[[name]] <- g
  }
  list(fits = fits, gates = do.call(rbind, gates))
}

# PSIS leave-one-individual-out of one fit: each held-out individual's
# concentration offset is integrated over N(0, sd^2) by adaptive quadrature
# around each draw's and individual's mode (loo_group_marginal in
# R/unwrap_helpers.R; n_nodes matters only with method = "gauss_hermite"). The
# predictors are constant within an individual, so the linear predictors
# are computed once per individual and expanded, and loo_group_marginal
# reduces each individual to its step count and sums of cos y and sin y
# (about a minute per model on one core for 4000 draws). n_draws evenly
# spaced draws per chain are used, to bound memory (draws x 23,740
# matrices). cores runs blocks of draws in parallel (Unix only).
loio <- function(fit, data, n_draws = 1000L, n_nodes = 60L,
                 method = c("adaptive", "gauss_hermite"),
                 cores = getOption("mc.cores", 1L)) {
  method <- match.arg(method)
  ids <- as.character(data$animal_id)
  first <- data[!duplicated(ids), , drop = FALSE]
  row <- match(ids, as.character(first$animal_id))
  n_chains <- brms::nchains(fit)
  per_chain <- brms::ndraws(fit) / n_chains
  step <- max(1L, floor(per_chain / n_draws))
  keep <- seq(step, per_chain, by = step)[seq_len(min(n_draws, per_chain))]
  draw_ids <- as.vector(outer(keep, (seq_len(n_chains) - 1L) * per_chain, "+"))
  chain_id <- rep(seq_len(n_chains), each = length(keep))
  mu <- posterior_linpred(fit, newdata = first, dpar = "mu", re_formula = NA,
                          transform = FALSE, draw_ids = draw_ids)[, row]
  eta <- posterior_linpred(fit, newdata = first, dpar = "kappa", re_formula = NA,
                           transform = FALSE, draw_ids = draw_ids)[, row]
  sigma <- posterior::as_draws_matrix(fit,
    variable = "sd_animal_id__kappa_Intercept")[draw_ids, 1]
  # quiet_group_loo: the comparison table reports Pareto k per candidate
  # and the high-k individuals are listed, so loo's per-call note is dropped.
  quiet_group_loo(loo_group_marginal(data$y, ids, mu, eta = eta, chain_id = chain_id,
                     concentration_sigma = as.numeric(sigma), n_nodes = n_nodes,
                     method = method, cores = cores))
}

# Rank the candidates by PSIS-LOIO ELPD with differences paired across
# individuals. Columns match selection_forest_plot().
loio_comparison <- function(fits, data, ...) {
  results <- lapply(fits, function(f) { r <- loio(f, data, ...); gc(); r })
  table <- compare_group_loo(results)
  names(table)[names(table) == "se_delta"] <- "se_delta_elpd"
  table$best_model <- table$model[1]
  rownames(table) <- NULL
  list(table = table, results = results)
}

# Individuals with Pareto k above the threshold, per candidate.
high_k_individuals <- function(results) {
  do.call(rbind, lapply(names(results), function(name) {
    r <- results[[name]]
    i <- which(r$pareto_k > r$threshold)
    if (!length(i)) return(NULL)
    data.frame(model = name, animal_id = r$groups[i], pareto_k = r$pareto_k[i],
               elpd_i = r$elpd_i[i], row.names = NULL)
  }))
}

# Two grids, as in Python's alignment_stats: along order at each density
# level (axis "order") and along density at each order level (axis
# "density").
summarize_log_density <- function(m, k, newdata) {
  do.call(rbind, lapply(seq_len(nrow(newdata)), function(j) {
    lp <- vm_logpdf(0, m[, j], k[, j])
    # Python summarizes in log space, then exponentiates the interval.
    s <- interval_row(lp, prob = 0.9)
    data.frame(newdata[j, c("order", "density")], as.list(exp(s)))
  }))
}

final_grid_stats <- function(fit, data) {
  grid <- expand.grid(order = seq(0, 1, length.out = 50), density = density_levels)
  grid$t_order <- 2 * grid$order - 1
  grid$t_density <- 2 * log2(grid$density) / log2(64) - 1
  grid$animal_id <- data$animal_id[1]
  mu_grid <- mod_circular(posterior_linpred(fit, newdata = grid,
    dpar = "mu", transform = FALSE, re_formula = NA))
  k_grid <- posterior_linpred(fit, newdata = grid,
    dpar = "kappa", transform = TRUE, re_formula = NA)
  alignment <- A1_safe(k_grid) * cos(mu_grid)
  alignment_summary <- do.call(rbind, lapply(seq_len(nrow(grid)), function(j) {
    data.frame(grid[j, c("order", "density")], as.list(interval_row(alignment[, j], prob = 0.9)))
  }))
  density_grid <- expand.grid(density = 2^seq(0, 6, length.out = 50), order = order_levels)
  density_grid$t_order <- 2 * density_grid$order - 1
  density_grid$t_density <- 2 * log2(density_grid$density) / log2(64) - 1
  density_grid$animal_id <- data$animal_id[1]
  mu_density <- mod_circular(posterior_linpred(fit, newdata = density_grid,
    dpar = "mu", transform = FALSE, re_formula = NA))
  k_density <- posterior_linpred(fit, newdata = density_grid,
    dpar = "kappa", transform = TRUE, re_formula = NA)
  density_summary <- do.call(rbind, lapply(seq_len(nrow(density_grid)), function(j) {
    data.frame(density_grid[j, c("order", "density")],
      as.list(interval_row(A1_safe(k_density[, j]) * cos(mu_density[, j]), prob = 0.9)))
  }))
  list(grid = grid, mu_grid = mu_grid, k_grid = k_grid, density_grid = density_grid,
  mu_density = mu_density, k_density = k_density, alignment_summary = alignment_summary,
  density_summary = density_summary)
}

polar_pdf_stats <- function(fit, data) {
  cell_grid <- expand.grid(order = order_levels, density = density_levels)
  cell_grid$t_order <- 2 * cell_grid$order - 1
  cell_grid$t_density <- 2 * log2(cell_grid$density) / log2(64) - 1
  cell_grid$animal_id <- data$animal_id[1]
  m_cell <- mod_circular(posterior_linpred(fit, newdata = cell_grid,
    dpar = "mu", transform = FALSE, re_formula = NA))
  k_cell <- posterior_linpred(fit, newdata = cell_grid,
    dpar = "kappa", transform = TRUE, re_formula = NA)
  theta <- seq(-pi, pi, length.out = 900)
  pdf_summary <- do.call(rbind, lapply(seq_len(nrow(cell_grid)), function(j) {
    do.call(rbind, lapply(theta, function(t) {
      p <- exp(vm_logpdf(t, m_cell[, j], k_cell[, j]))
      data.frame(order = cell_grid$order[j], density = cell_grid$density[j],
        theta = t %% (2 * pi), median = median(p), as.list(hdi(p, 0.9)))
    }))
  }))
  list(theta = theta, pdf_summary = pdf_summary)
}

coefficient_summary <- function(fit, trace_parameters) {
  coefficient_draws <- as.data.frame(posterior::as_draws_df(fit))
  mu_pars <- trace_parameters[!grepl("b_kappa_", trace_parameters)]
  k_pars <- paste0("b_kappa_", sub("^b_", "", mu_pars))
  stopifnot(length(mu_pars) == 4L, all(grepl("b_kappa_", k_pars)))
  cs <- do.call(rbind, lapply(seq_along(mu_pars), function(j) {
    rbind(data.frame(term = j, comp = "mu",
      as.list(interval_row(coefficient_draws[[mu_pars[j]]],
        angular = mu_pars[j] == "b_Intercept"))),
      data.frame(term = j, comp = "kappa",
        as.list(interval_row(coefficient_draws[[k_pars[j]]]))))
  }))
  cs$ypos <- cs$term + ifelse(cs$comp == "kappa", 0.16, -0.16)
  cs
}

individual_ppc_simulation <- function(fit, data) {
  draw_ids <- sample.int(posterior::ndraws(posterior::as_draws_array(fit)), N_REPLICATES)
  # Subset before allocating draw x observation matrices (~23,740 columns).
  mu_obs <- mod_circular(posterior_linpred(fit, dpar = "mu", transform = FALSE, draw_ids = draw_ids))
  k_obs <- posterior_linpred(fit, dpar = "kappa", transform = TRUE, draw_ids = draw_ids)
  yrep <- simulate_angles(mu_obs, k_obs)
  animal_rows <- split(seq_len(nrow(data)), data$animal_id)
  animal_metadata <- data[vapply(animal_rows, function(ii) ii[1], integer(1)),
                          c("animal_id", "order", "density")]
  individual_ppc <- do.call(rbind, lapply(seq_along(animal_rows), function(j) {
    ii <- animal_rows[[j]]
    y <- data$y[ii]
    empirical <- replicate(B_INDIV, mean(cos(y[sample.int(length(y), length(y), replace = TRUE)])))
    predictive <- rowMeans(cos(yrep[, ii, drop = FALSE]))
    rbind(data.frame(animal_metadata[j, ], source = "data bootstrap",
      as.list(interval_row(empirical))),
      data.frame(animal_metadata[j, ], source = "posterior predictive",
      as.list(interval_row(predictive))))
  }))
  list(yrep = yrep, animal_rows = animal_rows, animal_metadata = animal_metadata,
  individual_ppc = individual_ppc)
}

cell_ppc_stats <- function(animal_metadata, data, animal_rows, yrep) {
  cell_rows <- split(seq_len(nrow(animal_metadata)),
    interaction(animal_metadata$order, animal_metadata$density, drop = TRUE))
  do.call(rbind, lapply(cell_rows, function(animals) {
    empirical <- replicate(B_DATA, {
      selected <- animals[sample.int(length(animals), length(animals), replace = TRUE)]
      mean(vapply(selected, function(j) {
        y <- data$y[animal_rows[[j]]]
        mean(cos(y[sample.int(length(y), length(y), replace = TRUE)]))
      }, numeric(1)))
    })
    predictive <- replicate(B_MODEL, {
      d <- sample.int(nrow(yrep), 1)
      selected <- animals[sample.int(length(animals), length(animals), replace = TRUE)]
      mean(vapply(selected, function(j) {
        y <- yrep[d, animal_rows[[j]]]
        mean(cos(y[sample.int(length(y), length(y), replace = TRUE)]))
      }, numeric(1)))
    })
    g <- animal_metadata[animals[1], c("order", "density")]
    rbind(data.frame(g, source = "data bootstrap", n_an = length(animals),
      as.list(interval_row(empirical))),
      data.frame(g, source = "posterior predictive", n_an = length(animals),
      as.list(interval_row(predictive))))
  }))
}
