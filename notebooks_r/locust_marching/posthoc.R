# Locust density/order: post-fit computation.
#
# Sourced by notebooks_r/locust_marching/locust_marching.ipynb (no standalone
# output). R twin of notebooks/locust_marching/posthoc.py: the five predictor
# sets, the sampling gates, the summaries of the model of one mean direction per
# locust, and the bootstrap and posterior predictive simulation of the full
# model. The full model itself, its leave-one-individual-out comparison and its
# predictions are in direction_agreement.R. The notebook keeps the data, the
# preprocessing, the seeds and the printed diagnostics, and calls the figure
# builders from plots.R (this folder).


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

# Hard gates on every population, group-level and sd parameter: R-hat,
# bulk ESS and tail ESS (posterior package definitions) and the number of
# divergent transitions. Each angle in `angular` is summarised after centring
# on its circular mean and wrapping.
LOIO_GATES <- list(max_rhat = 1.01, min_ess = 400, max_divergences = 0)

gate_table <- function(draws, angular, divergences) {
  for (v in angular) {
    x <- draws[, , v]
    draws[, , v] <- wrap_pi(x - circular_mean(as.numeric(x)))
  }
  s <- posterior::summarise_draws(draws, "rhat", "ess_bulk", "ess_tail")
  data.frame(n_params = nrow(s),
    max_rhat = max(s$rhat), max_rhat_param = s$variable[which.max(s$rhat)],
    min_ess_bulk = min(s$ess_bulk), min_ess_bulk_param = s$variable[which.min(s$ess_bulk)],
    min_ess_tail = min(s$ess_tail), min_ess_tail_param = s$variable[which.min(s$ess_tail)],
    divergences = divergences,
    passed = max(s$rhat) <= LOIO_GATES$max_rhat &&
      min(s$ess_bulk, s$ess_tail) >= LOIO_GATES$min_ess &&
      divergences <= LOIO_GATES$max_divergences)
}

sampling_gates <- function(fit) {
  d <- posterior::as_draws_array(fit)
  vars <- posterior::variables(d)
  d <- posterior::subset_draws(d, variable = vars[grepl("^(b_|sd_|r_)", vars)])
  gate_table(d, "b_Intercept", count_divergences(fit))
}

# One von Mises draw per element of mu and kappa (matrices of the same shape),
# by Best and Fisher's rejection method, over all elements at once.
draw_von_mises <- function(mu, kappa) {
  r <- pmax(kappa, 1e-6)
  tau <- 1 + sqrt(1 + 4 * r^2)
  rho <- (tau - sqrt(2 * tau)) / (2 * r)
  r <- ifelse(kappa > 1e5, 1 + 1 / (2 * kappa), (1 + rho^2) / (2 * rho))
  out <- mu
  todo <- seq_along(mu)
  while (length(todo)) {
    z <- cospi(stats::runif(length(todo)))
    f <- pmin(1, (1 + r[todo] * z) / (r[todo] + z))
    a <- kappa[todo] * (r[todo] - f)
    u <- stats::runif(length(todo))
    accept <- a * (2 - a) > u | log(a / u) + 1 >= a
    accept[is.na(accept)] <- FALSE
    hit <- todo[accept]
    out[hit] <- mu[hit] + sample(c(-1, 1), length(hit), TRUE) * acos(f[accept])
    todo <- todo[!accept]
  }
  wrap_pi(out)
}

# Headings simulated for every fitted locust from its own mean direction and
# concentration (direction_agreement_fitted), with the alignment of each locust in
# the data (bootstrap over its headings) and in the simulations.
individual_ppc_simulation <- function(fit, data) {
  fitted <- direction_agreement_fitted(fit, data,
    sample.int(posterior::ndraws(fit$draws), N_REPLICATES))
  yrep <- draw_von_mises(fitted$mu, fitted$kappa)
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


# ---------------------------------------------------------------------
# Step 1: one mean direction per locust
# ---------------------------------------------------------------------
# One row per locust: the direction y of its mean step (the steps have equal
# length) and its scaled predictors.
mean_direction_table <- function(data) {
  ids <- droplevels(factor(data$animal_id))
  first <- match(levels(ids), as.character(data$animal_id))
  data.frame(animal_id = levels(ids),
    y = atan2(as.vector(rowsum(sin(data$y), ids)), as.vector(rowsum(cos(data$y), ids))),
    data[first, c("order", "density", "t_density", "t_order")], row.names = NULL)
}

# Agreement between the locusts' mean directions by order, at the mean density
# over the headings: mean resultant length with its 90% HDI.
mean_direction_order_effects <- function(fit, data) {
  grid <- data.frame(t_order = 2 * order_levels - 1, t_density = mean(data$t_density))
  k <- posterior_linpred(fit, newdata = grid, dpar = "kappa", transform = TRUE)
  do.call(rbind, lapply(seq_along(order_levels), function(j)
    data.frame(quantity = "agreement", order = order_levels[j],
      as.list(interval_row(resultant_length_from_concentration(k[, j]), prob = 0.9)))))
}

# Mean resultant length of the locusts' mean directions at each order.
observed_agreement <- function(means) {
  g <- split(means$y, factor(means$order))
  data.frame(order = sort(unique(means$order)), observed = vapply(g, resultant_length, 0))
}

# The two quantities that the models describe, computed from the headings at
# each order: `concentration` is the mean resultant length of a locust's
# headings, averaged over the locusts with at least `min_steps` steps (with few
# steps it is biased upwards), and `agreement` that of the locusts' mean
# directions.
observed_resultant_lengths <- function(data, min_steps = 10) {
  means <- mean_direction_table(data)
  headings <- split(data$y, droplevels(factor(data$animal_id)))
  within <- vapply(headings, resultant_length, 0)[means$animal_id]
  enough <- lengths(headings)[means$animal_id] >= min_steps
  between <- observed_agreement(means)
  rbind(
    data.frame(quantity = "concentration", order = between$order,
      value = as.vector(tapply(within[enough], factor(means$order[enough]), mean))),
    data.frame(quantity = "agreement", order = between$order, value = between$observed))
}
