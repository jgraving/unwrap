# Locust direction/mixture: post-fit computation.
#
# Sourced by notebooks_r/locust_decision/locust_decision.ipynb
# (no standalone output). R twin of notebooks/locust_decision/posthoc.py: the von
# Mises mixture math, the posterior state extraction
# and convergence diagnostics, the PSIS-LOO helper, the parameter
# and hypothesis tables, and the posterior predictive
# check. The notebook keeps the data, the preprocessing, the fits
# (and their fit-cache names), the seeds and the printed post-hoc
# tables, and calls the figure builders from
# plots.R (this folder).

clip_mixture_weight <- function(w) {
  w1 <- pmax(w, 1e-12)
  w2 <- pmax(1 - w, 1e-12)
  w1 / (w1 + w2)
}

mixture_at <- function(theta, state, clip = FALSE) {
  W <- state$weight
  stopifnot(is.matrix(W), identical(dim(W), dim(state$muone)))
  if (clip) {
    W <- clip_mixture_weight(W)
    log_w1 <- log(W)
    log_w2 <- log1p(-W)
  } else {
    log_w1 <- -softplus(-state$eta)
    log_w2 <- -softplus(state$eta)
  }
  log_add_exp(log_w1 + vonmises_logpdf(theta, state$muone, state$kone),
          log_w2 + vonmises_logpdf(theta, state$mutwo, state$ktwo))
}

extract_state <- function(fit, bimodal = TRUE) {
  draws <- posterior::as_draws_array(fit)
  draw_index <- expand.grid(.iteration = seq_len(dim(draws)[1]),
    .chain = seq_len(dim(draws)[2]), KEEP.OUT.ATTRS = FALSE)
  get <- function(name) {
    stopifnot(name %in% posterior::variables(draws))
    as.numeric(draws[, , name])
  }
  predict_matrix <- function(dpar, transform = FALSE) {
    x <- t(posterior_linpred(fit, newdata = animal_grid,
                            dpar = dpar, transform = transform))
    stopifnot(identical(dim(x), c(num_individuals, nrow(draw_index))))
    x
  }
  m1 <- wrap_pi(predict_matrix("mu"))
  k1 <- predict_matrix("kappa", transform = TRUE)
  # The one-direction model's population direction is the parameter mu_pop.
  p1 <- get(if (bimodal) "b_popone_Intercept" else "mu_pop")
  kp1 <- softplus(get("b_kappa_Intercept"))
  if (!bimodal) {
    return(list(draws = draw_index, muone = m1, kone = k1,
      pop_muone = matrix(wrap_pi(p1), nrow = 1L),
      pop_kone = matrix(kp1, nrow = 1L),
      quantities = c(list(mu_pop = wrap_pi(p1), mu_kappa = get("kmu_one"),
        kappa_log_pop = get("b_kappa_Intercept"), kappa_pop = kp1,
        kappa_sigma = get("sd_animal__kappa_Intercept")),
        setNames(lapply(seq_len(num_individuals), function(i) m1[i, ]),
                 paste0("mu[", seq_len(num_individuals), "]")),
        setNames(lapply(seq_len(num_individuals), function(i) k1[i, ]),
                 paste0("kappa[", seq_len(num_individuals), "]")))))
  }
  m2 <- wrap_pi(predict_matrix("mutwo"))
  k2 <- predict_matrix("kappatwo", transform = TRUE)
  eta <- predict_matrix("eta")
  p2 <- get("b_poptwo_Intercept")
  kp2 <- softplus(get("b_kappatwo_Intercept"))
  eta_pop <- get("b_eta_Intercept")
  first_component <- get("first_component")
  stopifnot(all(first_component %in% 1:2),
            all((first_component == 2) == (wrap_pi(p1) > wrap_pi(p2))))
  swap <- first_component == 2
  # Read the saved Stan index for all summaries and predictive draws.
  reorder_pair <- function(a, b) {
    stopifnot(identical(dim(a), dim(b)), ncol(a) == length(swap))
    first <- a
    second <- b
    first[, swap] <- b[, swap, drop = FALSE]
    second[, swap] <- a[, swap, drop = FALSE]
    list(first, second)
  }
  means <- reorder_pair(m1, m2)
  kappas <- reorder_pair(k1, k2)
  pop_means <- reorder_pair(matrix(p1, nrow = 1L), matrix(p2, nrow = 1L))
  pop_kappas <- reorder_pair(matrix(kp1, nrow = 1L), matrix(kp2, nrow = 1L))
  pool_k <- reorder_pair(matrix(get("kmu_one"), nrow = 1L),
                         matrix(get("kmu_two"), nrow = 1L))
  sigma_k <- reorder_pair(matrix(get("sd_animal__kappa_Intercept"), nrow = 1L),
                          matrix(get("sd_animal__kappatwo_Intercept"), nrow = 1L))
  eta[, swap] <- -eta[, swap, drop = FALSE]
  eta_pop[swap] <- -eta_pop[swap]
  w <- plogis(eta)
  wp <- plogis(eta_pop)
  quantities <- list(logit_sigma = get("sd_animal__eta_Intercept"),
                     weights_pop_sorted = wp)
  for (k in 1:2) {
    quantities[[paste0("mu_pop_sorted[", k, "]")]] <- as.numeric(pop_means[[k]])
    quantities[[paste0("mu_kappa_sorted[", k, "]")]] <- as.numeric(pool_k[[k]])
    quantities[[paste0("kappa_pop_sorted[", k, "]")]] <- as.numeric(pop_kappas[[k]])
    quantities[[paste0("kappa_sigma_sorted[", k, "]")]] <- as.numeric(sigma_k[[k]])
    for (i in seq_len(num_individuals)) {
      quantities[[paste0("mu_sorted[", i, ",", k, "]")]] <- means[[k]][i, ]
      quantities[[paste0("kappa_sorted[", i, ",", k, "]")]] <- kappas[[k]][i, ]
    }
  }
  for (i in seq_len(num_individuals)) quantities[[paste0("weights_sorted[", i, "]")]] <- w[i, ]
  list(draws = draw_index, muone = means[[1]], mutwo = means[[2]],
       kone = kappas[[1]], ktwo = kappas[[2]], weight = w, eta = eta,
       pop_muone = pop_means[[1]], pop_mutwo = pop_means[[2]],
       pop_kone = pop_kappas[[1]], pop_ktwo = pop_kappas[[2]],
       pop_weight = matrix(wp, nrow = 1L), pop_eta = matrix(eta_pop, nrow = 1L),
       quantities = quantities)
}

chain_matrix <- function(x, draws) {
  stopifnot(length(x) == nrow(draws))
  ids <- split(seq_len(nrow(draws)), draws[[".chain"]])
  stopifnot(length(ids) >= 2L, length(unique(lengths(ids))) == 1L)
  do.call(cbind, lapply(ids, function(ii) x[ii[order(draws[[".iteration"]][ii])]]))
}

# Mean directions (population and animal), which live on the circle.
is_direction <- function(p) grepl("^mu(_pop)?(_sorted)?($|\\[)", p)

# The mixture's two components are exchangeable, so chains can settle with them
# in either order. Only the quantities sorted by first_component (`*_sorted`)
# and `logit_sigma`, which does not depend on the order, are checked for
# convergence; any other name stops here.
check_sorted_names <- function(state) {
  if (is.null(state$mutwo)) return(invisible(TRUE))  # one component
  p <- names(state$quantities)
  bad <- p[!grepl("_sorted($|\\[)", p) & p != "logit_sigma"]
  if (length(bad) > 0L) {
    stop("mixture quantities without the _sorted suffix: ", paste(bad, collapse = ", "))
  }
  invisible(TRUE)
}

# Prints the convergence checks and stops if one fails.
diagnose_state <- function(fit, state) {
  check_sorted_names(state)
  # NUTS divergences from the sampler parameters (count_divergences).
  divergences <- count_divergences(fit)
  if (is.na(divergences)) {
    cat("Divergences: no sampler parameters in this fit object.\n")
  } else {
    cat("Divergences:", divergences, "\n")
  }
  table <- do.call(rbind, lapply(names(state$quantities), function(p) {
    parameter_diagnostics(p, chain_matrix(state$quantities[[p]], state$draws),
                          is_direction(p))
  }))
  # Angular R-hat is the centred circular R-hat (circular_rhat). Every ESS
  # and R-hat calculation receives an [iteration x chain] matrix.
  failed <- table[!is.finite(table$rhat) | table$rhat >= 1.01 |
    !is.finite(table$ess_bulk) | table$ess_bulk <= 400 |
    !is.finite(table$ess_tail) | table$ess_tail <= 400, , drop = FALSE]
  # Print the evidence, not only the failures: an empty failure table alone
  # can't be told apart from a table that checked nothing.
  worst_rhat <- which.max(table$rhat)
  worst_ess <- which.min(table$ess_bulk)
  worst_tail <- which.min(table$ess_tail)
  cat(sprintf("[gate] %d quantities (%d angular): rhat_max=%.4f @%s ess_bulk_min=%.0f @%s ess_tail_min=%.0f @%s failed=%d\n",
    nrow(table), sum(is_direction(table$parameter)),
    table$rhat[worst_rhat], table$parameter[worst_rhat],
    table$ess_bulk[worst_ess], table$parameter[worst_ess],
    table$ess_tail[worst_tail], table$parameter[worst_tail], nrow(failed)))
  if (nrow(failed) > 0L) print(failed, row.names = FALSE)
  stopifnot(nrow(failed) == 0L, is.na(divergences) || divergences == 0)
  table
}

explicit_loo <- function(state, bimodal = TRUE, chunk_size = 128L) {
  S <- nrow(state$draws)
  ll <- matrix(NA_real_, nrow = S, ncol = nrow(df))
  for (start in seq.int(1L, nrow(df), by = chunk_size)) {
    ii <- seq.int(start, min(start + chunk_size - 1L, nrow(df)))
    a <- df$animal_id[ii] + 1L
    y <- matrix(rep(df$direction[ii], S), nrow = length(ii))
    l1 <- vonmises_logpdf(y, state$muone[a, , drop = FALSE], state$kone[a, , drop = FALSE])
    if (bimodal) {
      eta <- state$eta[a, , drop = FALSE]
      l2 <- vonmises_logpdf(y, state$mutwo[a, , drop = FALSE], state$ktwo[a, , drop = FALSE])
      ll[, ii] <- t(log_add_exp(-softplus(-eta) + l1, -softplus(eta) + l2))
    } else {
      ll[, ii] <- t(l1)
    }
  }
  stopifnot(all(is.finite(ll)))
  # Scale each likelihood column before exponentiating; relative_eff is
  # invariant to this scaling. Preserve chain IDs rather than flattening.
  likelihood <- exp(sweep(ll, 2, apply(ll, 2, max), "-"))
  r_eff <- loo::relative_eff(likelihood, chain_id = state$draws[[".chain"]])
  # The full Pareto-k table is printed below and its summary columns are
  # carried in the ELPD table, so suppress loo()'s redundant high-k nag.
  result <- suppressWarnings(loo::loo(ll, r_eff = r_eff))
  print(result)
  print(loo::pareto_k_table(result))
  result
}

# --- Posterior predictive check ------------------------------------------------
# Twin of notebooks/locust_decision/ppc.py: kernel densities of the observed and of
# simulated headings, with as many headings for each locust as were observed.

# Mean directions, concentrations and mixture weight of component 1 of the observed
# locusts, as matrices (locust x draw). The model with one direction has weight 1.
observed_individuals <- function(state, draws) {
  of <- function(x) x[, draws, drop = FALSE]
  if (is.null(state$mutwo))
    return(list(mu = list(of(state$muone)), kappa = list(of(state$kone)),
      weight = 1 + 0 * of(state$muone)))
  list(mu = list(of(state$muone), of(state$mutwo)),
    kappa = list(of(state$kone), of(state$ktwo)), weight = of(state$weight))
}

# The same for as many locusts, drawn from the population of each draw.
new_individuals <- function(state, draws) {
  quantity <- function(name) state$quantities[[name]][draws]
  G <- num_individuals
  shape <- function(x) matrix(x, G, length(draws))
  each <- function(x) rep(x, each = G)
  normal <- function(mean, sd) shape(rnorm(G * length(draws), each(mean), each(sd)))
  two <- !is.null(state$mutwo)
  name <- function(base, k) if (two) sprintf("%s_sorted[%d]", base, k) else base
  components <- if (two) 1:2 else 1L
  list(
    mu = lapply(components, function(k) shape(wrap_pi(each(quantity(name("mu_pop", k))) +
      brms::rvon_mises(G * length(draws), 0, each(quantity(name("mu_kappa", k))))))),
    kappa = lapply(components, function(k) softplus(normal(
      inv_softplus(quantity(name("kappa_pop", k))), quantity(name("kappa_sigma", k))))),
    weight = if (two) plogis(normal(qlogis(quantity("weights_pop_sorted")),
      quantity("logit_sigma"))) else shape(1))
}

# Kernel density of each locust's headings (angle x locust), with von Mises kernels
# of concentration `bw`, one for all locusts or one for each.
individual_densities <- function(theta, headings, individual, bw) {
  bw <- rep_len(bw, max(individual))[individual]
  kernel <- exp(rep(bw, each = length(theta)) * (tcrossprod(cbind(cos(theta), sin(theta)),
    cbind(cos(headings), sin(headings))) - 1)) /
    rep(2 * pi * besselI(bw, 0, expon.scaled = TRUE), each = length(theta))
  t(rowsum(t(kernel), individual) / as.numeric(table(individual)))
}

# The density of all headings, with the same weight for every locust and locusts drawn
# from the population (level = "population"), or of each locust's headings, with
# simulated headings of the same locust (level = "individual"). One row per angle (and
# locust), with the observed density and the median and 90% HDI of the simulated ones.
density_ppc <- function(state, level, n_draws = 4000L) {
  theta <- seq(-pi, pi, length.out = 360L)
  individual <- df$animal_id + 1L
  n <- length(individual)
  bw <- if (level == "population") 15 else kde_concentration(as.numeric(table(individual)))
  density <- function(headings) {
    d <- individual_densities(theta, headings, individual, bw)
    if (level == "population") rowMeans(d) else as.numeric(d)
  }
  draws <- sample.int(nrow(state$draws), n_draws)
  parameters <- (if (level == "population") new_individuals else observed_individuals)(state, draws)
  simulated <- vapply(seq_along(draws), function(d) {
    k <- 1L + (runif(n) > parameters$weight[individual, d])
    pick <- function(x) if (length(x) == 1L) x[[1]][individual, d] else
      ifelse(k == 1L, x[[1]][individual, d], x[[2]][individual, d])
    density(wrap_pi(pick(parameters$mu) + brms::rvon_mises(n, 0, pick(parameters$kappa))))
  }, numeric(length(theta) * if (level == "population") 1L else num_individuals))
  bounds <- t(apply(simulated, 1, function(x) c(median(x), linear_hdi(x, 0.9))))
  data.frame(theta = theta, observed = density(df$direction), median = bounds[, 1],
    low = bounds[, 2], high = bounds[, 3],
    individual = if (level == "population") NA else rep(seq_len(num_individuals), each = length(theta)))
}

hypothesis_arrays <- function(state, clip = FALSE) {
  forward <- mixture_at(0, state, clip)
  left <- mixture_at(-pi / 2, state, clip)
  right <- mixture_at(pi / 2, state, clip)
  list(forward = forward, perpendicular = log_add_exp(left, right) - log(2))
}

# One row per hypothesis and locust (and the mean over locusts, `Pooled`):
# median and 90% HDI of the predictive density in the hypothesis's direction,
# and the posterior probability that the lateral density is higher. `arrays`
# holds log densities (hypothesis_arrays).
make_hyp_table <- function(arrays, pooled = FALSE) {
  f <- arrays$forward
  p <- arrays$perpendicular
  stopifnot(is.matrix(f), identical(dim(f), dim(p)))
  labels <- as.character(seq_len(nrow(f)))
  if (pooled) {
    f <- rbind(f, colMeans(f))
    p <- rbind(p, colMeans(p))
    labels <- c(labels, "Pooled")
  }
  interval <- function(x) exp(c(median(x), linear_hdi(x, 0.9)))
  do.call(rbind, lapply(seq_len(nrow(f)), function(i) {
    z <- rbind(interval(f[i, ]), interval(p[i, ]))
    data.frame(individual = labels[i], hypothesis = c("Optic flow", "Vec. encoding"),
      center = z[, 1], low = z[, 2], high = z[, 3],
      probability = mean(p[i, ] > f[i, ]), row.names = NULL)
  }))
}

# The comparison of the two hypotheses for the population: the predictive
# density in each direction and their ratio (median and 90% HDI).
hypothesis_table <- function(arrays) {
  forward <- exp(as.numeric(arrays$forward))
  lateral <- exp(as.numeric(arrays$perpendicular))
  rows <- list("Forward, 0\u00b0 (optic flow)" = forward,
               "Lateral, \u00b190\u00b0 (vectorial encoding)" = lateral,
               "Lateral / forward" = lateral / forward)
  data.frame(density = names(rows), round(t(vapply(rows, function(x)
    c(median = median(x), linear_hdi(x, 0.9)), c(median = 0, low = 0, high = 0))), 2),
    row.names = NULL)
}

# Mean and 90% HDI of the population parameters of either model (extract_state).
# Directions are in degrees, the concentrations are values of kappa, and the SDs
# are on the scale of the link (softplus for the concentrations and logit for
# the weight).
population_table <- function(state) {
  q <- state$quantities
  names <- if (is.null(state$mutwo)) {
    c("Mean direction \u03bc\u2080 (degrees)" = "mu_pop",
      "Between-individual concentration, \u03ba_\u03bc" = "mu_kappa",
      "Within-individual concentration, \u03ba\u2080" = "kappa_pop",
      "SD of \u03ba between individuals, \u03c3_\u03ba" = "kappa_sigma")
  } else {
    c(unlist(lapply(1:2, function(k) stats::setNames(
        sprintf(c("mu_pop_sorted[%d]", "mu_kappa_sorted[%d]", "kappa_pop_sorted[%d]",
                  "kappa_sigma_sorted[%d]"), k),
        sprintf(c("Component %d: mean direction (degrees)",
                  "Component %d: between-individual concentration, \u03ba_\u03bc",
                  "Component %d: within-individual concentration, \u03ba",
                  "Component %d: SD of \u03ba between individuals"), k)))),
      "Mixture weight of component 1, \u03c9" = "weights_pop_sorted",
      "SD of \u03c9 between individuals" = "logit_sigma")
  }
  rows <- vapply(names, function(n) {
    row <- interval_row(q[[n]], angular = is_direction(n), prob = 0.9)
    if (is_direction(n)) row * 180 / pi else row
  }, c(mean = 0, low = 0, high = 0))
  data.frame(parameter = names(names), round(t(rows), 2), row.names = NULL)
}
