# Zebra escape: the models of the headings. What does the heading of each step depend on?
#
# Sourced by notebooks_r/zebra_group_escape/zebra_group_escape.ipynb after
# posthoc.R. R version of notebooks/zebra_group_escape/consensus.py and
# consensus_results.py.
#
# Up to three directions attract the heading of a step: the direction of the neighbors, the
# zebra's own heading on its previous step, and the group mean direction, which the model
# estimates for each flight before and after the approach. Each has a concentration. The
# heading is von Mises. Its mean direction and concentration are the direction and the
# length of the sum of three vectors,
#   V = kappa_neighbor u(NeighborDirection) + kappa_previous u(PreviousHeading) +
#       kappa_group u(group mean direction),   with u(a) = (cos a, sin a).
# In brms, V is a pair of nonlinear formulas, vCos and vSin. Names of brms parameters have
# no underscores, and the first two concentrations are estimated on the log scale:
#   logKappaNeighbor, logKappaPrevious   log of kappa_neighbor and kappa_previous
#   groupCos, groupSin                   the third vector at the average speed
#   logKappaGroup                        what the focal speed adds to the log of kappa_group

# The von Mises likelihood with a log link for the concentration. Same density as unwrap_von_mises, but with the
# normalizing constant computed stably: Stan's von_mises_lpdf evaluates
# I0(kappa) directly, which overflows (a fatal error, not a rejected
# proposal) when exp(eta) passes about 700 during warmup.
zebra_von_mises <- custom_family(
  name = "zebra_von_mises", dpars = c("mu", "kappa"),
  links = c("identity", "log"), lb = c(NA, 0), ub = c(NA, NA), type = "real")

stan_zebra_von_mises <- stanvar(scode = "
  // log I0(kappa): direct below 500, else the asymptotic series
  // kappa - log(2 pi kappa) / 2 + log(1 + 1/(8k) + 9/(128k^2) + 225/(3072k^3)),
  // whose next term is below 1e-12 there. Stan's
  // log_modified_bessel_first_kind also overflows for large kappa.
  real zebra_log_i0(real kappa) {
    if (kappa < 500) return log(modified_bessel_first_kind(0, kappa));
    return kappa - 0.5 * log(2 * pi() * kappa)
      + log1p(1 / (8 * kappa) + 9 / (128 * square(kappa))
              + 225 / (3072 * kappa^3));
  }
  real zebra_von_mises_lpdf(real y, real mu, real kappa) {
    return kappa * cos(y - mu) - log(2 * pi()) - zebra_log_i0(kappa);
  }
  real zebra_von_mises_vect_lpdf(vector y, real mu, real kappa) {
    return kappa * sum(cos(y - mu))
      - num_elements(y) * (log(2 * pi()) + zebra_log_i0(kappa));
  }
", block = "functions")

# The steps that directly follow another step of the same zebra, with the heading of that
# step (PreviousHeading) and its angle to the neighbor direction (RelativePreviousHeading).
# The predictors are standardized again over these steps. R version of
# data.with_previous_heading.
zebra_with_previous_heading <- function(data) {
  key <- function(individual, step) paste(individual, step, sep = "|")
  before <- match(key(data$Individual, data$Step - 1L), key(data$Individual, data$Step))
  found <- !is.na(before) & data$FrameEnd[before] == data$FrameStart
  out <- data[which(found), ]
  out$PreviousHeading <- data$Heading[before[which(found)]]
  out$RelativePreviousHeading <- wrap_pi(out$PreviousHeading - out$NeighborDirection)
  out <- zebra_with_predictors(out)
  out$Individual <- factor(out$Individual)
  rownames(out) <- NULL
  out
}

# The models, from simple to complex: the formula of each log concentration (NULL: without
# that direction). Each model adds one feature to the one before it. "Approach only" is the
# marginal von Mises model of before_after.R, in which each zebra has its own mean direction
# around the group mean direction. In the others, the previous heading and then the neighbor
# direction replace that direction. Flight:factor(Approach) is one vector for each flight
# before and after the approach.
ZEBRA_MODELS <- list(
  "Approach only" = NULL,
  "+ previous heading" = list(
    kappa_previous = ~ Approach + (1 + Approach || Individual),
    kappa_group = ~ Flight:factor(Approach)),
  "+ focal speed" = list(
    kappa_previous = ~ Approach * FocalSpeed + (1 + Approach || Individual),
    kappa_group = ~ Flight:factor(Approach) + FocalSpeed),
  "+ neighbor direction" = list(
    kappa_neighbor = ~ Approach * FocalSpeed + (1 + Approach || Individual),
    kappa_previous = ~ Approach * FocalSpeed + (1 + Approach || Individual),
    kappa_group = ~ Flight:factor(Approach) + FocalSpeed),
  "+ neighbor alignment" = list(
    kappa_neighbor = ~ Approach * (FocalSpeed + NeighborAlignment) + (1 + Approach || Individual),
    kappa_previous = ~ Approach * FocalSpeed + (1 + Approach || Individual),
    kappa_group = ~ Flight:factor(Approach) + FocalSpeed),
  "+ neighbor speed" = list(
    kappa_neighbor = ~ Approach * (FocalSpeed + NeighborAlignment + NeighborSpeed) +
      (1 + Approach || Individual),
    kappa_previous = ~ Approach * FocalSpeed + (1 + Approach || Individual),
    kappa_group = ~ Flight:factor(Approach) + FocalSpeed),
  "+ neighbor distance" = list(
    kappa_neighbor = ~ Approach * (FocalSpeed + NeighborAlignment + NeighborSpeed +
                                     NeighborDistance) + (1 + Approach || Individual),
    kappa_previous = ~ Approach * FocalSpeed + (1 + Approach || Individual),
    kappa_group = ~ Flight:factor(Approach) + FocalSpeed))
# The full model, whose results the study reports.
ZEBRA_FULL <- "+ neighbor distance"

# The concentrations with coefficients, and their names in brms.
ZEBRA_KAPPAS <- c(kappa_neighbor = "logKappaNeighbor", kappa_previous = "logKappaPrevious")
zebra_kappas <- function(model) ZEBRA_KAPPAS[names(ZEBRA_KAPPAS) %in% names(model)]

# The terms of a concentration: "Intercept", "Approach", "FocalSpeed", "Approach:FocalSpeed", ...
zebra_terms <- function(model, kappa) {
  labels <- attr(terms(model[[kappa]]), "term.labels")
  c("Intercept", labels[!grepl("|", labels, fixed = TRUE)])
}
# Whether kappa_group depends on the speed of the focal zebra.
zebra_group_speed <- function(model) "FocalSpeed" %in% attr(terms(model$kappa_group), "term.labels")

zebra_stanvars <- function(name) {
  if (name == "Approach only") stan_marginal_von_mises else stan_zebra_von_mises
}

# The data of a model: the steps, or for "Approach only" a table with one row for each
# zebra before and after the approach.
zebra_model_data <- function(name, data) {
  if (name != "Approach only") return(data)
  resultant_vectors(data, "Heading", by = c("Flight", "Approach", "Individual"))
}

# The brms formula of a model.
zebra_formula <- function(name) {
  if (name == "Approach only")
    return(bf(n | vreal(C, S) ~ 0 + Flight:factor(Approach),
              kappa ~ 0 + Flight:factor(Approach) + (1 + Approach || Individual),
              kappamu ~ 0 + Flight:factor(Approach),
              family = marginal_von_mises(link_kappa = "log", link_kappamu = "log")))
  model <- ZEBRA_MODELS[[name]]
  kappas <- zebra_kappas(model)
  direction <- c(kappa_neighbor = "NeighborDirection", kappa_previous = "PreviousHeading")
  component <- function(out, fun, group) as.formula(paste(out, "~", paste(c(
    sprintf("exp(%s) * %s(%s)", kappas, fun, direction[names(kappas)]),
    paste0(group, if (zebra_group_speed(model)) " * exp(logKappaGroup)")), collapse = " + ")),
    env = globalenv())
  form <- bf(Heading ~ mu, nlf(mu ~ atan2(vSin, vCos)),
             nlf(kappa ~ 0.5 * log(vCos^2 + vSin^2)),
             nlf(component("vCos", "cos", "groupCos")), nlf(component("vSin", "sin", "groupSin")),
             family = zebra_von_mises)
  for (kappa in names(kappas)) {
    rhs <- paste(deparse(model[[kappa]][[2]], width.cutoff = 500L), collapse = " ")
    form <- form + lf(as.formula(paste(kappas[[kappa]], "~ 0 + Intercept +", rhs), env = globalenv()))
  }
  form <- form + lf(groupCos ~ 0 + Flight:factor(Approach)) + lf(groupSin ~ 0 + Flight:factor(Approach))
  if (zebra_group_speed(model)) form <- form + lf(logKappaGroup ~ 0 + FocalSpeed)
  form
}

# The priors of a model, those of consensus.py.
zebra_priors <- function(name) {
  if (name == "Approach only")
    return(prior_string("normal(0, 2 * pi())", class = "b") +
      prior_string("normal(log(2), 1)", class = "b", dpar = "kappa") +
      prior_string("normal(0, 2)", class = "sd", group = "Individual", coef = "Intercept", dpar = "kappa") +
      prior_string("normal(0, 1)", class = "sd", group = "Individual", coef = "Approach", dpar = "kappa") +
      prior_string("normal(log(2), 2)", class = "b", dpar = "kappamu"))
  model <- ZEBRA_MODELS[[name]]
  p <- prior_string("normal(0, 3)", class = "b", nlpar = "groupCos") +
    prior_string("normal(0, 3)", class = "b", nlpar = "groupSin")
  if (zebra_group_speed(model)) p <- p + prior_string("normal(0, 1)", class = "b", nlpar = "logKappaGroup")
  for (kappa in names(zebra_kappas(model))) {
    nlpar <- ZEBRA_KAPPAS[[kappa]]
    # the prior for class b without a coefficient is that of the slopes
    if (length(zebra_terms(model, kappa)) > 2L) p <- p + prior_string("normal(0, 1)", class = "b", nlpar = nlpar)
    p <- p + prior_string("normal(log(2), 1)", class = "b", nlpar = nlpar, coef = "Intercept") +
      prior_string("normal(0, 2)", class = "b", nlpar = nlpar, coef = "Approach") +
      prior_string("normal(0, 2)", class = "sd", nlpar = nlpar, group = "Individual", coef = "Intercept") +
      prior_string("normal(0, 1)", class = "sd", nlpar = nlpar, group = "Individual", coef = "Approach")
  }
  p
}

# The name of a saved fit: zebra_headings_approach_only, zebra_headings_previous_heading, ...
zebra_cache_name <- function(name)
  paste0("zebra_headings_", gsub(" ", "_", tolower(sub("^[+] ", "", name))), "_v1")

# The fit of a model for a formula and priors written out in the notebook. They must give
# the same Stan code as zebra_formula() and zebra_priors(), or this stops.
# The fit is then read from the fit cache, or sampled.
zebra_fit <- function(name, data, seed, chains, iter, warmup, adapt_delta,
                            formula = zebra_formula(name), prior = zebra_priors(name),
                            cores = chains, backend = getOption("brms.backend", "cmdstanr")) {
  data <- zebra_model_data(name, data)
  code <- function(f, p) make_stancode(f, data = data, prior = p, stanvars = zebra_stanvars(name))
  if (!identical(code(formula, prior), code(zebra_formula(name), zebra_priors(name))))
    stop("The formula and priors are not those that the saved fit '", name, "' was sampled from.")
  init <- if (name == "Approach only") "random" else 0.5
  unwrap_brms_fit(zebra_cache_name(name), seed, iter, warmup, data = data, function()
    brm(formula, data = data, prior = prior, stanvars = zebra_stanvars(name),
        backend = backend, chains = chains, iter = iter, warmup = warmup, cores = cores,
        seed = seed, refresh = 0, init = init, control = list(adapt_delta = adapt_delta)))
}

# --- the vector V -----------------------------------------------------------

# The log of a concentration for every draw (rows of d) and step. `offsets` are the
# deviations of the zebras from the population, list(Intercept =, Approach =), each
# draws x steps (NULL for a typical zebra).
zebra_log_kappa <- function(d, data, model, kappa, offsets = NULL) {
  terms <- zebra_terms(model, kappa)
  design <- vapply(terms, function(term) {   # steps x terms
    if (term == "Intercept") return(rep(1, nrow(data)))
    Reduce(`*`, lapply(strsplit(term, ":", fixed = TRUE)[[1]], function(v) as.numeric(data[[v]])))
  }, numeric(nrow(data)))
  coefficients <- as.matrix(as.data.frame(d)[paste0("b_", ZEBRA_KAPPAS[[kappa]], "_", terms)])
  eta <- coefficients %*% t(design)
  if (!is.null(offsets))
    eta <- eta + offsets$Intercept + offsets$Approach * rep(data$Approach, each = nrow(d))
  unname(eta)
}

# Draws x steps of the vector of the group mean direction, as a complex number with the
# length kappa_group, relative to the neighbor direction of each step.
zebra_group_vector <- function(d, data, model) {
  column <- function(name) as.matrix(as.data.frame(d)[
    paste0("b_", name, "_Flight", data$Flight, ":factorApproach", data$Approach)])
  out <- unname(complex(real = column("groupCos"), imaginary = column("groupSin")))
  out <- matrix(out, nrow(d)) * rep(exp(-1i * data$NeighborDirection), each = nrow(d))
  if (zebra_group_speed(model)) out <- out * exp(outer(d$b_logKappaGroup_FocalSpeed, data$FocalSpeed))
  out
}

# V of every draw and step as a complex number, relative to the neighbor direction: its
# argument is the mean direction and its modulus the concentration. `offsets`: the result
# of zebra_offsets(), or NULL for a typical zebra.
zebra_sum_of_vectors <- function(d, data, model, offsets = NULL,
                                 group_vector = zebra_group_vector(d, data, model)) {
  kappa <- function(name) exp(zebra_log_kappa(d, data, model, name, offsets[[name]]))
  V <- group_vector
  if (!is.null(model$kappa_neighbor)) V <- V + kappa("kappa_neighbor")
  if (!is.null(model$kappa_previous))
    V <- V + kappa("kappa_previous") * rep(exp(1i * data$RelativePreviousHeading), each = nrow(d))
  V
}

# The deviations of each step's zebra for each concentration (draws x steps): of the
# observed zebras, or with `new` of zebras drawn from the population.
zebra_offsets <- function(d, data, model, new = FALSE) {
  individuals <- unique(as.character(data$Individual))
  j <- match(as.character(data$Individual), individuals)
  lapply(zebra_kappas(model), function(nlpar)
    lapply(c(Intercept = "Intercept", Approach = "Approach"), function(term) {
      a <- if (new) d[[paste0("sd_Individual__", nlpar, "_", term)]] *
          matrix(rnorm(nrow(d) * length(individuals)), nrow(d))
        else as.matrix(as.data.frame(d)[sprintf("r_Individual__%s[%s,%s]", nlpar, individuals, term)])
      unname(a)[, j, drop = FALSE]
    }))
}

zebra_sample_draws <- function(fit, n) {
  d <- posterior::as_draws_df(fit)
  d[sort(sample.int(nrow(d), min(n, nrow(d)))), ]
}

# --- tables -----------------------------------------------------------------

zebra_gate_table <- function(fits) {
  do.call(rbind, lapply(names(fits), function(name) {
    if (name == "Approach only") {
      s <- zebra_before_after_checks(fits[[name]])
      return(data.frame(model = name, divergences = s$divergences, flagged_parameters = as.integer(!s$passed),
        max_rhat = s$max_rhat, min_ess_bulk = s$min_ess_bulk, min_ess_tail = s$min_ess_tail))
    }
    s <- diagnose_fit(fits[[name]], character())
    data.frame(model = name, divergences = zebra_divergences(fits[[name]]),
               flagged_parameters = sum(s$rhat > 1.01 | s$ess_bulk < 400 | s$ess_tail < 400),
               max_rhat = max(s$rhat), min_ess_bulk = min(s$ess_bulk), min_ess_tail = min(s$ess_tail))
  }))
}

# The estimates of a model in words: posterior mean, 90% HDI and the name in the code.
# kappa_group is that at the average speed.
ZEBRA_TERM_LABELS <- c(FocalSpeed = "focal speed", NeighborAlignment = "neighbor alignment",
                       NeighborSpeed = "neighbor speed", NeighborDistance = "neighbor distance")
ZEBRA_KAPPA_LABELS <- c(kappa_neighbor = "log kappa_neighbor", kappa_previous = "log kappa_previous")
zebra_estimates <- function(fit, name, prob = 0.9) {
  model <- ZEBRA_MODELS[[name]]
  d <- posterior::as_draws_df(fit)
  words <- function(term) switch(term, Intercept = "before the approach", Approach = "change with the approach",
    if (grepl(":", term, fixed = TRUE)) paste("change in the slope of",
      ZEBRA_TERM_LABELS[[sub("Approach:", "", term, fixed = TRUE)]]) else ZEBRA_TERM_LABELS[[term]])
  rows <- list()
  add <- function(label, code, draws)
    rows[[length(rows) + 1L]] <<- data.frame(parameter = label, t(interval_row(draws, prob = prob)),
                                            "name in the code" = code, check.names = FALSE)
  labels <- ZEBRA_KAPPA_LABELS[names(zebra_kappas(model))]
  for (kappa in names(labels)) for (term in zebra_terms(model, kappa)) {
    code <- paste0("b_", ZEBRA_KAPPAS[[kappa]], "_", term)
    add(paste0(labels[[kappa]], ": ", words(term)), code, d[[code]])
  }
  for (kappa in names(labels)) for (term in c("Intercept", "Approach")) {
    code <- paste0("sd_Individual__", ZEBRA_KAPPAS[[kappa]], "_", term)
    add(paste0(labels[[kappa]], ": ", words(term), ", SD between individuals"), code, d[[code]])
  }
  for (k in seq_len(nrow(ZEBRA_FLIGHT_APPROACH))) {
    flight <- ZEBRA_FLIGHT_APPROACH$Flight[k]; approach <- ZEBRA_FLIGHT_APPROACH$Approach[k]
    term <- paste0("Flight", flight, ":factorApproach", approach)
    add(sprintf("kappa_group, flight %s, %s", sub("observation", "", flight), c("before", "after")[approach + 1]),
        "length of (groupCos, groupSin)", Mod(complex(
          real = d[[paste0("b_groupCos_", term)]], imaginary = d[[paste0("b_groupSin_", term)]])))
  }
  if (zebra_group_speed(model)) add("log kappa_group: focal speed", "b_logKappaGroup_FocalSpeed", d$b_logKappaGroup_FocalSpeed)
  out <- do.call(rbind, rows)
  out[c("mean", "low", "high")] <- round(out[c("mean", "low", "high")], 2)
  out[c("parameter", "mean", "low", "high", "name in the code")]
}

# kappa_neighbor and kappa_previous of a typical zebra before and after the approach: geometric
# means over the steps before and after it (mean and HDI).
zebra_concentrations <- function(fit, data, name = ZEBRA_FULL, n_draws = 1000L, prob = 0.9) {
  model <- ZEBRA_MODELS[[name]]
  d <- posterior::as_draws_df(fit)
  d <- d[round(seq(1, nrow(d), length.out = min(n_draws, nrow(d)))), ]
  do.call(rbind, lapply(names(zebra_kappas(model)), function(kappa) {
    eta <- lapply(0:1, function(x)
      rowMeans(zebra_log_kappa(d, data[data$Approach == x, ], model, kappa)))
    rows <- list("before the approach" = exp(eta[[1]]), "after the approach" = exp(eta[[2]]),
                 "change on the log scale" = eta[[2]] - eta[[1]])
    data.frame(concentration = kappa, quantity = names(rows),
               t(vapply(rows, interval_row, numeric(3), prob = prob)), row.names = NULL)
  }))
}

# kappa_neighbor and kappa_previous of every zebra before and after the approach: geometric
# means over its steps, at the posterior mean of the log.
zebra_individuals <- function(fit, data, name = ZEBRA_FULL, n_draws = 400L) {
  model <- ZEBRA_MODELS[[name]]
  d <- posterior::as_draws_df(fit)
  d <- d[round(seq(1, nrow(d), length.out = min(n_draws, nrow(d)))), ]
  group <- interaction(data$Individual, data$Approach, drop = TRUE)
  first <- match(levels(group), group)
  out <- data.frame(Individual = as.character(data$Individual)[first], Flight = as.character(data$Flight)[first],
                    Approach = data$Approach[first], steps = as.integer(table(group)))
  offsets <- zebra_offsets(d, data, model)
  for (kappa in names(offsets))
    out[[kappa]] <- as.numeric(exp(tapply(colMeans(zebra_log_kappa(
      d, data, model, kappa, offsets[[kappa]])), group, mean)))
  out
}

# --- leave-one-zebra-out ----------------------------------------------------

# Log-likelihood of each zebra's headings as a zebra that was left out (draws x zebras), for
# the marginal model. The mean direction of the zebra before and after the approach is integrated out
# exactly, and its two deviations in the log concentration on a grid of n_points
# standardized values each. R version of held_out_log_lik in before_after.py.
zebra_marginal_held_out <- function(fit, data, thin = 8L, cores = 1L, n_points = 61L, limit = 5) {
  d <- posterior::as_draws_df(fit)
  keep <- which((d$.iteration - 1L) %% thin == 0L)
  population <- cbind(ZEBRA_FLIGHT_APPROACH, n = 1, C = 0, S = 0, Individual = NA)
  average <- function(dpar) unname(brms::posterior_linpred(fit, dpar = dpar, transform = TRUE,
    newdata = population, re_formula = NA))[keep, , drop = FALSE]
  mu <- average("mu"); kappa <- average("kappa"); kappa_mu <- average("kappamu")
  sd <- d$sd_Individual__kappa_Intercept[keep]; slope_sd <- d$sd_Individual__kappa_Approach[keep]
  z <- seq(-limit, limit, length.out = n_points)
  w <- exp(-0.5 * z^2); w <- w / sum(w)
  grid <- expand.grid(u = z, v = z)
  log_weight <- as.numeric(log(outer(w, w)))
  table <- zebra_model_data("Approach only", data)
  individuals <- sort(unique(as.character(table$Individual)))
  one <- function(individual) {
    rows <- table[as.character(table$Individual) == individual, ]
    cells <- match(paste(rows$Flight, rows$Approach),
                   paste(ZEBRA_FLIGHT_APPROACH$Flight, ZEBRA_FLIGHT_APPROACH$Approach))
    vapply(seq_along(sd), function(s) {
      total <- log_weight
      for (r in seq_along(cells)) {
        i <- cells[r]
        k <- kappa[s, i] * exp(sd[s] * grid$u + rows$Approach[r] * slope_sd[s] * grid$v)
        length_v <- sqrt((k * rows$C[r] + kappa_mu[s, i] * cos(mu[s, i]))^2 +
                           (k * rows$S[r] + kappa_mu[s, i] * sin(mu[s, i]))^2)
        total <- total + log_i0(length_v) - rows$n[r] * (log_i0(k) + log(2 * pi)) - log_i0(kappa_mu[s, i])
      }
      top <- max(total)
      top + log(sum(exp(total - top)))
    }, numeric(1))
  }
  out <- do.call(cbind, parallel::mclapply(individuals, one, mc.cores = cores))
  colnames(out) <- individuals
  out
}

# Log-likelihood of each zebra's headings as a zebra that was left out (draws x zebras).
# The four deviations of the zebra from the population, standardized by their SDs, are
# integrated out by importance sampling in every draw: Fisher scoring finds the mode, and
# the n_points points are quasi-random, from a Student t around it. R version of
# held_out_log_lik in consensus.py.
zebra_held_out <- function(d, data, name, n_points = 256L, cores = 1L, seed = 1L) {
  model <- ZEBRA_MODELS[[name]]
  dof <- 5
  wide <- 1.3
  u <- pmin(pmax(sobol_points(n_points, 5L, seed), 1e-10), 1 - 1e-10)
  tt <- qnorm(u[, 1:4]) / sqrt(qchisq(u[, 5], dof) / dof)
  log_t <- lgamma((dof + 4) / 2) - lgamma(dof / 2) - 2 * log(dof * pi) -
    0.5 * (dof + 4) * log1p(rowSums(tt^2) / dof)
  # A model without a direction has a concentration of 0 there, with no deviations.
  present <- names(zebra_kappas(model))
  sd_of <- function(kappa) vapply(c("Intercept", "Approach"), function(term)
    if (kappa %in% present) d[[paste0("sd_Individual__", ZEBRA_KAPPAS[[kappa]], "_", term)]] else
      rep(0, nrow(d)), numeric(nrow(d)))
  sds <- cbind(sd_of("kappa_neighbor"), sd_of("kappa_previous"))
  one_zebra <- function(individual) {
    x <- data[as.character(data$Individual) == individual, ]
    n <- nrow(x)
    kappa_of <- function(kappa)
      if (kappa %in% present) exp(zebra_log_kappa(d, x, model, kappa)) else matrix(0, nrow(d), n)
    kappa_neighbor <- kappa_of("kappa_neighbor")
    kappa_previous <- kappa_of("kappa_previous")
    group_vector <- zebra_group_vector(d, x, model)
    previous <- exp(1i * x$RelativePreviousHeading)
    y <- wrap_pi(x$Heading - x$NeighborDirection)
    design <- cbind(1, x$Approach)
    D0 <- cbind(design, design)
    vapply(seq_len(nrow(d)), function(s) {
      D <- D0 * rep(sds[s, ], each = n)
      n0 <- kappa_neighbor[s, ]
      p0 <- kappa_previous[s, ]
      g0 <- group_vector[s, ]
      log_post <- function(z) {   # z: points x 4
        a <- exp(tcrossprod(z[, 1:2, drop = FALSE], D[, 1:2, drop = FALSE])) * rep(n0, each = nrow(z))
        b <- exp(tcrossprod(z[, 3:4, drop = FALSE], D[, 3:4, drop = FALSE])) * rep(p0, each = nrow(z))
        each <- nrow(z)
        re <- a + b * rep(Re(previous), each = each) + rep(Re(g0), each = each)
        im <- b * rep(Im(previous), each = each) + rep(Im(g0), each = each)
        k <- sqrt(re^2 + im^2)
        rowSums(re * rep(cos(y), each = each) + im * rep(sin(y), each = each) - log_i0(k)) -
          n * log(2 * pi) - 0.5 * rowSums(z^2)
      }
      scoring <- function(z) {
        a <- n0 * exp(drop(D[, 1:2, drop = FALSE] %*% z[1:2]))
        b <- p0 * exp(drop(D[, 3:4, drop = FALSE] %*% z[3:4])) * previous
        V <- a + b + g0
        k <- pmax(Mod(V), 1e-9)
        e <- V / k
        R <- besselI(k, 1, TRUE) / besselI(k, 0, TRUE)
        J <- cbind(a * D[, 1:2, drop = FALSE], b * D[, 3:4, drop = FALSE])
        H <- crossprod(Re(J * Conj(e)) * sqrt(pmax(1 - R / k - R^2, 0))) +
          crossprod(Im(J * Conj(e)) * sqrt(R / k)) + diag(4)
        list(grad = colSums(Re(J * Conj(exp(1i * y) - R * e))) - z, H = H)
      }
      z <- rep(0, 4)
      for (iteration in 1:20) {
        at <- scoring(z)
        move <- solve(at$H, at$grad)
        tries <- outer(c(1, 0.5, 0.2, 0.05, 0), move) + rep(z, each = 5)
        new <- tries[which.max(log_post(tries)), ]
        done <- max(abs(new - z)) < 1e-4
        z <- new
        if (done) break
      }
      A <- chol(scoring(z)$H)   # H = A' A, so the points are z + sqrt(wide) A^-1 t
      points <- t(z + sqrt(wide) * backsolve(A, t(tt)))
      w <- log_post(points) - 2 * log(2 * pi) -
        (log_t + sum(log(diag(A))) - 2 * log(wide))
      max(w) + log(mean(exp(w - max(w))))
    }, numeric(1))
  }
  individuals <- levels(droplevels(data$Individual))
  ll <- parallel::mclapply(individuals, one_zebra, mc.cores = cores, mc.preschedule = FALSE)
  failed <- vapply(ll, inherits, TRUE, "try-error")
  if (any(failed)) stop("no score for ", paste(individuals[failed], collapse = ", "), ": ", ll[[which(failed)[1]]])
  matrix(unlist(ll), nrow(d), dimnames = list(NULL, individuals))
}

# PSIS leave-one-individual-out scores of the models, best
# first. Every thin-th draw of each chain is used.
zebra_loo <- function(fits, data, thin = 8L, n_points = 256L, cores = 1L) {
  results <- lapply(setNames(nm = names(fits)), function(name) {
    d <- posterior::as_draws_df(fits[[name]])
    d <- d[(d$.iteration - 1L) %% thin == 0L, ]
    ll <- if (name == "Approach only") zebra_marginal_held_out(fits[[name]], data, thin, cores) else
      zebra_held_out(d, data, name, n_points, cores)
    fit <- quiet_group_loo(loo::loo(ll, r_eff = loo::relative_eff(exp(ll), chain_id = d$.chain)))
    group_loo_totals(list(elpd_i = fit$pointwise[, "elpd_loo"], pareto_k = fit$diagnostics$pareto_k,
                          groups = colnames(ll), threshold = 0.7))
  })
  order <- sort(results[[1]]$groups)
  results <- lapply(results, function(r) {
    i <- match(order, r$groups)
    group_loo_totals(list(elpd_i = unname(r$elpd_i)[i], pareto_k = unname(r$pareto_k)[i], groups = order,
                          threshold = 0.7))
  })
  table <- compare_group_loo(results)
  table$label <- table$model
  rownames(table) <- NULL
  attr(table, "elpd_i") <- lapply(results, `[[`, "elpd_i")
  attr(table, "pareto_k") <- lapply(results, function(r) setNames(r$pareto_k, r$groups))
  table
}

# What each model adds to the one before it: the difference in ELPD, its standard error
# and the number of zebras that the larger model predicts better. `exclude` leaves out
# zebras.
zebra_loo_steps <- function(table, exclude = character(0)) {
  e <- attr(table, "elpd_i")
  names <- names(ZEBRA_MODELS)
  do.call(rbind, lapply(seq_along(names)[-1], function(i) {
    dd <- e[[names[i]]] - e[[names[i - 1L]]]
    dd <- dd[!names(dd) %in% exclude]
    data.frame(step = paste(names[i - 1L], "->", names[i]), delta_elpd = sum(dd),
               se = sqrt(length(dd)) * sd(dd), zebras_better = sum(dd > 0), zebras = length(dd))
  }))
}

zebra_pareto_k <- function(table, threshold = 0.7) {
  k <- attr(table, "pareto_k")
  list(table = data.frame(model = names(k), max_k = vapply(k, max, 0), zebras_k_over_0.7 =
                            vapply(k, function(v) paste(names(v)[v > threshold], collapse = ", "), ""),
                          row.names = NULL),
       high_k = sort(unique(unlist(lapply(k, function(v) names(v)[v > threshold])))))
}

# --- predictions ------------------------------------------------------------

# Posterior predictive density at the neighbor direction (per radian) against speed,
# neighbor distance and neighbor alignment for a typical zebra, as a
# data frame for zebra_density_response_plot. It is averaged over observed steps before or after the approach, which keep
# their previous heading, group mean direction and other predictors.
zebra_density_response <- function(fit, data, name = ZEBRA_FULL, n_draws = 400L, n_steps = 300L,
                                         grid_size = 30L, min_speed = 0.03, prob = 0.9, seed = 1L) {
  set.seed(seed)
  model <- ZEBRA_MODELS[[name]]
  d <- zebra_sample_draws(fit, n_draws)
  z <- function(v, raw) (log(v) - mean(log(raw))) / sd(log(raw))
  a <- zebra_alignment_predictor(data$NeighborAlignment_R)
  move <- list(
    speed = function(s, v) transform(s, FocalSpeed = z(v, data$FocalSpeed_mps), NeighborSpeed = z(v, data$NeighborSpeed_mps)),
    distance = function(s, v) transform(s, NeighborDistance = z(v, data$NeighborDistance_m)),
    alignment = function(s, v) transform(s, NeighborAlignment = (zebra_alignment_predictor(v) - mean(a)) / sd(a)))
  column <- c(speed = "FocalSpeed_mps", distance = "NeighborDistance_m", alignment = "NeighborAlignment_R")
  do.call(rbind, lapply(names(move), function(predictor) do.call(rbind, lapply(0:1, function(x) {
    steps <- data[data$Approach == x, ]
    range <- quantile(steps[[column[[predictor]]]], c(0.02, 0.98), names = FALSE)
    if (predictor == "speed") range[1] <- max(range[1], min_speed)
    grid <- if (predictor == "alignment") seq(range[1], range[2], length.out = grid_size) else
      exp(seq(log(range[1]), log(range[2]), length.out = grid_size))
    steps <- steps[sort(sample.int(nrow(steps), min(n_steps, nrow(steps)))), ]
    do.call(rbind, lapply(grid, function(v) {
      V <- zebra_sum_of_vectors(d, move[[predictor]](steps, v), model)
      iv <- interval_row(rowMeans(density_at_neighbor_direction(Arg(V), Mod(V))), prob = prob)
      data.frame(predictor = predictor, approach = c("before", "after")[x + 1], value = v,
                 mean = iv[["mean"]], low = iv[["low"]], high = iv[["high"]])
    }))
  }))))
}

# The effect of the approach on the density at the neighbor direction, split into the
# direct effect and the contributions of the mediators (causal Shapley values), for zebras
# drawn from the population. Every mediator keeps the values of the steps before the
# approach until it changes to those after it. R version of split_approach in
# consensus_results.py.
zebra_decomposition <- function(fit, data, name = ZEBRA_FULL, n_draws = 400L, n_pairs = 20000L,
                                      prob = 0.9, seed = 0L) {
  set.seed(seed)
  model <- ZEBRA_MODELS[[name]]
  d <- zebra_sample_draws(fit, n_draws)
  mediators <- list(FocalSpeed_mps = c("FocalSpeed", "NeighborSpeed"), "Neighbor distance" = "NeighborDistance",
                    "Neighbor alignment" = "NeighborAlignment",
                    "Previous heading" = "RelativePreviousHeading")
  data$step <- seq_len(nrow(data))
  pick <- function(x) { rows <- which(data$Approach == x); rows[sample.int(length(rows), n_pairs, replace = TRUE)] }
  before <- data[pick(0), ]
  after <- data[pick(1), ]
  group_vector <- zebra_group_vector(d, data, model)   # at the speed of its own step
  # A new zebra for each pair of steps and draw: its deviations, draws x pairs.
  offsets <- zebra_offsets(d, data.frame(Individual = seq_len(n_pairs)), model, new = TRUE)
  density <- function(moved) {
    steps <- before
    for (m in intersect(names(mediators), moved)) steps[mediators[[m]]] <- after[mediators[[m]]]
    steps$Approach <- as.numeric("Direct" %in% moved)
    # the group mean direction is estimated, not measured, so it changes with the approach
    if ("Direct" %in% moved) steps$step <- after$step
    V <- zebra_sum_of_vectors(d, steps, model, offsets, group_vector[, steps$step])
    rowMeans(density_at_neighbor_direction(Arg(V), Mod(V)))
  }
  med <- names(mediators)
  m <- length(med)
  sets <- lapply(0:(2^m - 1), function(b) med[bitwAnd(b, 2^(seq_len(m) - 1)) > 0])
  key <- function(S) paste(c("state", med[med %in% S], if ("Direct" %in% S) "Direct"), collapse = "|")
  value <- new.env()
  for (S in sets) for (direct in list(character(0), "Direct"))
    assign(key(c(S, direct)), density(c(S, direct)), envir = value)
  at <- function(S) get(key(S), envir = value)
  phis <- list(Direct = ((at("Direct") - at(character(0))) + (at(c(med, "Direct")) - at(med))) / 2)
  for (f in med) phis[[f]] <- Reduce(`+`, lapply(Filter(function(S) !f %in% S, sets), function(S) {
    w <- factorial(length(S)) * factorial(m - length(S) - 1) / factorial(m)
    w / 2 * (at(c(S, f)) - at(S) + at(c(S, f, "Direct")) - at(c(S, "Direct")))
  }))
  phis$Total <- at(c(med, "Direct")) - at(character(0))
  phis$Indirect <- phis$Total - phis$Direct
  interval <- function(v) { iv <- interval_row(v, prob = prob); data.frame(mean = iv[["mean"]], lo = iv[["low"]], hi = iv[["high"]]) }
  contrib <- do.call(rbind, lapply(names(phis), function(f)
    cbind(factor = f, interval(phis[[f]]), share = mean(phis[[f]]) / mean(phis$Total))))
  states <- list(before = character(0), direct = "Direct", after = c(med, "Direct"))
  list(R = do.call(rbind, lapply(names(states), function(s) cbind(state = s, interval(at(states[[s]]))))),
       contrib = contrib, stat = "density")
}

# Headings relative to the neighbor direction (draws x steps), simulated for every
# observed step with its own predictors and its observed previous heading.
zebra_simulate <- function(d, data, name = ZEBRA_FULL, new = FALSE) {
  model <- ZEBRA_MODELS[[name]]
  V <- zebra_sum_of_vectors(d, data, model, zebra_offsets(d, data, model, new))
  matrix(rvonmises_vec(as.numeric(Arg(V)), as.numeric(Mod(V))), nrow(d))
}

zebra_ppc <- function(fit, data, name = ZEBRA_FULL, n_draws = 400L, ...) {
  d <- zebra_sample_draws(fit, n_draws)
  zebra_ppc_tables(data, population = zebra_simulate(d, data, name, new = TRUE),
                   individual = zebra_simulate(d, data, name), ...)
}
