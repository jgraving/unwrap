# Zebra escape: the models of following, persistence and a group direction.
#
# Sourced by notebooks_r/zebra_group_escape/zebra_group_escape.ipynb after
# models.R and posthoc.R. R version of notebooks/zebra_group_escape/consensus.py
# and consensus_results.py.
#
# A heading depends on three directions: that of the neighbors, the zebra's own
# heading on its previous step and a group direction for all zebras of a flight
# in a period. Each has a concentration. The heading is von Mises, and its mean
# direction and concentration are the direction and the length of the vector
#   V = exp(nbr) u(neighbors) + exp(own) u(previous heading) + shared,
# with u(a) = (cos a, sin a). exp(nbr) is called following and exp(own)
# persistence. In brms, V is a pair of nonlinear formulas, vc and vs.

# The steps that directly follow another step of the same zebra, with the heading
# of that step (PreviousHeading), its angle to the neighbor direction (OwnRel) and
# the flight and period (Period). The predictors are standardized again over these
# steps. R version of data.with_previous_heading.
zebra_with_previous_heading <- function(data) {
  key <- function(track, step) paste(track, step, sep = "|")
  before <- match(key(data$Track, data$Step - 1L), key(data$Track, data$Step))
  found <- !is.na(before) & data$FrameEnd[before] == data$FrameStart
  out <- data[which(found), ]
  out$PreviousHeading <- data$Heading[before[which(found)]]
  out$OwnRel <- wrap_pi(out$PreviousHeading - out$GroupHeading)
  z <- function(v) (v - mean(v)) / sd(v)
  out$SpeedZ <- z(log(out$Speed))
  out$DistanceZ <- z(log(out$GroupDistance))
  out$NeighborSpeedZ <- z(log(out$NeighborSpeed))
  a <- zebra_alignment_predictor(out$GroupAlignment)   # angular spread, sign reversed
  out$AlignmentZ <- z(a)
  out$Period <- factor(paste0(sub("observation", "", out$Observation),
                              ifelse(out$Approach == 1, "after", "before")))
  out$Track <- factor(out$Track)
  rownames(out) <- NULL
  out
}

# The models, from simple to complex: the file of the fit, the predictors of each
# concentration, whether the neighbor direction has a term (following), whether every neighbor counts on its own, whether there is a
# group direction (shared), and whether its strength depends on the zebra's speed
# (shared_speed). "Approach only" has no other predictors: it is the marginal von Mises model of
# before_after.R, in which each zebra has its own mean direction around the group direction.
# In the others, the previous heading and then the neighbor direction replace that direction.
ZEBRA_STUDY_MODELS <- list(
  "Approach only" = list(code = "marginal"),
  "+ previous heading" = list(code = "persistence_course", own = character(0), following = FALSE,
                              each_neighbor = FALSE, shared = TRUE, shared_speed = FALSE),
  "+ focal speed" = list(code = "persistence_speed_course", own = "SpeedZ", following = FALSE,
                         each_neighbor = FALSE, shared = TRUE, shared_speed = TRUE),
  "+ neighbor direction" = list(code = "following_speed_course", nbr = "SpeedZ", own = "SpeedZ",
                                each_neighbor = FALSE, shared = TRUE, shared_speed = TRUE),
  "+ neighbor alignment" = list(code = "with_alignment", nbr = c("SpeedZ", "AlignmentZ"), own = "SpeedZ",
                                each_neighbor = FALSE, shared = TRUE, shared_speed = TRUE),
  "+ neighbor speed" = list(code = "with_neighbor_speed",
                            nbr = c("SpeedZ", "NeighborSpeedZ", "AlignmentZ"), own = "SpeedZ",
                            each_neighbor = FALSE, shared = TRUE, shared_speed = TRUE),
  "+ neighbor distance" = list(code = "full",
                               nbr = c("SpeedZ", "NeighborSpeedZ", "DistanceZ", "AlignmentZ"), own = "SpeedZ",
                               each_neighbor = FALSE, shared = TRUE, shared_speed = TRUE))
# The model whose results the study reports.
ZEBRA_FULL <- "+ neighbor distance"

zebra_study_stanvars <- function(name) {
  if (name == "Approach only") stan_marginal_von_mises else stan_zebra_von_mises
}

# The data of a model: the steps, or for "Approach only" a table with one row for each
# zebra and period.
zebra_study_data <- function(name, data) {
  if (name != "Approach only") return(data)
  resultant_vectors(data, "Heading", by = c("Observation", "Condition", "Approach", "Track"))
}

# The concentrations of a model: following (nbr) if it has one, and persistence (own).
zebra_study_parts <- function(spec) c(if (!isFALSE(spec$following)) "nbr", "own")

# The formula of a model. C and S are the two components of V. AlignmentZ is the angular
# spread of the neighbors' headings with its sign reversed, standardized. With
# each_neighbor, GroupAlignment (their mean resultant length) multiplies exp(nbr) instead.
zebra_study_formula <- function(name) {
  if (name == "Approach only")
    return(bf(n | vreal(C, S) ~ 0 + Observation:Condition,
              kappa ~ 0 + Observation:Condition + (1 + Approach || Track),
              kappamu ~ 0 + Observation:Condition,
              family = marginal_von_mises(link_kappa = "log", link_kappamu = "log")))
  spec <- ZEBRA_STUDY_MODELS[[name]]
  parts <- zebra_study_parts(spec)
  nbr <- if (spec$each_neighbor) "exp(nbr) * GroupAlignment" else "exp(nbr)"
  strength <- if (spec$shared_speed) " * exp(speedslope)" else ""
  component <- function(out, fun, shared)
    as.formula(paste(out, "~", paste(c(
      if ("nbr" %in% parts) sprintf("%s * %s(GroupHeading)", nbr, fun),
      sprintf("exp(own) * %s(PreviousHeading)", fun),
      if (spec$shared) paste0(shared, strength)), collapse = " + ")), env = globalenv())
  rhs <- function(terms) paste0("0 + Intercept + Approach",
    if (length(terms)) paste0(" * (", paste(terms, collapse = " + "), ")"),
    " + (1 + Approach || Track)")
  form <- bf(Heading ~ mu, nlf(mu ~ atan2(vs, vc)),
             nlf(kappa ~ 0.5 * log(vc^2 + vs^2)),
             nlf(component("vc", "cos", "sharedc")), nlf(component("vs", "sin", "shareds")),
             family = zebra_von_mises)
  for (part in parts)
    form <- form + lf(as.formula(paste(part, "~", rhs(spec[[part]])), env = globalenv()))
  if (spec$shared) form <- form + lf(sharedc ~ 0 + Period) + lf(shareds ~ 0 + Period)
  if (spec$shared_speed) form <- form + lf(speedslope ~ 0 + SpeedZ)
  form
}

# The priors of a model, those of consensus.py.
zebra_study_priors <- function(name) {
  if (name == "Approach only")
    return(prior_string("normal(0, 2 * pi())", class = "b") +
      prior_string("normal(log(2), 1)", class = "b", dpar = "kappa") +
      prior_string("normal(0, 2)", class = "sd", group = "Track", coef = "Intercept", dpar = "kappa") +
      prior_string("normal(0, 1)", class = "sd", group = "Track", coef = "Approach", dpar = "kappa") +
      prior_string("normal(log(2), 2)", class = "b", dpar = "kappamu"))
  spec <- ZEBRA_STUDY_MODELS[[name]]
  p <- if (spec$shared) prior_string("normal(0, 3)", class = "b", nlpar = "sharedc") +
    prior_string("normal(0, 3)", class = "b", nlpar = "shareds") else empty_prior()
  if (spec$shared_speed) p <- p + prior_string("normal(0, 1)", class = "b", nlpar = "speedslope")
  for (part in zebra_study_parts(spec)) {
    if (length(spec[[part]])) p <- p + prior_string("normal(0, 1)", class = "b", nlpar = part)
    p <- p + prior_string("normal(log(2), 1)", class = "b", nlpar = part, coef = "Intercept") +
      prior_string("normal(0, 2)", class = "b", nlpar = part, coef = "Approach") +
      prior_string("normal(0, 2)", class = "sd", nlpar = part, group = "Track", coef = "Intercept") +
      prior_string("normal(0, 1)", class = "sd", nlpar = part, group = "Track", coef = "Approach")
  }
  p
}

zebra_study_cache_name <- function(name)
  paste0("zebra_consensus_same_", ZEBRA_STUDY_MODELS[[name]]$code, "_v1")

# The fit of a model for a formula and priors written out in the notebook. They must give
# the same Stan code as zebra_study_formula() and zebra_study_priors(), or this stops.
# The fit is then read from the fit cache, or sampled.
zebra_study_fit <- function(name, data, seed, chains, iter, warmup, adapt_delta,
                            formula = zebra_study_formula(name), prior = zebra_study_priors(name),
                            cores = chains, backend = getOption("brms.backend", "cmdstanr")) {
  data <- zebra_study_data(name, data)
  code <- function(f, p) make_stancode(f, data = data, prior = p, stanvars = zebra_study_stanvars(name))
  if (!identical(code(formula, prior), code(zebra_study_formula(name), zebra_study_priors(name))))
    stop("The formula and priors are not those that the saved fit '", name, "' was sampled from.")
  init <- if (name == "Approach only") "random" else 0.5
  unwrap_brms_fit(zebra_study_cache_name(name), seed, iter, warmup, data = data, function()
    brm(formula, data = data, prior = prior, stanvars = zebra_study_stanvars(name),
        backend = backend, chains = chains, iter = iter, warmup = warmup, cores = cores,
        seed = seed, refresh = 0, init = init, control = list(adapt_delta = adapt_delta)))
}

# --- the vector V -----------------------------------------------------------

# The terms of a concentration, and its design matrix (steps x terms).
zebra_part_terms <- function(spec, part)
  c("Intercept", "Approach", spec[[part]], if (length(spec[[part]])) paste0("Approach:", spec[[part]]))
zebra_part_design <- function(data, terms)
  vapply(terms, function(term) {
    if (term == "Intercept") return(rep(1, nrow(data)))
    Reduce(`*`, lapply(strsplit(term, ":", fixed = TRUE)[[1]], function(v) as.numeric(data[[v]])))
  }, numeric(nrow(data)))

# Draws x terms of the population coefficients of a concentration.
zebra_part_coefficients <- function(d, spec, part) {
  terms <- zebra_part_terms(spec, part)
  as.matrix(as.data.frame(d)[paste0("b_", part, "_", terms)])
}

# The log of a concentration for every draw and step. `offsets` are the deviations of
# the zebras from the population, list(Intercept =, Approach =), each draws x steps
# (NULL for a typical zebra).
zebra_log_concentration <- function(d, data, spec, part, offsets = NULL) {
  terms <- zebra_part_terms(spec, part)
  eta <- zebra_part_coefficients(d, spec, part) %*% t(zebra_part_design(data, terms))
  if (!is.null(offsets))
    eta <- eta + offsets$Intercept + offsets$Approach * rep(data$Approach, each = nrow(d))
  unname(eta)
}

# Draws x steps of the group direction as a complex number, relative to the neighbor
# direction of each step (0 in a model without one).
zebra_shared <- function(d, data, spec) {
  if (!spec$shared) return(matrix(0i, nrow(d), nrow(data)))
  column <- function(part) as.matrix(as.data.frame(d)[
    paste0("b_", part, "_Period", as.character(data$Period))])
  out <- unname(complex(real = column("sharedc"), imaginary = column("shareds")))
  out <- matrix(out, nrow(d)) * rep(exp(-1i * data$GroupHeading), each = nrow(d))
  if (spec$shared_speed) out <- out * exp(outer(d$b_speedslope_SpeedZ, data$SpeedZ))
  out
}

# V of every draw and step as a complex number, relative to the neighbor direction: its
# argument is the mean direction and its modulus the concentration.
zebra_resultant <- function(d, data, spec, nbr = NULL, own = NULL, shared = zebra_shared(d, data, spec)) {
  each <- nrow(d)
  aligned <- if (spec$each_neighbor) data$GroupAlignment else rep(1, nrow(data))
  V <- exp(zebra_log_concentration(d, data, spec, "own", own)) * rep(exp(1i * data$OwnRel), each = each) + shared
  if (!"nbr" %in% zebra_study_parts(spec)) return(V)
  V + exp(zebra_log_concentration(d, data, spec, "nbr", nbr)) * rep(aligned, each = each)
}

# The deviations of each step's zebra (draws x steps): of the observed zebras, or of
# zebras drawn from the population.
zebra_offsets <- function(d, data, part, new = FALSE) {
  tracks <- unique(as.character(data$Track))
  j <- match(as.character(data$Track), tracks)
  lapply(c(Intercept = "Intercept", Approach = "Approach"), function(term) {
    a <- if (new) d[[paste0("sd_Track__", part, "_", term)]] * matrix(rnorm(nrow(d) * length(tracks)), nrow(d))
      else as.matrix(as.data.frame(d)[sprintf("r_Track__%s[%s,%s]", part, tracks, term)])
    unname(a)[, j, drop = FALSE]
  })
}

zebra_some_draws <- function(fit, n) {
  d <- posterior::as_draws_df(fit)
  d[sort(sample.int(nrow(d), min(n, nrow(d)))), ]
}

# --- tables -----------------------------------------------------------------

zebra_study_gate_table <- function(fits) {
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
# The concentrations of the group directions are those at the average speed.
zebra_study_estimates <- function(fit, name, prob = 0.9) {
  spec <- ZEBRA_STUDY_MODELS[[name]]
  d <- posterior::as_draws_df(fit)
  words <- function(term) switch(term, Intercept = "before the approach", Approach = "change with the approach",
    if (grepl(":", term, fixed = TRUE)) paste("change in the slope of",
      ZEBRA_TERM_LABELS[[sub("Approach:", "", term, fixed = TRUE)]]) else ZEBRA_TERM_LABELS[[term]])
  rows <- list()
  add <- function(label, code, draws)
    rows[[length(rows) + 1L]] <<- data.frame(parameter = label, t(interval_row(draws, prob = prob)),
                                            "name in the code" = code, check.names = FALSE)
  labels <- c(nbr = "Following", own = "Persistence")[zebra_study_parts(spec)]
  for (part in names(labels)) for (term in zebra_part_terms(spec, part)) {
    code <- paste0("b_", part, "_", term)
    add(paste0(labels[[part]], ": ", words(term)), code, d[[code]])
  }
  for (part in names(labels)) for (term in c("Intercept", "Approach")) {
    code <- paste0("sd_Track__", part, "_", term)
    add(paste0(labels[[part]], ": ", words(term), ", SD between individuals"), code, d[[code]])
  }
  for (code in grep("^b_sharedc_", names(d), value = TRUE)) {
    period <- sub("b_sharedc_Period", "", code)
    add(sprintf("Group mean direction, flight %s: concentration", sub("(before|after)", ", \\1", period)),
        paste0("length of sharedc, shareds"), Mod(complex(real = d[[code]],
          imaginary = d[[sub("sharedc", "shareds", code)]])))
  }
  if (spec$shared_speed) add("Group mean direction: focal speed", "b_speedslope_SpeedZ", d$b_speedslope_SpeedZ)
  out <- do.call(rbind, rows)
  out[c("mean", "low", "high")] <- round(out[c("mean", "low", "high")], 2)
  out[c("parameter", "mean", "low", "high", "name in the code")]
}

# Following and persistence of a typical zebra before and after the approach: geometric
# means over the steps of each period (mean and HDI).
zebra_study_concentrations <- function(fit, data, name = ZEBRA_FULL, n_draws = 1000L, prob = 0.9) {
  spec <- ZEBRA_STUDY_MODELS[[name]]
  d <- posterior::as_draws_df(fit)
  d <- d[round(seq(1, nrow(d), length.out = min(n_draws, nrow(d)))), ]
  do.call(rbind, lapply(c(Following = "nbr", Persistence = "own"), function(part) {
    eta <- lapply(0:1, function(x)
      rowMeans(zebra_log_concentration(d, data[data$Approach == x, ], spec, part)))
    rows <- list("before the approach" = exp(eta[[1]]), "after the approach" = exp(eta[[2]]),
                 "change on the log scale" = eta[[2]] - eta[[1]])
    data.frame(concentration = c(nbr = "Following", own = "Persistence")[[part]], quantity = names(rows),
               t(vapply(rows, interval_row, numeric(3), prob = prob)), row.names = NULL)
  }))
}

# Following and persistence of every zebra in each period: geometric means over its
# steps, at the posterior mean of the log.
zebra_study_individuals <- function(fit, data, name = ZEBRA_FULL, n_draws = 400L) {
  spec <- ZEBRA_STUDY_MODELS[[name]]
  d <- posterior::as_draws_df(fit)
  d <- d[round(seq(1, nrow(d), length.out = min(n_draws, nrow(d)))), ]
  group <- interaction(data$Track, data$Approach, drop = TRUE)
  first <- match(levels(group), group)
  out <- data.frame(Track = as.character(data$Track)[first], Observation = as.character(data$Observation)[first],
                    Approach = data$Approach[first], steps = as.integer(table(group)))
  for (part in c("nbr", "own"))
    out[[part]] <- as.numeric(exp(tapply(colMeans(zebra_log_concentration(
      d, data, spec, part, zebra_offsets(d, data, part))), group, mean)))
  out
}

# --- leave-one-zebra-out ----------------------------------------------------

# Log-likelihood of each zebra's headings as a zebra that was left out (draws x zebras), for
# the marginal model. The mean direction of the zebra in each period is integrated out
# exactly, and its two deviations in the log concentration on a grid of n_points
# standardized values each. R version of held_out_log_lik in before_after.py.
zebra_marginal_held_out <- function(fit, data, thin = 8L, cores = 1L, n_points = 61L, limit = 5) {
  d <- posterior::as_draws_df(fit)
  keep <- which((d$.iteration - 1L) %% thin == 0L)
  population <- cbind(ZEBRA_BA_FLIGHT_PERIODS, n = 1, C = 0, S = 0, Track = NA)
  average <- function(dpar) unname(brms::posterior_linpred(fit, dpar = dpar, transform = TRUE,
    newdata = population, re_formula = NA))[keep, , drop = FALSE]
  mu <- average("mu"); kappa <- average("kappa"); kappa_mu <- average("kappamu")
  sd <- d$sd_Track__kappa_Intercept[keep]; slope_sd <- d$sd_Track__kappa_Approach[keep]
  z <- seq(-limit, limit, length.out = n_points)
  w <- exp(-0.5 * z^2); w <- w / sum(w)
  grid <- expand.grid(u = z, v = z)
  log_weight <- as.numeric(log(outer(w, w)))
  table <- zebra_study_data("Approach only", data)
  tracks <- sort(unique(as.character(table$Track)))
  one <- function(track) {
    rows <- table[as.character(table$Track) == track, ]
    cells <- match(paste(rows$Observation, rows$Condition),
                   paste(ZEBRA_BA_FLIGHT_PERIODS$Observation, ZEBRA_BA_FLIGHT_PERIODS$Condition))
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
  out <- do.call(cbind, parallel::mclapply(tracks, one, mc.cores = cores))
  colnames(out) <- tracks
  out
}

# Log-likelihood of each zebra's headings as a zebra that was left out (draws x zebras).
# The four deviations of the zebra from the population, standardized by their SDs, are
# integrated out by importance sampling in every draw: Fisher scoring finds the mode, and
# the n_points points are quasi-random, from a Student t around it. R version of
# held_out_log_lik in consensus.py.
zebra_study_held_out <- function(d, data, name, n_points = 256L, cores = 1L, seed = 1L) {
  spec <- ZEBRA_STUDY_MODELS[[name]]
  dof <- 5
  wide <- 1.3
  u <- pmin(pmax(sobol_points(n_points, 5L, seed), 1e-10), 1 - 1e-10)
  tt <- qnorm(u[, 1:4]) / sqrt(qchisq(u[, 5], dof) / dof)
  log_t <- lgamma((dof + 4) / 2) - lgamma(dof / 2) - 2 * log(dof * pi) -
    0.5 * (dof + 4) * log1p(rowSums(tt^2) / dof)
  # A model without following has a concentration of 0 there, with no deviations.
  absent <- setdiff(c("nbr", "own"), zebra_study_parts(spec))
  sds <- vapply(c("nbr_Intercept", "nbr_Approach", "own_Intercept", "own_Approach"), function(term)
    if (sub("_.*", "", term) %in% absent) rep(0, nrow(d)) else d[[paste0("sd_Track__", term)]],
    numeric(nrow(d)))
  one_zebra <- function(track) {
    x <- data[as.character(data$Track) == track, ]
    n <- nrow(x)
    base <- lapply(c(nbr = "nbr", own = "own"), function(part)
      if (part %in% absent) matrix(-Inf, nrow(d), n) else zebra_log_concentration(d, x, spec, part))
    shared <- zebra_shared(d, x, spec)
    aligned <- if (spec$each_neighbor) x$GroupAlignment else rep(1, n)
    own <- exp(1i * x$OwnRel)
    y <- wrap_pi(x$Heading - x$GroupHeading)
    design <- cbind(1, x$Approach)
    D0 <- cbind(design, design)
    is_nbr <- c(TRUE, TRUE, FALSE, FALSE)
    vapply(seq_len(nrow(d)), function(s) {
      D <- D0 * rep(sds[s, ], each = n)
      n0 <- exp(base$nbr[s, ]) * aligned
      o0 <- exp(base$own[s, ])
      c0 <- shared[s, ]
      log_post <- function(z) {   # z: points x 4
        a <- exp(tcrossprod(z[, 1:2, drop = FALSE], D[, 1:2, drop = FALSE])) * rep(n0, each = nrow(z))
        b <- exp(tcrossprod(z[, 3:4, drop = FALSE], D[, 3:4, drop = FALSE])) * rep(o0, each = nrow(z))
        each <- nrow(z)
        re <- a + b * rep(Re(own), each = each) + rep(Re(c0), each = each)
        im <- b * rep(Im(own), each = each) + rep(Im(c0), each = each)
        k <- sqrt(re^2 + im^2)
        rowSums(re * rep(cos(y), each = each) + im * rep(sin(y), each = each) - log_i0(k)) -
          n * log(2 * pi) - 0.5 * rowSums(z^2)
      }
      scoring <- function(z) {
        a <- n0 * exp(drop(D[, 1:2, drop = FALSE] %*% z[1:2]))
        b <- o0 * exp(drop(D[, 3:4, drop = FALSE] %*% z[3:4])) * own
        V <- a + b + c0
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
  tracks <- levels(droplevels(data$Track))
  ll <- parallel::mclapply(tracks, one_zebra, mc.cores = cores, mc.preschedule = FALSE)
  failed <- vapply(ll, inherits, TRUE, "try-error")
  if (any(failed)) stop("no score for ", paste(tracks[failed], collapse = ", "), ": ", ll[[which(failed)[1]]])
  matrix(unlist(ll), nrow(d), dimnames = list(NULL, tracks))
}

# PSIS leave-one-individual-out scores of the models, best
# first. Every thin-th draw of each chain is used.
zebra_study_loo <- function(fits, data, thin = 8L, n_points = 256L, cores = 1L) {
  results <- lapply(setNames(nm = names(fits)), function(name) {
    d <- posterior::as_draws_df(fits[[name]])
    d <- d[(d$.iteration - 1L) %% thin == 0L, ]
    ll <- if (name == "Approach only") zebra_marginal_held_out(fits[[name]], data, thin, cores) else
      zebra_study_held_out(d, data, name, n_points, cores)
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
  table$se_delta_track <- table$se_delta
  rownames(table) <- NULL
  attr(table, "elpd_i") <- lapply(results, `[[`, "elpd_i")
  attr(table, "pareto_k") <- lapply(results, function(r) setNames(r$pareto_k, r$groups))
  table
}

# What each model adds to the one before it: the difference in ELPD, its standard error
# and the number of zebras that the larger model predicts better. `exclude` leaves out
# zebras.
zebra_study_loo_steps <- function(table, exclude = character(0)) {
  e <- attr(table, "elpd_i")
  names <- names(ZEBRA_STUDY_MODELS)
  do.call(rbind, lapply(seq_along(names)[-1], function(i) {
    dd <- e[[names[i]]] - e[[names[i - 1L]]]
    dd <- dd[!names(dd) %in% exclude]
    data.frame(step = paste(names[i - 1L], "->", names[i]), delta_elpd = sum(dd),
               se = sqrt(length(dd)) * sd(dd), zebras_better = sum(dd > 0), zebras = length(dd))
  }))
}

zebra_study_pareto_k <- function(table, threshold = 0.7) {
  k <- attr(table, "pareto_k")
  list(table = data.frame(model = names(k), max_k = vapply(k, max, 0), zebras_k_over_0.7 =
                            vapply(k, function(v) paste(names(v)[v > threshold], collapse = ", "), ""),
                          row.names = NULL),
       high_k = sort(unique(unlist(lapply(k, function(v) names(v)[v > threshold])))))
}

# --- predictions ------------------------------------------------------------

# Posterior predictive density at the neighbor direction (per radian) against speed,
# neighbor distance and neighbor alignment for a typical zebra, as a
# data frame for zebra_density_response_plot. It is averaged over observed steps of the period, which keep
# their previous heading, group direction and other predictors.
zebra_study_density_response <- function(fit, data, name = ZEBRA_FULL, n_draws = 400L, n_steps = 300L,
                                         grid_size = 30L, min_speed = 0.03, prob = 0.9, seed = 1L) {
  set.seed(seed)
  spec <- ZEBRA_STUDY_MODELS[[name]]
  d <- zebra_some_draws(fit, n_draws)
  z <- function(v, raw) (log(v) - mean(log(raw))) / sd(log(raw))
  a <- zebra_alignment_predictor(data$GroupAlignment)
  move <- list(
    speed = function(s, v) transform(s, SpeedZ = z(v, data$Speed), NeighborSpeedZ = z(v, data$NeighborSpeed)),
    distance = function(s, v) transform(s, DistanceZ = z(v, data$GroupDistance)),
    alignment = function(s, v) transform(s, GroupAlignment = v,
      AlignmentZ = (zebra_alignment_predictor(v) - mean(a)) / sd(a)))
  column <- c(speed = "Speed", distance = "GroupDistance", alignment = "GroupAlignment")
  do.call(rbind, lapply(names(move), function(predictor) do.call(rbind, lapply(0:1, function(x) {
    steps <- data[data$Approach == x, ]
    range <- quantile(steps[[column[[predictor]]]], c(0.02, 0.98), names = FALSE)
    if (predictor == "speed") range[1] <- max(range[1], min_speed)
    grid <- if (predictor == "alignment") seq(range[1], range[2], length.out = grid_size) else
      exp(seq(log(range[1]), log(range[2]), length.out = grid_size))
    steps <- steps[sort(sample.int(nrow(steps), min(n_steps, nrow(steps)))), ]
    do.call(rbind, lapply(grid, function(v) {
      V <- zebra_resultant(d, move[[predictor]](steps, v), spec)
      iv <- interval_row(rowMeans(zebra_window_density(Arg(V), Mod(V))), prob = prob)
      data.frame(predictor = predictor, condition = c("pre", "post")[x + 1], value = v,
                 mean = iv[["mean"]], low = iv[["low"]], high = iv[["high"]])
    }))
  }))))
}

# The effect of the approach on the density at the neighbor direction, split into the
# direct effect and the contributions of the mediators (causal Shapley values), for zebras
# drawn from the population. Every mediator keeps the values of the steps before the
# approach until it changes to those after it. R version of split_approach in
# consensus_results.py.
zebra_study_decomposition <- function(fit, data, name = ZEBRA_FULL, n_draws = 400L, n_pairs = 20000L,
                                      prob = 0.9, seed = 0L) {
  set.seed(seed)
  spec <- ZEBRA_STUDY_MODELS[[name]]
  d <- zebra_some_draws(fit, n_draws)
  mediators <- list(Speed = c("SpeedZ", "NeighborSpeedZ"), "Neighbor distance" = "DistanceZ",
                    "Neighbor alignment" = if (spec$each_neighbor) "GroupAlignment" else "AlignmentZ",
                    "Previous heading" = "OwnRel")
  data$step <- seq_len(nrow(data))
  pick <- function(x) { rows <- which(data$Approach == x); rows[sample.int(length(rows), n_pairs, replace = TRUE)] }
  before <- data[pick(0), ]
  after <- data[pick(1), ]
  shared <- zebra_shared(d, data, spec)   # at the speed of its own step
  # A new zebra for each pair of steps and draw: its deviations, draws x pairs.
  deviations <- lapply(c(nbr = "nbr", own = "own"), function(part)
    lapply(c(Intercept = "Intercept", Approach = "Approach"), function(term)
      d[[paste0("sd_Track__", part, "_", term)]] * matrix(rnorm(nrow(d) * n_pairs), nrow(d))))
  density <- function(moved) {
    steps <- before
    for (m in intersect(names(mediators), moved)) steps[mediators[[m]]] <- after[mediators[[m]]]
    steps$Approach <- as.numeric("Direct" %in% moved)
    # the group mean direction is estimated, not measured, so it changes with the approach
    if ("Direct" %in% moved) steps$step <- after$step
    part <- function(p) exp(zebra_log_concentration(d, steps, spec, p, deviations[[p]]))
    aligned <- if (spec$each_neighbor) steps$GroupAlignment else rep(1, nrow(steps))
    V <- part("nbr") * rep(aligned, each = nrow(d)) +
      part("own") * rep(exp(1i * steps$OwnRel), each = nrow(d)) + shared[, steps$step]
    rowMeans(zebra_window_density(Arg(V), Mod(V)))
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
  states <- list(pre = character(0), direct = "Direct", post = c(med, "Direct"))
  list(R = do.call(rbind, lapply(names(states), function(s) cbind(state = s, interval(at(states[[s]]))))),
       contrib = contrib, stat = "density")
}

# Headings relative to the neighbor direction (draws x steps), simulated for every
# observed step with its own predictors and its observed previous heading.
zebra_study_simulate <- function(d, data, name = ZEBRA_FULL, new = FALSE) {
  V <- zebra_resultant(d, data, ZEBRA_STUDY_MODELS[[name]], zebra_offsets(d, data, "nbr", new),
                       zebra_offsets(d, data, "own", new))
  matrix(rvonmises_vec(as.numeric(Arg(V)), as.numeric(Mod(V))), nrow(d))
}

zebra_study_ppc <- function(fit, data, name = ZEBRA_FULL, n_draws = 400L, ...) {
  d <- zebra_some_draws(fit, n_draws)
  zebra_ppc_tables(data, population = zebra_study_simulate(d, data, name, new = TRUE),
                   individual = zebra_study_simulate(d, data, name), ...)
}
