# Zebra escape: models and post-fit analysis.
#
# Sourced by notebooks_r/zebra_escape.ipynb (no standalone output). R twin
# of the model section of notebooks/zebra_posthoc.py: the three brms
# models (group direction; + alignment; x alignment), their priors, the
# leave-one-zebra-out comparison and the draw-level summaries the figures
# use.
#
# The models are the Python twin's Bambi models written as a brms custom
# family, zebra_von_mises (the unwrap_von_mises density with a log link for
# the concentration). Every model takes the group direction
# as an offset in the mean direction (coefficient fixed at 1, inside the
# nonlinear formula), a fitted shift (beta0: intercept and approach) and a
# von Mises offset per zebra (bias0, with a shared LogNormal(log 30, 0.5)
# concentration through explicit target priors, as in the other R twins).
# The concentration has the approach, speed (SpeedZ) and neighbor distance
# (DistanceZ), the alignment terms of the second and third models, and per
# zebra an intercept and slopes on alignment and the approach. The zebra
# terms are independent (|| in brms), as in Bambi, which has no correlated
# group-level terms; brms could correlate them, but then the twins would
# fit different models. Flights are pooled with no flight terms: every
# model measures direction from the group, so directions are comparable
# across flights.

# The von Mises likelihood with kappa = exp(eta), as in the Python twin
# (KAPPA_LINK = "log"). Same density as unwrap_von_mises, but with the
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

# Von Mises target priors with the stable density (the shared
# vm_target_prior / vm_vector_target_prior use von_mises_lpdf, which
# overflows when the zebra offsets' concentration kmu_intercept passes
# about 700 during warmup).
zebra_vm_prior <- function(coef, center, kappa, vector = FALSE) {
  set_prior(paste0("target += zebra_von_mises", if (vector) "_vect", "_lpdf(",
                   coef, " | ", center, ", ", kappa, ")"), check = FALSE)
}

ZEBRA_MODELS <- list(
  "Group direction" = list(code = "M0",
    kappa = "0 + Intercept + Approach + SpeedZ + DistanceZ + (1 + Approach || Track)",
    question = "Do steps follow the group direction, more closely after the approach?"),
  "+ alignment" = list(code = "M1",
    kappa = paste("0 + Intercept + Approach + SpeedZ + DistanceZ + AlignmentZ +",
                  "(1 + AlignmentZ + Approach || Track)"),
    question = "Do steps follow the group direction more closely when the group is aligned?"),
  "× alignment" = list(code = "M2",
    kappa = paste("0 + Intercept + Approach * AlignmentZ + SpeedZ + DistanceZ +",
                  "(1 + AlignmentZ + Approach || Track)"),
    question = "Does the effect of group alignment change after the approach?")
)

zebra_formula <- function(name) {
  spec <- ZEBRA_MODELS[[name]]
  bf(Heading ~ mu, nlf(mu ~ GroupHeading + beta0 + bias0),
     beta0 ~ 1 + Approach, bias0 ~ 0 + Track,
     as.formula(paste("kappa ~", spec$kappa)), family = zebra_von_mises)
}

zebra_stanvars <- function(name) {
  stan_zebra_von_mises + modulo_circular_fun +
    stanvar(scode = "  real<lower=0> kmu_intercept;\n", block = "parameters")
}

# Priors of the Python twin (zebra_posthoc.model_priors). Direction
# coefficients are unconstrained reals with von Mises target priors (the
# 1e-6 intercept term is effectively flat over any 2*pi window).
# Concentration (log scale): Normal(log 2, 1) intercept, Normal(0, 2) for
# the approach, Normal(0, 1) for speed, neighbor distance, alignment and the
# interaction, HalfNormal(2) for the SD of the zebra intercepts and
# HalfNormal(1) for the SDs of the zebra slopes (brms's sd are bounded at
# zero, so a normal prior is half-normal).
zebra_priors <- function(name) {
  spec <- ZEBRA_MODELS[[name]]
  has <- function(term) grepl(term, spec$kappa, fixed = TRUE)
  group_term <- sub(".*\\(", "(", spec$kappa)
  p <- zebra_vm_prior("b_beta0[1]", "0", "1e-6") +
    zebra_vm_prior("b_beta0[2]", "0", "2") +
    zebra_vm_prior("b_bias0", "0", "kmu_intercept", vector = TRUE) +
    lognormal_target_prior("kmu_intercept", "log(30)", "0.5") +
    prior("normal(log(2), 1)", class = "b", dpar = "kappa", coef = "Intercept") +
    prior("normal(0, 2)", class = "b", dpar = "kappa", coef = "Approach") +
    prior("normal(0, 1)", class = "b", dpar = "kappa", coef = "SpeedZ") +
    prior("normal(0, 1)", class = "b", dpar = "kappa", coef = "DistanceZ") +
    prior("normal(0, 2)", class = "sd", dpar = "kappa", group = "Track",
          coef = "Intercept")
  if (has("AlignmentZ +") || has("* AlignmentZ"))
    p <- p + prior("normal(0, 1)", class = "b", dpar = "kappa", coef = "AlignmentZ")
  if (has("Approach * AlignmentZ"))
    p <- p + prior("normal(0, 1)", class = "b", dpar = "kappa",
                   coef = "Approach:AlignmentZ")
  for (slope in c("AlignmentZ", "Approach")) {
    if (grepl(paste0("+ ", slope, " "), group_term, fixed = TRUE))
      p <- p + prior_string("normal(0, 1)", class = "sd", dpar = "kappa",
                            group = "Track", coef = slope)
  }
  p
}

# All chains start in one 2*pi class of the direction coefficients (the
# posterior repeats every 2*pi), near the origin; this changes only the
# sampler's path, never the posterior.
zebra_init <- function(name, n_track, anchor_seed) {
  set.seed(anchor_seed)
  j <- function(n) runif(n, -0.25, 0.25)
  list(b_beta0 = j(2), b_bias0 = j(n_track), kmu_intercept = 30)
}

zebra_check_stancode <- function(name, data) {
  code <- make_stancode(zebra_formula(name), data = data,
    prior = zebra_priors(name), stanvars = zebra_stanvars(name))
  stopifnot(grepl("vector[K_beta0] b_beta0;", code, fixed = TRUE),
            grepl("vector[K_bias0] b_bias0;", code, fixed = TRUE),
            !grepl("uniform_lpdf", code, fixed = TRUE),
            grepl("zebra_von_mises_vect_lpdf(b_bias0", code, fixed = TRUE),
            !grepl("von_mises_lpdf(", gsub("zebra_von_mises_lpdf(", "", code, fixed = TRUE),
                   fixed = TRUE),   # only the stable density
            grepl("kappa = exp(kappa)", code, fixed = TRUE),
            grepl("zebra_von_mises_lpdf(Y[n]", code, fixed = TRUE),
            !grepl("L_1", code, fixed = TRUE))   # no correlated zebra terms
  invisible(code)
}

zebra_fit_models <- function(data, models = names(ZEBRA_MODELS), seed,
                             chains, iter, warmup, adapt_delta,
                             backend = getOption("brms.backend", "cmdstanr"),
                             cores = chains) {
  n_track <- nlevels(data$Track)
  fits <- list()
  for (name in models) {
    zebra_check_stancode(name, data)
    # Bump the version suffix whenever a formula, prior or sampling
    # setting changes (the cache keys on name, seed, iter, warmup and a
    # hash of the input data).
    cache_name <- paste0("zebra_pooled_slopes_", ZEBRA_MODELS[[name]]$code, "_v1")
    fits[[name]] <- unwrap_brms_fit(cache_name, seed, iter, warmup, data = data, function() {
      brm(zebra_formula(name), data = data,
        prior = zebra_priors(name), stanvars = zebra_stanvars(name),
        backend = backend, chains = chains, iter = iter, warmup = warmup,
        cores = cores, seed = seed, refresh = 0,
        init = lapply(seq_len(chains), function(k) zebra_init(name, n_track, seed + k)),
        control = list(adapt_delta = adapt_delta))
    })
  }
  fits
}

zebra_divergences <- function(fit) {
  np <- brms::nuts_params(fit)
  sum(np$Value[np$Parameter == "divergent__"])
}

zebra_angular_parameters <- function(fit) {
  v <- posterior::variables(posterior::as_draws_array(fit))
  v[grepl("^b_(beta0|bias0|bias1)_", v)]
}

zebra_draw <- function(d, name) {
  if (name %in% names(d)) as.numeric(d[[name]]) else rep(0, nrow(d))
}

# S x n_track draws of a per-zebra term (r_Track__kappa[<track>,<coef>],
# or the direction offsets b_bias0_Track<track>), zeros if the fit has no
# such term.
zebra_track_draws <- function(d, tracks, coef) {
  sapply(tracks, function(t) {
    nm <- if (coef == "bias0") paste0("b_bias0_Track", gsub("-", "M", t, fixed = TRUE))
      else sprintf("r_Track__kappa[%s,%s]", t, coef)
    zebra_draw(d, nm)
  })
}

# Population parts of each step's predictors for every draw (S x n): the
# group offset, shift and approach in mu; intercept, approach, alignment,
# interaction, speed and neighbor distance in eta. No zebra terms (twin of Python's
# _fixed_parts, used to integrate a held-out zebra's terms out).
zebra_fixed_parts <- function(d, data) {
  x <- data$Approach
  z <- data$AlignmentZ
  col <- function(name) zebra_draw(d, name)
  mu <- outer(col("b_beta0_Intercept"), rep(1, nrow(data))) +
    outer(col("b_beta0_Approach"), x) +
    matrix(data$GroupHeading, nrow(d), nrow(data), byrow = TRUE)
  eta <- outer(col("b_kappa_Intercept"), rep(1, nrow(data))) +
    outer(col("b_kappa_Approach"), x) +
    outer(col("b_kappa_AlignmentZ"), z) +
    outer(col("b_kappa_Approach:AlignmentZ"), x * z) +
    outer(col("b_kappa_SpeedZ"), data$SpeedZ) +
    outer(col("b_kappa_DistanceZ"), data$DistanceZ)
  list(mu = mu, eta = eta)
}

# PSIS leave-one-zebra-out table, ranked best first (twin of Python's
# loio_comparison). Each zebra's whole track is scored with its direction
# offset (von Mises, kmu_intercept) and concentration intercept and slopes
# (Normal, sd_Track__kappa_*) integrated over their population
# distributions: the direction offset in closed form, the concentration
# terms jointly by adaptive quadrature around each draw's and zebra's mode
# (adaptive Gauss-Hermite with n_slope_nodes per dimension, on every
# slope_thin-th draw; loo_group_marginal in R/unwrap_helpers.R). chunk sets
# how many draws are integrated at a time (memory). se_delta is the SE of the
# paired differences across zebras; pareto_k above 0.7 flags zebras whose
# PSIS estimate is unreliable.
zebra_loio_comparison <- function(fits, data, n_nodes = 40L, n_slope_nodes = 7L,
                                  slope_thin = 4L, chunk = 32L) {
  results <- list()
  for (name in names(fits)) {
    d <- posterior::as_draws_df(fits[[name]])
    slope_vars <- c(AlignmentZ = "sd_Track__kappa_AlignmentZ",
                    Approach = "sd_Track__kappa_Approach")
    slope_vars <- slope_vars[slope_vars %in% names(d)]
    # Every slope_thin-th draw of each chain (equal lengths per chain, for
    # loo's relative efficiency).
    if (length(slope_vars)) d <- d[(d$.iteration - 1L) %% slope_thin == 0L, ]
    parts <- zebra_fixed_parts(d, data)
    slopes <- lapply(names(slope_vars), function(v)
      list(sigma = d[[slope_vars[[v]]]], x = data[[v]]))
    results[[name]] <- loo_group_marginal(
      data$Heading, as.character(data$Track), parts$mu, eta = parts$eta,
      chain_id = d$.chain, direction_kappa = d$kmu_intercept,
      concentration_sigma = d$sd_Track__kappa_Intercept,
      concentration_slopes = if (length(slopes)) slopes else NULL,
      kappa_link = exp, chunk = chunk,
      n_nodes = if (length(slopes)) n_slope_nodes else n_nodes)
    rm(parts)
  }
  table <- compare_group_loo(results)
  names(table)[names(table) == "n_k_over_threshold"] <- "n_k_over_0.7"
  table$zebras_k_over_0.7 <- vapply(table$model, function(m) {
    r <- results[[m]]
    paste(r$groups[r$pareto_k > 0.7], collapse = ", ")
  }, character(1))
  table$question <- vapply(table$model, function(m) ZEBRA_MODELS[[m]]$question, character(1))
  table$alignment <- grepl("AlignmentZ", vapply(table$model, function(m)
    ZEBRA_MODELS[[m]]$kappa, character(1)), fixed = TRUE)
  # Column shared with the step-level table, so the plot takes either.
  table$se_delta_track <- table$se_delta
  rownames(table) <- NULL
  table
}

# The model's AlignmentZ at raw group alignments: AlignmentZ standardizes
# LogGroupKappa = log A^-1(alignment) (zebra_preprocess.R); the
# standardization is read back from the two columns, so a subset of the
# fitted table keeps the fit's scale.
zebra_alignment_to_z <- function(data, alignment) {
  lk <- data$LogGroupKappa
  z <- data$AlignmentZ
  s <- sd(lk) / sd(z)
  m <- mean(lk) - s * mean(z)
  a <- pmin(pmax(alignment, ZEBRA_ALIGN_CLIP[1]), ZEBRA_ALIGN_CLIP[2])
  (log(vapply(a, inverse_A1, numeric(1))) - m) / s
}

# Speed and neighbor-distance terms (list of length-S vectors) at n steps spread
# evenly over the observed steps (of the period approach, or of all of
# data): the steps at evenly spaced quantiles of the posterior-mean term.
# Curves average the predicted mean resultant length over them, so they
# are standardized over the speeds and neighbor distances actually seen (twin of
# Python's _speed_terms).
zebra_adjust_terms <- function(d, data, approach = NULL, n = 25L) {
  bsp <- zebra_draw(d, "b_kappa_SpeedZ")
  bd <- zebra_draw(d, "b_kappa_DistanceZ")
  sel <- if (is.null(approach)) rep(TRUE, nrow(data)) else data$Approach == approach
  sp <- data$SpeedZ[sel]
  dist <- data$DistanceZ[sel]
  if (!length(sp)) return(list(rep(0, nrow(d))))
  c <- mean(bsp) * sp + mean(bd) * dist
  o <- order(c)
  rows <- o[pmin(floor(((seq_len(n) - 0.5) / n) * length(c)) + 1L, length(c))]
  lapply(rows, function(r) bsp * sp[r] + bd * dist[r])
}

zebra_kappa <- function(eta) exp(pmin(eta, 50))

# Population concentration predictor at approach (0/1) and AlignmentZ z.
zebra_kappa_eta <- function(d, approach, z) {
  zebra_draw(d, "b_kappa_Intercept") +
    approach * zebra_draw(d, "b_kappa_Approach") +
    z * (zebra_draw(d, "b_kappa_AlignmentZ") +
         approach * zebra_draw(d, "b_kappa_Approach:AlignmentZ"))
}

# Mean resultant length A(kappa) of the heading relative to the group at
# chosen alignments, before and after the approach: population level (zebra
# terms at zero), averaged over the speeds and neighbor distances seen in the period.
zebra_resultant_length_table <- function(fit, data, alignments = c(0.6, 0.8),
                                         prob = 0.9) {
  d <- posterior::as_draws_df(fit)
  do.call(rbind, lapply(c("pre-approach", "post-approach"), function(label) {
    x <- as.integer(label == "post-approach")
    adj <- zebra_adjust_terms(d, data, x)
    do.call(rbind, lapply(alignments, function(a) {
      eta <- zebra_kappa_eta(d, x, zebra_alignment_to_z(data, a))
      R <- Reduce(`+`, lapply(adj, function(v) A1_safe(zebra_kappa(eta + v)))) / length(adj)
      iv <- interval_row(R, prob = prob)
      data.frame(approach = label, group_alignment = a,
                 mean_resultant_length = iv[["mean"]],
                 hdi_low = iv[["low"]], hdi_high = iv[["high"]])
    }))
  }))
}

zebra_alignment_response <- function(fit, data, grid_size = 60L, prob = 0.9) {
  d <- posterior::as_draws_df(fit)
  a <- data$GroupAlignment
  grid <- seq(quantile(a, 0.02, names = FALSE), quantile(a, 0.98, names = FALSE),
              length.out = grid_size)
  z <- zebra_alignment_to_z(data, grid)
  do.call(rbind, lapply(c("pre-approach", "post-approach"), function(label) {
    x <- as.integer(label == "post-approach")
    adj <- zebra_adjust_terms(d, data, x)
    do.call(rbind, lapply(seq_along(grid), function(g) {
      eta <- zebra_kappa_eta(d, x, z[g])
      R <- Reduce(`+`, lapply(adj, function(v) A1_safe(zebra_kappa(eta + v)))) / length(adj)
      iv <- interval_row(R, prob = prob)
      data.frame(condition = label, alignment = grid[g], mean = iv[["mean"]],
                 low = iv[["low"]], high = iv[["high"]])
    }))
  }))
}

zebra_observed_alignment_bins <- function(data, n_bins = 8L) {
  edges <- quantile(data$GroupAlignment, seq(0, 1, length.out = n_bins + 1L),
                    names = FALSE)
  do.call(rbind, lapply(levels(data$Condition), function(cond) {
    g <- data[data$Condition == cond, ]
    # numpy.digitize on the interior edges (right-open bins).
    b <- pmin(pmax(findInterval(g$GroupAlignment, edges[2:n_bins]), 0L), n_bins - 1L)
    do.call(rbind, lapply(sort(unique(b)), function(i) {
      r <- g$RelHeading[b == i]
      data.frame(condition = cond, alignment = mean(g$GroupAlignment[b == i]),
                 R = resultant(r), n = length(r))
    }))
  }))
}

# Group- and individual-level summaries of the interaction model (twin of
# Python's group_summary_stats), for one flight (the notebook passes
# observation088, the flight on the map).
# Directions are compass bearings, as on the map. A step's predicted mean
# direction is the group direction over that step plus the fitted shift and
# the zebra's own offset. A zebra's direction in a period is the circular
# mean over its steps, which is exactly the circular mean of the group
# direction over those steps plus the shift and offset. The group direction
# is the circular mean over zebras (equal weights). Both are computed per
# draw. Rings are kernel densities of those draws; observed counterparts
# are circular means of Heading.
# Alignment: A(kappa) against group alignment over each period's alignment
# range, the population curve with HDI band (averaged over the period's
# speeds and neighbor distances) and one posterior-mean curve per zebra (adding its
# concentration intercept and slopes, averaged over its own steps) over
# the alignment range it experienced. data must keep the full table's
# LogGroupKappa and AlignmentZ columns.
zebra_group_summary <- function(fit, data, prob = 0.9, grid_size = 40L) {
  d <- posterior::as_draws_df(fit)
  tracks <- unique(as.character(data$Track))
  b0 <- d[["b_beta0_Intercept"]]; b1 <- d[["b_beta0_Approach"]]
  a0 <- d[["b_kappa_Intercept"]]; a1 <- d[["b_kappa_Approach"]]
  ba <- d[["b_kappa_AlignmentZ"]]; bpa <- d[["b_kappa_Approach:AlignmentZ"]]
  b_i <- zebra_track_draws(d, tracks, "bias0")
  a_i <- zebra_track_draws(d, tracks, "Intercept")
  aZ_i <- zebra_track_draws(d, tracks, "AlignmentZ")
  aP_i <- zebra_track_draws(d, tracks, "Approach")
  mean_A <- function(eta, adj)
    Reduce(`+`, lapply(adj, function(v) A1_safe(zebra_kappa(eta + v)))) / length(adj)
  theta <- seq(-pi, pi, length.out = 360L)
  ring <- function(draws, kappa)
    vapply(theta, function(t) mean(exp(vm_logpdf(t, draws, kappa))), numeric(1))
  kde <- list(); group_mu <- list(); observed <- list()
  curves <- list(); band <- list()
  for (k in c("pre", "post")) {
    x <- as.integer(k == "post")
    gbar <- emp <- rep(NA_real_, length(tracks))
    for (j in seq_along(tracks)) {
      dj <- data[data$Track == tracks[j] & data$Approach == x, ]
      if (nrow(dj)) {
        gbar[j] <- circ_mean(dj$GroupHeading)
        emp[j] <- circ_mean(dj$Heading)
      }
    }
    ok <- which(is.finite(gbar))
    mu_i <- mod_circular(outer(b0 + x * b1, gbar[ok], "+") + b_i[, ok, drop = FALSE])
    mu_g <- atan2(rowMeans(sin(mu_i)), rowMeans(cos(mu_i)))
    kde[[k]] <- rbind(
      data.frame(level = "group", id = k, theta = theta, density = ring(mu_g, 500)),
      do.call(rbind, lapply(seq_along(ok), function(j)
        data.frame(level = "individual", id = paste(k, tracks[ok[j]]),
                   theta = theta, density = ring(mu_i[, j], 300)))))
    kde[[k]]$condition <- k
    group_mu[[k]] <- data.frame(condition = k, mu = circ_mean(mu_g))
    observed[[k]] <- data.frame(condition = k, mu = emp[ok])

    al_k <- data$GroupAlignment[data$Approach == x]
    grid <- seq(quantile(al_k, 0.02, names = FALSE), quantile(al_k, 0.98, names = FALSE),
                length.out = grid_size)
    z <- zebra_alignment_to_z(data, grid)
    adj <- zebra_adjust_terms(d, data, x)
    R <- mean_A(outer(a0 + x * a1, rep(1, grid_size)) + outer(ba + x * bpa, z), adj)
    iv <- t(apply(R, 2, interval_row, prob = prob))
    band[[k]] <- data.frame(condition = k, alignment = grid, mean = iv[, "mean"],
                            low = iv[, "low"], high = iv[, "high"])
    curves[[k]] <- do.call(rbind, lapply(seq_along(tracks), function(j) {
      sel <- data$Track == tracks[j] & data$Approach == x
      al <- data$GroupAlignment[sel]
      if (length(al) < 5L) return(NULL)
      gj <- seq(quantile(al, 0.05, names = FALSE), quantile(al, 0.95, names = FALSE),
                length.out = grid_size)
      zj <- zebra_alignment_to_z(data, gj)
      Rj <- mean_A(outer(a0 + x * a1 + a_i[, j] + x * aP_i[, j], rep(1, grid_size)) +
                   outer(ba + x * bpa + aZ_i[, j], zj),
                   zebra_adjust_terms(d, data[sel, ], NULL, n = 10L))
      data.frame(condition = k, Track = tracks[j], alignment = gj,
                 R = colMeans(Rj))
    }))
  }
  rings <- do.call(rbind, kde)
  rings$r <- 1 + rings$density / max(rings$density)
  list(rings = rings, group_mu = do.call(rbind, group_mu),
       observed = do.call(rbind, observed), band = do.call(rbind, band),
       curves = do.call(rbind, curves))
}

# Vectorized von Mises sampler (Best & Fisher 1979), one draw per element.
rvonmises_vec <- function(mu, kappa) {
  n <- length(mu)
  out <- numeric(n)
  todo <- seq_len(n)
  tau <- 1 + sqrt(1 + 4 * kappa^2)
  rho <- (tau - sqrt(2 * tau)) / (2 * kappa)
  r <- (1 + rho^2) / (2 * rho)
  while (length(todo)) {
    u1 <- runif(length(todo)); u2 <- runif(length(todo)); u3 <- runif(length(todo))
    zz <- cos(pi * u1)
    f <- (1 + r[todo] * zz) / (r[todo] + zz)
    cc <- kappa[todo] * (r[todo] - f)
    ok <- (cc * (2 - cc) - u2 > 0) | (log(cc / u2) + 1 - cc >= 0)
    out[todo[ok]] <- sign(u3[ok] - 0.5) * acos(pmin(1, pmax(-1, f[ok])))
    todo <- todo[!ok]
  }
  mod_circular(out + mu)
}

# Posterior predictive check of the interaction model (twin of Python's
# ppc_stats): simulate a travel direction for every observed step from the
# full model (its speed, neighbor distance, alignment, and the zebra's direction
# offset and concentration intercept and slopes) for n_draws posterior draws and compare with the data on the
# mean resultant length of the heading from the group direction, by
# group-alignment bin (hierarchical bootstrap: zebras, then steps) and per
# zebra (bootstrap of its steps).
zebra_ppc_stats <- function(fit, data, n_draws = 400L, n_boot = 1000L,
                            n_bins = 8L, prob = 0.9) {
  d <- posterior::as_draws_df(fit)
  tracks <- unique(as.character(data$Track))
  b_i <- zebra_track_draws(d, tracks, "bias0")
  a_i <- zebra_track_draws(d, tracks, "Intercept")
  aZ_i <- zebra_track_draws(d, tracks, "AlignmentZ")
  aP_i <- zebra_track_draws(d, tracks, "Approach")
  bsp <- zebra_draw(d, "b_kappa_SpeedZ")
  bd <- zebra_draw(d, "b_kappa_DistanceZ")
  j <- match(as.character(data$Track), tracks)
  x <- data$Approach; g <- data$GroupHeading; z <- data$AlignmentZ
  edges <- quantile(data$GroupAlignment, seq(0, 1, length.out = n_bins + 1L),
                    names = FALSE)
  bins <- pmin(pmax(findInterval(data$GroupAlignment, edges[2:n_bins]), 0L),
               n_bins - 1L)
  cells <- unique(data.frame(c = x, k = bins))
  cells <- cells[order(cells$c, cells$k), ]
  cell_of <- lapply(seq_len(nrow(cells)), function(i)
    which(x == cells$c[i] & bins == cells$k[i]))
  ind <- unique(data.frame(t = j, c = x))
  ind <- ind[order(ind$t, ind$c), ]
  ind_of <- lapply(seq_len(nrow(ind)), function(i)
    which(j == ind$t[i] & x == ind$c[i]))
  R <- function(a) sqrt(mean(cos(a))^2 + mean(sin(a))^2)

  draws <- sample.int(nrow(d), min(n_draws, nrow(d)))
  pp_cell <- matrix(NA_real_, length(draws), length(cell_of))
  pp_ind <- matrix(NA_real_, length(draws), length(ind_of))
  for (s in seq_along(draws)) {
    i <- draws[s]
    mu <- g + d$b_beta0_Intercept[i] + x * d$b_beta0_Approach[i] + b_i[i, j]
    kappa <- zebra_kappa(d$b_kappa_Intercept[i] + x * d$b_kappa_Approach[i] +
      z * (d$b_kappa_AlignmentZ[i] + x * d[["b_kappa_Approach:AlignmentZ"]][i]) +
      data$SpeedZ * bsp[i] + data$DistanceZ * bd[i] +
      a_i[i, j] + x * aP_i[i, j] + z * aZ_i[i, j])
    rel <- rvonmises_vec(mu, kappa) - g
    pp_cell[s, ] <- vapply(cell_of, function(ii) R(rel[ii]), numeric(1))
    pp_ind[s, ] <- vapply(ind_of, function(ii) R(rel[ii]), numeric(1))
  }
  rel_obs <- data$RelHeading
  by_track <- split(seq_along(j), j)
  bs_cell <- t(replicate(n_boot, {
    pick <- sample.int(length(tracks), replace = TRUE)
    idx <- unlist(lapply(pick, function(t) {
      ii <- by_track[[as.character(t)]]
      ii[sample.int(length(ii), replace = TRUE)]
    }))
    vapply(seq_len(nrow(cells)), function(i) {
      sel <- idx[x[idx] == cells$c[i] & bins[idx] == cells$k[i]]
      if (length(sel)) R(rel_obs[sel]) else NA_real_
    }, numeric(1))
  }))
  bs_ind <- t(replicate(n_boot, vapply(ind_of, function(ii)
    R(rel_obs[ii[sample.int(length(ii), replace = TRUE)]]), numeric(1))))
  summ <- function(v, prefix) {
    v <- v[is.finite(v)]
    iv <- interval_row(v, prob = prob)
    setNames(as.list(iv), paste0(prefix, c("_mean", "_low", "_high")))
  }
  label <- c("pre-approach", "post-approach")
  pop <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) data.frame(
    condition = label[cells$c[i] + 1L],
    alignment = mean(data$GroupAlignment[cell_of[[i]]]),
    n = length(cell_of[[i]]), observed = R(rel_obs[cell_of[[i]]]),
    summ(bs_cell[, i], "boot"), summ(pp_cell[, i], "ppc"))))
  indiv <- do.call(rbind, lapply(seq_len(nrow(ind)), function(i) data.frame(
    Track = tracks[ind$t[i]], condition = label[ind$c[i] + 1L],
    n = length(ind_of[[i]]), observed = R(rel_obs[ind_of[[i]]]),
    summ(bs_ind[, i], "boot"), summ(pp_ind[, i], "ppc"))))
  list(population = pop, individual = indiv)
}

# Half-width of the window around the neighbor direction for the predictive
# density (twin of Python's DENSITY_HALF_WIDTH).
ZEBRA_DENSITY_HALF_WIDTH <- 15 * pi / 180

# Von Mises density averaged over [-half_width, half_width] (per radian) by
# the midpoint rule: P(|theta| < half_width) / (2 half_width), on the scale
# of the observed share of steps in that window (twin of _window_density).
zebra_window_density <- function(mu, kappa, half_width = ZEBRA_DENSITY_HALF_WIDTH,
                                 n = 11L) {
  x <- (seq_len(n) - 0.5) / n * 2 * half_width - half_width
  acc <- 0
  for (xi in x) acc <- acc + exp(kappa * (cos(xi - mu) - 1))
  acc / n / (2 * pi * besselI(kappa, 0, expon.scaled = TRUE))
}

# The factors of zebra_approach_decomposition, in display order: the
# approach itself (the direct effect) and the three mediators.
ZEBRA_DECOMPOSITION_FACTORS <- c(Direct = NA, Speed = "SpeedZ",
                                 "Neighbor distance" = "DistanceZ",
                                 "Neighbor alignment" = "AlignmentZ")

# Split the approach's total effect on heading concentration into direct and
# indirect effects, and attribute the indirect effect to speed, neighbor
# distance and neighbor alignment (twin of Python's approach_decomposition;
# see its docstring for the full description). Causal Shapley values
# (Heskes et al. 2020) under the ordering approach -> {speed, neighbor
# distance, neighbor alignment} -> heading concentration, with the three
# mediators as one chain component:
# * The mediators move as a block: "pre" reads all three from a random
#   pre-approach step i, "post" from a random post-approach step j, so both
#   keep their observed joint distribution. The approach and the block share
#   the total effect as a two-player Shapley value (Direct and Indirect).
# * Within the block the mediators' correlation is treated as confounding
#   (the paper's conditional rule): when a subset is moved to x_S(j), the
#   others come from a pre-approach step drawn from the n_match nearest in
#   x_S (z-scored). Each mediator's share is its Shapley value within the
#   block, averaged over the approach off and on, so the three add up to
#   Indirect.
# stat = "density" is the predictive density of headings over +/-15 deg of
# the neighbor direction for a new zebra (direction offset and
# concentration intercept and slopes drawn from their population
# distributions); "mrl" is the mean resultant length around it. Returns
# list(R = data.frame of the pre/direct/post levels, contrib = data.frame,
# theta, density = list(pre, direct, post), stat).
zebra_approach_decomposition <- function(fit, data, stat = c("density", "mrl"),
                                         n_draws = 400L, n_pairs = 800L,
                                         n_zebras = 8L, n_match = 10L,
                                         prob = 0.9, n_theta = 181L, seed = 0L) {
  stat <- match.arg(stat)
  set.seed(seed)
  d <- posterior::as_draws_df(fit)
  d <- d[sort(sample.int(nrow(d), min(n_draws, nrow(d)))), ]
  D <- nrow(d)
  draw <- function(name) zebra_draw(d, name)
  sig <- function(name) draw(name)
  rand <- list(
    u0 = sig("sd_Track__kappa_Intercept") * matrix(rnorm(D * n_zebras), D),
    ul = sig("sd_Track__kappa_AlignmentZ") * matrix(rnorm(D * n_zebras), D),
    ua = sig("sd_Track__kappa_Approach") * matrix(rnorm(D * n_zebras), D),
    v = matrix(rvonmises_vec(rep(0, D * n_zebras), rep(draw("kmu_intercept"), n_zebras)), D))
  pre_rows <- which(data$Approach == 0)
  post_rows <- which(data$Approach == 1)
  i <- pre_rows[sample.int(length(pre_rows), n_pairs, replace = TRUE)]
  j <- post_rows[sample.int(length(post_rows), n_pairs, replace = TRUE)]
  med <- names(ZEBRA_DECOMPOSITION_FACTORS)[-1]
  zs <- lapply(ZEBRA_DECOMPOSITION_FACTORS[med], function(c) {
    x <- data[[c]]
    (x - mean(x[pre_rows])) / sd(x[pre_rows])
  })
  # Matched pre-approach step for every proper, non-empty subset of the
  # mediators: one of the n_match nearest (Euclidean, z-scored) to x_S(j).
  match <- list()
  for (r in 1:2) for (S in combn(med, r, simplify = FALSE)) {
    X <- do.call(cbind, zs[S])
    Xp <- X[pre_rows, , drop = FALSE]
    pick <- vapply(seq_len(n_pairs), function(p) {
      dist2 <- colSums((t(Xp) - X[j[p], ])^2)
      nn <- order(dist2)[seq_len(n_match)]
      nn[sample.int(n_match, 1L)]
    }, integer(1))
    match[[paste(sort(S), collapse = "|")]] <- pre_rows[pick]
  }
  zebra_decomposition_from(d, data, i, j, match, rand, stat = stat, prob = prob,
                           n_theta = n_theta)
}

# The deterministic part of zebra_approach_decomposition, given the draws
# d, the pre/post step pairs i and j, the matched pre steps per mediator
# subset (named by the sorted mediator names joined with "|") and the new
# zebras' terms rand = list(u0, ul, ua, v), each draws x zebras. Kept apart
# so the parity test can feed it the Python twin's random numbers.
zebra_decomposition_from <- function(d, data, i, j, match, rand,
                                     stat = "density", prob = 0.9, n_theta = 181L) {
  draw <- function(name) zebra_draw(d, name)
  D <- nrow(d)
  Z <- ncol(rand$u0)
  P <- length(i)
  k0 <- draw("b_kappa_Intercept"); ka <- draw("b_kappa_Approach")
  kl <- draw("b_kappa_AlignmentZ"); kal <- draw("b_kappa_Approach:AlignmentZ")
  ks <- draw("b_kappa_SpeedZ"); kd <- draw("b_kappa_DistanceZ")
  b_mu <- draw("b_beta0_Intercept"); b_mu_a <- draw("b_beta0_Approach")
  factors <- names(ZEBRA_DECOMPOSITION_FACTORS)
  med <- factors[-1]
  key <- function(S) paste(sort(S), collapse = "|")
  # The empty state needs a non-empty list name.
  rkey <- function(S) paste0("s:", key(S))
  # Arrays are draws x zebras x pairs: a[d, z, p].
  dzp <- function(v_d = NULL, m_dz = NULL, x_p = NULL) {
    out <- array(0, c(D, Z, P))
    if (!is.null(v_d)) out <- out + v_d
    if (!is.null(m_dz)) out <- out + as.vector(m_dz)
    if (!is.null(x_p)) out <- out + rep(x_p, each = D * Z)
    out
  }
  state <- function(shifted) {
    a <- as.numeric("Direct" %in% shifted)
    S <- intersect(med, shifted)
    rows <- if (!length(S)) i else if (length(S) == length(med)) j else match[[key(S)]]
    x <- lapply(ZEBRA_DECOMPOSITION_FACTORS[med], function(c) data[[c]][rows])
    names(x) <- ZEBRA_DECOMPOSITION_FACTORS[med]
    for (n in S) x[[ZEBRA_DECOMPOSITION_FACTORS[[n]]]] <- data[[ZEBRA_DECOMPOSITION_FACTORS[[n]]]][j]
    L <- dzp(x_p = x$AlignmentZ)
    eta <- dzp(k0 + ka * a) + dzp(kl + kal * a) * L +
      dzp(ks) * dzp(x_p = x$SpeedZ) + dzp(kd) * dzp(x_p = x$DistanceZ) +
      dzp(m_dz = rand$u0) + dzp(m_dz = rand$ul) * L + dzp(m_dz = rand$ua * a)
    mu <- dzp(b_mu + b_mu_a * a) + dzp(m_dz = rand$v)
    list(kappa = zebra_kappa(eta), mu = mu)
  }
  R_of <- function(shifted) {
    s <- state(shifted)
    v <- if (stat == "density") zebra_window_density(s$mu, s$kappa)
      else A1_safe(s$kappa) * cos(s$mu)
    apply(v, 1, mean)
  }
  subsets <- unlist(lapply(0:length(factors), function(r)
    combn(factors, r, simplify = FALSE)), recursive = FALSE)
  R <- list()
  for (S in subsets) R[[rkey(S)]] <- R_of(S)
  Rk <- function(S) R[[rkey(S)]]
  total <- Rk(factors) - Rk(character(0))
  phis <- list(Direct = 0.5 * ((Rk("Direct") - Rk(character(0))) +
                                 (Rk(factors) - Rk(med))))
  m <- length(med)
  for (f in med) {
    others <- setdiff(med, f)
    phi <- 0
    for (base in list(character(0), "Direct")) for (r in 0:(m - 1)) {
      w <- factorial(r) * factorial(m - r - 1) / factorial(m)
      for (S in if (r) combn(others, r, simplify = FALSE) else list(character(0))) {
        phi <- phi + 0.5 * w * (Rk(c(base, S, f)) - Rk(c(base, S)))
      }
    }
    phis[[f]] <- phi
  }
  phis$Total <- total
  phis$Indirect <- total - phis$Direct
  contrib <- do.call(rbind, lapply(names(phis), function(f) {
    iv <- interval_row(phis[[f]], prob = prob)
    data.frame(factor = f, mean = iv[["mean"]], lo = iv[["low"]], hi = iv[["high"]],
               share = mean(phis[[f]]) / mean(total))
  }))
  theta <- seq(-pi, pi, length.out = n_theta)
  states <- list(pre = character(0), direct = "Direct", post = factors)
  levels <- do.call(rbind, lapply(names(states), function(k) {
    iv <- interval_row(Rk(states[[k]]), prob = prob)
    data.frame(state = k, mean = iv[["mean"]], lo = iv[["low"]], hi = iv[["high"]])
  }))
  density <- lapply(states, function(S) {
    s <- state(S)
    norm <- 2 * pi * besselI(s$kappa, 0, expon.scaled = TRUE)
    vapply(theta, function(th) mean(exp(s$kappa * (cos(th - s$mu) - 1)) / norm),
           numeric(1))
  })
  list(R = levels, contrib = contrib, theta = theta, density = density, stat = stat)
}
