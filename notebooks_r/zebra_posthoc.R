# Zebra escape: models and post-fit analysis.
#
# Sourced by notebooks_r/zebra_escape.ipynb (no standalone output). R twin
# of the model section of notebooks/zebra_posthoc.py: the three brms
# models (approach; approach + group; approach x group), their priors, the
# PSIS-LOO comparison and the draw-level summaries the figures use.
#
# The models are the Python twin's Bambi models written with the
# unwrap_von_mises custom family. The per-zebra direction offsets are von
# Mises with a shared LogNormal(log 30, 0.5) concentration (nonlinear
# coefficient vectors with explicit target priors, as in the other R
# twins); the group direction enters the mean direction as an offset
# (coefficient fixed at 1) inside the nonlinear formula.

ZEBRA_MODELS <- list(
  "Approach" = list(code = "M0", group = FALSE, slope = TRUE,
    kappa = "0 + Intercept + Approach + (1 | Track)",
    question = "Do zebras head somewhere else after the approach?"),
  "Approach + group" = list(code = "M1", group = TRUE, slope = FALSE,
    kappa = "0 + Intercept + Approach + AlignmentZ + (1 | Track)",
    question = "Do steps follow the group direction, more closely when the group is aligned?"),
  "Approach × group" = list(code = "M2", group = TRUE, slope = FALSE,
    kappa = "0 + Intercept + Approach * AlignmentZ + (1 | Track)",
    question = "Does the effect of alignment change after the approach?")
)

zebra_mu_formula <- function(name) {
  spec <- ZEBRA_MODELS[[name]]
  paste("mu ~", paste(c(if (spec$group) "GroupHeading", "beta0", "bias0",
                        if (spec$slope) "Approach * bias1"), collapse = " + "))
}

zebra_formula <- function(name) {
  spec <- ZEBRA_MODELS[[name]]
  parts <- list(Heading ~ mu, nlf(as.formula(zebra_mu_formula(name))),
                beta0 ~ 1 + Approach, bias0 ~ 0 + Track)
  if (spec$slope) parts <- c(parts, list(bias1 ~ 0 + Track))
  parts <- c(parts, list(as.formula(paste("kappa ~", spec$kappa))))
  do.call(bf, c(parts, list(family = unwrap_von_mises)))
}

zebra_stanvars <- function(name) {
  spec <- ZEBRA_MODELS[[name]]
  params <- paste0("  real<lower=0> kmu_intercept;\n",
                   if (spec$slope) "  real<lower=0> kmu_slope;\n" else "")
  stan_unwrap_fun + modulo_circular_fun + stan_unwrap_vector_lpdf +
    stanvar(scode = params, block = "parameters")
}

# Priors of the Python twin (zebra_posthoc.model_priors). Direction
# coefficients are unconstrained reals with von Mises target priors (the
# 1e-6 intercept term is effectively flat over any 2*pi window); kappa
# coefficients are on the pre-softplus scale.
zebra_priors <- function(name) {
  spec <- ZEBRA_MODELS[[name]]
  p <- vm_target_prior("b_beta0[1]", "0", "1e-6") +
    vm_target_prior("b_beta0[2]", "0", "2") +
    vm_vector_target_prior("b_bias0", "0", "kmu_intercept") +
    lognormal_target_prior("kmu_intercept", "log(30)", "0.5")
  if (spec$slope) {
    p <- p + vm_vector_target_prior("b_bias1", "0", "kmu_slope") +
      lognormal_target_prior("kmu_slope", "log(30)", "0.5")
  }
  p <- p +
    prior("normal(log(exp(2) - 1), 1)", class = "b", dpar = "kappa",
          coef = "Intercept") +
    prior("normal(0, 2)", class = "b", dpar = "kappa", coef = "Approach") +
    prior("normal(0, 2)", class = "sd", dpar = "kappa")
  if (grepl("AlignmentZ", spec$kappa, fixed = TRUE))
    p <- p + prior("normal(0, 1)", class = "b", dpar = "kappa",
                   coef = "AlignmentZ")
  if (grepl("Approach * AlignmentZ", spec$kappa, fixed = TRUE))
    p <- p + prior("normal(0, 1)", class = "b", dpar = "kappa",
                   coef = "Approach:AlignmentZ")
  p
}

# All chains start in one 2*pi class of the direction coefficients (the
# posterior repeats every 2*pi), near the origin; this changes only the
# sampler's path, never the posterior.
zebra_init <- function(name, n_track, anchor_seed) {
  spec <- ZEBRA_MODELS[[name]]
  set.seed(anchor_seed)
  j <- function(n) runif(n, -0.25, 0.25)
  init <- list(b_beta0 = j(2), b_bias0 = j(n_track), kmu_intercept = 30)
  if (spec$slope) {
    init$b_bias1 <- j(n_track)
    init$kmu_slope <- 30
  }
  init
}

zebra_check_stancode <- function(name, data) {
  code <- make_stancode(zebra_formula(name), data = data,
    prior = zebra_priors(name), stanvars = zebra_stanvars(name))
  stopifnot(grepl("vector[K_beta0] b_beta0;", code, fixed = TRUE),
            grepl("vector[K_bias0] b_bias0;", code, fixed = TRUE),
            !grepl("uniform_lpdf", code, fixed = TRUE),
            grepl("unwrap_von_mises_vect_lpdf(b_bias0", code, fixed = TRUE))
  invisible(code)
}

zebra_fit_models <- function(data, models = names(ZEBRA_MODELS), seed,
                             chains, iter, warmup, adapt_delta,
                             backend = getOption("brms.backend", "cmdstanr")) {
  n_track <- nlevels(data$Track)
  fits <- list()
  for (name in models) {
    zebra_check_stancode(name, data)
    # Bump the version suffix whenever a formula, prior or sampling
    # setting changes (the cache keys on name, seed, iter, warmup and a
    # hash of the input data).
    cache_name <- paste0("zebra_group_", ZEBRA_MODELS[[name]]$code, "_v1")
    fits[[name]] <- unwrap_brms_fit(cache_name, seed, iter, warmup, data = data, function() {
      brm(zebra_formula(name), data = data,
        prior = zebra_priors(name), stanvars = zebra_stanvars(name),
        backend = backend, chains = chains, iter = iter, warmup = warmup,
        cores = chains, seed = seed, refresh = 0,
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

# Pointwise log-likelihood from the response parameters (as in the locust
# twin), in blocks to limit memory; mu includes the group-direction offset.
zebra_loo <- function(fit, data, response = "Heading") {
  draw_index <- posterior::as_draws_df(fit)
  log_lik <- matrix(0, nrow = nrow(draw_index), ncol = nrow(data))
  for (start in seq.int(1L, nrow(data), by = 512L)) {
    ii <- seq.int(start, min(start + 511L, nrow(data)))
    block <- data[ii, , drop = FALSE]
    mu_ll <- mod_circular(posterior_linpred(fit, newdata = block,
                                            dpar = "mu", transform = FALSE))
    k_ll <- posterior_linpred(fit, newdata = block, dpar = "kappa",
                              transform = TRUE)
    log_lik[, ii] <- vm_logpdf(matrix(block[[response]], nrow = nrow(mu_ll),
      ncol = nrow(block), byrow = TRUE), mu_ll, k_ll)
  }
  likelihood <- exp(sweep(log_lik, 2, apply(log_lik, 2, max), "-"))
  r_eff <- loo::relative_eff(likelihood, chain_id = draw_index[[".chain"]])
  loo::loo(log_lik, r_eff = r_eff)
}

# PSIS-LOO table ranked best first. se_delta is the usual pointwise SE of
# the difference; se_delta_track sums the pointwise differences within each
# zebra first and takes the SE across zebras (allows for dependence
# between steps of the same animal).
zebra_loo_comparison <- function(loos, data) {
  elpd <- vapply(loos, function(l) l$estimates["elpd_loo", "Estimate"], numeric(1))
  best <- names(which.max(elpd))
  best_pw <- loos[[best]]$pointwise[, "elpd_loo"]
  out <- do.call(rbind, lapply(names(loos), function(name) {
    l <- loos[[name]]
    d <- l$pointwise[, "elpd_loo"] - best_pw
    per_track <- tapply(d, data$Track, sum)
    data.frame(model = name,
      group = ZEBRA_MODELS[[name]]$group,
      elpd = elpd[[name]], se = l$estimates["elpd_loo", "SE"],
      p_loo = l$estimates["p_loo", "Estimate"],
      delta_elpd = sum(d), se_delta = sqrt(length(d) * var(d)),
      se_delta_track = sqrt(length(per_track) * var(per_track)),
      pareto_k_max = max(l$diagnostics$pareto_k),
      n_k_over_0.7 = sum(l$diagnostics$pareto_k > 0.7),
      check.names = FALSE, row.names = NULL)
  }))
  out[order(out$delta_elpd, decreasing = TRUE), , drop = FALSE]
}

zebra_draw <- function(fit, name) {
  d <- posterior::as_draws_df(fit)
  if (name %in% names(d)) as.numeric(d[[name]]) else 0
}

# Population mean resultant length A(kappa) of the heading relative to the
# group, from the kappa coefficients at standardized alignment z.
zebra_kappa_eta <- function(fit, approach, z) {
  zebra_draw(fit, "b_kappa_Intercept") +
    approach * zebra_draw(fit, "b_kappa_Approach") +
    z * (zebra_draw(fit, "b_kappa_AlignmentZ") +
         approach * zebra_draw(fit, "b_kappa_Approach:AlignmentZ"))
}

zebra_resultant_length_table <- function(fit, data, alignments = c(0.6, 0.8),
                                         prob = 0.9) {
  m <- mean(data$GroupAlignment)
  s <- sd(data$GroupAlignment)
  do.call(rbind, lapply(c("pre-approach", "post-approach"), function(label) {
    do.call(rbind, lapply(alignments, function(a) {
      R <- A1_safe(softplus(zebra_kappa_eta(fit, label == "post-approach",
                                            (a - m) / s)))
      iv <- interval_row(R, prob = prob)
      data.frame(approach = label, group_alignment = a,
                 mean_resultant_length = iv[["mean"]],
                 hdi_low = iv[["low"]], hdi_high = iv[["high"]])
    }))
  }))
}

zebra_alignment_response <- function(fit, data, grid_size = 60L, prob = 0.9) {
  a <- data$GroupAlignment
  grid <- seq(quantile(a, 0.02, names = FALSE), quantile(a, 0.98, names = FALSE),
              length.out = grid_size)
  z <- (grid - mean(a)) / sd(a)
  do.call(rbind, lapply(c("pre-approach", "post-approach"), function(label) {
    do.call(rbind, lapply(seq_along(grid), function(g) {
      R <- A1_safe(softplus(zebra_kappa_eta(fit, label == "post-approach", z[g])))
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
# Python's group_summary_stats).
# Directions are compass bearings, as on the map. A step's predicted mean
# direction is the group direction over that step plus the fitted shift and
# the zebra's own offset. A zebra's direction in a period is the circular
# mean over its steps, which is exactly the circular mean of the group
# direction over those steps plus the shift and offset. The group direction
# is the circular mean over zebras (equal weights). Both are computed per
# draw. Rings are kernel densities of those draws; observed counterparts
# are circular means of Heading.
# Alignment: A(kappa) against group alignment, the population curve with
# HDI band and one posterior-mean curve per zebra (adding its kappa offset)
# over the alignment range it experienced.
zebra_group_summary <- function(fit, data, prob = 0.9, grid_size = 40L) {
  d <- posterior::as_draws_df(fit)
  tracks <- levels(data$Track)
  b0 <- d[["b_beta0_Intercept"]]; b1 <- d[["b_beta0_Approach"]]
  a0 <- d[["b_kappa_Intercept"]]; a1 <- d[["b_kappa_Approach"]]
  ba <- d[["b_kappa_AlignmentZ"]]; bpa <- d[["b_kappa_Approach:AlignmentZ"]]
  b_i <- sapply(tracks, function(t)
    d[[paste0("b_bias0_Track", gsub("-", "M", t, fixed = TRUE))]])
  a_i <- sapply(tracks, function(t)
    d[[sprintf("r_Track__kappa[%s,Intercept]", t)]])
  a_mean <- mean(data$GroupAlignment); a_sd <- sd(data$GroupAlignment)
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

    grid <- seq(quantile(data$GroupAlignment, 0.02, names = FALSE),
                quantile(data$GroupAlignment, 0.98, names = FALSE),
                length.out = grid_size)
    z <- (grid - a_mean) / a_sd
    R <- A1_safe(softplus(outer(a0 + x * a1, rep(1, grid_size)) +
                          outer(ba + x * bpa, z)))
    iv <- t(apply(R, 2, interval_row, prob = prob))
    band[[k]] <- data.frame(condition = k, alignment = grid, mean = iv[, "mean"],
                            low = iv[, "low"], high = iv[, "high"])
    curves[[k]] <- do.call(rbind, lapply(seq_along(tracks), function(j) {
      al <- data$GroupAlignment[data$Track == tracks[j] & data$Approach == x]
      if (length(al) < 5L) return(NULL)
      gj <- seq(quantile(al, 0.05, names = FALSE), quantile(al, 0.95, names = FALSE),
                length.out = grid_size)
      zj <- (gj - a_mean) / a_sd
      Rj <- A1_safe(softplus(outer(a0 + x * a1 + a_i[, j], rep(1, grid_size)) +
                             outer(ba + x * bpa, zj)))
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
# full model for n_draws posterior draws and compare with the data on the
# mean resultant length of the heading from the group direction, by
# group-alignment bin (hierarchical bootstrap: zebras, then steps) and per
# zebra (bootstrap of its steps).
zebra_ppc_stats <- function(fit, data, n_draws = 400L, n_boot = 1000L,
                            n_bins = 8L, prob = 0.9) {
  d <- posterior::as_draws_df(fit)
  tracks <- levels(data$Track)
  b_i <- sapply(tracks, function(t)
    d[[paste0("b_bias0_Track", gsub("-", "M", t, fixed = TRUE))]])
  a_i <- sapply(tracks, function(t)
    d[[sprintf("r_Track__kappa[%s,Intercept]", t)]])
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
    kappa <- softplus(d$b_kappa_Intercept[i] + x * d$b_kappa_Approach[i] +
      z * (d$b_kappa_AlignmentZ[i] + x * d[["b_kappa_Approach:AlignmentZ"]][i]) +
      a_i[i, j])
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
