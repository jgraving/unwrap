# Zebra escape: calculations on the fitted models.
#
# Sourced by notebooks_r/zebra_group_escape/zebra_group_escape.ipynb after
# models.R. R version of notebooks/zebra_group_escape/posthoc.py: the
# convergence gate, the leave-one-individual-out comparison with its paired
# steps, and the draw-level summaries that the figures use.

# The convergence gate of every fit: divergences, the estimates with
# R-hat > 1.01, or bulk or tail ESS < 400 (circular for the directions), and the
# worst R-hat, bulk ESS and tail ESS.
zebra_gate_table <- function(fits) {
  do.call(rbind, lapply(names(fits), function(name) {
    s <- diagnose_fit(fits[[name]], zebra_angular_parameters(fits[[name]]))
    data.frame(model = ZEBRA_MODELS[[name]]$label, divergences = zebra_divergences(fits[[name]]),
               flagged_parameters = sum(s$rhat > 1.01 | s$ess_bulk < 400 | s$ess_tail < 400),
               max_rhat = max(s$rhat), min_ess_bulk = min(s$ess_bulk),
               min_ess_tail = min(s$ess_tail))
  }))
}

# The population parameters of the full model in words, each with its mean, 90%
# HDI and name in the model code. The mean directions are in radians, and the
# concentration is on the log scale.
zebra_population_table <- function(fit, prob = 0.9) {
  terms <- ZEBRA_TERM_LABELS[c("SpeedZ", "NeighborSpeedZ", "DistanceZ", "AlignmentZ")]
  described <- c(
    b_beta0_Intercept = "Mean direction relative to the neighbors, before the approach",
    b_beta0_Approach = "Mean direction: change with the approach",
    kmu_intercept = "Concentration of the zebras' shifts in mean direction",
    b_kappa_Intercept = "Concentration before the approach, average predictors",
    b_kappa_Approach = "Concentration: change with the approach",
    setNames(paste0("Concentration: ", terms, ", before the approach"),
             paste0("b_kappa_", names(terms))),
    setNames(paste0("Concentration: change in the slope of ", terms, " with the approach"),
             paste0("b_kappa_Approach:", names(terms))),
    sd_Track__kappa_Intercept = "Differences between zebras: concentration (SD)",
    sd_Track__kappa_Approach = "Differences between zebras: change with the approach (SD)",
    setNames(paste0("Differences between zebras: slope of ", terms, " (SD)"),
             paste0("sd_Track__kappa_", names(terms))))
  d <- posterior::as_draws_df(fit)
  rows <- t(sapply(names(described), function(name)
    interval_row(d[[name]], name %in% c("b_beta0_Intercept", "b_beta0_Approach"), prob)))
  data.frame(parameter = unname(described), rows[, c("mean", "low", "high")],
             "name in the code" = names(described), check.names = FALSE, row.names = NULL)
}

# The highest Pareto k of each model and the zebras above `threshold`, and
# the sorted zebras above it in any model (for zebra_group_loo_steps exclude
# =).
zebra_pareto_k_table <- function(loo_table, threshold = 0.7) {
  k <- attr(loo_table, "pareto_k")
  table <- do.call(rbind, lapply(names(ZEBRA_MODELS), function(m) data.frame(
    model = ZEBRA_MODELS[[m]]$label, max_k = max(k[[m]]),
    zebras_k_over_0.7 = paste(names(k[[m]])[k[[m]] > threshold], collapse = ", "))))
  high_k <- sort(unique(unlist(lapply(k, function(v) names(v)[v > threshold]))))
  list(table = table, high_k = high_k)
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
zebra_group_draws <- function(d, tracks, coef) {
  sapply(tracks, function(t) {
    nm <- if (coef == "bias0") paste0("b_bias0_Track", gsub("-", "M", t, fixed = TRUE))
      else sprintf("r_Track__kappa[%s,%s]", t, coef)
    zebra_draw(d, nm)
  })
}

# Population parts of each step's predictors for every draw (S x n): the
# group offset, shift and approach in mu; intercept, approach and every
# concentration predictor with its approach interaction in eta. No zebra
# terms (twin of Python's fixed_parts, used to integrate a held-out zebra's
# terms out).
zebra_fixed_parts <- function(d, data) {
  x <- data$Approach
  col <- function(name) zebra_draw(d, name)
  mu <- outer(col("b_beta0_Intercept"), rep(1, nrow(data))) +
    outer(col("b_beta0_Approach"), x) +
    matrix(data$GroupHeading, nrow(d), nrow(data), byrow = TRUE)
  eta <- outer(col("b_kappa_Intercept"), rep(1, nrow(data))) +
    outer(col("b_kappa_Approach"), x)
  for (t in ZEBRA_KAPPA_TERMS) {
    if (!paste0("b_kappa_", t) %in% names(d)) next
    eta <- eta + outer(col(paste0("b_kappa_", t)), data[[t]]) +
      outer(col(paste0("b_kappa_Approach:", t)), x * data[[t]])
  }
  list(mu = mu, eta = eta)
}

# PSIS leave-one-zebra-out table, ranked best first (as
# group_loo_comparison in notebooks/zebra_group_escape/model_comparison.py).
# Each zebra's whole track is scored with its direction offset (von Mises,
# kmu_intercept) and concentration intercept and slopes (Normal,
# sd_Track__kappa_*) integrated over their population distributions: the
# direction offset in closed form, the concentration terms jointly around
# each draw's and zebra's mode, on every slope_thin-th draw: adaptive
# Gauss-Hermite with n_slope_nodes per dimension for up to three effects,
# and with more, defensive randomized quasi-Monte Carlo (n_qmc points from a
# Student-t around the mode, plus the population distribution), where a
# tensor grid would grow too fast (loo_group_marginal in R/loo.R). chunk
# sets how many draws are integrated at a time and cores how many chunks run
# at once. se_delta is the SE of the paired differences across zebras;
# pareto_k above 0.7 flags zebras whose PSIS estimate is unreliable. The
# per-zebra ELPDs and Pareto k are kept as attributes elpd_i and pareto_k
# (for zebra_group_loo_steps). verbose = TRUE reports each model's draws and
# run time as it finishes.
zebra_group_loo_comparison <- function(fits, data, n_nodes = 40L, n_slope_nodes = 7L,
                                  slope_thin = 4L, n_qmc = 1024L, chunk = 16L,
                                  cores = 1L, verbose = FALSE) {
  results <- list()
  for (name in names(fits)) {
    d <- posterior::as_draws_df(fits[[name]])
    slope_cols <- c("Approach", ZEBRA_KAPPA_TERMS)
    slope_cols <- slope_cols[paste0("sd_Track__kappa_", slope_cols) %in% names(d)]
    # Every slope_thin-th draw of each chain (equal lengths per chain, for
    # loo's relative efficiency).
    if (length(slope_cols)) d <- d[(d$.iteration - 1L) %% slope_thin == 0L, ]
    parts <- zebra_fixed_parts(d, data)
    slopes <- lapply(slope_cols, function(v)
      list(sigma = d[[paste0("sd_Track__kappa_", v)]], x = data[[v]]))
    t0 <- Sys.time()
    results[[name]] <- quiet_group_loo(loo_group_marginal(
      data$Heading, as.character(data$Track), parts$mu, eta = parts$eta,
      chain_id = d$.chain, direction_kappa = d$kmu_intercept,
      concentration_sigma = d$sd_Track__kappa_Intercept,
      concentration_slopes = if (length(slopes)) slopes else NULL,
      kappa_link = exp, chunk = chunk, cores = cores,
      n_nodes = if (length(slopes)) n_slope_nodes else n_nodes,
      rule = if (length(slopes) + 1L > 3L) "qmc" else NULL, n_qmc = n_qmc))
    if (verbose) message(sprintf("%s: %d draws, %d concentration effects, %.0f s", name, nrow(d),
                    length(slopes) + 1L, as.numeric(Sys.time() - t0, units = "secs")))
    rm(parts)
  }
  table <- compare_group_loo(results)
  names(table)[names(table) == "n_k_over_threshold"] <- "n_k_over_0.7"
  table$zebras_k_over_0.7 <- vapply(table$model, function(m) {
    r <- results[[m]]
    paste(r$groups[r$pareto_k > 0.7], collapse = ", ")
  }, character(1))
  table$label <- vapply(table$model, function(m) ZEBRA_MODELS[[m]]$label, character(1))
  table$question <- vapply(table$model, function(m) ZEBRA_MODELS[[m]]$question, character(1))
  # Column shared with the step-level table, so the plot takes either.
  table$se_delta_track <- table$se_delta
  rownames(table) <- NULL
  attr(table, "elpd_i") <- lapply(results, function(r) setNames(r$elpd_i, r$groups))
  attr(table, "pareto_k") <- lapply(results, function(r) setNames(r$pareto_k, r$groups))
  table
}

# zebra_group_loo_comparison through the development fit cache: with
# UNWRAP_R_FIT_CACHE=1 the comparison table (with its per-zebra ELPDs and
# Pareto k) is saved next to the fits as <name>.rds (zebra_masked5m_k3_log_lin_spread_loio_v1 for
# the 3-nearest-neighbor table) and reused while the
# key matches: a hash of the input data, of every fit's posterior draws
# and of the integration settings. The integrals take hours for the larger
# models, so a figure or text change need not redo them. With the cache
# off it simply calls zebra_group_loo_comparison.
zebra_group_loo_comparison_cached <- function(fits, data,
                                         name = paste0("zebra_masked5m_",
                                           if (is.null(ZEBRA_NEIGHBOR_K)) "" else paste0("k", ZEBRA_NEIGHBOR_K, "_"),
                                           "log_lin_spread_loio_v1"), ...) {
  path <- unwrap_fit_cache_path(name)
  if (is.null(path)) return(zebra_group_loo_comparison(fits, data, ...))
  args <- list(...)
  args$cores <- NULL  # the number of workers does not change the result
  key <- digest::digest(list(
    data = unwrap_data_hash(data),
    fits = lapply(fits, function(f) digest::digest(posterior::as_draws_matrix(f))),
    settings = args[order(names(args))]), algo = "sha256")
  if (file.exists(path)) {
    entry <- tryCatch(readRDS(path), error = function(e) NULL)
    if (identical(attr(entry, "unwrap_loio_key"), key)) {
      message("Unwrap fit cache: reusing '", name, "' (key ", substr(key, 1, 12), ").")
      attr(entry, "unwrap_loio_key") <- NULL
      return(entry)
    }
    message("Unwrap fit cache: '", name, "' is stale (fits, data or settings changed); recomputing.")
  }
  table <- zebra_group_loo_comparison(fits, data, ...)
  attr(table, "unwrap_loio_key") <- key
  unwrap_write_fit_cache(path, table)
  attr(table, "unwrap_loio_key") <- NULL
  table
}

# Paired leave-one-zebra-out gains up the ladder (as group_loo_steps
# in notebooks/zebra_group_escape/model_comparison.py): for each model
# against the one before it, the ELPD gain summed over zebras, its SE from
# the paired per-zebra differences (sqrt(n) * sd) and how many zebras the
# larger model predicts better. exclude drops zebras from the sums (a
# sensitivity check for zebras with a high Pareto k; nothing is refitted).
zebra_group_loo_steps <- function(table, models = names(ZEBRA_MODELS), exclude = character(0)) {
  e <- attr(table, "elpd_i")
  do.call(rbind, lapply(seq_len(length(models) - 1L), function(i) {
    small <- models[i]; large <- models[i + 1L]
    dd <- e[[large]] - e[[small]][names(e[[large]])]
    dd <- dd[!names(dd) %in% exclude]
    data.frame(step = paste(ZEBRA_MODELS[[small]]$label, "->", ZEBRA_MODELS[[large]]$label),
               delta_elpd = sum(dd), se = sqrt(length(dd)) * sd(dd),
               zebras_better = sum(dd > 0), zebras = length(dd))
  }))
}

# The model's AlignmentZ at raw group alignments: AlignmentZ standardizes
# the angular spread, zebra_alignment_predictor(GroupAlignment) (data.R); the
# standardization is read back from the two columns, so a subset of the
# fitted table keeps the fit's scale.
zebra_alignment_to_z <- function(data, alignment) {
  v <- zebra_alignment_predictor(data$GroupAlignment)
  z <- data$AlignmentZ
  s <- sd(v) / sd(z)
  m <- mean(v) - s * mean(z)
  (zebra_alignment_predictor(alignment) - m) / s
}

# Concentration contribution of the predictors not in exclude at each row
# (twin of Python's other_terms_eta): for every predictor in the fit, its
# population slope plus its approach interaction at the row's Approach,
# times the row's value; with track, also that zebra's own slope on it.
# Returns S x n draws, or a length-n vector at the posterior-mean
# coefficients with mean = TRUE.
zebra_adjust_eta <- function(d, data, exclude = "AlignmentZ", track = NULL, mean = FALSE) {
  x <- data$Approach
  coef <- function(name) { v <- zebra_draw(d, name); if (mean) base::mean(v) else v }
  out <- if (mean) rep(0, nrow(data)) else matrix(0, nrow(d), nrow(data))
  for (t in setdiff(ZEBRA_KAPPA_TERMS, exclude)) {
    if (!paste0("b_kappa_", t) %in% names(d)) next
    col <- data[[t]]
    sl <- coef(paste0("b_kappa_", t))
    sx <- coef(paste0("b_kappa_Approach:", t))
    if (!is.null(track)) sl <- sl + coef(sprintf("r_Track__kappa[%s,%s]", track, t))
    out <- out + if (mean) sl * col + sx * x * col else outer(sl, col) + outer(sx, x * col)
  }
  out
}

# Adjustment terms (list of length-S vectors) at n steps spread evenly over
# the observed steps (of the period approach, or of all of data): the steps
# at evenly spaced quantiles of their posterior-mean adjustment term.
# Curves average the predicted mean resultant length over them, so they are
# standardized over the values of the other concentration predictors (own
# speed, neighbor speed, neighbor distance, with their approach
# interactions) actually seen together (as speed_terms in
# notebooks/zebra_group_escape/step_terms.py).
zebra_adjust_terms <- function(d, data, approach = NULL, n = 25L,
                               exclude = "AlignmentZ", track = NULL) {
  sub <- if (is.null(approach)) data else data[data$Approach == approach, ]
  if (!nrow(sub)) return(list(rep(0, nrow(d))))
  c <- zebra_adjust_eta(d, sub, exclude, track, mean = TRUE)
  o <- order(c)
  rows <- o[pmin(floor(((seq_len(n) - 0.5) / n) * length(c)) + 1L, length(c))]
  full <- zebra_adjust_eta(d, sub[rows, ], exclude, track)
  lapply(seq_len(ncol(full)), function(k) full[, k])
}

zebra_kappa <- function(eta) exp(pmin(eta, 50))

# S x n concentration predictor of every step for the draws `rows` (as
# step_kappa_eta in notebooks/zebra_group_escape/step_terms.py): intercept,
# approach, every predictor with its approach interaction and, with track,
# the zebra's intercept and slopes.
zebra_step_kappa_eta <- function(d, data, rows = seq_len(nrow(d)), track = TRUE) {
  dd <- d[rows, ]
  x <- data$Approach
  eta <- outer(zebra_draw(dd, "b_kappa_Intercept"), rep(1, nrow(data))) +
    outer(zebra_draw(dd, "b_kappa_Approach"), x) + zebra_adjust_eta(dd, data, exclude = NULL)
  if (track) {
    tracks <- unique(as.character(data$Track))
    j <- match(as.character(data$Track), tracks)
    covs <- list(Intercept = rep(1, nrow(data)), Approach = x)
    for (t in ZEBRA_KAPPA_TERMS) covs[[t]] <- data[[t]]
    for (cf in names(covs)) {
      if (!sprintf("r_Track__kappa[%s,%s]", tracks[1], cf) %in% names(dd)) next
      a <- zebra_group_draws(dd, tracks, cf)
      eta <- eta + a[, j, drop = FALSE] * matrix(covs[[cf]], nrow(dd), nrow(data), byrow = TRUE)
    }
  }
  eta
}

# Posterior predictive density at the neighbor direction (per radian) against
# speed, neighbor distance and neighbor alignment, before and after the
# approach: a typical zebra (zebra terms at zero), averaged over up to n_steps
# observed steps of the period, so the other predictors keep their observed
# values. Speed sets the speed of the zebra and of its neighbors together. Each
# curve covers the central 96% of the values in its period. Speeds below
# min_speed (standing) are left out.
zebra_density_response <- function(fit, data, n_draws = 400L, n_steps = 300L,
                                   grid_size = 30L, min_speed = 0.03, prob = 0.9, seed = 1L) {
  set.seed(seed)
  d <- posterior::as_draws_df(fit)
  d <- d[sort(sample.int(nrow(d), min(n_draws, nrow(d)))), ]
  # A predictor at values on the scale of `raw`, standardized as the column z.
  standardize <- function(v, raw, z) {
    s <- sd(raw) / sd(z)
    (v - (mean(raw) - s * mean(z))) / s
  }
  move <- list(
    speed = function(step, v) {
      step$SpeedZ <- standardize(log(v), log(data$Speed), data$SpeedZ)
      step$NeighborSpeedZ <- standardize(log(v), log(data$NeighborSpeed), data$NeighborSpeedZ)
      step
    },
    distance = function(step, v) {
      step$DistanceZ <- standardize(log(v), log(data$GroupDistance), data$DistanceZ)
      step
    },
    alignment = function(step, v) {
      step$AlignmentZ <- zebra_alignment_to_z(data, v)
      step
    })
  column <- c(speed = "Speed", distance = "GroupDistance", alignment = "GroupAlignment")
  do.call(rbind, lapply(names(move), function(predictor) {
    do.call(rbind, lapply(0:1, function(x) {
      steps <- data[data$Approach == x, ]
      range <- quantile(steps[[column[[predictor]]]], c(0.02, 0.98), names = FALSE)
      if (predictor == "speed") range[1] <- max(range[1], min_speed)
      grid <- if (predictor == "alignment") seq(range[1], range[2], length.out = grid_size) else
        exp(seq(log(range[1]), log(range[2]), length.out = grid_size))
      steps <- steps[sort(sample.int(nrow(steps), min(n_steps, nrow(steps)))), ]
      mu <- zebra_draw(d, "b_beta0_Intercept") + x * zebra_draw(d, "b_beta0_Approach")
      do.call(rbind, lapply(grid, function(v) {
        kappa <- zebra_kappa(zebra_step_kappa_eta(d, move[[predictor]](steps, v), track = FALSE))
        density <- rowMeans(zebra_window_density(matrix(mu, nrow(kappa), ncol(kappa)), kappa))
        iv <- interval_row(density, prob = prob)
        data.frame(predictor = predictor, condition = c("pre", "post")[x + 1], value = v,
                   mean = iv[["mean"]], low = iv[["low"]], high = iv[["high"]])
      }))
    }))
  }))
}

# Predictive density at the mean direction against neighbor alignment for one
# flight, before and after the approach (R version of Python's
# group_summary_stats): the curve of a typical zebra (zebra terms at zero) with its HDI band, averaged over the
# period's speeds and neighbor distances, over the period's alignments; and one
# posterior-mean curve per zebra (adding its concentration intercept and
# slopes, averaged over its own steps) over the alignments it experienced. data
# must keep the full table's GroupAlignment and AlignmentZ columns.
zebra_flight_alignment <- function(fit, data, prob = 0.9, grid_size = 40L) {
  d <- posterior::as_draws_df(fit)
  tracks <- unique(as.character(data$Track))
  a0 <- d[["b_kappa_Intercept"]]; a1 <- d[["b_kappa_Approach"]]
  ba <- d[["b_kappa_AlignmentZ"]]; bpa <- d[["b_kappa_Approach:AlignmentZ"]]
  a_i <- zebra_group_draws(d, tracks, "Intercept")
  aZ_i <- zebra_group_draws(d, tracks, "AlignmentZ")
  aP_i <- zebra_group_draws(d, tracks, "Approach")
  mean_density <- function(eta, adj)
    Reduce(`+`, lapply(adj, function(v) zebra_peak_density(zebra_kappa(eta + v)))) / length(adj)
  curves <- list(); band <- list()
  for (k in c("pre", "post")) {
    x <- as.integer(k == "post")
    al_k <- data$GroupAlignment[data$Approach == x]
    grid <- seq(quantile(al_k, 0.02, names = FALSE), quantile(al_k, 0.98, names = FALSE),
                length.out = grid_size)
    z <- zebra_alignment_to_z(data, grid)
    adj <- zebra_adjust_terms(d, data, x)
    y <- mean_density(outer(a0 + x * a1, rep(1, grid_size)) + outer(ba + x * bpa, z), adj)
    iv <- t(apply(y, 2, interval_row, prob = prob))
    band[[k]] <- data.frame(condition = k, alignment = grid, mean = iv[, "mean"],
                            low = iv[, "low"], high = iv[, "high"])
    curves[[k]] <- do.call(rbind, lapply(seq_along(tracks), function(j) {
      sel <- data$Track == tracks[j] & data$Approach == x
      al <- data$GroupAlignment[sel]
      if (length(al) < 5L) return(NULL)
      gj <- seq(quantile(al, 0.05, names = FALSE), quantile(al, 0.95, names = FALSE),
                length.out = grid_size)
      zj <- zebra_alignment_to_z(data, gj)
      yj <- mean_density(outer(a0 + x * a1 + a_i[, j] + x * aP_i[, j], rep(1, grid_size)) +
                   outer(ba + x * bpa + aZ_i[, j], zj),
                   zebra_adjust_terms(d, data[sel, ], NULL, n = 10L, track = tracks[j]))
      data.frame(condition = k, Track = tracks[j], alignment = gj,
                 density = colMeans(yj))
    }))
  }
  list(band = do.call(rbind, band), curves = do.call(rbind, curves))
}

# zebra_flight_alignment for every flight, as one table of bands and one of
# curves with the flight's label.
zebra_alignment_by_flight <- function(fit, data) {
  flights <- split(data, as.character(data$Observation))
  parts <- lapply(names(flights), function(o) {
    d <- flights[[o]]
    label <- sprintf("Flight %s\n(%d zebras)", sub("observation", "", o),
                     length(unique(as.character(d$Track))))
    lapply(zebra_flight_alignment(fit, d), function(x) cbind(x, flight = label))
  })
  list(band = do.call(rbind, lapply(parts, `[[`, "band")),
       curves = do.call(rbind, lapply(parts, `[[`, "curves")))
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
  wrap_pi(out + mu)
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
  b_i <- zebra_group_draws(d, tracks, "bias0")
  j <- match(as.character(data$Track), tracks)
  x <- data$Approach; g <- data$GroupHeading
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
  # Every step's full concentration predictor (all predictors with their
  # approach interactions, and the zebra's intercept and slopes).
  eta_all <- zebra_step_kappa_eta(d, data, draws)
  for (s in seq_along(draws)) {
    i <- draws[s]
    mu <- g + d$b_beta0_Intercept[i] + x * d$b_beta0_Approach[i] + b_i[i, j]
    kappa <- zebra_kappa(eta_all[s, ])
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

# Half-width of the window around the neighbor direction over which the
# observed density is measured (twin of Python's DENSITY_HALF_WIDTH).
ZEBRA_DENSITY_HALF_WIDTH <- 15 * pi / 180
# Von Mises density (per radian) at heading 0, the group direction: the
# package's vonmises_pdf (as window_density in
# notebooks/zebra_group_escape/step_terms.py).
zebra_window_density <- function(mu, kappa) vonmises_pdf(0, mu, kappa)

# The factors of zebra_approach_decomposition, in display order: the
# approach itself (the direct effect) and the three mediators, each with the
# columns it moves (speed moves the focal speed, its square and the
# neighbors' speed together: they are correlated 0.91 and rise together when
# the group flees). Twin of Python's DECOMPOSITION_FACTORS.
ZEBRA_DECOMPOSITION_FACTORS <- list(Direct = NULL,
                                    Speed = c("SpeedZ", "SpeedSq", "NeighborSpeedZ"),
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
# * Within the block (within = "interventional", the default), a mediator
#   not yet moved keeps its own pre-approach value (step i), independently
#   of the moved ones, so a mediator gets credit only through its own model
#   terms. within = "conditional" instead draws the unmoved mediators from a
#   pre-approach step among the n_match nearest in the moved ones
#   (z-scored). Each mediator's share is its Shapley value within the
#   block, averaged over the approach off and on (Owen values), so the three
#   add up to Indirect.
# stat = "density" is the predictive density of headings at the neighbor
# direction for a new zebra (direction offset and
# concentration intercept and slopes drawn from their population
# distributions); "mrl" is the mean resultant length around it. Returns
# list(R = data.frame of the pre/direct/post levels, contrib = data.frame,
# theta, density = list(pre, direct, post), stat).
zebra_approach_decomposition <- function(fit, data, stat = c("density", "mrl"),
                                         n_draws = 400L, n_pairs = 800L,
                                         n_individuals = 8L, n_match = 10L,
                                         within = c("interventional", "conditional"),
                                         prob = 0.9, n_theta = 181L, seed = 0L) {
  stat <- match.arg(stat)
  within <- match.arg(within)
  set.seed(seed)
  d <- posterior::as_draws_df(fit)
  d <- d[sort(sample.int(nrow(d), min(n_draws, nrow(d)))), ]
  D <- nrow(d)
  factors <- Filter(function(c) is.null(c) || paste0("b_kappa_", c[1]) %in% names(d),
                    ZEBRA_DECOMPOSITION_FACTORS)
  med <- names(factors)[-1]
  terms <- unlist(factors[med], use.names = FALSE)
  rnorm_dz <- function() matrix(rnorm(D * n_individuals), D)
  rand <- list(
    u0 = zebra_draw(d, "sd_Track__kappa_Intercept") * rnorm_dz(),
    ua = zebra_draw(d, "sd_Track__kappa_Approach") * rnorm_dz())
  rand$us <- lapply(setNames(terms, terms), function(t)
    zebra_draw(d, paste0("sd_Track__kappa_", t)) * rnorm_dz())
  rand$v <- matrix(rvonmises_vec(rep(0, D * n_individuals), rep(d$kmu_intercept, n_individuals)), D)
  pre_rows <- which(data$Approach == 0)
  post_rows <- which(data$Approach == 1)
  i <- pre_rows[sample.int(length(pre_rows), n_pairs, replace = TRUE)]
  j <- post_rows[sample.int(length(post_rows), n_pairs, replace = TRUE)]
  zs <- lapply(factors[med], function(c) {
    x <- data[[c[1]]]
    (x - mean(x[pre_rows])) / sd(x[pre_rows])
  })
  # The pre-approach step whose unmoved mediators go with the moved
  # mediators' post values, for every proper, non-empty subset.
  match <- list()
  for (r in seq_len(length(med) - 1L)) for (S in combn(med, r, simplify = FALSE)) {
    key <- paste(sort(S), collapse = "|")
    if (within == "interventional") { match[[key]] <- i; next }
    X <- do.call(cbind, zs[S])
    Xp <- X[pre_rows, , drop = FALSE]
    pick <- vapply(seq_len(n_pairs), function(p) {
      dist2 <- colSums((t(Xp) - X[j[p], ])^2)
      nn <- order(dist2)[seq_len(n_match)]
      nn[sample.int(n_match, 1L)]
    }, integer(1))
    match[[key]] <- pre_rows[pick]
  }
  zebra_decomposition_from(d, data, i, j, match, rand, factors = factors, stat = stat,
                           prob = prob, n_theta = n_theta)
}

# The deterministic part of zebra_approach_decomposition, given the draws
# d, the pre/post step pairs i and j, the matched pre steps per mediator
# subset (named by the sorted mediator names joined with "|") and the new
# zebras' terms rand = list(u0, ua, us = list(<term> = ...), v), each draws x
# zebras.
zebra_decomposition_from <- function(d, data, i, j, match, rand,
                                     factors = ZEBRA_DECOMPOSITION_FACTORS,
                                     stat = "density", prob = 0.9, n_theta = 181L) {
  draw <- function(name) zebra_draw(d, name)
  D <- nrow(d)
  Z <- ncol(rand$u0)
  P <- length(i)
  med <- names(factors)[-1]
  terms <- unlist(factors[med], use.names = FALSE)
  k0 <- draw("b_kappa_Intercept"); ka <- draw("b_kappa_Approach")
  kb <- lapply(setNames(terms, terms), function(t) draw(paste0("b_kappa_", t)))
  kx <- lapply(setNames(terms, terms), function(t) draw(paste0("b_kappa_Approach:", t)))
  b_mu <- draw("b_beta0_Intercept"); b_mu_a <- draw("b_beta0_Approach")
  all_f <- names(factors)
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
    eta <- dzp(k0 + ka * a) + dzp(m_dz = rand$u0) + dzp(m_dz = rand$ua * a)
    for (f in med) for (t in factors[[f]]) {
      xv <- data[[t]][if (f %in% S) j else rows]
      eta <- eta + (dzp(kb[[t]] + kx[[t]] * a) + dzp(m_dz = rand$us[[t]])) * dzp(x_p = xv)
    }
    mu <- dzp(b_mu + b_mu_a * a) + dzp(m_dz = rand$v)
    list(kappa = zebra_kappa(eta), mu = mu)
  }
  R_of <- function(shifted) {
    s <- state(shifted)
    v <- if (stat == "density") zebra_window_density(s$mu, s$kappa)
      else resultant_length_from_concentration(s$kappa) * cos(s$mu)
    apply(v, 1, mean)
  }
  subsets <- unlist(lapply(0:length(all_f), function(r)
    combn(all_f, r, simplify = FALSE)), recursive = FALSE)
  R <- list()
  for (S in subsets) R[[rkey(S)]] <- R_of(S)
  Rk <- function(S) R[[rkey(S)]]
  total <- Rk(all_f) - Rk(character(0))
  phis <- list(Direct = 0.5 * ((Rk("Direct") - Rk(character(0))) +
                                 (Rk(all_f) - Rk(med))))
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
  states <- list(pre = character(0), direct = "Direct", post = all_f)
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

# The approach decomposition's predictive densities and its direct effect,
# printed: the direct effect is the mean of the approach switched on with the
# mediators at their pre-approach values and at their post-approach values.
zebra_direct_effect_summary <- function(decomposition) {
  R_lv <- setNames(decomposition$R$mean, decomposition$R$state)
  direct <- decomposition$contrib$mean[decomposition$contrib$factor == "Direct"]
  at_pre <- unname(R_lv["direct"] - R_lv["pre"])
  cat(sprintf("pre-approach %.3f -> post-approach %.3f (density per radian)\n",
              R_lv["pre"], R_lv["post"]))
  cat(sprintf(paste("direct effect: %+.3f with the mediators at pre-approach values,",
                    "%+.3f at post-approach values, mean %+.3f\n"),
              at_pre, 2 * direct - at_pre, direct))
  invisible(NULL)
}
