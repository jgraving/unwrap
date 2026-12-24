# Zebra escape: models and post-fit analysis.
#
# Sourced by notebooks_r/zebra_group_escape/zebra_group_escape.ipynb (no standalone output). R twin
# of the model section of notebooks/zebra_group_escape/posthoc.py: the five brms models
# of the ladder (approach only; + focal speed; + neighbor speed; + neighbor
# distance; + neighbor alignment), their priors, the leave-one-zebra-out
# comparison with its paired steps, and the draw-level summaries the
# figures use.
#
# The models are the Python twin's Bambi models written as a brms custom
# family, zebra_von_mises (the unwrap_von_mises density with a log link for
# the concentration). Every model takes the group direction
# as an offset in the mean direction (coefficient fixed at 1, inside the
# nonlinear formula), a fitted shift (beta0: intercept and approach) and a
# von Mises offset per zebra (bias0, with a shared LogNormal(log 30, 0.5)
# concentration through explicit target priors, as in the other R twins).
# The concentration has the approach and, from the second model on, one more
# predictor per model, each with its approach interaction: the focal speed
# (SpeedZ, a straight line), the neighbors' speed (NeighborSpeedZ),
# the neighbor distance (DistanceZ) and the neighbor alignment (AlignmentZ).
# Per zebra it has an intercept and slopes on the approach and on every
# predictor. The zebra terms are independent (|| in
# brms), as in Bambi, which has no correlated group-level terms; brms could
# correlate them, but then the twins would fit different models. Flights are
# pooled with no flight terms: every model measures direction from the
# group, so directions are comparable across flights.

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

# Every standardized concentration predictor a model can have
# (zebra_group_escape/models.py, KAPPA_TERMS).
ZEBRA_KAPPA_TERMS <- c("SpeedZ", "SpeedSq", "NeighborSpeedZ", "DistanceZ", "AlignmentZ")

# The concentration formula of a model with predictors `terms` (each with its
# approach interaction, and a per-zebra slope on each), twin of Python's
# _kappa_rhs. Own speed is a straight line in SpeedZ (the standardized log
# of m/s); curved_speed = TRUE adds its square SpeedSq, population-level
# only, the "(quadratic speed)" sensitivity form of models.py (on the log
# scale it changes LOIO by -1.0 +/- 2.4 ELPD for the full model).
zebra_kappa_rhs <- function(terms, curved_speed = FALSE) {
  if (!length(terms)) return("0 + Intercept + Approach + (1 + Approach || Track)")
  fixed <- c(if (curved_speed && "SpeedZ" %in% terms) "SpeedSq", terms)
  paste0("0 + Intercept + Approach * (", paste(fixed, collapse = " + "),
         ") + (1 + Approach + ", paste(terms, collapse = " + "), " || Track)")
}

# The ladder, in order (names and cache codes of MODELS and CACHE_CODES in
# zebra_group_escape/models.py; labels of plots.MODEL_LABELS).
ZEBRA_MODELS <- list(
  "Approach only" = list(code = "M4", label = "Approach only", terms = character(0),
    question = "How closely does a zebra follow the neighbor direction, before and after the approach?"),
  "Self" = list(code = "M0", label = "+ Focal speed", terms = "SpeedZ",
    question = "Does a zebra's own speed set how closely it follows the neighbor direction?"),
  "+ neighbor speed" = list(code = "M3", label = "+ Neighbor speed",
    terms = c("SpeedZ", "NeighborSpeedZ"),
    question = "Does the neighbors' speed add to the zebra's own speed?"),
  "+ others' motion" = list(code = "M1", label = "+ Neighbor distance",
    terms = c("SpeedZ", "NeighborSpeedZ", "DistanceZ"),
    question = "Does the neighbor distance add to the zebra's and its neighbors' speed?"),
  "+ neighbor alignment" = list(code = "M2", label = "+ Neighbor alignment",
    terms = c("SpeedZ", "NeighborSpeedZ", "DistanceZ", "AlignmentZ"),
    question = "Does the alignment of the neighbors add to their motion and distance?")
)
for (name in names(ZEBRA_MODELS))
  ZEBRA_MODELS[[name]]$kappa <- zebra_kappa_rhs(ZEBRA_MODELS[[name]]$terms)
rm(name)

# The full model, the one the effect summaries, figures and checks use.
ZEBRA_BEST <- "+ neighbor alignment"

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

# Priors of the Python twin (zebra_group_escape/models.py, model_priors). Direction
# coefficients are unconstrained reals with von Mises target priors (the
# 1e-6 intercept term is effectively flat over any 2*pi window).
# Concentration (log scale): Normal(log 2, 1) intercept, Normal(0, 2) for
# the approach, Normal(0, 1) for every standardized slope and its approach
# interaction, HalfNormal(2) for the SD of the zebra intercepts and
# HalfNormal(1) for the SDs of the zebra slopes (brms's sd are bounded at
# zero, so a normal prior is half-normal).
zebra_priors <- function(name) {
  spec <- ZEBRA_MODELS[[name]]
  fixed <- c(if (grepl("SpeedSq", spec$kappa, fixed = TRUE)) "SpeedSq", spec$terms)
  p <- zebra_vm_prior("b_beta0[1]", "0", "1e-6") +
    zebra_vm_prior("b_beta0[2]", "0", "2") +
    zebra_vm_prior("b_bias0", "0", "kmu_intercept", vector = TRUE) +
    lognormal_target_prior("kmu_intercept", "log(30)", "0.5") +
    prior("normal(log(2), 1)", class = "b", dpar = "kappa", coef = "Intercept") +
    prior("normal(0, 2)", class = "b", dpar = "kappa", coef = "Approach") +
    prior("normal(0, 2)", class = "sd", dpar = "kappa", group = "Track",
          coef = "Intercept") +
    prior("normal(0, 1)", class = "sd", dpar = "kappa", group = "Track",
          coef = "Approach")
  for (term in fixed) {
    p <- p + prior_string("normal(0, 1)", class = "b", dpar = "kappa", coef = term) +
      prior_string("normal(0, 1)", class = "b", dpar = "kappa",
                   coef = paste0("Approach:", term))
  }
  for (term in spec$terms)
    p <- p + prior_string("normal(0, 1)", class = "sd", dpar = "kappa",
                          group = "Track", coef = term)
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

# Fit-cache name of a model ("zebra_masked5m_k3_log_lin_spread_M2_v1" ...). Bump the
# version suffix whenever a formula, prior or sampling setting changes (the
# cache keys on name, seed, iter, warmup and a hash of the input data).
# "_k3": group predictors from the 3 nearest neighbors (ZEBRA_NEIGHBOR_K).
# "log_": speeds and distance on the log scale, neighbor speed a shifted
# geometric mean (the fits without it used log1p). "lin_": own speed as a
# straight line, no SpeedSq (the "log_" fits without it had the square).
zebra_cache_name <- function(name) {
  paste0("zebra_masked5m_",
         if (is.null(ZEBRA_NEIGHBOR_K)) "" else paste0("k", ZEBRA_NEIGHBOR_K, "_"),
         "log_lin_spread_", ZEBRA_MODELS[[name]]$code, "_v1")
}

# Initial values for every chain (zebra_init), seeded per chain.
zebra_inits <- function(name, chains, n_track, seed) {
  lapply(seq_len(chains), function(k) zebra_init(name, n_track, seed + k))
}

# The fit of the model `name` for a formula and priors written out in the
# notebook. The Stan code they generate must equal that of zebra_formula()
# and zebra_priors() (the model the saved fit was sampled from), or this
# stops. The fit is then read from the fit cache (or `fit_call` samples it
# and saves it, unwrap_brms_fit), keyed on zebra_cache_name(name).
zebra_load_model_fit <- function(name, formula, prior, data, seed, iter, warmup,
                                 fit_call) {
  code <- make_stancode(formula, data = data, prior = prior,
                        stanvars = zebra_stanvars(name))
  if (!identical(code, zebra_check_stancode(name, data)))
    stop("The formula and priors differ from zebra_formula('", name,
         "') and zebra_priors('", name, "'), which the saved fit ",
         zebra_cache_name(name), " was sampled from.")
  unwrap_brms_fit(zebra_cache_name(name), seed, iter, warmup, data = data, fit_call)
}

# Fit (or load) the models. `fitted` holds fits already loaded (a named
# list, such as the notebook's final model from zebra_load_model_fit),
# which are reused as they are.
zebra_fit_models <- function(data, models = names(ZEBRA_MODELS), seed,
                             chains, iter, warmup, adapt_delta,
                             backend = getOption("brms.backend", "cmdstanr"),
                             cores = chains, fitted = list()) {
  n_track <- nlevels(data$Track)
  fits <- list()
  for (name in models) {
    if (!is.null(fitted[[name]])) {
      fits[[name]] <- fitted[[name]]
      next
    }
    fits[[name]] <- zebra_load_model_fit(
      name, zebra_formula(name), zebra_priors(name), data, seed, iter, warmup,
      function() {
        brm(zebra_formula(name), data = data,
          prior = zebra_priors(name), stanvars = zebra_stanvars(name),
          backend = backend, chains = chains, iter = iter, warmup = warmup,
          cores = cores, seed = seed, refresh = 0,
          init = zebra_inits(name, chains, n_track, seed),
          control = list(adapt_delta = adapt_delta))
      })
  }
  fits[models]
}

# What varies between the models: their concentration predictors (each with
# its approach interaction and a per-zebra slope) and the one each adds. The
# mean direction is the same in every model.
ZEBRA_TERM_LABELS <- c(SpeedZ = "own speed", SpeedSq = "own speed squared",
                       NeighborSpeedZ = "neighbors' speed",
                       DistanceZ = "neighbor distance",
                       AlignmentZ = "neighbor alignment")
zebra_model_table <- function(models = names(ZEBRA_MODELS)) {
  before <- character(0)
  do.call(rbind, lapply(models, function(name) {
    spec <- ZEBRA_MODELS[[name]]
    added <- setdiff(spec$terms, before)
    before <<- spec$terms
    data.frame(model = name, code = spec$code,
               concentration_predictors = paste(c("approach", ZEBRA_TERM_LABELS[spec$terms]),
                                                collapse = ", "),
               adds = if (length(added)) paste(ZEBRA_TERM_LABELS[added], collapse = ", ") else "-",
               question = spec$question)
  }))
}

# The convergence gate of every fit: divergences, the estimates with
# R-hat > 1.01 or bulk ESS < 400 (circular for the directions) and the worst
# R-hat and bulk ESS.
zebra_gate_table <- function(fits) {
  do.call(rbind, lapply(names(fits), function(name) {
    s <- diagnose_fit(fits[[name]], zebra_angular_parameters(fits[[name]]))
    data.frame(model = name, divergences = zebra_divergences(fits[[name]]),
               flagged_parameters = sum(s$rhat > 1.01 | s$ess_bulk < 400),
               max_rhat = max(s$rhat), min_ess_bulk = min(s$ess_bulk))
  }))
}

# The highest Pareto k of each model and the zebras above `threshold`, and
# the sorted zebras above it in any model (for zebra_loio_steps exclude =).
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
zebra_track_draws <- function(d, tracks, coef) {
  sapply(tracks, function(t) {
    nm <- if (coef == "bias0") paste0("b_bias0_Track", gsub("-", "M", t, fixed = TRUE))
      else sprintf("r_Track__kappa[%s,%s]", t, coef)
    zebra_draw(d, nm)
  })
}

# Population parts of each step's predictors for every draw (S x n): the
# group offset, shift and approach in mu; intercept, approach and every
# concentration predictor with its approach interaction in eta. No zebra
# terms (twin of Python's _fixed_parts, used to integrate a held-out zebra's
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

# PSIS leave-one-zebra-out table, ranked best first (twin of Python's
# loio_comparison). Each zebra's whole track is scored with its direction
# offset (von Mises, kmu_intercept) and concentration intercept and slopes
# (Normal, sd_Track__kappa_*) integrated over their population
# distributions: the direction offset in closed form, the concentration
# terms jointly around each draw's and zebra's mode, on every slope_thin-th
# draw: adaptive Gauss-Hermite with n_slope_nodes per dimension for up to
# three effects, and with more, defensive randomized quasi-Monte Carlo
# (n_qmc points from a Student-t around the mode, plus the population
# distribution), where a tensor grid would grow too fast
# (loo_group_marginal in R/loo.R). chunk sets how many draws are
# integrated at a time and cores how many chunks run at once. se_delta is
# the SE of the paired differences across zebras; pareto_k above 0.7 flags
# zebras whose PSIS estimate is unreliable. The per-zebra ELPDs and Pareto k
# are kept as attributes elpd_i and pareto_k (for zebra_loio_steps).
# verbose = TRUE reports each model's draws and run time as it finishes.
zebra_loio_comparison <- function(fits, data, n_nodes = 40L, n_slope_nodes = 7L,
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

# zebra_loio_comparison through the development fit cache: with
# UNWRAP_R_FIT_CACHE=1 the comparison table (with its per-zebra ELPDs and
# Pareto k) is saved next to the fits as <name>.rds (zebra_masked5m_k3_log_lin_spread_loio_v1 for
# the 3-nearest-neighbor table) and reused while the
# key matches: a hash of the input data, of every fit's posterior draws
# and of the integration settings. The integrals take hours for the larger
# models, so a figure or text change need not redo them. With the cache
# off it simply calls zebra_loio_comparison.
zebra_loio_comparison_cached <- function(fits, data,
                                         name = paste0("zebra_masked5m_",
                                           if (is.null(ZEBRA_NEIGHBOR_K)) "" else paste0("k", ZEBRA_NEIGHBOR_K, "_"),
                                           "log_lin_spread_loio_v1"), ...) {
  path <- unwrap_fit_cache_path(name)
  if (is.null(path)) return(zebra_loio_comparison(fits, data, ...))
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
  table <- zebra_loio_comparison(fits, data, ...)
  attr(table, "unwrap_loio_key") <- key
  unwrap_write_fit_cache(path, table)
  attr(table, "unwrap_loio_key") <- NULL
  table
}

# Paired leave-one-zebra-out gains up the ladder (twin of Python's
# loio_steps): for each model against the one before it, the ELPD gain
# summed over zebras, its SE from the paired per-zebra differences
# (sqrt(n) * sd) and how many zebras the larger model predicts better.
# exclude drops zebras from the sums (a sensitivity check for zebras with a
# high Pareto k; nothing is refitted).
zebra_loio_steps <- function(table, models = names(ZEBRA_MODELS), exclude = character(0)) {
  e <- attr(table, "elpd_i")
  do.call(rbind, lapply(seq_len(length(models) - 1L), function(i) {
    small <- models[i]; large <- models[i + 1L]
    dd <- e[[large]] - e[[small]][names(e[[large]])]
    dd <- dd[!names(dd) %in% exclude]
    data.frame(step = paste(small, "->", large),
               label = ZEBRA_MODELS[[large]]$label,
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
# (twin of Python's _adjust_eta): for every predictor in the fit, its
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
# interactions) actually seen together (twin of Python's _speed_terms).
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

# Population concentration predictor at approach (0/1) and AlignmentZ z.
zebra_kappa_eta <- function(d, approach, z) {
  zebra_draw(d, "b_kappa_Intercept") +
    approach * zebra_draw(d, "b_kappa_Approach") +
    z * (zebra_draw(d, "b_kappa_AlignmentZ") +
         approach * zebra_draw(d, "b_kappa_Approach:AlignmentZ"))
}

# S x n concentration predictor of every step for the draws `rows` (twin of
# Python's _step_kappa_eta): intercept, approach, every predictor with its
# approach interaction and, with track, the zebra's intercept and slopes.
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
      a <- zebra_track_draws(dd, tracks, cf)
      eta <- eta + a[, j, drop = FALSE] * matrix(covs[[cf]], nrow(dd), nrow(data), byrow = TRUE)
    }
  }
  eta
}

# Mean resultant length A(kappa) of the heading relative to the group at
# chosen alignments, before and after the approach: population level (zebra
# terms at zero), averaged over the speeds, neighbor speeds and neighbor
# distances seen in the period.
zebra_resultant_length_table <- function(fit, data, alignments = c(0.6, 0.8),
                                         prob = 0.9) {
  d <- posterior::as_draws_df(fit)
  do.call(rbind, lapply(c("pre-approach", "post-approach"), function(label) {
    x <- as.integer(label == "post-approach")
    adj <- zebra_adjust_terms(d, data, x)
    do.call(rbind, lapply(alignments, function(a) {
      eta <- zebra_kappa_eta(d, x, zebra_alignment_to_z(data, a))
      R <- Reduce(`+`, lapply(adj, function(v) resultant_length_from_concentration(zebra_kappa(eta + v)))) / length(adj)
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
      R <- Reduce(`+`, lapply(adj, function(v) resultant_length_from_concentration(zebra_kappa(eta + v)))) / length(adj)
      iv <- interval_row(R, prob = prob)
      data.frame(condition = label, alignment = grid[g], mean = iv[["mean"]],
                 low = iv[["low"]], high = iv[["high"]])
    }))
  }))
}

# The model's SpeedZ at speeds in m/s (twin of speed_to_z); SpeedSq at SpeedZ
# values (speed_sq_of). Standardizations are read back from the columns.
zebra_speed_to_z <- function(data, speed) {
  ls <- log(data$Speed); z <- data$SpeedZ
  s <- sd(ls) / sd(z); m <- mean(ls) - s * mean(z)
  (log(speed) - m) / s
}
zebra_speed_sq_of <- function(data, z) {
  sq <- data$SpeedZ^2; q <- data$SpeedSq
  s <- sd(sq) / sd(q); m <- mean(sq) - s * mean(q)
  (z^2 - m) / s
}

# Mean resultant length against alignment and speed together (twin of
# speed_alignment_response): before and after the approach, population curves
# against group alignment at fixed speeds (by_speed) and against speed at
# fixed alignments (by_alignment), with the neighbor speed and distance
# averaged over their observed values in the period. Each period's curves
# span its observed range (range_q quantiles), and only fixed levels inside
# it are drawn. Returns a long data frame.
zebra_speed_alignment_response <- function(fit, data, speeds = c(0.1, 0.3, 1, 3),
                                           alignments = c(0.2, 0.4, 0.6, 0.8, 0.95),
                                           grid_size = 60L, prob = 0.9,
                                           range_q = c(0.02, 0.98)) {
  d <- posterior::as_draws_df(fit)
  b0 <- zebra_draw(d, "b_kappa_Intercept"); bp <- zebra_draw(d, "b_kappa_Approach")
  ba <- zebra_draw(d, "b_kappa_AlignmentZ"); bpa <- zebra_draw(d, "b_kappa_Approach:AlignmentZ")
  bsp <- zebra_draw(d, "b_kappa_SpeedZ"); bpsp <- zebra_draw(d, "b_kappa_Approach:SpeedZ")
  bsq <- zebra_draw(d, "b_kappa_SpeedSq"); bpsq <- zebra_draw(d, "b_kappa_Approach:SpeedSq")
  curve <- function(z_al, z_sp, p) {
    others <- zebra_adjust_terms(d, data, p, exclude = c("AlignmentZ", "SpeedZ", "SpeedSq"))
    q_sp <- zebra_speed_sq_of(data, z_sp)
    eta <- outer(b0 + p * bp, rep(1, length(z_al))) + outer(ba + p * bpa, z_al) +
      outer(bsp + p * bpsp, z_sp) + outer(bsq + p * bpsq, q_sp)
    R <- Reduce(`+`, lapply(others, function(v) resultant_length_from_concentration(zebra_kappa(eta + v)))) / length(others)
    iv <- t(apply(R, 2, interval_row, prob = prob))
    list(mean = iv[, "mean"], low = iv[, "low"], high = iv[, "high"])
  }
  out <- list()
  for (label in c("pre-approach", "post-approach")) {
    p <- as.integer(label == "post-approach")
    sel <- data$Approach == p
    ar <- quantile(data$GroupAlignment[sel], range_q, names = FALSE)
    sr <- quantile(data$Speed[sel], range_q, names = FALSE)
    a_grid <- seq(ar[1], ar[2], length.out = grid_size)
    s_grid <- exp(seq(log(max(sr[1], 1e-3)), log(sr[2]), length.out = grid_size))
    for (v in speeds) if (v >= sr[1] && v <= sr[2]) {
      cv <- curve(zebra_alignment_to_z(data, a_grid),
                  rep(zebra_speed_to_z(data, v), grid_size), p)
      out[[length(out) + 1L]] <- data.frame(condition = label, panel = "by_speed",
        level = v, x = a_grid, mean = cv$mean, low = cv$low, high = cv$high)
    }
    for (a in alignments) if (a >= ar[1] && a <= ar[2]) {
      cv <- curve(rep(zebra_alignment_to_z(data, a), grid_size),
                  zebra_speed_to_z(data, s_grid), p)
      out[[length(out) + 1L]] <- data.frame(condition = label, panel = "by_alignment",
        level = a, x = s_grid, mean = cv$mean, low = cv$low, high = cv$high)
    }
  }
  do.call(rbind, out)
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
                 R = resultant_length(r), n = length(r))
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
# GroupAlignment and AlignmentZ columns.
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
    Reduce(`+`, lapply(adj, function(v) resultant_length_from_concentration(zebra_kappa(eta + v)))) / length(adj)
  theta <- seq(-pi, pi, length.out = 360L)
  ring <- function(draws, kappa)
    vapply(theta, function(t) mean(exp(vonmises_logpdf(t, draws, kappa))), numeric(1))
  kde <- list(); group_mu <- list(); observed <- list()
  curves <- list(); band <- list()
  for (k in c("pre", "post")) {
    x <- as.integer(k == "post")
    gbar <- emp <- rep(NA_real_, length(tracks))
    for (j in seq_along(tracks)) {
      dj <- data[data$Track == tracks[j] & data$Approach == x, ]
      if (nrow(dj)) {
        gbar[j] <- circular_mean(dj$GroupHeading)
        emp[j] <- circular_mean(dj$Heading)
      }
    }
    ok <- which(is.finite(gbar))
    mu_i <- wrap_pi(outer(b0 + x * b1, gbar[ok], "+") + b_i[, ok, drop = FALSE])
    mu_g <- atan2(rowMeans(sin(mu_i)), rowMeans(cos(mu_i)))
    kde[[k]] <- rbind(
      data.frame(level = "group", id = k, theta = theta, density = ring(mu_g, 500)),
      do.call(rbind, lapply(seq_along(ok), function(j)
        data.frame(level = "individual", id = paste(k, tracks[ok[j]]),
                   theta = theta, density = ring(mu_i[, j], 300)))))
    kde[[k]]$condition <- k
    group_mu[[k]] <- data.frame(condition = k, mu = circular_mean(mu_g))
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
                   zebra_adjust_terms(d, data[sel, ], NULL, n = 10L, track = tracks[j]))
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
  b_i <- zebra_track_draws(d, tracks, "bias0")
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
# package's vonmises_pdf (twin of _window_density).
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
                                         n_zebras = 8L, n_match = 10L,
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
  rnorm_dz <- function() matrix(rnorm(D * n_zebras), D)
  rand <- list(
    u0 = zebra_draw(d, "sd_Track__kappa_Intercept") * rnorm_dz(),
    ua = zebra_draw(d, "sd_Track__kappa_Approach") * rnorm_dz())
  rand$us <- lapply(setNames(terms, terms), function(t)
    zebra_draw(d, paste0("sd_Track__kappa_", t)) * rnorm_dz())
  rand$v <- matrix(rvonmises_vec(rep(0, D * n_zebras), rep(d$kmu_intercept, n_zebras)), D)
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
