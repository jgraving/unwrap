# Post-hoc of the periwinkle rotation example (R twin of
# notebooks/periwinkle_rotation/{models,posthoc}.py). Sourced by
# periwinkle_rotation.ipynb after the package (R/).

PERIWINKLE_MODELS <- c("vm_identity", "vm_tan2", "gaussian")
PERIWINKLE_LABELS <- c(vm_identity = "von Mises\n(identity)",
                       vm_tan2 = "von Mises\n(2·arctan)",
                       gaussian = "Normal\n(identity)")
PERIWINKLE_FRAMES <- c(original = "direction_unshifted", rotated = "direction_shifted")
PERIWINKLE_ROTATION <- pi / 2
# The rotated 2arctan fit is expected not to converge (see the notebook).
EXPECTED_NOT_CONVERGED <- "rotated/vm_tan2"

frame_offset <- function(frame) if (frame == "rotated") PERIWINKLE_ROTATION else 0

# The three regressions of heading on log1p(distance), as brms formulas,
# families and priors. Priors are the Python twin's (Bambi's defaults,
# printed by the Python notebook), except the identity-link intercept,
# which is circular uniform (von Mises with machine-epsilon concentration).
# Bambi and brms both put the intercept prior on the centred predictor.
GAUSSIAN_PRIORS <- list(
  # intercept mean and SD, slope SD, sigma scale
  direction_unshifted = c(1.2944, 12.3842, 3.336, 1.2159),
  direction_shifted = c(0.433, 26.7332, 7.2012, 2.6248))

periwinkle_spec <- function(name, data, response) {
  form <- as.formula(paste(response, "~ log_distance"))
  kappa_prior <- prior(student_t(4, 0, 1), class = "kappa")
  if (name == "vm_identity") {
    list(formula = bf(form, family = unwrap_von_mises),
         prior = prior("unwrap_von_mises(0, 2.220446049250313e-16)", class = "Intercept") +
           prior(normal(0, 2.7435), class = "b") + kappa_prior,
         stanvars = stan_unwrap_fun + modulo_circular_fun)
  } else if (name == "vm_tan2") {
    # brms's own von Mises family: mu = 2 * atan(eta) (link "tan_half").
    list(formula = bf(form, family = von_mises(link = "tan_half")),
         prior = prior(normal(0, 10.1849), class = "Intercept") +
           prior(normal(0, 2.7435), class = "b") + kappa_prior,
         stanvars = NULL)
  } else if (name == "gaussian") {
    # Bambi's default priors for the Normal model scale with the response,
    # so they differ between the frames (values printed by the Python twin).
    p <- GAUSSIAN_PRIORS[[response]]
    list(formula = bf(form, family = gaussian()),
         prior = c(set_prior(sprintf("normal(%s, %s)", p[1], p[2]), class = "Intercept"),
                   set_prior(sprintf("normal(0, %s)", p[3]), class = "b"),
                   set_prior(sprintf("student_t(4, 0, %s)", p[4]), class = "sigma")),
         stanvars = NULL)
  } else stop("unknown model ", name)
}

# Mean direction at predictor values x from the coefficient draws: the
# linear predictor at the raw log_distance, through the model's mean link.
mean_direction <- function(name, intercept, slope, x) {
  eta <- outer(intercept, rep(1, length(x))) + outer(slope, x)
  if (name == "vm_tan2") 2 * atan(eta) else eta
}

coef_draws <- function(fit) {
  d <- posterior::as_draws_df(fit)
  column <- function(v) if (v %in% names(d)) d[[v]] else NULL
  list(intercept = d$b_Intercept, slope = d$b_log_distance,
       kappa = column("kappa"), sigma = column("sigma"))
}

# Draws x observations of the mean direction at x, rotated back into the
# original frame.
mean_direction_draws <- function(frame, name, fit, x) {
  cf <- coef_draws(fit)
  mean_direction(name, cf$intercept, cf$slope, x) - frame_offset(frame)
}

# Check the mean direction against the fit: brms's pointwise
# log-likelihood must equal the density evaluated at it.
check_mean_direction <- function(frame, name, fit, data, tol = 1e-6) {
  y <- data[[PERIWINKLE_FRAMES[[frame]]]]
  cf <- coef_draws(fit)
  mu <- mean_direction(name, cf$intercept, cf$slope, data$log_distance)
  ll <- brms::log_lik(fit)
  expect <- if (name == "gaussian") {
    dnorm(matrix(y, nrow(mu), length(y), byrow = TRUE), mu, cf$sigma, log = TRUE)
  } else {
    vonmises_logpdf(matrix(y, nrow(mu), length(y), byrow = TRUE), mu, cf$kappa)
  }
  err <- max(abs(expect - ll))
  if (err > tol) stop(frame, " ", name, ": mean direction does not reproduce the ",
                      "log-likelihood (max difference ", signif(err, 3), ")")
  err
}

# Gate: R-hat <= 1.01, bulk and tail ESS >= 400 and no divergences on the scalar
# parameters; the identity-link intercept is an angle (circular R-hat/ESS).
convergence_gate <- function(fits) {
  rows <- list()
  for (frame in names(fits)) for (name in names(fits[[frame]])) {
    fit <- fits[[frame]][[name]]
    arr <- posterior::as_draws_array(fit)
    pars <- intersect(c("b_Intercept", "b_log_distance", "kappa", "sigma"),
                      posterior::variables(arr))
    stats <- do.call(rbind, lapply(pars, function(p) {
      x <- posterior::extract_variable_matrix(arr, p)
      angular <- name == "vm_identity" && p == "b_Intercept"
      z <- if (angular) wrap_pi(x - circular_mean(x)) else x
      data.frame(param = p, rhat = if (angular) circular_rhat(x) else posterior::rhat(x),
                 ess = posterior::ess_bulk(z), ess_tail = posterior::ess_tail(z))
    }))
    worst <- stats[which.max(stats$rhat), ]
    divs <- count_divergences(fit)
    key <- paste(frame, name, sep = "/")
    rows[[key]] <- data.frame(frame = frame, model = name, rhat = worst$rhat,
      param = worst$param, ess = min(stats$ess), ess_tail = min(stats$ess_tail),
      divergences = divs,
      passed = worst$rhat <= 1.01 && min(stats$ess, stats$ess_tail) >= 400 && isTRUE(divs == 0),
      should_converge = !(key %in% EXPECTED_NOT_CONVERGED))
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

check_gate <- function(gate) {
  for (i in seq_len(nrow(gate))) {
    g <- gate[i, ]
    verdict <- if (g$passed) "pass" else if (g$should_converge) "FAIL" else
      "did not converge (expected)"
    cat(sprintf("%-8s %-12s R-hat %.3f (%s), bulk ESS %.0f, tail ESS %.0f, divergences %d: %s\n",
                g$frame, g$model, g$rhat, g$param, g$ess, g$ess_tail, g$divergences, verdict))
  }
  bad <- gate$should_converge & !gate$passed
  if (any(bad)) stop("convergence gate failed for ",
                     paste(gate$frame[bad], gate$model[bad], collapse = ", "))
  invisible(gate)
}

converged <- function(gate, frame, name) gate$passed[gate$frame == frame & gate$model == name]

# Per-draw circular mean of the residuals, in the original frame.
residual_bias <- function(frame, name, fit, data) {
  mu <- mean_direction_draws(frame, name, fit, data$log_distance)
  res <- matrix(data$direction_unshifted, nrow(mu), ncol(mu), byrow = TRUE) - mu
  atan2(rowMeans(sin(res)), rowMeans(cos(res)))
}

# Pointwise PSIS-LOO ELPD and Pareto k.
pointwise_elpd <- function(fit) {
  l <- suppressWarnings(brms::loo(fit))
  list(elpd = l$pointwise[, "elpd_loo"], k = l$diagnostics$pareto_k)
}

# Each model's ELPD minus the best converged model's in one frame, with
# the SE of the paired difference sqrt(n var(d)) (Python's
# unwrap.loo.elpd_diff_from_pointwise).
elpd_diff_vs_best <- function(by_model, frame, gate) {
  loo_by_model <- lapply(by_model, pointwise_elpd)
  elpd <- lapply(loo_by_model, `[[`, "elpd")
  ok <- names(elpd)[vapply(names(elpd), function(n) converged(gate, frame, n), logical(1))]
  if (!length(ok)) stop("no fit in the ", frame, " frame passed the gate")
  best <- ok[which.max(vapply(elpd[ok], sum, numeric(1)))]
  do.call(rbind, lapply(names(elpd), function(n) {
    d <- elpd[[n]] - elpd[[best]]
    data.frame(frame = frame, model = n, elpd = sum(elpd[[n]]), diff = sum(d),
               se = if (n == best) 0 else sqrt(length(d) * var(d)),
               k_over_0.7 = sum(loo_by_model[[n]]$k > 0.7),
               best = n == best, converged = converged(gate, frame, n))
  }))
}

# The periwinkle table from `data_file` (checked against its SHA-256), with
# log1p(distance) and the headings in both frames: as recorded and rotated
# by PERIWINKLE_ROTATION, wrapped to [-pi, pi).
periwinkle_table <- function(data_file) {
  stopifnot(digest::digest(file = data_file, algo = "sha256") ==
            "50da9791b7a66fbcc9ea4dd828dc7a3a66d5e067faf10f3bfd143af6c590923a")
  data <- read.csv(data_file)
  data$log_distance <- log1p(data$distance)
  data$direction_unshifted <- wrap_pi(data$direction)
  data$direction_shifted <- wrap_pi(data$direction + PERIWINKLE_ROTATION)
  data
}

# What varies between the three models: family, mean link and priors. Each
# regresses the heading on log_distance and is fitted in both frames.
periwinkle_model_table <- function() {
  data.frame(model = PERIWINKLE_MODELS,
    family = c("von Mises (unwrap_von_mises)", "von Mises (brms)", "Normal"),
    mean_link = c("identity", "2 arctan (tan_half, bounded)", "identity"),
    priors = c("circular-uniform intercept; Bambi's defaults otherwise",
               "Bambi's defaults", "Bambi's defaults (scaled to each frame's response)"))
}

# The saved fit of the model `name` in `frame` (fit cache
# "periwinkles_<frame>_<name>"), for a formula and priors written out in the
# notebook: their Stan code must equal that of periwinkle_spec(), or this
# stops. `fit_call` samples it when no valid snapshot is saved.
periwinkle_load_fit <- function(frame, name, formula, prior, stanvars, data, seed,
                                iter, warmup, fit_call) {
  response <- PERIWINKLE_FRAMES[[frame]]
  model_data <- data[, c(response, "log_distance")]
  spec <- periwinkle_spec(name, data, response)
  code <- make_stancode(formula, data = model_data, prior = prior, stanvars = stanvars)
  expected <- make_stancode(spec$formula, data = model_data, prior = spec$prior,
                            stanvars = spec$stanvars)
  if (!identical(code, expected))
    stop("The formula and priors differ from periwinkle_spec('", name, "'), which the ",
         "saved fit periwinkles_", frame, "_", name, " was sampled from.")
  unwrap_brms_fit(paste0("periwinkles_", frame, "_", name), seed, iter, warmup,
                  fit_call, data = model_data)
}

# All six fits, {frame: {model: fit}}, from the fit cache (or sampled with
# each model's periwinkle_spec). brms's own messages and its divergence
# warning are silenced: convergence_gate() reports R-hat, ESS and
# divergences for every fit. `fitted` (list(frame = list(model = fit)))
# holds fits already loaded, which are reused.
periwinkle_fit_all <- function(data, seed, chains, iter, warmup, fitted = list()) {
  fits <- list()
  for (frame in names(PERIWINKLE_FRAMES)) for (name in PERIWINKLE_MODELS) {
    if (!is.null(fitted[[frame]][[name]])) {
      fits[[frame]][[name]] <- fitted[[frame]][[name]]
      next
    }
    response <- PERIWINKLE_FRAMES[[frame]]
    spec <- periwinkle_spec(name, data, response)
    model_data <- data[, c(response, "log_distance")]
    fits[[frame]][[name]] <- periwinkle_load_fit(frame, name, spec$formula, spec$prior,
      spec$stanvars, data, seed, iter, warmup,
      function() suppressWarnings(suppressMessages(brm(spec$formula,
        data = model_data, prior = spec$prior, stanvars = spec$stanvars,
        chains = chains, cores = chains, iter = iter, warmup = warmup, seed = seed,
        backend = "cmdstanr", refresh = 0, silent = 2))))
  }
  fits
}
