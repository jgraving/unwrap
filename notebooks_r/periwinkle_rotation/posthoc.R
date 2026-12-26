# Periwinkle rotation: calculations on the fitted models. R version of
# notebooks/periwinkle_rotation/posthoc.py. Sourced by
# periwinkle_rotation.ipynb after data.R and models.R.

# The rotated 2arctan fit is expected not to converge (see the notebook).
EXPECTED_NOT_CONVERGED <- "rotated/vm_tan2"

frame_offset <- function(frame) if (frame == "rotated") PERIWINKLE_ROTATION else 0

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

# Posterior predictive density per radian (directions x distances) of a new
# heading in the original frame: the model's density averaged over the draws,
# with the Normal density wrapped onto the circle. The density of one draw is
# a Fourier series in the heading, (1 + 2 sum_n rho_n cos(n (y - mu))) / (2 pi),
# with rho_n = I_n(kappa) / I_0(kappa) for the von Mises and
# exp(-n^2 sigma^2 / 2) for the wrapped Normal distribution, so averaging the
# coefficients over the draws averages the density.
predictive_density <- function(frame, name, fit, distances, directions, n_terms = 40) {
  mu <- mean_direction_draws(frame, name, fit, log1p(distances))
  cf <- coef_draws(fit)
  total <- matrix(1, length(directions), length(distances))
  for (n in seq_len(n_terms)) {
    rho <- if (name == "gaussian") exp(-0.5 * (n * cf$sigma)^2) else
      besselI(cf$kappa, n, TRUE) / besselI(cf$kappa, 0, TRUE)
    moment <- colMeans(rho * exp(-1i * n * mu))
    total <- total + 2 * Re(outer(exp(1i * n * directions), moment))
  }
  total / (2 * pi)
}

# Estimates of the model `name` from the recorded and the rotated headings:
# posterior mean and 90% HDI, with the mean directions rotated back. `fits`
# is periwinkle_load_frames().
estimates_table <- function(fits, name, gate = NULL, distances = c(5, 20, 100)) {
  text <- function(v, digits, unit = "") {
    v <- gsub("-", "\u2212", sprintf("%.*f%s", digits, v, unit))
    sprintf("%s [%s, %s]", v[1], v[2], v[3])
  }
  linear <- function(x) text(c(mean(x), as.numeric(linear_hdi(x, prob = 0.9))), 2)
  spread <- if (name == "gaussian") "sigma" else "kappa"
  columns <- lapply(names(fits), function(frame) {
    if (!is.null(gate) && !converged(gate, frame, name))
      return(rep("did not converge", length(distances) + 2))
    mu <- mean_direction_draws(frame, name, fits[[frame]], log1p(distances))
    cf <- coef_draws(fits[[frame]])
    c(apply(mu, 2, function(draws) {
        center <- circular_mean(draws)
        hdi <- center + as.numeric(linear_hdi(wrap_pi(draws - center), prob = 0.9))
        text(wrap_pi(c(center, hdi)) * 180 / pi, 0, "\u00b0")
      }), linear(cf$slope), linear(cf[[spread]]))
  })
  data.frame(
    "Parameter" = c(sprintf("Mean direction at %d cm", distances),
      if (name == "vm_tan2") "Slope before the link" else "Slope, radians",
      if (name == "gaussian") "Standard deviation, \u03c3 (radians)" else
        "Concentration, \u03ba"),
    "Recorded headings" = columns[[1]], "Rotated headings" = columns[[2]],
    "Name in the code" = c(rep("", length(distances)), "b_log_distance", spread),
    check.names = FALSE)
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

# The model's name on one line, for tables and printed checks.
model_label <- function(name) gsub("\n", " ", unname(PERIWINKLE_LABELS[name]))
HEADINGS <- c(original = "recorded", rotated = "rotated")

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
    cat(sprintf("%s, %s headings: R-hat %.3f (%s), bulk ESS %.0f, tail ESS %.0f, divergences %d: %s\n",
                model_label(g$model), HEADINGS[[g$frame]], g$rhat, g$param, g$ess, g$ess_tail, g$divergences, verdict))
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
# the SE of the paired difference sqrt(n var(d)).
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
