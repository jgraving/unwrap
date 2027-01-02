# Zebra escape: calculations on the fitted models.
#
# Sourced by notebooks_r/zebra_group_escape/zebra_group_escape.ipynb after
# models.R. R version of parts of notebooks/zebra_group_escape/posthoc.py. The
# functions for the models with a previous heading are in consensus.R.

# The population parameters of "Approach only" in words, each with its mean, 90%
# HDI and name in the model code. The mean directions are in radians, and the
# concentration is on the log scale.
zebra_population_table <- function(fit, prob = 0.9) {
  described <- c(
    b_beta0_Intercept = "Mean direction relative to the neighbors, before the approach",
    b_beta0_Approach = "Mean direction: change with the approach",
    kmu_intercept = "Concentration of the individuals' shifts in mean direction",
    b_kappa_Intercept = "Concentration before the approach",
    b_kappa_Approach = "Concentration: change with the approach",
    sd_Track__kappa_Intercept = "Differences between individuals: concentration (SD)",
    sd_Track__kappa_Approach = "Differences between individuals: change with the approach (SD)")
  d <- posterior::as_draws_df(fit)
  rows <- t(sapply(names(described), function(name)
    interval_row(d[[name]], name %in% c("b_beta0_Intercept", "b_beta0_Approach"), prob)))
  data.frame(parameter = unname(described), round(rows[, c("mean", "low", "high")], 2),
             "name in the code" = names(described), check.names = FALSE, row.names = NULL)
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

# The circular standard deviation in degrees of each row of a matrix of angles.
row_circular_sd <- function(angles)
  sqrt(-2 * log(pmin(Mod(rowMeans(exp(1i * angles))), 1))) * 180 / pi

# Posterior predictive check: the circular standard deviation of the headings relative to
# the neighbor direction, observed and simulated (draws x steps; mean and HDI). The mean
# resultant length R is bounded at 1, and most values after the approach are close to it.
# The circular standard deviation, sqrt(-2 log(R)), has no such bound. A zebra with a single
# step in a period has no standard deviation there and is left out.
# `population` compares bins of alignment with zebras drawn from the population, and
# `individual` each zebra with simulated headings of the same zebra, before and after the approach.
zebra_ppc_tables <- function(data, population, individual, n_bins = 8L, prob = 0.9) {
  edges <- quantile(data$GroupAlignment, seq(0, 1, length.out = n_bins + 1L), names = FALSE)
  bin <- findInterval(data$GroupAlignment, edges[2:n_bins]) + 1L
  check <- function(simulated, labels) {
    rows <- split(seq_len(nrow(data)), labels[ncol(labels):1], drop = TRUE)
    rows <- rows[lengths(rows) > 1L]
    do.call(rbind, unname(lapply(rows, function(i) data.frame(
      labels[i[1], , drop = FALSE], alignment = mean(data$GroupAlignment[i]), n = length(i),
      observed = row_circular_sd(t(data$RelHeading[i])),
      as.list(interval_row(row_circular_sd(simulated[, i, drop = FALSE]), prob = prob)),
      row.names = NULL))))
  }
  condition <- c("pre-approach", "post-approach")[data$Approach + 1L]
  list(population = check(population, data.frame(bin = bin, condition = condition)),
       individual = check(individual,
         data.frame(Track = as.character(data$Track), condition = condition)))
}

# Von Mises density (per radian) at heading 0, the neighbor direction: the
# package's vonmises_pdf (as window_density in
# notebooks/zebra_group_escape/step_terms.py).
zebra_window_density <- function(mu, kappa) vonmises_pdf(0, mu, kappa)

# The predictive densities and its direct effect,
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
