# Zebra escape: calculations on the fitted models.
#
# Sourced by notebooks_r/zebra_group_escape/zebra_group_escape.ipynb after
# data.R. R version of parts of notebooks/zebra_group_escape/posthoc.py. The
# functions for the models with a previous heading are in consensus.R.

zebra_divergences <- function(fit) {
  np <- brms::nuts_params(fit)
  sum(np$Value[np$Parameter == "divergent__"])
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
# step before or after the approach has no standard deviation there and is left out.
# `population` compares bins of alignment with zebras drawn from the population, and
# `individual` each zebra with simulated headings of the same zebra, before and after the approach.
zebra_ppc_tables <- function(data, population, individual, n_bins = 8L, prob = 0.9) {
  edges <- quantile(data$NeighborAlignment_R, seq(0, 1, length.out = n_bins + 1L), names = FALSE)
  bin <- findInterval(data$NeighborAlignment_R, edges[2:n_bins]) + 1L
  check <- function(simulated, labels) {
    rows <- split(seq_len(nrow(data)), labels[ncol(labels):1], drop = TRUE)
    rows <- rows[lengths(rows) > 1L]
    do.call(rbind, unname(lapply(rows, function(i) data.frame(
      labels[i[1], , drop = FALSE], alignment = mean(data$NeighborAlignment_R[i]), n = length(i),
      observed = row_circular_sd(t(data$RelativeHeading[i])),
      as.list(interval_row(row_circular_sd(simulated[, i, drop = FALSE]), prob = prob)),
      row.names = NULL))))
  }
  approach <- c("before", "after")[data$Approach + 1L]
  list(population = check(population, data.frame(bin = bin, approach = approach)),
       individual = check(individual,
         data.frame(Individual = as.character(data$Individual), approach = approach)))
}

# Von Mises density (per radian) at heading 0, the neighbor direction: the
# package's vonmises_pdf (as window_density in
# notebooks/zebra_group_escape/consensus_results.py).
density_at_neighbor_direction <- function(mu, kappa) vonmises_pdf(0, mu, kappa)

# The predictive densities and its direct effect,
# printed: the direct effect is the mean of the approach switched on with the
# mediators at their pre-approach values and at their post-approach values.
zebra_direct_effect_summary <- function(decomposition) {
  R_lv <- setNames(decomposition$R$mean, decomposition$R$state)
  direct <- decomposition$contrib$mean[decomposition$contrib$factor == "Direct"]
  at_pre <- unname(R_lv["direct"] - R_lv["before"])
  cat(sprintf("pre-approach %.3f -> post-approach %.3f (density per radian)\n",
              R_lv["before"], R_lv["after"]))
  cat(sprintf(paste("direct effect: %+.3f with the mediators at pre-approach values,",
                    "%+.3f at post-approach values, mean %+.3f\n"),
              at_pre, 2 * direct - at_pre, direct))
  invisible(NULL)
}
