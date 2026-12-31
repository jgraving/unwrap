# Circular regression: calculations on the fits. R version of
# notebooks/circular_regression/posthoc.py. Sourced by
# circular_regression.ipynb after the package (R/).

# "mean [low, high]" as text.
interval_text <- function(values, digits, unit = "") {
  v <- gsub("-", "\u2212", sprintf("%.*f%s", digits, values, unit))
  sprintf("%s [%s, %s]", v[1], v[2], v[3])
}

# One row of estimates_table(): the posterior mean and 90% HDI of `draws`, and
# the true value (NULL: it changes with the cue). `kind` is "direction"
# (radians, summarized on the circle, shown in degrees), "rotation" (radians,
# shown in degrees) or "number".
estimate_row <- function(description, draws, truth, kind, name, prob = 0.90) {
  draws <- as.numeric(draws)
  values <- if (kind == "direction") {
    center <- circular_mean(draws)
    wrap_pi(c(center, center + as.numeric(linear_hdi(wrap_pi(draws - center), prob = prob))))
  } else c(mean(draws), as.numeric(linear_hdi(draws, prob = prob)))
  number <- kind == "number"
  factor <- if (number) 1 else 180 / pi
  digits <- if (number) 2 else 0
  unit <- if (number) "" else "\u00b0"
  data.frame("Parameter" = description,
    "Estimate [90% HDI]" = interval_text(values * factor, digits, unit),
    "True value" = if (is.null(truth)) "changes with the cue" else
      gsub("-", "\u2212", sprintf("%.*f%s", digits, truth * factor, unit)),
    "Name in the code" = name, check.names = FALSE)
}

estimates_table <- function(...) do.call(rbind, list(...))

# Observed mean direction and mean resultant length per cue strength.
observed_table <- function(data) {
  do.call(rbind, lapply(split(data, data$x), function(rows)
    data.frame("Cue strength, x" = rows$x[1], "Animals" = nrow(rows),
      "Mean direction (\u00b0)" = round(circular_mean(rows$y) * 180 / pi),
      "Mean resultant length" = round(Mod(mean(exp(1i * rows$y))), 2),
      check.names = FALSE, row.names = NULL))) |> `rownames<-`(NULL)
}

# Mean over the posterior draws of the von Mises density at `theta`, and its
# pointwise 90% HDI. `mu` and `kappa` hold one value per draw.
# `kernel` smooths each density with a von Mises kernel of this concentration, for a
# comparison with a kernel density of the data (`kernel_density`), which is wider than
# the distribution of the data.
predictive_density <- function(theta, mu, kappa, prob = 0.90, kernel = NULL) {
  density <- if (is.null(kernel)) sapply(theta, function(t) vonmises_pdf(t, mu, kappa)) else {
    around <- seq(-pi, pi, length.out = 181)[-181]
    weights <- sapply(theta, function(t) vonmises_pdf(around, t, kernel)) * 2 * pi / length(around)
    sapply(around, function(a) vonmises_pdf(a, mu, kappa)) %*% weights
  }
  hdi <- apply(density, 2, function(d) as.numeric(linear_hdi(d, prob = prob)))
  data.frame(theta = theta, mean = colMeans(density), low = hdi[1, ], high = hdi[2, ])
}

# Kernel density of the angles `y` at `theta`, with von Mises kernels.
kernel_density <- function(y, theta, kernel)
  vapply(theta, function(t) mean(vonmises_pdf(t, y, kernel)), numeric(1))

# Mean vectors (complex) of simulated groups of `n_animals` headings, one row
# per replicate and one column per cue strength. `pred` holds draws x cue
# strengths of mu and kappa. Each replicate uses one posterior draw for all cue
# strengths. `sample_headings(n, mu, kappa)` draws the headings.
replicated_vectors <- function(pred, n_animals, sample_headings, n_replicates = 400, seed = 0) {
  set.seed(seed)
  chosen <- sample.int(nrow(pred$mu), n_replicates)
  sapply(seq_len(ncol(pred$mu)), function(j) vapply(chosen, function(d)
    mean(exp(1i * sample_headings(n_animals, pred$mu[d, j], pred$kappa[d, j]))), complex(1)))
}

# Pointwise ELPD of a fit (PSIS-LOO) and the largest Pareto k.
pointwise_elpd <- function(fit) {
  result <- loo::loo(fit)
  list(elpd = result$pointwise[, "elpd_loo"], pareto_k_max = max(result$diagnostics$pareto_k))
}

# Difference between two pointwise ELPDs, summed within each level of `by`,
# with the standard error of the sum.
elpd_difference <- function(elpd, reference, by = rep(1, length(elpd))) {
  d <- elpd - reference
  data.frame(x = sort(unique(by)), delta_elpd = as.numeric(tapply(d, by, sum)),
             se_delta = as.numeric(tapply(d, by, function(v) sqrt(length(v) * var(v)))))
}
