# Classical circular tests: the tests that the R package circular does not have,
# and the table of results. R version of notebooks/classical_tests/classical.py.
# Angles are in radians. Sourced by classical_tests.ipynb.

# Confidence interval of the mean direction, c(mean, low, high) (Zar 2010). The
# one-sample test of the mean direction rejects a direction outside it.
mean_direction_interval <- function(y, level = 0.90) {
  n <- length(y)
  r <- resultant_length(y)
  threshold <- qchisq(level, 1)
  if (r <= sqrt(threshold / (2 * n)))
    stop("The headings are too dispersed for a confidence interval.")
  t <- if (r < 0.9) sqrt(2 * n * (2 * (n * r)^2 - n * threshold) / (4 * n - threshold)) else
    sqrt(n^2 - (n^2 - (n * r)^2) * exp(threshold / n))
  circular_mean(y) + c(0, -1, 1) * acos(t / (n * r))
}

# Is the average of these vectors zero? `vectors` are complex, one per
# individual, such as its mean vector.
hotelling_test <- function(vectors) {
  xy <- cbind(Re(vectors), Im(vectors))
  n <- nrow(xy)
  t2 <- n * drop(colMeans(xy) %*% solve(cov(xy), colMeans(xy)))
  f <- (n - 2) / (2 * (n - 1)) * t2
  list(statistic = f, p.value = pf(f, 2, n - 2, lower.tail = FALSE))
}

# Correlation between a direction and a number.
circular_linear_correlation <- function(y, x) {
  xc <- cor(x, cos(y)); xs <- cor(x, sin(y)); cs <- cor(cos(y), sin(y))
  rho2 <- (xc^2 + xs^2 - 2 * xc * xs * cs) / (1 - cs^2)
  list(statistic = sqrt(rho2), p.value = pchisq(length(y) * rho2, 2, lower.tail = FALSE))
}

# P-value of Watson's two-sample U2 test, from its asymptotic distribution.
# watson.two.test of the package circular gives only a range.
watson_u2_p <- function(u2) {
  k <- 1:50
  min(max(2 * sum((-1)^(k - 1) * exp(-2 * (k * pi)^2 * u2)), 0), 1)
}

# Range of the p-value of Rao's spacing test, from the critical values that the
# package circular has. `statistic` is in degrees.
rao_spacing_p <- function(statistic, n) {
  printed <- capture.output(print(structure(list(statistic = statistic, alpha = 0, n = n),
                                            class = "rao.spacing.test")))
  p <- grep("P-value", printed, value = TRUE)
  gsub("[[:space:]]+", " ", trimws(sub("P-value", "", p)))
}

# One row of results_table(). `p` is a number, or text for a range.
test_row <- function(name, statistic, p) {
  data.frame(Test = name, Statistic = round(as.numeric(statistic), 2),
    p = if (is.character(p)) p else if (p < 0.001) "< 0.001" else sprintf("%.3f", p))
}

results_table <- function(...) do.call(rbind, list(...))
