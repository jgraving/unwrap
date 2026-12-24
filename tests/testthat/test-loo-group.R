test_that("without group effects the group log-likelihood is the sum", {
  set.seed(1)
  n <- 12
  S <- 5
  y <- runif(n, -pi, pi)
  group <- rep(c("a", "b", "c"), each = 4)
  mu <- matrix(rnorm(S * n, 0, 0.5), S, n)
  eta <- matrix(rnorm(S * n, 1, 0.3), S, n)
  ll <- group_marginal_log_likelihood(y, group, mu, eta)
  expect_equal(dim(ll), c(S, 3L))
  expect_equal(colnames(ll), c("a", "b", "c"))
  pointwise <- vonmises_logpdf(matrix(y, S, n, byrow = TRUE), mu, softplus(eta))
  expected <- t(rowsum(t(pointwise), group))
  expect_equal(unname(ll), unname(expected), tolerance = 1e-10)
})

test_that("a von Mises direction offset integrates in closed form", {
  set.seed(2)
  y <- c(0.2, -0.1, 0.4)
  kb <- 3
  ll <- group_marginal_log_likelihood(y, rep(1, 3), mu = rep(0, 3),
                               eta = rep(inv_softplus(2), 3),
                               direction_kappa = kb)
  integrand <- function(b) vapply(b, function(bi)
    exp(sum(vonmises_logpdf(y, bi, 2)) + vonmises_logpdf(bi, 0, kb)), 0)
  expected <- log(stats::integrate(integrand, -pi, pi)$value)
  expect_equal(unname(ll[1, 1]), expected, tolerance = 1e-6)
})

test_that("adaptive and Gauss-Hermite concentration quadrature agree", {
  set.seed(3)
  n <- 20
  y <- as.numeric(circular::rvonmises(n, circular::circular(0), 3))
  group <- rep(1:4, each = 5)
  mu <- matrix(0, 2, n)
  eta <- matrix(inv_softplus(3), 2, n)
  a <- group_marginal_log_likelihood(y, group, mu, eta, concentration_sigma = 0.5)
  g <- group_marginal_log_likelihood(y, group, mu, eta, concentration_sigma = 0.5,
                              method = "gauss_hermite", n_nodes = 60)
  expect_equal(a, g, tolerance = 1e-4)
})

test_that("loo_group_marginal and compare_group_loo", {
  set.seed(4)
  n <- 40
  S <- 200
  y <- as.numeric(circular::rvonmises(n, circular::circular(0.5), 4))
  group <- rep(1:8, each = 5)
  mu_good <- matrix(rnorm(S, 0.5, 0.05), S, n)
  mu_bad <- matrix(rnorm(S, -1, 0.05), S, n)
  kappa <- matrix(4, S, n)
  good <- loo_group_marginal(y, group, mu_good, kappa = kappa,
                             concentration_sigma = 0.3)
  bad <- loo_group_marginal(y, group, mu_bad, kappa = kappa,
                            concentration_sigma = 0.3)
  expect_named(good$elpd_i, as.character(1:8))
  expect_equal(good$elpd, sum(good$elpd_i))
  expect_type(good$needs_refit, "character")
  expect_error(loo_group_marginal(y, group, mu_good), "exactly one")
  cmp <- compare_group_loo(list(bad = bad, good = good))
  expect_equal(cmp$model, c("good", "bad"))
  expect_equal(cmp$delta_elpd[1], 0)
  expect_lt(cmp$delta_elpd[2], 0)
})

test_that("groups with constant predictors match the per-observation path", {
  set.seed(5)
  n_g <- c(4, 30, 9)
  n <- sum(n_g)
  S <- 6
  group <- rep(c("a", "b", "c"), n_g)
  y <- as.numeric(circular::rvonmises(n, circular::circular(0.4), 3))
  y[group == "c"] <- y[group == "c"] + pi            # a group heading the wrong way
  codes <- match(group, c("a", "b", "c"))
  mu <- matrix(rnorm(S * 3, 0.4, 0.2), S, 3)[, codes]
  eta <- matrix(rnorm(S * 3, 1.5, 0.3), S, 3)[, codes]
  sd_a <- runif(S, 0.3, 1)
  kb <- runif(S, 2, 6)
  # A fourth group whose predictors vary within it forces every group
  # through the per-observation sums; the others must not change.
  y2 <- c(y, 0.1, -0.2, 0.3)
  group2 <- c(group, rep("d", 3))
  mu2 <- cbind(mu, matrix(rnorm(S * 3, 0.4, 0.2), S, 3))
  eta2 <- cbind(eta, matrix(rnorm(S * 3, 1.5, 0.3), S, 3))
  for (args in list(list(concentration_sigma = sd_a),
                    list(concentration_sigma = sd_a, direction_kappa = kb),
                    list(concentration_sigma = sd_a, method = "gauss_hermite",
                         n_nodes = 30))) {
    a <- do.call(group_marginal_log_likelihood, c(list(y, group, mu, eta), args))
    b <- do.call(group_marginal_log_likelihood, c(list(y2, group2, mu2, eta2), args))
    expect_equal(a, b[, c("a", "b", "c")], tolerance = 1e-6)
  }
})

test_that("draws run in parallel give the same result", {
  skip_on_os("windows")
  set.seed(6)
  n <- 30
  S <- 40
  y <- as.numeric(circular::rvonmises(n, circular::circular(0), 2))
  group <- rep(1:6, each = 5)
  mu <- matrix(rnorm(S * n, 0, 0.3), S, n)
  eta <- matrix(rnorm(S * n, 1, 0.3), S, n)
  a <- group_marginal_log_likelihood(y, group, mu, eta, concentration_sigma = 0.5,
                              chunk = 8)
  b <- group_marginal_log_likelihood(y, group, mu, eta, concentration_sigma = 0.5,
                              chunk = 8, cores = 2)
  expect_equal(a, b)
})

test_that("a parallel worker that returns nothing is an error", {
  skip_on_os("windows")
  set.seed(7)
  n <- 30
  S <- 40
  y <- runif(n, -pi, pi)
  group <- rep(1:6, each = 5)
  mu <- matrix(rnorm(S * n, 0, 0.3), S, n)
  eta <- matrix(rnorm(S * n, 1, 0.3), S, n)
  # mclapply gives NULL (with a warning) for a worker that was killed.
  local_mocked_bindings(
    mclapply = function(X, FUN, ...) {
      out <- lapply(X, FUN)
      out[2] <- list(NULL)
      out
    },
    .package = "parallel")
  expect_error(
    group_marginal_log_likelihood(y, group, mu, eta, concentration_sigma = 0.5,
                           chunk = 8, cores = 2),
    "returned no result")
})

test_that("the qmc rule agrees with adaptive Gauss-Hermite on several effects", {
  set.seed(7)
  n <- 60
  group <- rep(1:4, each = 15)
  x1 <- rnorm(n)
  x2 <- rbinom(n, 1, 0.5)
  y <- as.numeric(circular::rvonmises(n, circular::circular(0), 4))
  S <- 3
  mu <- matrix(rnorm(S * n, 0, 0.05), S, n)
  eta <- matrix(log(3), S, n)
  slopes <- list(list(sigma = rep(0.5, S), x = x1), list(sigma = rep(0.7, S), x = x2))
  ll <- function(...) group_marginal_log_likelihood(y, group, mu, eta, direction_kappa = 20,
                                             concentration_sigma = 0.8,
                                             concentration_slopes = slopes,
                                             kappa_link = exp, ...)
  gh <- ll(n_nodes = 15)
  q <- ll(rule = "qmc")
  expect_equal(dim(q), dim(gh))
  expect_lt(max(abs(q - gh)), 0.02)
})

test_that("scrambled Sobol points are balanced and leave the random stream alone", {
  set.seed(1)
  before <- runif(1)
  set.seed(1)
  p <- sobol_points(256, 4, seed = 3)
  expect_equal(runif(1), before)
  expect_equal(dim(p), c(256L, 4L))
  expect_true(all(p >= 0 & p < 1))
  # Each coordinate has exactly one point in each of 256 equal bins.
  for (j in 1:4) expect_true(all(tabulate(floor(p[, j] * 256) + 1, 256) == 1))
})

test_that("a Normal direction offset is exact for groups with many headings", {
  set.seed(8)
  n <- 100
  group <- rep(1:4, each = n)
  offset <- c(-2.5, -0.6, 0.8, 2.9)
  y <- wrap_pi(offset[group] + rnorm(4 * n, 0, 0.36))
  eta <- inv_softplus(8)
  sd_a <- 0.7
  b <- seq(-pi, pi, length.out = 3001)[-1]
  a <- seq(-30, 30, length.out = 6001) * sd_a      # two groups lie 13 SDs out
  for (sd_b in c(0.05, 0.5, 1.2, 4)) {
    log_b <- log(rowSums(sapply(-8:8, function(turn) dnorm(b + 2 * pi * turn, 0, sd_b)))) +
      log(b[2] - b[1])
    ll <- group_marginal_log_likelihood(y, group, rep(0, 4 * n), rep(eta, 4 * n),
                                        direction_sigma = sd_b)
    both <- group_marginal_log_likelihood(y, group, rep(0, 4 * n), rep(eta, 4 * n),
                                          direction_sigma = sd_b, concentration_sigma = sd_a)
    log_sum <- function(x) max(x) + log(sum(exp(x - max(x))))
    for (g in 1:4) {
      C <- sum(cos(y[group == g]))
      S <- sum(sin(y[group == g]))
      at <- function(k) log_sum(k * (C * cos(b) + S * sin(b)) + log_b) -
        n * (log(2 * pi) + log_i0(k))
      expect_equal(ll[[1, g]], at(8), tolerance = 1e-8)
      expected <- log_sum(vapply(softplus(eta + a), at, 0) + dnorm(a, 0, sd_a, log = TRUE)) +
        log(a[2] - a[1])
      expect_equal(both[[1, g]], expected, tolerance = 1e-7)
    }
  }
})

test_that("kappa is converted with the inverse of its link", {
  y <- c(0.2, -0.1, 0.4, 1, 2, 3)
  group <- rep(1:2, each = 3)
  mu <- matrix(rnorm(300, 0, 0.1), 50, 6)
  kappa <- matrix(runif(50, 1, 4), 50, 6)
  score <- function(...) suppressWarnings(
    loo_group_marginal(y, group, mu, ..., direction_kappa = 3, concentration_sigma = 0.3))
  expect_equal(score(kappa = kappa, kappa_link = exp)$log_lik,
               score(eta = log(kappa), kappa_link = exp)$log_lik)
  expect_equal(score(kappa = kappa)$log_lik, score(eta = inv_softplus(kappa))$log_lik)
  expect_error(score(kappa = kappa, kappa_link = sqrt), "give eta")
})
