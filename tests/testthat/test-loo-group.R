test_that("without group effects the group log-likelihood is the sum", {
  set.seed(1)
  n <- 12
  S <- 5
  y <- runif(n, -pi, pi)
  group <- rep(c("a", "b", "c"), each = 4)
  mu <- matrix(rnorm(S * n, 0, 0.5), S, n)
  eta <- matrix(rnorm(S * n, 1, 0.3), S, n)
  ll <- group_marginal_log_lik(y, group, mu, eta)
  expect_equal(dim(ll), c(S, 3L))
  expect_equal(colnames(ll), c("a", "b", "c"))
  pointwise <- vm_logpdf(matrix(y, S, n, byrow = TRUE), mu, softplus(eta))
  expected <- t(rowsum(t(pointwise), group))
  expect_equal(unname(ll), unname(expected), tolerance = 1e-10)
})

test_that("a von Mises direction offset integrates in closed form", {
  set.seed(2)
  y <- c(0.2, -0.1, 0.4)
  kb <- 3
  ll <- group_marginal_log_lik(y, rep(1, 3), mu = rep(0, 3),
                               eta = rep(inv_softplus(2), 3),
                               direction_kappa = kb)
  integrand <- function(b) vapply(b, function(bi)
    exp(sum(vm_logpdf(y, bi, 2)) + vm_logpdf(bi, 0, kb)), 0)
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
  a <- group_marginal_log_lik(y, group, mu, eta, concentration_sigma = 0.5)
  g <- group_marginal_log_lik(y, group, mu, eta, concentration_sigma = 0.5,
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
