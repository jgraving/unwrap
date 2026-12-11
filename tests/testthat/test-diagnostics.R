chains_at_seam <- function(n = 1000) {
  set.seed(42)
  # Four chains on the same direction (pi), two of them 2*pi lower.
  draws <- matrix(rnorm(4 * n, pi, 0.1), n, 4)
  draws[, 3:4] <- draws[, 3:4] - 2 * pi
  draws
}

test_that("circular R-hat treats chains 2*pi apart as agreeing", {
  x <- chains_at_seam()
  expect_lt(circular_rhat(x), 1.01)
  expect_equal(Rhat_unwrap(x), circular_rhat(x))
  expect_lt(Rhat_unwrap(x, method = "median"), 1.01)
  expect_gt(posterior::rhat(x), 1.5)
  expect_error(Rhat_unwrap(x, method = "nope"), "method must be")
})

test_that("circular R-hat still catches chains that disagree", {
  set.seed(1)
  x <- cbind(rnorm(500, 0, 0.1), rnorm(500, 1, 0.1))
  expect_gt(circular_rhat(x), 1.5)
})

test_that("circular MCSE is small and positive", {
  m <- circular_mcse(chains_at_seam())
  expect_gt(m, 0)
  expect_lt(m, 0.01)
})

nuts_params_frame <- function(divergent) {
  # The long format of brms::nuts_params(): one row per chain, iteration
  # and sampler parameter.
  n <- length(divergent)
  data.frame(
    Chain = rep(rep(1:2, each = n / 2), 2),
    Iteration = rep(rep(seq_len(n / 2), 2), 2),
    Parameter = factor(rep(c("accept_stat__", "divergent__"), each = n)),
    Value = c(runif(n), divergent))
}

test_that("count_divergences sums the divergent__ sampler flag", {
  set.seed(1)
  expect_equal(count_divergences(nuts_params_frame(c(0, 1, 0, 0, 1, 1))), 3)
  expect_equal(count_divergences(nuts_params_frame(rep(0, 8))), 0)
})

test_that("count_divergences is NA, not zero, without sampler parameters", {
  expect_true(is.na(count_divergences(list())))
  expect_true(is.na(count_divergences(
    data.frame(Parameter = "accept_stat__", Value = 0.9))))
})
