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
