test_that("rediscretize_trajectory keeps the first point and steps near the step length", {
  path <- rediscretize_trajectory(c(0, 1), c(0, 0), 0.24)
  expect_identical(path$X[1], 0)
  expect_equal(diff(path$X), rep(0.24, 4), tolerance = 1e-4)
  expect_identical(nrow(rediscretize_trajectory(0, 0, 0.24)), 1L)
})

test_that("a large loop is walked, not skipped", {
  # A circle of radius 1 that starts and ends near the origin, then a straight
  # line back out past the start.
  angle <- seq(0, 2 * pi, length.out = 2000)
  x <- c(sin(angle), seq(0, 2, length.out = 500))
  y <- c(1 - cos(angle), rep(0, 500))
  path <- rediscretize_trajectory(x, y, 0.5, return_index = TRUE)
  steps <- sqrt(diff(path$X)^2 + diff(path$Y)^2)
  expect_true(all(steps >= 0.5 & steps <= 0.5 + 1e-3))
  expect_gt(max(path$Y), 1.7)
  expect_true(all(diff(path$index) > 0))
  # chunked search: the same points for any chunk
  dense <- densely_interpolate(x, y, 5e-4)
  expect_identical(first_crossings(dense$x, dense$y, 0.5, chunk = 7L),
                   first_crossings(dense$x, dense$y, 0.5))
})

test_that("the index is the recorded position nearest to each point", {
  x <- seq(0, 1, by = 0.01)
  path <- rediscretize_trajectory(x, 0 * x, 0.1, tolerance = 1e-3, return_index = TRUE)
  expect_identical(path$index[1], 1L)
  expect_true(all(abs(x[path$index] - path$X) <= 0.006))
  # standing still for 50 samples
  x <- c(seq(0, 1, length.out = 11), rep(1, 50), seq(1.1, 2, length.out = 10))
  path <- rediscretize_trajectory(x, 0 * x, 0.5, tolerance = 1e-3, return_index = TRUE)
  expect_equal(path$X, c(0, 0.5, 1, 1.5, 2), tolerance = 2e-3)
  expect_gte(path$index[4], 61L)
})
