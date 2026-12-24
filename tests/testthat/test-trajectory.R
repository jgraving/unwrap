# The compiled rediscretization must return exactly the R loop's points.

same_points <- function(x, y, step_length, tolerance = 1e-4) {
  ref <- rediscretize_trajectory(x, y, step_length, tolerance, engine = "r", warn = FALSE)
  fast <- rediscretize_trajectory(x, y, step_length, tolerance, engine = "cpp", warn = FALSE)
  expect_identical(fast, ref)
}

test_that("the compiled engine matches the R loop exactly", {
  skip_if_not_installed("Rcpp")
  skip_on_cran()
  set.seed(1)
  for (rep in 1:24) {
    k <- sample(c(2, 3, 10, 60, 300), 1)
    kind <- rep %% 4
    if (kind == 0) { x <- cumsum(rnorm(k, 0.002, 0.01)); y <- cumsum(rnorm(k, 0, 0.01)) }
    if (kind == 1) {          # loops back over itself
      th <- seq(0, 6 * pi, length.out = k)
      x <- 0.1 * cos(th); y <- 0.1 * sin(th)
    }
    if (kind == 2) {          # repeated points and zero-length segments
      x <- round(cumsum(rnorm(k, 0, 0.01)), 3); y <- round(cumsum(rnorm(k, 0, 0.01)), 3)
      x[sample(k, k %/% 3)] <- x[1]
    }
    if (kind == 3) {          # a square, axis-aligned segments
      x <- rep(c(0, 0.05, 0.05, 0), length.out = k)
      y <- rep(c(0, 0, 0.05, 0.05), length.out = k)
    }
    for (step_length in c(0.004, 0.024, 0.05)) same_points(x, y, step_length)
  }
  same_points(c(0, 0, 0.1), c(0, 0, 0), 0.02)
  same_points(c(1, 1), c(2, 2), 0.02)
})

test_that("rediscretize_trajectory keeps the first point and steps near the step length", {
  path <- rediscretize_trajectory(c(0, 1), c(0, 0), 0.24)
  expect_identical(path$X[1], 0)
  expect_equal(diff(path$X), rep(0.24, 4), tolerance = 1e-4)
  expect_identical(nrow(rediscretize_trajectory(0, 0, 0.24)), 1L)
})
