# The same deterministic paths as in tests/test_autocorrelation.py.
wavy_track <- function(phase = 0, n = 4000) {
  s <- (seq_len(n) - 1) * 0.05
  h <- 1.1 * sin(0.9 * s + phase) + 0.8 * sin(0.37 * s^1.1)
  cbind(cumsum(cos(h)), cumsum(sin(h))) * 0.05
}

test_that("step_length_correlation gives Python's correlations", {
  tracks <- list(wavy_track(0), wavy_track(1, 3000), wavy_track(2, 100))
  out <- step_length_correlation(tracks, c(0.5, 2), n_draws = 200)
  expect_equal(out$r, c(0.908371987153, -0.628287973726), tolerance = 1e-9)
  expect_identical(out$individuals, c(2L, 2L))  # the third track is too short
  expect_equal(out$pairs, c(689.4, 128.1))
  expect_identical(out$passes, c(FALSE, TRUE))
  # draws: close to Python's with 2,000 of them
  expect_true(all(abs(out$lo - c(0.898, -0.697)) < 0.03 & abs(out$hi - c(0.918, -0.556)) < 0.03))
  expect_true(all(abs(out$null_lo - c(-0.064, -0.157)) < 0.04))
  expect_true(all(abs(out$null_hi - c(0.060, 0.119)) < 0.04))
})

test_that("crossings lie one step length apart on the path", {
  p <- wavy_track()
  along <- c(0, cumsum(sqrt(rowSums(diff(p)^2))))
  steps <- crossings_from(p[, 1], p[, 2], along, 0.31, 0.7)
  expect_equal(sqrt(rowSums(diff(steps[, 1:2])^2)), rep(0.7, nrow(steps) - 1L))
  expect_equal(steps[, 1], stats::approx(along, p[, 1], steps[, 3])$y)
  expect_equal(steps[, 2], stats::approx(along, p[, 2], steps[, 3])$y)
})

test_that("starts are spread up to the first crossing and pieces stay apart", {
  line <- cbind(seq(0, 10, length.out = 201), 0)
  cut <- turns_from_starts(list(line, line + 5), 1, 4)
  expect_equal(cut$path_length, 20)
  expect_equal(vapply(cut$turns, function(t) t$position[1], numeric(1)), c(1, 1.25, 1.5, 1.75))
  expect_identical(vapply(cut$turns, nrow, integer(1)), c(18L, 16L, 16L, 16L))
  expect_identical(vapply(cut$turns, function(t) sum(t$followed), integer(1)),
                   c(16L, 14L, 14L, 14L))
})

test_that("pieces with a single position are skipped", {
  line <- cbind(seq(0, 10, length.out = 201), 0)
  expect_equal(turns_from_starts(list(line[1, , drop = FALSE], line), 1, 4),
               turns_from_starts(list(line), 1, 4))
})

test_that("individuals without enough turns are left out", {
  out <- step_length_correlation(list(wavy_track(n = 50)), 1, n_draws = 10)
  expect_identical(out$individuals, 0L)
  expect_true(is.na(out$r))
})
