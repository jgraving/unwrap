# The onset of directed flight of the bat notebook (notebooks_r/bat_homing/posthoc.R),
# with the cases of tests/test_bats_flight_directedness.py. The notebook helpers are not
# part of the package, so the test runs from a source checkout only.

bat_posthoc <- function() {
  path <- testthat::test_path("..", "..", "notebooks_r", "bat_homing", "posthoc.R")
  testthat::skip_if_not(file.exists(path), "notebook helpers not in this checkout")
  env <- new.env(parent = globalenv())
  sys.source(path, envir = env)
  env
}

test_that("onset_probability matches the likelihood of each split", {
  ph <- bat_posthoc()
  set.seed(1)
  log_ratio <- matrix(rnorm(24), 8, 3)
  usable <- replace(rep(TRUE, 8), 5, FALSE)
  # Undirected steps have a log ratio of 0.
  likelihood <- rbind(t(sapply(1:8, function(t) sapply(1:3, function(s) {
    after <- t:8
    usable[t] * exp(sum(log_ratio[after[usable[after]], s]))
  }))), 1)
  expected <- rowMeans(sweep(likelihood, 2, colSums(likelihood), "/"))
  expect_equal(ph$onset_probability(log_ratio, usable), expected)
})

test_that("the onset follows the lowest point of the running sum", {
  ph <- bat_posthoc()
  log_ratio <- matrix(rep(c(rep(-2, 10), rep(1, 20)), 5), 30, 5)
  probability <- ph$onset_probability(log_ratio, rep(TRUE, 30))
  expect_equal(which.max(probability), 11L)
  expect_equal(ph$onset_peaks(probability)$step, 11L)
  never <- ph$onset_probability(matrix(-1, 30, 5), rep(TRUE, 30))
  expect_equal(nrow(ph$onset_peaks(never)), 0L)
})

test_that("onset_peaks gives each peak its part of the region", {
  ph <- bat_posthoc()
  one <- ph$onset_peaks(c(0.05, 0, 0.3, 0.6, 0.05, 0))
  expect_equal(unlist(one[c("step", "first", "last")], use.names = FALSE), c(4, 3, 4))
  expect_equal(one$probability, 0.9)
  probability <- c(0.1, 0.15, 0.01, 0.01, 0.2, 0.03, 0.5)
  two <- ph$onset_peaks(probability, min_gap = 2L)
  expect_equal(two$step, c(2, 5))
  expect_equal(two$first, c(1, 5))
  expect_equal(two$last, c(2, 5))
  expect_equal(two$probability, c(0.5, 0.4))
  close <- ph$onset_peaks(probability, min_gap = 3L)
  expect_equal(unlist(close[c("step", "first", "last")], use.names = FALSE), c(5, 1, 5))
})
