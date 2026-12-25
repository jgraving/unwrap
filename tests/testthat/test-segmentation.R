test_that("find_segments finds runs of supported steps", {
  support <- c(1, 1, 1, 0, 1, 1, 1, 1, 0, 0, 1, 1, 1, 1, 1, 1) * 0.9
  segments <- find_segments(support, min_length = 3)
  expect_equal(segments$start, c(1, 5, 11))
  expect_equal(segments$end, c(3, 8, 16))
  expect_equal(segments$length, c(3, 4, 6))
  expect_equal(segments$at_start, c(TRUE, FALSE, FALSE))
  expect_equal(nrow(find_segments(support, min_length = 7)), 0)
  expect_equal(nrow(find_segments(numeric(0))), 0)
})

test_that("a gap, missing support and another group end a segment", {
  gap <- replace(logical(8), 4, TRUE)
  expect_equal(find_segments(rep(1, 8), gap_before = gap, min_length = 2)$start, c(1, 4))
  expect_equal(find_segments(replace(rep(1, 8), 4, NA), min_length = 2)$start, c(1, 5))
  turns <- find_segments(rep(1, 8), group = rep(c("b", "a"), 4), min_length = 4,
                      average = list(row = 1:8))
  expect_equal(turns$group, c("b", "a"))
  expect_equal(turns$length, c(4, 4))
  expect_equal(turns$row, c(4, 5))
})

test_that("first_segment gives the first run in each draw", {
  supported <- cbind(c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE), rep(FALSE, 6))
  expect_equal(first_segment(supported, 3), c(4L, NA))
  expect_equal(summarize_first_segment(c(4L, NA)),
               list(probability = 0.5, median = 4L, lo = 4L, hi = 4L))
  expect_error(first_segment(supported * 0.7), "TRUE and FALSE")
})

test_that("smooth_scores averages the recent steps", {
  scores <- c(0.2, 0.8, 0.8, 0.8)
  expect_equal(smooth_scores(scores, window = 1), scores)
  decay <- 1 - 2 / (1 + sqrt(4))
  expect_equal(smooth_scores(scores, window = 4)[2], (0.8 + decay * 0.2) / (1 + decay))
  expect_equal(smooth_scores(scores, gap_before = c(FALSE, TRUE, FALSE, FALSE), window = 4),
               scores)
  expect_error(smooth_scores(scores, window = 0), "at least 1")
})
