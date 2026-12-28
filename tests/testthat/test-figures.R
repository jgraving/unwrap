test_that("palette_png keeps a few-colour figure exactly and shrinks it", {
  skip_if_not_installed("png")
  file <- tempfile(fileext = ".png")
  on.exit(unlink(file))
  # a white figure with a dark line and a blue band: few distinct colours
  img <- array(1, c(60, 80, 3))
  img[30, , ] <- 0.2
  img[10:20, 20:60, 1] <- 0.18
  img[10:20, 20:60, 2] <- 0.39
  img[10:20, 20:60, 3] <- 0.68
  png::writePNG(img, file)
  palette_png(file)
  bytes <- readBin(file, "raw", 64)
  expect_identical(bytes[26], as.raw(3L))          # colour type 3: indexed
  back <- png::readPNG(file)
  expect_identical(dim(back), dim(img))
  expect_lt(max(abs(back - round(img * 255) / 255)), 1e-9)
})

test_that("palette_png maps many colours to their nearest palette entry", {
  skip_if_not_installed("png")
  file <- tempfile(fileext = ".png")
  on.exit(unlink(file))
  set.seed(1)
  img <- array(runif(40 * 50 * 3), c(40, 50, 3))
  png::writePNG(img, file)
  palette_png(file)
  back <- png::readPNG(file)
  expect_identical(dim(back), dim(img))
  expect_lte(length(unique(as.vector(back[, , 1] * 255 * 65536 +
                                     back[, , 2] * 255 * 256 + back[, , 3] * 255))), 256)
  expect_lt(mean(abs(back - img)), 0.15)
})

test_that("palette_png keeps the rare colours of a gradient", {
  skip_if_not_installed("png")
  file <- tempfile(fileext = ".png")
  on.exit(unlink(file))
  # 300 rows of one dark colour each, and a colour bar in the first 10 rows
  set.seed(1)
  img <- array(runif(300 * 3, 0, 0.3)[rep(1:300, 100) + rep(0:2 * 300, each = 30000)], c(300, 100, 3))
  bar <- cbind(seq(0, 1, length.out = 100), 0.2, 0.9)
  for (row in 1:10) img[row, , ] <- bar
  png::writePNG(img, file)
  palette_png(file)
  expect_lt(max(abs(png::readPNG(file)[1, , ] - bar)), 0.1)
})

test_that("trace_plot centres angles and reads fits and data frames", {
  skip_if_not_installed("ggplot2")
  draws <- array(c(rep(c(3.1, -3.1), 50), rnorm(100, 5)), c(50, 2, 2),
                 dimnames = list(NULL, NULL, c("angle", "slope")))
  p <- trace_plot(posterior::as_draws_array(draws), c("angle", "slope"), "angle")
  expect_lt(max(abs(p$data$value[p$data$parameter == "angle"])), 0.1)
  expect_gt(min(p$data$value[p$data$parameter == "slope"]), 1)
  frame <- posterior::as_draws_df(posterior::as_draws_array(draws))
  expect_equal(trace_plot(frame, "slope")$data$value, as.numeric(draws[, , "slope"]))
})
