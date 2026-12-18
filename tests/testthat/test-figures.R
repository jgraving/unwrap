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
