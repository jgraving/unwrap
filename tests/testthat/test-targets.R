degrees <- function(angle) (angle * 180 / pi + 179.999) %% 360 - 179.999
box <- function(left, low, right, high) {
  sf::st_polygon(list(cbind(c(left, right, right, left, left), c(low, low, high, high, low))))
}
methods <- c("harmonic", "smoothed_distance", "average", "nearest")

test_that("direction_to_point gives directions, bearings and distances", {
  out <- direction_to_point(c(0, 0, 3, NA), c(0, 5, 4, 0), c(3, 4))
  expect_equal(out$distance, c(5, sqrt(10), 0, NA))
  expect_equal(out$direction[1:2], atan2(c(4, -1), c(3, 3)))
  expect_equal(out$bearing[1:2], atan2(c(3, 3), c(4, -1)))
  expect_true(all(is.na(out[3:4, c("dx", "dy", "direction", "bearing")])))
  each <- direction_to_point(c(0, 0), c(0, 0), list(c(1, 0), c(0, 2)))
  expect_equal(degrees(each$direction), c(0, 90))
})

test_that("every method points at a square from the middle of its sides", {
  skip_if_not_installed("sf")
  skip_if_not_installed("Matrix")
  lake <- sf::st_sfc(box(-205, -205, 205, 205))
  x <- c(0, -900, 0, 900)
  y <- c(-900, 0, 900, 0)
  for (method in methods) {
    out <- direction_to_area(x, y, direction_field(lake, x, y, method, resolution = 10))
    expect_equal(degrees(out$bearing), c(0, 90, 180, -90), tolerance = 1e-5, info = method)
    expect_equal(degrees(out$direction), c(90, 0, -90, 180), tolerance = 1e-5, info = method)
    expect_equal(out$distance, rep(695, 4), info = method)
    expect_equal(out$distance_along, rep(695, 4), info = method)
  }
})

test_that("the methods weigh the parts of an area differently", {
  skip_if_not_installed("sf")
  lake <- sf::st_sfc(box(35, -5, 45, 5), box(-5, 195, 5, 205))
  average <- direction_field(lake, 0, 0, "average", resolution = 20)
  expect_equal(degrees(direction_to_area(0, 0, average)$bearing), 45)
  lake <- sf::st_sfc(box(300, -50, 400, 50), box(-50, 600, 50, 700))
  for (method in c("nearest", "smoothed_distance")) {
    target <- direction_field(lake, 0, 0, method, resolution = 5)
    expect_lt(abs(degrees(direction_to_area(0, 0, target)$direction)), 0.5)
  }
})

test_that("positions in the area, outside the grid and missing", {
  skip_if_not_installed("sf")
  skip_if_not_installed("Matrix")
  lake <- sf::st_sfc(box(0, 0, 100, 100))
  for (method in methods) {
    out <- direction_to_area(30, 40, direction_field(lake, -200, 50, method, resolution = 2))
    expect_equal(out$distance_along, 0, info = method)
    expect_equal(out$distance, 30, info = method)
    expect_equal(is.na(out$dx), method != "average", info = method)
  }
  target <- direction_field(lake, -200, 50, resolution = 5)
  out <- direction_to_area(c(NA, 5000, -200), c(0, 0, 50), target)
  expect_equal(is.na(out$dx), c(TRUE, TRUE, FALSE))
  expect_equal(is.na(out$distance), c(TRUE, FALSE, FALSE))
  expect_named(direction_to_area(-200, 50, target, distance = FALSE),
               c("dx", "dy", "direction", "bearing"))
})

test_that("distance_to_cells is the distance to the nearest cell inside", {
  set.seed(1)
  inside <- matrix(runif(20 * 13) < 0.03, 20, 13)
  inside[4, 9] <- TRUE
  cells <- which(inside, arr.ind = TRUE)
  expected <- outer(1:20, 1:13, Vectorize(function(i, j) {
    min(sqrt((cells[, 1] - i)^2 + (cells[, 2] - j)^2))
  }))
  expect_equal(distance_to_cells(inside), expected)
})

test_that("wrong input stops", {
  skip_if_not_installed("sf")
  lake <- sf::st_sfc(box(0, 0, 100, 100))
  expect_error(direction_field(lake, 0, 0), "resolution")
  expect_error(direction_field(lake, 0, 0, "closest", resolution = 5), "arg")
  expect_error(direction_field(sf::st_sfc(box(0, 0, 1, 1), crs = 4326), 0, 0, "nearest"),
               "projected")
})
