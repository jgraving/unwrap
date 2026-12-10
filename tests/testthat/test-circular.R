test_that("wrap and mod_circular map to one turn", {
  x <- c(-10, -pi, -1, 0, 1, pi, 10)
  w <- wrap(x)
  expect_true(all(w >= -pi & w < pi))
  expect_equal(cos(w), cos(x))
  expect_equal(sin(w), sin(x))
  m <- mod_circular(x)
  expect_true(all(m > -pi - 1e-12 & m <= pi + 1e-12))
  expect_equal(cos(m), cos(x))
})

test_that("unwrapping keeps a cluster at the seam continuous", {
  x <- c(3.0, 3.1, -3.1, -3.0)
  u <- unwrap_circular(x)
  expect_lt(diff(range(u)), 0.5)
  expect_equal(cos(u), cos(x))
  expect_lt(diff(range(unwrap_circular_median(x))), 0.5)
  expect_lt(diff(range(unwrap_circular_deg(x))), 30)
  expect_equal(Mod360.180(c(190, -270, 360)), c(-170, 90, 0))
})

test_that("circular summaries handle the seam", {
  a <- c(pi - 0.1, -pi + 0.1)
  expect_equal(abs(circ_mean(a)), pi, tolerance = 1e-12)
  expect_equal(resultant(a), cos(0.1), tolerance = 1e-12)
  expect_equal(circ_sd(a), sqrt(-2 * log(cos(0.1))), tolerance = 1e-12)
  expect_equal(resultant(c(0, pi)), 0, tolerance = 1e-12)
})

test_that("A1_safe and inverse_A1 invert each other", {
  for (k in c(0.1, 1, 5, 50, 1e4)) {
    expect_equal(inverse_A1(A1_safe(k)), k, tolerance = 1e-5)
  }
  expect_equal(A1_safe(2), circular::A1(2))
  m <- matrix(1:4, 2)
  expect_equal(dim(A1_safe(m)), c(2L, 2L))
  expect_equal(inverse_A1(0), 0)
  expect_equal(inverse_A1(1), Inf)
})

test_that("softplus and inv_softplus are inverses", {
  x <- c(-5, -1, 0, 0.5, 3, 20)
  expect_equal(inv_softplus(softplus(x)), x, tolerance = 1e-8)
  expect_equal(softplus(0), log(2))
  expect_equal(softplus(1000), 1000)
  expect_equal(softplus(-1000), 0)
})

test_that("vm_logpdf is the von Mises density", {
  y <- seq(-pi, pi, length.out = 7)
  expect_equal(
    vm_logpdf(y, 0.3, 2.5),
    log(as.numeric(circular::dvonmises(circular::circular(y),
                                       circular::circular(0.3), 2.5))),
    tolerance = 1e-10)
  total <- stats::integrate(function(t) exp(vm_logpdf(t, 1, 3)), -pi, pi)
  expect_equal(total$value, 1, tolerance = 1e-8)
  expect_true(is.finite(vm_logpdf(0, 0, 1e5)))
})

test_that("simulate_angles keeps the shape and wraps", {
  set.seed(1)
  mu <- matrix(c(0, 3, -3, 1), 2)
  kappa <- matrix(5, 2, 2)
  sim <- simulate_angles(mu, kappa)
  expect_equal(dim(sim), c(2L, 2L))
  expect_true(all(abs(sim) <= pi))
})

test_that("hdi and interval_row", {
  set.seed(1)
  x <- rnorm(1e4)
  h <- hdi(x, 0.9)
  expect_equal(unname(h), c(-1.645, 1.645), tolerance = 0.05)
  r <- interval_row(c(pi - 0.05, -pi + 0.05, pi - 0.1, -pi + 0.1),
                    angular = TRUE)
  expect_equal(names(r), c("mean", "low", "high"))
  expect_lt(r[["high"]] - r[["low"]], 0.3)
})

test_that("MardiaSD matches the circular SD formula", {
  expect_equal(MardiaSD(2), sqrt(-2 * log(circular::A1(2))))
})
