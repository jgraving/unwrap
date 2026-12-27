test_that("wrap_pi maps to one turn", {
  x <- c(-10, -pi, -1, 0, 1, pi, 10)
  w <- wrap_pi(x)
  expect_true(all(w >= -pi & w < pi))
  expect_equal(cos(w), cos(x))
  expect_equal(sin(w), sin(x))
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
  expect_equal(abs(circular_mean(a)), pi, tolerance = 1e-12)
  expect_equal(resultant_length(a), cos(0.1), tolerance = 1e-12)
  expect_equal(circular_sd(a), sqrt(-2 * log(cos(0.1))), tolerance = 1e-12)
  expect_equal(resultant_length(c(0, pi)), 0, tolerance = 1e-12)
})

test_that("resultant_length_from_concentration and concentration_from_resultant_length invert each other", {
  for (k in c(0.1, 1, 5, 50, 1e4)) {
    expect_equal(concentration_from_resultant_length(resultant_length_from_concentration(k)), k, tolerance = 1e-5)
  }
  expect_equal(resultant_length_from_concentration(2), circular::A1(2))
  m <- matrix(1:4, 2)
  expect_equal(dim(resultant_length_from_concentration(m)), c(2L, 2L))
  expect_equal(concentration_from_resultant_length(0), 0)
  expect_equal(concentration_from_resultant_length(1), Inf)
})

test_that("softplus and inv_softplus are inverses", {
  x <- c(-5, -1, 0, 0.5, 3, 20)
  expect_equal(inv_softplus(softplus(x)), x, tolerance = 1e-8)
  expect_equal(softplus(0), log(2))
  expect_equal(softplus(1000), 1000)
  expect_equal(softplus(-1000), 0)
})

test_that("vonmises_logpdf is the von Mises density", {
  y <- seq(-pi, pi, length.out = 7)
  expect_equal(
    vonmises_logpdf(y, 0.3, 2.5),
    log(as.numeric(circular::dvonmises(circular::circular(y),
                                       circular::circular(0.3), 2.5))),
    tolerance = 1e-10)
  total <- stats::integrate(function(t) exp(vonmises_logpdf(t, 1, 3)), -pi, pi)
  expect_equal(total$value, 1, tolerance = 1e-8)
  expect_true(is.finite(vonmises_logpdf(0, 0, 1e5)))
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
  h <- linear_hdi(x, 0.9)
  expect_equal(unname(h), c(-1.645, 1.645), tolerance = 0.05)
  r <- interval_row(c(pi - 0.05, -pi + 0.05, pi - 0.1, -pi + 0.1),
                    angular = TRUE)
  expect_equal(names(r), c("mean", "low", "high"))
  expect_lt(r[["high"]] - r[["low"]], 0.3)
})

test_that("MardiaSD matches the circular SD formula", {
  expect_equal(MardiaSD(2), sqrt(-2 * log(circular::A1(2))))
})

test_that("sector_probability matches quadrature, the seam and uniform limits", {
  quad <- function(mu, kappa, half, center = 0) {
    integrate(function(t) exp(vonmises_logpdf(center + t, mu, kappa)), -half, half,
              rel.tol = 1e-12)$value
  }
  cases <- list(c(0, 10, 5 * pi / 180, 0), c(pi / 6, 3, pi / 4, 0),
                c(170 * pi / 180, 4, pi / 6, 0), c(pi - 0.05, 2, 0.3, -pi + 0.05),
                c(5 * pi, 6, 1, pi), c(0, 2000, 0.2, 0))
  for (x in cases) {
    expect_equal(sector_probability(x[1], x[2], x[3], x[4]),
                 quad(x[1], x[2], x[3], x[4]), tolerance = 1e-7)
  }
  half <- c(0, 5, 45, 90, 180, 200) * pi / 180
  expect_equal(sector_probability(0.3, 0, half), pmin(half, pi) / pi, tolerance = 1e-12)
  expect_equal(sector_probability(0.3, 5, half, uniform_weight = 1),
               pmin(half, pi) / pi, tolerance = 1e-12)
  expect_equal(sector_probability(0, 10, 5 * pi / 180), 0.214571, tolerance = 1e-5)
})

test_that("sector_probability keeps draws x individuals dimensions", {
  mu <- matrix(c(0, 0.5, -2.5, 1, 2, 3), nrow = 3)
  kappa <- matrix(c(1, 4, 2, 8, 0.5, 3), nrow = 3)
  out <- sector_probability(mu, kappa, pi / 6, uniform_weight = 0.2)
  expect_equal(dim(out), c(3L, 2L))
  expect_equal(out, 0.8 * sector_probability(mu, kappa, pi / 6) + 0.2 / 6)
})

test_that("vonmises_pdf matches the von Mises density and uniform limits", {
  expect_equal(vonmises_pdf(0, 0, 10), 1.245019, tolerance = 1e-6)
  expect_equal(vonmises_pdf(pi, 210 * pi / 180, 3), 0.4381875, tolerance = 1e-6)
  expect_equal(vonmises_pdf(0, 0.3, 0), 1 / (2 * pi))
  expect_true(is.finite(vonmises_pdf(0, 0, 5000)))
})

test_that("log_i0 agrees with besselI and stays finite where besselI gives 0", {
  x <- c(0, 0.5, 49, 51, 400, 9e4)
  expect_equal(log_i0(x), log(besselI(x, 0, expon.scaled = TRUE)) + x, tolerance = 1e-12)
  expect_equal(log_i0(1e6), 1e6 - 0.5 * log(2 * pi * 1e6), tolerance = 1e-12)
  expect_equal(dim(log_i0(matrix(c(1, 60, 2, 70), 2))), c(2L, 2L))
})

test_that("diagnose_fit summarises angles on the circle and gates when asked", {
  set.seed(1)
  draws <- array(rnorm(4000, 0, 0.1), c(1000, 4, 2),
                 dimnames = list(NULL, NULL, c("b_angle", "b_slope")))
  draws[, , "b_angle"] <- wrap_pi(draws[, , "b_angle"] + pi)
  draws <- posterior::as_draws_array(draws)
  capture.output(d <- diagnose_fit(draws, "b_angle", gate = TRUE))
  expect_equal(d$parameter, c("b_angle", "b_slope"))
  expect_equal(d$sd, c(0.1, 0.1), tolerance = 0.05)
  expect_gt(abs(d$mean[1]), 3)
  capture.output(one <- diagnose_fit(draws, parameters = "b_slope"))
  expect_equal(one$parameter, "b_slope")
  # an angle is checked whatever its name
  other <- posterior::rename_variables(draws, mu_pop = "b_angle")
  capture.output(named <- diagnose_fit(other, "mu_pop"))
  expect_equal(named$parameter, c("b_slope", "mu_pop"))
  expect_equal(named[2, c("mean", "sd", "rhat")], d[1, c("mean", "sd", "rhat")],
               ignore_attr = TRUE)
  # chains that disagree fail the gate, and only the gate
  stuck <- draws
  stuck[, 1, "b_slope"] <- stuck[, 1, "b_slope"] + 1
  capture.output(expect_error(diagnose_fit(stuck, "b_angle", gate = TRUE)))
  capture.output(expect_gt(max(diagnose_fit(stuck, "b_angle")$rhat), 1.01))
})

test_that("diagnose_fit checks the tail ESS, on the circle for angles", {
  set.seed(1)
  # independent draws with a scale that changes slowly, in the same way in
  # every chain: the bulk mixes well and the tails do not
  x <- matrix(rnorm(4000), 1000) * exp(1.5 * sin(2 * pi * (1:1000) / 500))
  draws <- array(c(wrap_pi(pi + 0.1 * x), 0.1 * x), c(1000, 4, 2),
                 dimnames = list(NULL, NULL, c("b_angle", "b_slope")))
  draws <- posterior::as_draws_array(draws)
  capture.output(d <- diagnose_fit(draws, "b_angle"))
  expect_equal(d$ess_tail, rep(round(posterior::ess_tail(x), 1), 2), tolerance = 0.01)
  expect_true(all(d$rhat < 1.01))
  expect_true(all(d$ess_bulk > 400))
  expect_true(all(d$ess_tail <= 400))
  capture.output(expect_error(diagnose_fit(draws, "b_angle", gate = TRUE), "ess_tail"))
})

test_that("circular_band and wrapped_band stay continuous across the seam", {
  set.seed(1)
  x <- seq(-1, 1, length.out = 21)
  draws <- wrap_pi(outer(rnorm(500, pi, 0.1), 2 * x, `+`))
  band <- circular_band(draws)
  expect_lt(max(abs(diff(band$center))), 0.25)
  expect_true(all(band$low < band$center & band$center < band$high))
  expect_equal(unwrap_angles(wrap_pi(seq(0, 20, by = 0.5))), seq(0, 20, by = 0.5))
  copies <- wrapped_band(x, band$center, band$low, band$high)
  expect_equal(unique(diff(split(copies$value, copies$piece) |> vapply(`[`, 0, 1))), 2 * pi)
  # the copies cover the axis at every grid point, once
  inside <- copies$value >= -pi & copies$value < pi
  expect_equal(as.integer(table(copies$x[inside])), rep(1L, 21))
  # a copy that does not reach the axis is left out
  expect_equal(unique(wrapped_band(x, 0 * x, lower = -180, period = 360)$piece), 0)
})


test_that("the von Mises functions hold at very high concentration", {
  for (kappa in c(1e4, 1e6, 1e9)) {
    # close to a Normal density with variance 1 / kappa
    expect_equal(vonmises_logpdf(1 / sqrt(kappa), 0, kappa),
                 dnorm(1, log = TRUE) + 0.5 * log(kappa), tolerance = 1e-5)
    expect_equal(1 - resultant_length_from_concentration(kappa), 1 / (2 * kappa), tolerance = 1e-4)
  }
  k <- matrix(c(1, 10, 9999, 10001), 2)
  expect_equal(dim(resultant_length_from_concentration(k)), c(2L, 2L))
  expect_equal(concentration_from_resultant_length(resultant_length_from_concentration(2e5)), 2e5,
               tolerance = 1e-4)
})
