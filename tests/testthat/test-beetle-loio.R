# The beetle notebook's leave-one-beetle-out integral
# (notebooks_r/beetle_light_pollution/posthoc.R, light_group_log_lik), the
# R twin of tests/test_beetle_light_pollution_loio.py. The notebook helpers
# are not part of the package, so the test runs from a source checkout only.

beetle_posthoc <- function() {
  path <- testthat::test_path("..", "..", "notebooks_r", "beetle_light_pollution",
                              "posthoc.R")
  testthat::skip_if_not(file.exists(path), "notebook helpers not in this checkout")
  env <- new.env(parent = globalenv())
  sys.source(path, envir = env)
  env
}

# One draw of the treatment model's parameters, as a draws_array.
beetle_draws <- function(p) {
  posterior::as_draws_array(do.call(posterior::draws_array, lapply(p, function(v)
    array(v, c(length(v), 1L)))))
}

test_that("the treatment-model beetle integral matches a brute-force grid", {
  ph <- beetle_posthoc()
  p <- list(b_betaon_Intercept = c(2.9, 3.3), kmu_on = c(6, 15),
            b_kappa_Intercept = c(1.2, 0.8), b_kappa_Light = c(0.9, 1.4),
            sd_Individual__kappa_Intercept = c(0.6, 0.9),
            sd_Individual__kappa_Light = c(0.5, 0.3))
  data <- data.frame(
    HeadingRadians = c(0.3, -2.0, 1.4, 3.0, 2.7, 2.8, -1.0, 0.1, 3.1, -3.0),
    Light = c(0, 0, 0, 1, 1, 0, 0, 1, 1, 1),
    Individual = factor(c(1, 1, 1, 1, 1, 2, 2, 2, 2, 2)))
  ll <- ph$light_group_log_lik(beetle_draws(p), data, n_nodes = 48L)
  expect_equal(dim(ll), c(2L, 2L))
  expect_equal(colnames(ll), c("1", "2"))

  # Brute force: the two directions on a 720-angle grid, the two
  # concentration offsets by the trapezoid rule over +-6 SD.
  theta <- seq(-pi, pi, length.out = 721)[-721]
  a_grid <- seq(-6, 6, length.out = 121)
  h <- diff(a_grid[1:2])
  grid_mean <- function(y, centre, k, prior = 0) {
    lp <- colSums(vonmises_logpdf(matrix(y, length(y), length(centre)),
      matrix(centre, length(y), length(centre), byrow = TRUE), k)) + prior
    mean(exp(lp))
  }
  brute <- function(s, yo, yn) {
    total <- 0
    for (z0 in a_grid) for (z1 in a_grid) {
      k_off <- softplus(p$b_kappa_Intercept[s] + p$sd_Individual__kappa_Intercept[s] * z0)
      k_on <- softplus(p$b_kappa_Intercept[s] + p$b_kappa_Light[s] +
        p$sd_Individual__kappa_Intercept[s] * z0 + p$sd_Individual__kappa_Light[s] * z1)
      off <- grid_mean(yo, theta, k_off)
      on <- 2 * pi * grid_mean(yn, p$b_betaon_Intercept[s] + theta, k_on,
                               vonmises_logpdf(theta, 0, p$kmu_on[s]))
      total <- total + off * on * dnorm(z0) * dnorm(z1) * h * h
    }
    log(total)
  }
  for (s in 1:2) for (g in c("1", "2")) {
    yo <- data$HeadingRadians[data$Individual == g & data$Light == 0]
    yn <- data$HeadingRadians[data$Individual == g & data$Light == 1]
    expect_equal(unname(ll[s, g]), brute(s, yo, yn), tolerance = 1e-5)
  }
})

test_that("a typical beetle with no light-off direction has the uniform mass", {
  ph <- beetle_posthoc()
  sector <- list(center = 3.5, halfwidth = pi / 4)
  mu <- cbind(NA_real_, c(3.4, 3.6))
  kappa <- cbind(c(2, 5), c(10, 12))
  mass <- ph$typical_mass(mu, kappa, sector)
  expect_equal(mass[, 1], c(0.25, 0.25))
  expect_equal(mass[, 2], ph$sector_mass(mu[, 2], kappa[, 2], 3.5, pi / 4))
  dens <- ph$typical_density(mu, kappa, 3.5)
  expect_equal(dens[, 1], rep(1 / (2 * pi), 2))
  expect_equal(dens[, 2], exp(vonmises_logpdf(3.5, mu[, 2], kappa[, 2])))
})
