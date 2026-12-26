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

test_that("the models with pooled light-off directions and with turns are integrated", {
  ph <- beetle_posthoc()
  shared <- list(b_kappa_Intercept = c(1.2, 0.8), b_kappa_Light = c(0.9, 1.4),
                 sd_Individual__kappa_Intercept = c(0.6, 0.9),
                 sd_Individual__kappa_Light = c(0.5, 0.3))
  data <- data.frame(
    HeadingRadians = c(0.3, -2.0, 1.4, 3.0, 2.7, 2.8, -1.0, 0.1, 3.1, -3.0),
    Light = c(0, 0, 0, 1, 1, 0, 0, 1, 1, 1),
    Individual = factor(c(1, 1, 1, 1, 1, 2, 2, 2, 2, 2)))
  light_on <- ph$light_group_log_lik(beetle_draws(c(shared,
    list(b_betaon_Intercept = c(2.9, 3.3), kmu_on = c(6, 15)))), data)
  # A light-off population with almost no concentration is the uniform one.
  pooled <- function(kmu_off) ph$light_group_log_lik(beetle_draws(c(shared,
    list(b_beta0_Intercept = c(0.4, -1), b_beta1_Intercept = c(2.5, 4.3),
         kmu_off = kmu_off, kmu_on = c(6, 15)))), data)
  expect_equal(pooled(c(1e-9, 1e-9)), light_on, tolerance = 1e-6)
  expect_gt(max(abs(pooled(c(5, 5)) - light_on)), 0.1)
  # A turn that is the same for every beetle leaves one shared direction offset
  # per beetle, which group_marginal_log_likelihood integrates by itself.
  turn <- ph$turn_group_log_lik(beetle_draws(c(shared,
    list(b_beta0_Intercept = c(0.4, -1), b_beta1_Intercept = c(2.5, 4.3),
         kmu_intercept = c(3, 5), kmu_turn = c(400, 400)))), data, n_grid = 256L)
  x <- data$Light
  same_turn <- group_marginal_log_likelihood(
    data$HeadingRadians, as.character(data$Individual),
    outer(c(0.4, -1), rep(1, 10)) + outer(c(2.5, 4.3), x),
    outer(shared$b_kappa_Intercept, rep(1, 10)) + outer(shared$b_kappa_Light, x),
    direction_kappa = c(3, 5), concentration_sigma = shared$sd_Individual__kappa_Intercept,
    concentration_slopes = list(list(sigma = shared$sd_Individual__kappa_Light, x = x)))
  expect_equal(unname(turn), unname(same_turn), tolerance = 0.01)
})
