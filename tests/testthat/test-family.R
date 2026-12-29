test_that("the family has identity and softplus links", {
  expect_s3_class(unwrap_von_mises, "customfamily")
  expect_equal(unwrap_von_mises$name, "unwrap_von_mises")
  expect_equal(unwrap_von_mises$dpars, c("mu", "kappa"))
  expect_equal(unwrap_von_mises$link, "identity")
  expect_equal(unwrap_von_mises$link_kappa, "softplus")
})

test_that("the stanvars define the Stan functions", {
  code <- paste(vapply(stan_unwrap_fun, `[[`, "", "scode"), collapse = "\n")
  expect_match(code, "unwrap_von_mises_lpdf")
  expect_match(code, "unwrap_von_mises_rng")
  code <- paste(vapply(modulo_circular_fun, `[[`, "", "scode"), collapse = "\n")
  expect_match(code, "real modulo_circular\\(real y\\)")
  code <- paste(vapply(stan_unwrap_vector_lpdf, `[[`, "", "scode"),
                collapse = "\n")
  expect_match(code, "unwrap_von_mises_vect_lpdf")
})

test_that("brms writes Stan code for the family without compiling", {
  data <- data.frame(x = c(-1, 0, 1, 2), y = c(0.1, -0.3, 3.0, -3.0))
  priors <- brms::prior("unwrap_von_mises(0, 1e-16)", class = "Intercept",
                        dpar = "mu") +
    brms::prior("normal(0, pi()/2)", class = "b", dpar = "mu")
  code <- brms::make_stancode(
    brms::bf(y ~ x, kappa ~ x, family = unwrap_von_mises),
    data = data, prior = priors,
    stanvars = stan_unwrap_fun + modulo_circular_fun)
  expect_match(code, "unwrap_von_mises_lpdf\\(Y\\[n\\] \\| mu\\[n\\], kappa\\[n\\]\\)")
  expect_match(code, "log1p_exp")
})

test_that("target priors produce brms priors", {
  p <- vm_target_prior("b_Intercept", 0, 1e-16)
  expect_s3_class(p, "brmsprior")
  expect_match(p$prior, "target \\+= unwrap_von_mises_lpdf\\(b_Intercept \\| 0, 1e-16\\)")
  expect_match(vm_vector_target_prior("b", 0, 1)$prior,
               "unwrap_von_mises_vect_lpdf")
  expect_match(lognormal_target_prior("sigma", 0, 1)$prior, "lognormal_lpdf")
})

fake_prep <- function(mu, kappa, data = list()) {
  structure(list(dpars = list(mu = mu, kappa = kappa), ndraws = nrow(mu),
                 data = data, family = unwrap_von_mises),
            class = "brmsprep")
}

test_that("posterior_predict draws von Mises headings wrapped to [-pi, pi)", {
  set.seed(1)
  S <- 20000L
  # mu outside [-pi, pi): the identity link leaves it unwrapped
  mu <- matrix(c(rep(2 * pi + 1, S), rep(-7, S)), nrow = S)
  kappa <- matrix(c(rep(4, S), rep(0.5, S)), nrow = S)
  prep <- fake_prep(mu, kappa)
  for (i in 1:2) {
    y <- posterior_predict_unwrap_von_mises(i, prep)
    expect_length(y, S)
    expect_true(all(y >= -pi & y < pi))
    expect_equal(circular_mean(y), wrap_pi(mu[1, i]), tolerance = 0.03)
    expect_equal(resultant_length(y), resultant_length_from_concentration(kappa[1, i]), tolerance = 0.02)
  }
  # very large and very small concentrations
  prep <- fake_prep(matrix(1, S, 1), matrix(1e6, S, 1))
  expect_equal(range(posterior_predict_unwrap_von_mises(1, prep)), c(1, 1),
               tolerance = 0.01)
  prep <- fake_prep(matrix(1, S, 1), matrix(1e-12, S, 1))
  expect_lt(resultant_length(posterior_predict_unwrap_von_mises(1, prep)), 0.03)
})

test_that("posterior_predict respects truncation bounds", {
  set.seed(2)
  S <- 4000L
  prep <- fake_prep(matrix(0, S, 1), matrix(1, S, 1),
                    data = list(lb = -1, ub = 2))
  y <- posterior_predict_unwrap_von_mises(1, prep, ntrys = 20)
  expect_false(anyNA(y))
  expect_true(all(y >= -1 & y <= 2))
  # bounds that are almost never hit give NA with a warning
  prep <- fake_prep(matrix(0, S, 1), matrix(50, S, 1),
                    data = list(lb = 3, ub = 3.1))
  expect_warning(y <- posterior_predict_unwrap_von_mises(1, prep),
                 "truncation bounds")
  expect_true(all(is.na(y)))
})

test_that("log_lik gives the values of the von Mises family of brms", {
  set.seed(3)
  S <- 200L
  mu <- matrix(runif(S, -2, 2), S, 1)
  kappa <- matrix(rexp(S, 0.5), S, 1)
  variables <- list(
    plain = list(Y = 0.4),
    weighted = list(Y = 0.4, weights = 2.5),
    right_censored = list(Y = 0.4, cens = 1),
    left_censored = list(Y = 0.4, cens = -1),
    interval_censored = list(Y = 0.4, cens = 2, rcens = 1.1),
    truncated = list(Y = 0.4, lb = -1, ub = 2),
    truncated_below = list(Y = 0.4, lb = -1),
    truncated_above = list(Y = 0.4, ub = 2),
    all = list(Y = 0.4, cens = 1, lb = -1, weights = 2.5))
  for (case in names(variables)) {
    prep <- fake_prep(mu, kappa, data = variables[[case]])
    ours <- log_lik_unwrap_von_mises(1, prep)
    prep$family <- brms::von_mises()
    expect_equal(as.numeric(ours), as.numeric(brms:::log_lik_von_mises(1, prep)),
                 tolerance = 1e-6, info = case)
  }
})

test_that("posterior_epred wraps the mean direction", {
  mu <- matrix(c(-4, 0, 4, 2 * pi + 0.5), nrow = 2)
  prep <- fake_prep(mu, matrix(1, 2, 2))
  expect_equal(posterior_epred_unwrap_von_mises(prep), wrap_pi(mu))
})

test_that("brms finds the prediction methods for the family", {
  for (name in c("log_lik", "posterior_predict", "posterior_epred")) {
    expect_true(is.function(brms:::custom_family_method(unwrap_von_mises,
                                                        name)))
  }
})

test_that("a fit samples and gives a log-likelihood (needs CmdStan)", {
  skip_if_not(identical(Sys.getenv("UNWRAP_R_TEST_FIT"), "1"),
              "set UNWRAP_R_TEST_FIT=1 to run a CmdStan fit")
  skip_if_not_installed("cmdstanr")
  set.seed(1)
  x <- rep(c(-1, 0, 1), each = 40)
  y <- as.numeric(circular::rvonmises(120, circular::circular(0), 4))
  data <- data.frame(x = x, y = wrap_pi(y + 0.5 * x))
  fit <- brms::brm(
    brms::bf(y ~ x, kappa ~ 1, family = unwrap_von_mises), data = data,
    prior = brms::prior("unwrap_von_mises(0, 1e-16)", class = "Intercept",
                        dpar = "mu"),
    stanvars = stan_unwrap_fun, chains = 2, iter = 600, warmup = 300,
    seed = 1, refresh = 0, backend = "cmdstanr")
  d <- diagnose_fit(fit, circular_parameters = "b_Intercept")
  expect_true(all(d$rhat < 1.05))
  divergences <- attr(d, "divergences")
  expect_false(is.na(divergences))
  expect_equal(divergences, sum(brms::nuts_params(fit, pars = "divergent__")$Value))
  expect_equal(dim(brms::log_lik(fit)), c(600L, 120L))
  yrep <- brms::posterior_predict(fit)
  expect_equal(dim(yrep), c(600L, 120L))
  expect_true(all(yrep >= -pi & yrep < pi))
  epred <- brms::posterior_epred(fit)
  expect_equal(dim(epred), c(600L, 120L))
  expect_equal(epred, wrap_pi(brms::posterior_linpred(fit, dpar = "mu")))
  new <- data.frame(x = c(-1, 1))
  expect_equal(dim(brms::posterior_predict(fit, newdata = new)), c(600L, 2L))
})
