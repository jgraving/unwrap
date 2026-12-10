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

test_that("a fit samples and gives a log-likelihood (needs CmdStan)", {
  skip_if_not(identical(Sys.getenv("UNWRAP_R_TEST_FIT"), "1"),
              "set UNWRAP_R_TEST_FIT=1 to run a CmdStan fit")
  skip_if_not_installed("cmdstanr")
  set.seed(1)
  x <- rep(c(-1, 0, 1), each = 40)
  y <- as.numeric(circular::rvonmises(120, circular::circular(0), 4))
  data <- data.frame(x = x, y = mod_circular(y + 0.5 * x))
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
})
