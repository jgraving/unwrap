headings <- c(0.2, 1.1, 0.7, -0.4, 2.0)

# Log density of the headings, integrated over the mean direction numerically.
integrated <- function(y, mu, kappa, kappamu) {
  joint <- function(phi) vapply(phi, function(p)
    exp(sum(vonmises_logpdf(y, p, kappa)) + vonmises_logpdf(p, mu, kappamu)), numeric(1))
  log(integrate(joint, -pi, pi, rel.tol = 1e-10)$value)
}

fake_marginal_prep <- function(mu, kappa, kappamu, y) {
  structure(list(dpars = list(mu = mu, kappa = kappa, kappamu = kappamu),
                 ndraws = nrow(mu),
                 data = list(Y = length(y), vreal1 = sum(cos(y)), vreal2 = sum(sin(y))),
                 family = marginal_von_mises()), class = "brmsprep")
}

test_that("the log-likelihood is the integral over the mean direction", {
  mu <- matrix(c(0.4, -3, 2)); kappa <- matrix(c(2, 0.3, 6)); kappamu <- matrix(c(5, 0.1, 20))
  expect_equal(as.numeric(log_lik_marginal_von_mises(1, fake_marginal_prep(mu, kappa, kappamu, headings))),
               mapply(function(m, k, km) integrated(headings, m, k, km), mu, kappa, kappamu),
               tolerance = 1e-7)
})

test_that("brms writes Stan code with a formula for every parameter", {
  data <- data.frame(n = c(5, 6, 7, 8), C = c(1, 2, 3, 4), S = c(0, 1, 0, 1),
                     x = c(0, 1, 0, 1), animal = c("a", "a", "b", "b"))
  form <- brms::bf(n | vreal(C, S) ~ x, kappa ~ x + (1 | animal), kappamu ~ x,
                   family = marginal_von_mises(link_kappa = "log"))
  code <- brms::make_stancode(form, data = data, stanvars = stan_marginal_von_mises)
  expect_match(code, paste0("marginal_von_mises_lpmf(Y[n] | mu[n], kappa[n], kappamu[n], ",
                            "vreal1[n], vreal2[n])"), fixed = TRUE)
  expect_match(code, "kappa = exp(kappa)", fixed = TRUE)
  expect_match(code, "kappamu = log1p_exp(kappamu)", fixed = TRUE)
})

test_that("group directions follow their distribution given the headings", {
  set.seed(1)
  S <- 100000L
  one <- function(v) matrix(v, S, 1)
  C <- sum(cos(headings)); Sn <- sum(sin(headings))
  draws <- draw_group_directions(one(-3), one(1.5), one(2), C, Sn)
  expect_equal(dim(draws), c(S, 1L))
  a <- 1.5 * C + 2 * cos(-3); b <- 1.5 * Sn + 2 * sin(-3)
  expect_equal(circular_mean(draws), atan2(b, a), tolerance = 0.02)
  expect_equal(resultant_length(draws[, 1]),
               resultant_length_from_concentration(sqrt(a^2 + b^2)), tolerance = 0.01)
})

test_that("resultant_vectors has one row per group, sorted as by aggregate", {
  data <- data.frame(animal = c("b", "a", "b", "a", "b"), treatment = c(1, 0, 1, 0, 0),
                     heading = c(0.1, 3, 0.5, -3, 2))
  table <- resultant_vectors(data, "heading", by = c("animal", "treatment"))
  by_hand <- aggregate(cbind(n = 1, C = cos(heading), S = sin(heading)) ~ animal + treatment,
                       data = data, FUN = sum)
  by_hand$n <- as.integer(by_hand$n)
  expect_identical(table, by_hand)
  expect_identical(resultant_vectors(data, "heading", by = "treatment")$n, c(3L, 2L))
})

test_that("resultant_vectors refuses missing values and unknown or reserved columns", {
  data <- data.frame(animal = c("a", "a", NA), heading = c(0.1, 0.2, 0.3), C = 1)
  expect_error(resultant_vectors(data, "heading", "animal"), "1 angles have no label")
  expect_error(resultant_vectors(transform(data, heading = NA_real_), "heading", "C"), "rename")
  expect_error(resultant_vectors(data, "angle", "animal"), "no column angle")
  data$heading[1] <- NA
  expect_error(resultant_vectors(data, "heading", "animal"), "1 angles are missing")
})
