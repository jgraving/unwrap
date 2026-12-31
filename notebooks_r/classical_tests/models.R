# Classical circular tests: the mixture of two von Mises distributions for brms,
# with the density of unwrap.families.VonMisesMixture in Python. The notebook
# writes the formulas and priors out. Sourced by classical_tests.ipynb.

# Two mean directions (identity links), two concentrations (softplus links) and
# the log-odds `eta` of the mixture weight of component 1.
vonmises_mixture <- brms::custom_family("vonmises_mixture",
  dpars = c("mu", "mutwo", "kappa", "kappatwo", "eta"),
  links = c("identity", "identity", "softplus", "softplus", "identity"),
  lb = c(NA, NA, 0, 0, NA), type = "real")

stan_mixture_fun <- brms::stanvar(scode = "
  real vonmises_mixture_lpdf(real y, real mu, real mutwo, real kappa, real kappatwo, real eta) {
    return log_sum_exp(log_inv_logit(eta) + von_mises_lpdf(y | mu, kappa),
                       log_inv_logit(-eta) + von_mises_lpdf(y | mutwo, kappatwo));
  }
", block = "functions")

# brms calls it for loo(fit).
log_lik_vonmises_mixture <- function(i, prep) {
  value <- function(name) brms::get_dpar(prep, name, i = i)
  y <- prep$data$Y[i]
  w <- plogis(value("eta"))
  log(w * vonmises_pdf(y, value("mu"), value("kappa")) +
        (1 - w) * vonmises_pdf(y, value("mutwo"), value("kappatwo")))
}

# Draws of the two components in the same order: component 1 is the first one
# clockwise from `start`. Returns matrices of iterations by chains.
sorted_components <- function(fit, start = -pi / 2) {
  draws <- posterior::as_draws_array(fit)
  value <- function(name) posterior::extract_variable_matrix(draws, name)
  mu <- list(value("b_Intercept"), value("b_mutwo_Intercept"))
  kappa <- lapply(list(value("b_kappa_Intercept"), value("b_kappatwo_Intercept")), softplus)
  w <- plogis(value("b_eta_Intercept"))
  swap <- (mu[[2]] - start) %% (2 * pi) < (mu[[1]] - start) %% (2 * pi)
  list(mu1 = ifelse(swap, mu[[2]], mu[[1]]), mu2 = ifelse(swap, mu[[1]], mu[[2]]),
       kappa1 = ifelse(swap, kappa[[2]], kappa[[1]]), kappa2 = ifelse(swap, kappa[[1]], kappa[[2]]),
       w = ifelse(swap, 1 - w, w))
}
