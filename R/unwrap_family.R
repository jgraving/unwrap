# The unwrap von Mises family for brms and the Stan functions it needs.
#
# Part of the unwrap R package (library(unwrap)). The file can also be
# source()d on its own after library(brms), as the example notebooks do.

#' Stan function `modulo_circular()`
#'
#' A [brms::stanvar()] that defines the Stan function
#' `real modulo_circular(real y)`, which wraps any angle to `[-pi, pi)`:
#' `y - 2*pi()*floor((y + pi())/(2*pi()))`. It is for reporting and for
#' ordering mixture components; the likelihood does not need it. Add it to
#' `stanvars` only if your Stan code calls `modulo_circular`.
#'
#' @format A `stanvars` object for the `functions` block.
#' @seealso [stan_unwrap_fun], [unwrap_von_mises], [mod_circular()] for
#'   the R equivalent.
#' @export
modulo_circular_fun = brms::stanvar(scode = "
  real modulo_circular(real y) {
    return y - 2*pi()*floor((y + pi())/(2*pi()));
  }
",
                           block = 'functions')

#' Stan functions for the unwrap von Mises family
#'
#' A [brms::stanvar()] that defines `unwrap_von_mises_lpdf(y | mu, kappa)`
#' and `unwrap_von_mises_rng(mu, kappa)`: the von Mises density and sampler
#' with the identity link for `mu`. The von Mises density depends on `mu`
#' only through `cos(y - mu)`, so `mu` needs no wrapping. Pass it to every
#' [brms::brm()] call that uses [unwrap_von_mises].
#'
#' @format A `stanvars` object for the `functions` block.
#' @seealso [unwrap_von_mises], [modulo_circular_fun]
#' @export
stan_unwrap_fun = brms::stanvar(scode = "
  real unwrap_von_mises_lpdf(real y, real mu, real kappa) {
    return von_mises_lpdf(y | mu, kappa);
  }
  real unwrap_von_mises_rng(real mu, real kappa) {
    return von_mises_rng(mu, kappa);
  }
",
                          block = 'functions')

#' The unwrap von Mises family for brms
#'
#' A [brms::custom_family()] with distributional parameters `mu` (mean
#' direction, `identity` link, unbounded) and `kappa` (concentration,
#' `softplus` link, positive). Use it with `stanvars = stan_unwrap_fun`.
#' Concentration coefficients are on the pre-softplus scale. Wrap reported
#' mean directions to `[-pi, pi)` with [mod_circular()] or [wrap()].
#' [log_lik_unwrap_von_mises()] gives brms the pointwise log-likelihood, so
#' `loo()` works on a fit, and [posterior_predict_unwrap_von_mises()] and
#' [posterior_epred_unwrap_von_mises()] give it predictions, so
#' `posterior_predict()`, `pp_check()` and `posterior_epred()` work.
#'
#' @format A `customfamily` object.
#' @seealso [stan_unwrap_fun], [log_lik_unwrap_von_mises()],
#'   [posterior_predict_unwrap_von_mises()], [diagnose_fit()]
#' @examples
#' form <- brms::bf(y ~ x, kappa ~ x, family = unwrap_von_mises)
#' @export
unwrap_von_mises = brms::custom_family(
  name = "unwrap_von_mises",
  dpars = c("mu",
            "kappa"),
  links = c('identity',#identity link: the periodic likelihood wraps mu
            "softplus"),
  lb = c(NA,#mu is unbounded on the real line
         0),
  ub = c(NA,#mu is unbounded on the real line
         NA),
  type = "real",#takes continuous response data
)
