# Priors for brms: von Mises and lognormal priors on coefficients.

# Vector-valued von Mises log pdf (Stan): applies a scalar von Mises
# density to every element of a direction-coefficient vector and sums
# the log densities. This is the accumulator the `target += ...` prior
# terms below apply to a whole coefficient vector. It composes with the
# family's unwrap_von_mises_lpdf from R/families.R, so supply it to
# brm() together with stan_unwrap_fun. The Stan text is the exact block
# the examples carried inline.
#' Vector von Mises Stan function and posterior-target priors
#'
#' `stan_unwrap_vector_lpdf` is a [brms::stanvar()] defining
#' `unwrap_von_mises_vect_lpdf(vector y | mu, kappa)`, the summed von Mises
#' log density of a coefficient vector. Supply it together with
#' [stan_unwrap_fun].
#'
#' `vm_target_prior()` adds a von Mises prior on one direction coefficient
#' straight to the target (`target += unwrap_von_mises_lpdf(...)`), so the
#' coefficient stays an unbounded real instead of being boxed in by a
#' uniform prior. `vm_vector_target_prior()` does the same for a whole
#' coefficient vector (it needs `stan_unwrap_vector_lpdf`), and
#' `lognormal_target_prior()` adds a log-normal prior on a declared
#' positive parameter.
#'
#' @param coef,param Stan name of the coefficient or parameter.
#' @param center,kappa Prior mean direction and concentration (numbers or
#'   Stan expressions).
#' @param mu,sigma Log-normal location and scale.
#' @return A `brmsprior` object (or, for `stan_unwrap_vector_lpdf`, a
#'   `stanvars` object).
#' @examples
#' vm_target_prior("b_Intercept", 0, 1e-16)
#' @export
stan_unwrap_vector_lpdf <- brms::stanvar(scode = "
  real unwrap_von_mises_vect_lpdf(vector y, real mu, real kappa) {
    real lp = 0;
    for (i in 1:num_elements(y)) {
      lp += unwrap_von_mises_lpdf(y[i] | mu, kappa);
    }
    return lp;
  }
", block = "functions")

# Von Mises posterior-target prior for one direction coefficient. The
# coefficient is an unconstrained real with a periodic von Mises prior:
# its log density is added straight to the target instead of using a
# bounded uniform (uniform boxes pin NUTS chains against the +-pi walls).
#' @rdname stan_unwrap_vector_lpdf
#' @export
vm_target_prior <- function(coef, center, kappa) {
  brms::set_prior(paste0("target += unwrap_von_mises_lpdf(", coef,
                   " | ", center, ", ", kappa, ")"), check = FALSE)
}

# Same, applied to a whole direction-coefficient vector (it needs the
# stan_unwrap_vector_lpdf Stan function supplied via stanvars).
#' @rdname stan_unwrap_vector_lpdf
#' @export
vm_vector_target_prior <- function(coef, center, kappa) {
  brms::set_prior(paste0("target += unwrap_von_mises_vect_lpdf(", coef,
                   " | ", center, ", ", kappa, ")"), check = FALSE)
}

# LogNormal posterior-target prior for a declared positive parameter.
#' @rdname stan_unwrap_vector_lpdf
#' @export
lognormal_target_prior <- function(param, mu, sigma) {
  brms::set_prior(paste0("target += lognormal_lpdf(", param,
                   " | ", mu, ", ", sigma, ")"), check = FALSE)
}
