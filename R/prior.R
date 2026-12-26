# Priors for brms: von Mises priors on directions and a log-normal prior.

# Vector-valued von Mises log pdf (Stan): applies a scalar von Mises
# density to every element of a direction-coefficient vector and sums
# the log densities. This is the accumulator the `target += ...` prior
# terms below apply to a whole coefficient vector. It composes with the
# family's unwrap_von_mises_lpdf from R/families.R, so supply it to
# brm() together with stan_unwrap_fun. The Stan text is the exact block
# the examples carried inline.
#' Stan function for a von Mises prior on several coefficients
#'
#' A [brms::stanvar()] that defines `unwrap_von_mises_vect_lpdf(vector y | mu, kappa)`, the
#' summed von Mises log density of a vector. [vm_vector_target_prior()] needs it. Pass it
#' together with [stan_unwrap_fun]: `stanvars = stan_unwrap_fun + stan_unwrap_vector_lpdf`.
#'
#' @format A `stanvars` object for the `functions` block.
#' @seealso [vm_vector_target_prior()]
#' @examples
#' stan_unwrap_fun + stan_unwrap_vector_lpdf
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
#' Von Mises prior on a direction coefficient
#'
#' A prior for brms on a coefficient of the mean direction, such as its intercept.
#' `vm_target_prior()` is for one coefficient and `vm_vector_target_prior()` for all
#' coefficients in a vector, each with the same prior.
#'
#' @param coef Name of the coefficient in the Stan code, such as `"b_Intercept"`, or of the
#'   vector, such as `"b"`.
#' @param center Mean direction of the prior in radians, as a number or a Stan expression.
#' @param kappa Concentration of the prior, as a number or a Stan expression. A very small one,
#'   such as `1e-16`, gives every direction the same density.
#' @return A `brmsprior` object for the argument `prior` of [brms::brm()].
#' @details
#' The prior is added to the target of the Stan program
#' (`target += unwrap_von_mises_lpdf(...)`). The coefficient stays unbounded. A uniform prior
#' between `-pi` and `pi` would have edges, where chains get stuck.
#'
#' Both need `stanvars = stan_unwrap_fun` ([stan_unwrap_fun]).
#' `vm_vector_target_prior()` also needs [stan_unwrap_vector_lpdf].
#' @seealso [Choosing priors](https://circularstats.org/unwrap/priors/)
#' @examples
#' vm_target_prior("b_Intercept", center = 0, kappa = 1e-16)
#' vm_vector_target_prior("b", center = 0, kappa = 1)
#' @export
vm_target_prior <- function(coef, center, kappa) {
  brms::set_prior(paste0("target += unwrap_von_mises_lpdf(", coef,
                   " | ", center, ", ", kappa, ")"), check = FALSE)
}

# Same, applied to a whole direction-coefficient vector (it needs the
# stan_unwrap_vector_lpdf Stan function supplied via stanvars).
#' @rdname vm_target_prior
#' @export
vm_vector_target_prior <- function(coef, center, kappa) {
  brms::set_prior(paste0("target += unwrap_von_mises_vect_lpdf(", coef,
                   " | ", center, ", ", kappa, ")"), check = FALSE)
}

# LogNormal posterior-target prior for a declared positive parameter.
#' Log-normal prior on a positive parameter
#'
#' A prior for brms on a parameter that the Stan program declares with a lower bound of 0. It
#' is added to the target of the program, for parameters that [brms::set_prior()] does not reach.
#'
#' @param param Name of the parameter in the Stan code.
#' @param mu,sigma Mean and standard deviation of the logarithm of the parameter.
#' @return A `brmsprior` object for the argument `prior` of [brms::brm()].
#' @seealso [vm_target_prior()]
#' @examples
#' lognormal_target_prior("kmu_individual", mu = 1, sigma = 0.5)
#' @export
lognormal_target_prior <- function(param, mu, sigma) {
  brms::set_prior(paste0("target += lognormal_lpdf(", param,
                   " | ", mu, ", ", sigma, ")"), check = FALSE)
}
