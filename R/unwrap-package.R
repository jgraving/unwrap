#' unwrap: Bayesian circular regression of headings with brms
#'
#' A von Mises custom family for brms ([unwrap_von_mises],
#' [stan_unwrap_fun]) with an identity link for the mean direction and a
#' softplus link for the concentration, and helpers for circular summaries
#' ([circular_mean()], [linear_hdi()]), circular R-hat ([circular_rhat()]),
#' convergence checks ([diagnose_fit()]), posterior-target priors
#' ([vm_target_prior()]), a development fit cache ([unwrap_brms_fit()]) and
#' leave-one-group-out cross-validation ([loo_group_marginal()]).
#'
#' Angles are in radians unless a name says degrees. Documentation and
#' worked examples: <https://circularstats.org/unwrap/>.
#'
#' @keywords internal
#' @import brms
#' @import circular
#' @importFrom graphics hist lines mtext points rect .filled.contour
#' @importFrom grDevices hcl.colors
#' @importFrom stats median plogis qchisq qnorm quantile uniroot
#' @importFrom utils globalVariables head tail
"_PACKAGE"

# Names the notebook-plumbing helpers and DescriptCplot() read from the
# calling session, and columns used inside with().
utils::globalVariables(c(
  "data_root", "FIG_DIR",
  "col_obs", "col_rho", "col_sd", "col_pdf",
  "density", "mids", "x", "y", "z",
  "Intercept", "b_x", "Intercept_kappa", "b_kappa_x", "kappa",
  "iteration", "value", "chain"
))
