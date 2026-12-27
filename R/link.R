# The softplus link of the concentration and its inverse.

# Equal to log(exp(x) + 1), and finite for large |x|.
#' Softplus, the inverse link of the concentration
#'
#' `log(1 + exp(x))`, which maps every number to a positive one. The formula for
#' `kappa` of a model with [unwrap_von_mises] predicts `x`, and the concentration is
#' `softplus(x)`.
#'
#' @param x Values on the scale of the predictor.
#' @return Positive values. For large `x` they are close to `x`.
#' @seealso [inv_softplus()],
#'   [Links and wrapping](https://circularstats.org/unwrap/links/)
#' @examples
#' softplus(c(-50, 0, 50))
#' @export
softplus <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))

#this would return our kappa estimates back to the original scale
#' Softplus link: from a concentration to the scale of the predictor
#'
#' `log(exp(x) - 1)`, the inverse of [softplus()]. Use it to express a plausible
#' concentration on the scale of the predictor, for example to choose a prior.
#'
#' @param x Positive values, such as concentrations.
#' @return Values on the scale of the predictor.
#' @seealso [softplus()],
#'   [Choosing priors](https://circularstats.org/unwrap/priors/)
#' @examples
#' inv_softplus(c(0.5, 2, 10))
#' softplus(inv_softplus(2))
#' @export
inv_softplus = function(x)
{
  log(exp(x)-1) 
}
