# The softplus link of the concentration and its inverse.

# Equal to log(exp(x) + 1), and finite for large |x|.
#' Softplus inverse link
#'
#' `log(1 + exp(x))`, computed stably. The inverse link for `kappa` in
#' [unwrap_von_mises].
#'
#' @param x Values on the predictor scale.
#' @return Positive values.
#' @seealso [inv_softplus()]
#' @examples
#' softplus(c(-50, 0, 50))
#' @export
softplus <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))

#this would return our kappa estimates back to the original scale
#' Inverse of the softplus link
#'
#' `log(exp(x) - 1)`, which maps a positive value (such as a prior
#' `kappa`) to the predictor scale. The same as
#' `unwrap.link.inverse_softplus` in Python.
#'
#' @param x Positive values.
#' @return Values on the pre-softplus scale.
#' @seealso [softplus()]
#' @examples
#' softplus(inv_softplus(2))
#' @export
inv_softplus = function(x)
{
  log(exp(x)-1) 
}
