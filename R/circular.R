# Angles: wrapping, circular mean and SD, mean resultant length.

#' Wrap angles to the circle
#'
#' `wrap_pi()` wraps radians to `[-pi, pi)`. Use it to report
#' mean-direction draws, predictions and contrasts.
#' `unwrap_circular()` and `unwrap_circular_median()` instead return each
#' angle within `pi` of the circular mean (or median) of all of them, so a
#' cluster that straddles the `+-pi` seam stays continuous.
#'
#' @param x Angles in radians.
#' @return Angles in radians.
#' @examples
#' wrap_pi(c(-4, 0, 4))
#' unwrap_circular(c(3.1, -3.1))
#' @export
wrap_pi <- function(x) (x + pi) %% (2 * pi) - pi

# the unwrapped (no discontinuities)
#' @rdname wrap_pi
#' @export
unwrap_circular = function(x)
{
  mux = circular::mean.circular(x = circular::circular(x = x, template = 'none'))
  centx = atan2(y = sin(x - mux),
                x = cos(x  - mux))
  unwrx = centx + mux
}

# the unwrapped (no discontinuities)
#' @rdname wrap_pi
#' @export
unwrap_circular_median = function(x)
{
  mux = circular::median.circular(x = circular::circular(x = x, template = 'none'))[[1]]
  centx = atan2(y = sin(x - mux),
                x = cos(x  - mux))
  unwrx = centx + mux
}

#' @rdname circular_band
#' @export
unwrap_angles <- function(theta) cumsum(c(theta[1], wrap_pi(diff(theta))))

#' Circular summary statistics
#'
#' `circular_mean()` is the circular mean, `resultant_length()` the mean resultant
#' length, `circular_sd()` the circular SD `sqrt(-2 log R)` about `m`,
#' `resultant_length_from_concentration()` the ratio of Bessel functions `I1(k) / I0(k)` (kappa to mean
#' resultant length) without overflow, and `concentration_from_resultant_length()` its inverse
#' (mean resultant length to kappa).
#'
#' @param a Angles in radians.
#' @param m Centre for the SD (the circular mean by default).
#' @param k Concentration (vector or matrix).
#' @param r Mean resultant length in `[0, 1]`.
#' @return A number (or, for `resultant_length_from_concentration()`, an object shaped like `k`).
#' @examples
#' a <- c(0.1, -0.2, 0.3)
#' circular_mean(a)
#' resultant_length(a)
#' concentration_from_resultant_length(resultant_length_from_concentration(2))
#' @export
circular_mean <- function(a) atan2(mean(sin(a)), mean(cos(a)))

#' @rdname circular_mean
#' @export
resultant_length <- function(a) Mod(mean(exp(1i * a)))

#' @rdname circular_mean
#' @export
circular_sd <- function(a, m = circular_mean(a)) {
  sqrt(-2 * log(min(1, Mod(mean(exp(1i * (a - m)))))))
}
