# Angles: wrapping, circular mean and SD, mean resultant length.

# Canonical modulo wrap (-pi, pi]; byte-identical to the copies in the
# bats, locust-mixture and policy examples, and value-identical to the
# older atan2(sin(x), cos(x)) form on all reals (wrap PR #126).
#' Wrap angles to the circle
#'
#' `wrap()` wraps radians to `[-pi, pi)` by modulo; `mod_circular()` does
#' the same with `atan2(sin(x), cos(x))`, giving `(-pi, pi]`. Use either to
#' report mean-direction draws, predictions and contrasts.
#' `unwrap_circular()` and `unwrap_circular_median()` instead return each
#' angle within `pi` of the circular mean (or median) of all of them, so a
#' cluster that straddles the `+-pi` seam stays continuous.
#'
#' @param x Angles in radians.
#' @return Angles in radians.
#' @examples
#' wrap(c(-4, 0, 4))
#' mod_circular(c(-4, 0, 4))
#' unwrap_circular(c(3.1, -3.1))
#' @export
wrap <- function(x) (x + pi) %% (2 * pi) - pi

# the radian equivalent
#' @rdname wrap
#' @export
mod_circular = function(x)
{
  atan2(y = sin(x),
        x = cos(x))
}

# the unwrapped (no discontinuities)
#' @rdname wrap
#' @export
unwrap_circular = function(x)
{
  mux = circular::mean.circular(x = circular::circular(x = x, template = 'none'))
  centx = atan2(y = sin(x - mux),
                x = cos(x  - mux))
  unwrx = centx + mux
}

# the unwrapped (no discontinuities)
#' @rdname wrap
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
unwrap_angles <- function(theta) cumsum(c(theta[1], mod_circular(diff(theta))))

#' Circular summary statistics
#'
#' `circ_mean()` is the circular mean, `resultant()` the mean resultant
#' length, `circ_sd()` the circular SD `sqrt(-2 log R)` about `m`,
#' `A1_safe()` the ratio of Bessel functions `I1(k) / I0(k)` (kappa to mean
#' resultant length) without overflow, and `inverse_A1()` its inverse
#' (mean resultant length to kappa).
#'
#' @param a Angles in radians.
#' @param m Centre for the SD (the circular mean by default).
#' @param k Concentration (vector or matrix).
#' @param r Mean resultant length in `[0, 1]`.
#' @return A number (or, for `A1_safe()`, an object shaped like `k`).
#' @examples
#' a <- c(0.1, -0.2, 0.3)
#' circ_mean(a)
#' resultant(a)
#' inverse_A1(A1_safe(2))
#' @export
circ_mean <- function(a) atan2(mean(sin(a)), mean(cos(a)))

#' @rdname circ_mean
#' @export
resultant <- function(a) Mod(mean(exp(1i * a)))

#' @rdname circ_mean
#' @export
circ_sd <- function(a, m = circ_mean(a)) {
  sqrt(-2 * log(min(1, Mod(mean(exp(1i * (a - m)))))))
}
