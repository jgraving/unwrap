# Highest density intervals of numbers and angles, and bands along a predictor.

#' Highest density interval
#'
#' The shortest interval that holds `prob` of the draws, for numbers that are not
#' angles.
#'
#' @param x Draws, without missing values.
#' @param prob Probability mass of the interval.
#' @return A named vector with `low` and `high`.
#' @seealso [interval_row()] for angles too.
#' @examples
#' linear_hdi(qnorm(ppoints(1000)), prob = 0.9)
#' @export
linear_hdi <- function(x, prob = 0.95) {
  x <- sort(as.numeric(x))
  stopifnot(length(x) > 1L, all(is.finite(x)))
  gap <- min(length(x) - 1L, floor(prob * length(x)))
  starts <- seq_len(length(x) - gap)
  j <- starts[which.min(x[starts + gap] - x[starts])]
  c(low = x[j], high = x[j + gap])
}

#' Mean and highest density interval of draws, also of angles
#'
#' @param x Draws of a number, or of an angle in radians.
#' @param angular Whether `x` is an angle. The mean is then the circular mean, and
#'   the interval is computed on the angles next to it.
#' @param prob Probability mass of the interval.
#' @return A named vector with `mean`, `low` and `high`. The bounds of an angle can
#'   lie just outside `[-pi, pi]`, so that `low` is below `high`.
#' @seealso [linear_hdi()], [circular_band()] for a mean direction along a
#'   predictor.
#' @examples
#' interval_row(c(3.1, -3.1, 3.0, -3.0, 3.1), angular = TRUE, prob = 0.8)
#' @export
interval_row <- function(x, angular = FALSE, prob = 0.95) {
  m <- if (angular) circular_mean(x) else mean(x)
  # Unwrap angular intervals around their circular mean before drawing;
  # display endpoints can lie just beyond +/-pi to avoid a false long arc.
  z <- if (angular) m + wrap_pi(x - m) else x
  c(mean = m, linear_hdi(z, prob))
}

#' Mean direction and interval along a predictor, without jumps
#'
#' At each point of a grid, the circular mean of the draws and the shortest interval of
#' the draws around it. The angles are continuous along the grid. Wrapped angles would
#' jump from `pi` to `-pi` where the mean direction crosses the seam.
#'
#' @param draws Angles in radians, as a matrix with one row per draw and one column per
#'   point of the grid.
#' @param prob Probability mass of the interval.
#' @return A list with `center`, `low` and `high`, in radians. They can lie outside
#'   `[-pi, pi]`.
#' @seealso [wrapped_band()] to plot the result, [unwrap_angles()] for a single
#'   sequence.
#' @examples
#' x <- seq(-1, 1, length.out = 5)
#' set.seed(1)
#' draws <- outer(rnorm(200, 3, 0.1), x, `+`)      # one slope, 200 intercepts
#' band <- circular_band(draws)
#' round(band$center, 1)
#' @export
circular_band <- function(draws, prob = 0.90) {
  center <- unwrap_angles(Arg(colMeans(exp(1i * draws))))
  deviations <- wrap_pi(sweep(draws, 2, center, "-"))
  offsets <- apply(deviations, 2, function(z) as.numeric(linear_hdi(z, prob = prob)))
  list(center = center, low = center + offsets[1, ], high = center + offsets[2, ])
}
