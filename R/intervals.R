# Highest-density intervals of numbers and directions, and bands along a predictor.

#' Highest density intervals
#'
#' `linear_hdi()` is the shortest interval holding `prob` of the draws.
#' `interval_row()` returns the mean and HDI, on the circle when
#' `angular = TRUE` (the draws are unwrapped around their circular mean
#' first, so endpoints can lie just beyond `+-pi`).
#'
#' @param x Draws.
#' @param prob Interval mass.
#' @param angular Treat `x` as angles in radians.
#' @return A named numeric vector.
#' @examples
#' linear_hdi(rnorm(1000), 0.9)
#' interval_row(c(3.1, -3.1, 3.0), angular = TRUE)
#' @export
linear_hdi <- function(x, prob = 0.95) {
  x <- sort(as.numeric(x))
  stopifnot(length(x) > 1L, all(is.finite(x)))
  gap <- min(length(x) - 1L, floor(prob * length(x)))
  starts <- seq_len(length(x) - gap)
  j <- starts[which.min(x[starts + gap] - x[starts])]
  c(low = x[j], high = x[j + gap])
}

#' @rdname linear_hdi
#' @export
interval_row <- function(x, angular = FALSE, prob = 0.95) {
  m <- if (angular) circular_mean(x) else mean(x)
  # Unwrap angular intervals around their circular mean before drawing;
  # display endpoints can lie just beyond +/-pi to avoid a false long arc.
  z <- if (angular) m + wrap_pi(x - m) else x
  c(mean = m, linear_hdi(z, prob))
}

#' Draw directions along a grid without jumps at the seam
#'
#' `circular_band()` gives the circular mean direction at each grid point,
#' unwrapped along the grid, and the shortest interval of the draws around
#' it. The angles are continuous, so they can leave `[-pi, pi]`.
#' `wrapped_band()` makes such a curve, with or without its interval, ready
#' to plot on an axis from `lower` to `lower + period`: it repeats the curve
#' once for every whole turn that reaches the axis, and
#' `ggplot2::coord_cartesian()` then clips the copies, so a band that leaves
#' at the top comes back in at the bottom. `unwrap_angles()` removes the
#' whole-turn jumps between neighbouring angles. These are the twins of
#' `unwrap.intervals.circular_band`, `unwrap.plots.plot_wrapped_band` and
#' `numpy.unwrap` in Python.
#'
#' @param draws Matrix of angles in radians, one row per draw and one
#'   column per grid point.
#' @param prob Interval mass.
#' @param x Grid.
#' @param center,low,high Continuous angles along the grid, in the units of
#'   `period`.
#' @param lower,period Lower end of the axis and the length of one turn.
#' @param theta Angles in radians, in order.
#' @return `circular_band()` returns a list with `center`, `low` and `high`
#'   in radians, `wrapped_band()` a data frame with the columns `x`,
#'   `value`, `low`, `high` and `piece` (one number per copy, for the
#'   `group` aesthetic), and `unwrap_angles()` a numeric vector.
#' @examples
#' x <- seq(-1, 1, length.out = 20)
#' draws <- outer(rnorm(200, 3, 0.1), x, `+`)
#' band <- circular_band(draws)
#' wrapped_band(x, band$center, band$low, band$high)
#' @export
circular_band <- function(draws, prob = 0.90) {
  center <- unwrap_angles(Arg(colMeans(exp(1i * draws))))
  deviations <- wrap_pi(sweep(draws, 2, center, "-"))
  offsets <- apply(deviations, 2, function(z) as.numeric(linear_hdi(z, prob = prob)))
  list(center = center, low = center + offsets[1, ], high = center + offsets[2, ])
}
