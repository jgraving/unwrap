# Angles: wrapping, circular mean and standard deviation, mean resultant length, and
# resultant vectors.

#' Wrap angles to the circle
#'
#' Use it to report mean directions, predictions and contrasts from a model whose
#' mean direction has an identity link.
#'
#' @param x Angles in radians.
#' @return The same directions in `[-pi, pi)`. Both `-pi` and `pi` become `-pi`.
#' @seealso [unwrap_circular()] keeps a cluster of angles together instead.
#' @examples
#' wrap_pi(c(-4, 0, 4))
#' @export
wrap_pi <- function(x) (x + pi) %% (2 * pi) - pi

# the unwrapped (no discontinuities)
#' Move angles next to their circular mean
#'
#' A cluster of directions around `pi` has angles near `pi` and near `-pi`. These
#' functions add or subtract whole turns, so that the angles of a cluster are close to
#' each other. The result can be plotted on a linear axis or summarized with
#' functions for ordinary numbers.
#'
#' @param x Angles in radians.
#' @return The angles, each within `pi` of the circular mean
#'   (`unwrap_circular()`) or the circular median (`unwrap_circular_median()`) of
#'   all of them. They can lie outside `[-pi, pi)`.
#' @seealso [unwrap_circular_deg()] for degrees, [unwrap_angles()] for angles in a
#'   sequence.
#' @examples
#' unwrap_circular(c(3.1, -3.1))
#' unwrap_circular_median(c(3.1, -3.1, 3.0))
#' @export
unwrap_circular = function(x)
{
  mux = circular::mean.circular(x = circular::circular(x = x, template = 'none'))
  centx = atan2(y = sin(x - mux),
                x = cos(x  - mux))
  unwrx = centx + mux
}

# the unwrapped (no discontinuities)
#' @rdname unwrap_circular
#' @export
unwrap_circular_median = function(x)
{
  mux = circular::median.circular(x = circular::circular(x = x, template = 'none'))[[1]]
  centx = atan2(y = sin(x - mux),
                x = cos(x  - mux))
  unwrx = centx + mux
}

#' Remove whole-turn jumps from a sequence of angles
#'
#' Adds or subtracts whole turns, so that successive angles differ by at most `pi`.
#' Use it for a mean direction along a predictor or over time.
#'
#' @param theta Angles in radians, in order.
#' @return The angles as a continuous sequence that starts at the first one.
#' @seealso [circular_band()] for posterior draws along a grid.
#' @examples
#' unwrap_angles(c(3.0, 3.1, -3.1, -3.0))
#' @export
unwrap_angles <- function(theta) cumsum(c(theta[1], wrap_pi(diff(theta))))

#' Circular mean of angles
#'
#' The direction of the mean vector of the angles. If the angles cancel out, as 0
#' and `pi` do, the direction is arbitrary.
#'
#' @param a Angles in radians.
#' @return The mean direction in radians, in `[-pi, pi]`.
#' @seealso [resultant_length()] for how closely the angles agree,
#'   [interval_row()] for the mean with an interval.
#' @examples
#' circular_mean(c(3.0, -3.1))
#' @export
circular_mean <- function(a) atan2(mean(sin(a)), mean(cos(a)))

#' Mean resultant length of angles
#'
#' The length of the mean vector of the angles: how closely they agree.
#'
#' @param a Angles in radians.
#' @return A number from 0 (no common direction) to 1 (all angles are equal).
#' @seealso [circular_mean()],
#'   [concentration_from_resultant_length()] for the concentration of a von Mises
#'   distribution with this value.
#' @examples
#' resultant_length(c(0.1, -0.2, 0.3))
#' @export
resultant_length <- function(a) Mod(mean(exp(1i * a)))

#' Circular standard deviation of angles
#'
#' Computed as `sqrt(-2 * log(R))`, where `R` is the mean length of the angles'
#' vectors in the direction `m`.
#'
#' @param a Angles in radians.
#' @param m Center, in radians. The default is the circular mean.
#' @return The standard deviation in radians. It has no upper bound.
#' @seealso [resultant_length()]
#' @examples
#' circular_sd(c(0.1, -0.2, 0.3))
#' @export
circular_sd <- function(a, m = circular_mean(a)) {
  sqrt(-2 * log(min(1, Mod(mean(exp(1i * (a - m)))))))
}

#' Resultant vector of each group of angles
#'
#' Makes a table with one row per group of angles. A group is all angles that
#' share a mean direction, such as those of one individual in one condition.
#' [marginal_von_mises()] is fitted to this table. Every predictor of that model
#' has to be in `by`, because it needs one value per group.
#'
#' @param data A data frame with one row per angle.
#' @param angle Name of the column of angles, in radians.
#' @param by Names of the columns that define a group.
#' @return A data frame with one row per group: the columns of `by`, the number
#'   of angles `n`, and the resultant vector `C` and `S`, the sums of the
#'   cosines and sines of the angles. The rows are sorted as by
#'   [stats::aggregate()], with the first column of `by` varying fastest.
#'   A missing angle or label is an error.
#' @seealso [marginal_von_mises()], [draw_group_directions()]
#' @examples
#' data <- data.frame(individual = c("a", "a", "b", "b", "b"),
#'                    heading = c(0.1, 0.4, 2.9, -3.1, 3.0))
#' resultant_vectors(data, "heading", by = "individual")
#' @export
resultant_vectors <- function(data, angle, by) {
  absent <- setdiff(c(angle, by), names(data))
  if (length(absent)) stop("no column ", paste(absent, collapse = ", "), " in the data")
  reserved <- intersect(c("n", "C", "S"), by)
  if (length(reserved)) {
    stop("rename the columns ", paste(reserved, collapse = ", "), ": the result uses these names")
  }
  angles <- data[[angle]]
  if (any(!is.finite(angles))) {
    stop(sum(!is.finite(angles)), " angles are missing or infinite; leave them out first")
  }
  labels <- as.data.frame(data)[by]
  if (anyNA(labels)) {
    stop(sum(!stats::complete.cases(labels)), " angles have no label in ",
         paste(by, collapse = ", "), "; leave them out first")
  }
  stats::aggregate(data.frame(n = 1L, C = cos(angles), S = sin(angles)), by = labels, FUN = sum)
}
