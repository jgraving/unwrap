# Angles: wrapping, circular mean and SD, mean resultant length, resultant vectors.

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

#' Resultant vector of each group of angles
#'
#' Makes a table with one row per group of angles. A group is all angles that
#' share a mean direction, such as one individual in one condition.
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
