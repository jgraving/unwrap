# Trajectories resampled into steps of equal length.

#' Resample a trajectory into points at equal straight-line distances
#'
#' The walk starts at the first point and goes along the path. The next point is where the path
#' first leaves the circle with the radius `step_length` around the current point. It ends when
#' the path does not leave that circle again.
#'
#' @param x,y Coordinates of the trajectory, in time order.
#' @param step_length Straight-line length of a step, in the unit of the coordinates.
#' @param tolerance Spacing of the points that are filled in between the recorded positions. The
#'   steps are longer than `step_length` by at most this.
#' @param return_index Also return the recorded position nearest to each point.
#' @return A data frame with the points, `X` and `Y`, and with `return_index` the `index` of the
#'   nearest recorded position, from 1. It gives the time of each step.
#' @seealso [step_length_correlation()] to choose the step length,
#'   [Rediscretizing trajectories](https://circularstats.org/unwrap/rediscretization/)
#' @examples
#' # a path with a right angle, cut into steps of the length 2
#' path <- rediscretize_trajectory(c(0, 1, 2, 3, 3, 3, 3), c(0, 0, 0, 0, 1, 2, 3), 2)
#' path
#' atan2(diff(path$Y), diff(path$X))     # the heading of each step
#' @export
rediscretize_trajectory <- function(x, y, step_length, tolerance = step_length / 1000,
                                    return_index = FALSE) {
  x <- as.double(x)
  y <- as.double(y)
  if (length(x) < 2L) {
    path <- data.frame(X = x, Y = y)
    if (return_index) path$index <- seq_along(x)
    return(path)
  }
  dense <- densely_interpolate(x, y, tolerance)
  kept <- first_crossings(dense$x, dense$y, step_length)
  path <- data.frame(X = dense$x[kept], Y = dense$y[kept])
  if (return_index) path$index <- as.integer(round(dense$source[kept])) + 1L
  path
}

# Points at most `tolerance` apart along the path, end points of every recorded
# segment included, and where each lies in units of recorded positions (from 0:
# 2.25 is a quarter of the way from the third position to the fourth).
densely_interpolate <- function(x, y, tolerance) {
  segment <- sqrt(diff(x)^2 + diff(y)^2)
  counts <- as.integer(ceiling(segment / tolerance)) + 1L
  # The first segment keeps its start point. The others drop theirs, which is
  # the end of the segment before.
  kept <- counts
  kept[-1] <- kept[-1] - 1L
  id <- rep(seq_along(counts) - 1L, kept)
  k <- seq_along(id) - 1L - rep(cumsum(kept) - kept, kept)
  k[id > 0L] <- k[id > 0L] + 1L
  intervals <- pmax(counts[id + 1L] - 1L, 1L)
  # As numpy.linspace: start + k * spacing, with the end point set exactly.
  dense_x <- k * ((x[id + 2L] - x[id + 1L]) / intervals) + x[id + 1L]
  dense_y <- k * ((y[id + 2L] - y[id + 1L]) / intervals) + y[id + 1L]
  end <- k == counts[id + 1L] - 1L & counts[id + 1L] > 1L
  dense_x[end] <- x[id[end] + 2L]
  dense_y[end] <- y[id[end] + 2L]
  list(x = dense_x, y = dense_y, source = id + k / intervals)
}

# Indices of the points kept by the walk of rediscretize_trajectory(). The
# search goes in chunks, because the next point is usually close.
first_crossings <- function(x, y, step_length, chunk = 4096L) {
  n <- length(x)
  kept <- 1L
  repeat {
    here <- kept[length(kept)]
    found <- NA_integer_
    start <- here
    while (start <= n) {
      j <- start:min(n, start + chunk - 1L)
      hit <- which(sqrt((x[j] - x[here])^2 + (y[j] - y[here])^2) >= step_length)
      if (length(hit)) {
        found <- j[hit[1]]
        break
      }
      start <- start + chunk
    }
    if (is.na(found) || found == here) return(kept)
    kept <- c(kept, found)
  }
}
