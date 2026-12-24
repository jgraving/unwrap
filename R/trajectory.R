# Resample recorded trajectories into steps of equal length (the R version of
# unwrap/trajectory.py).

#' Resample a trajectory into steps of equal length
#'
#' Fills in the path `(x, y)` with points at most `tolerance` apart and walks
#' it from its first point. Each next point is the first crossing: the first
#' remaining point at least `step_length` from the previous one in a straight
#' line, where the path first leaves the circle of that radius. Steps follow
#' the path in time order, and whatever a step passes over happened within one
#' step length of its start. The walk stops when the path never leaves that
#' circle again. This is `unwrap.trajectory.rediscretize_trajectory` in Python.
#'
#' @param x,y Coordinates of the trajectory.
#' @param step_length Step length, in the units of `x` and `y`.
#' @param tolerance Largest spacing of the filled-in points, by default a
#'   thousandth of `step_length`.
#' @param return_index Also return the recorded position nearest to each point.
#' @return A data frame with the step points `X`, `Y` (the first is the
#'   first point of the trajectory) and, with `return_index`, the `index` of
#'   the nearest recorded position (from 1).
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
