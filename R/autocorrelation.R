# The correlation between successive turns of recorded trajectories, to choose a step
# length.

#' Correlation between successive turns at each step length, to choose one
#'
#' At a step length that is too short, the steps oversample the path: a bend spans several steps,
#' so successive turns are alike. The correlation is compared with that of the same turns in
#' random order.
#'
#' @param trajectories A list with the recorded trajectory of each individual: a matrix or data
#'   frame whose first two columns are the coordinates, or a list of these for a trajectory with
#'   gaps.
#' @param step_lengths The step lengths to try, in the unit of the positions.
#' @param n_starts Number of starting points per trajectory.
#' @param min_pairs Number of pairs of successive turns that a start needs. An individual
#'   without such a start is left out at that step length.
#' @param block_steps Length of the blocks of path that the bootstrap resamples, in steps.
#' @param n_draws Number of random orders and of bootstrap samples.
#' @param prob Probability mass of the intervals.
#' @param seed Seed of the random numbers at each step length.
#' @return A data frame with one row per `step_length`: the correlation `r` and its interval
#'   (`lo`, `hi`), the mean and interval for turns in random order (`null_mean`, `null_lo`,
#'   `null_hi`), `passes`, whether `r` is not above `null_hi`, the number of `individuals`, and
#'   `pairs`, the number of pairs of turns, averaged over the starts and summed over individuals.
#' @details
#' **Starting points.** Where a walk along a trajectory starts is arbitrary, and each start gives
#' other steps. Every trajectory is therefore cut into steps from `n_starts` points, spaced
#' evenly up to the first crossing ([rediscretize_trajectory()]). The correlation is Pearson's,
#' between the sines of successive turns. It is averaged over the starts of an individual and
#' then over individuals, which all count the same.
#'
#' **Intervals.** The bootstrap resamples individuals and, within each, blocks of its path. The
#' starts of an individual cut the same path, so they share each random order and each set of
#' blocks. Otherwise the interval of the null would be too narrow.
#'
#' **False alarms.** On simulated trajectories without excess correlation, about 10% failed
#' instead of the nominal 5%, so a narrow failure is weak evidence.
#' @seealso [rediscretize_trajectory()],
#'   [Rediscretizing trajectories](https://circularstats.org/unwrap/rediscretization/)
#' @examples
#' # a smooth path, whose bends are longer than the shortest step
#' set.seed(1)
#' path <- function() {
#'   bend <- stats::filter(rnorm(10000, 0, 0.03), rep(1, 10), circular = TRUE)
#'   heading <- cumsum(bend)
#'   cbind(cumsum(cos(heading)), cumsum(sin(heading)))
#' }
#' paths <- replicate(3, path(), simplify = FALSE)
#' step_length_correlation(paths, c(2, 80), n_starts = 2, n_draws = 100)
#' @export
step_length_correlation <- function(trajectories, step_lengths, n_starts = 10L, min_pairs = 10L,
                                    block_steps = 4, n_draws = 1000L, prob = 0.9, seed = 0) {
  stopifnot(all(step_lengths > 0))
  pieces <- lapply(trajectories, function(trajectory) {
    if (is.data.frame(trajectory) || is.matrix(trajectory)) trajectory <- list(trajectory)
    lapply(trajectory, function(p) cbind(as.double(p[, 1]), as.double(p[, 2])))
  })
  tail <- (1 - prob) / 2
  edges <- function(v) stats::quantile(v, c(tail, 1 - tail), names = FALSE)
  rows <- lapply(step_lengths, function(step_length) {
    set.seed(seed)
    kept <- Filter(Negate(is.null), lapply(pieces, function(trajectory) {
      cut <- turns_from_starts(trajectory, step_length, n_starts)
      out <- individual_turn_correlation(cut$turns, cut$path_length, min_pairs, block_steps,
                                         n_draws)
      if (is.null(out) || !is.finite(out$r)) return(NULL)
      out$pairs <- mean(vapply(cut$turns, function(t) sum(t$followed), numeric(1)))
      out
    }))
    n <- length(kept)
    row <- data.frame(step_length = step_length, r = NA_real_, lo = NA_real_, hi = NA_real_,
      null_mean = NA_real_, null_lo = NA_real_, null_hi = NA_real_, passes = NA,
      individuals = n, pairs = 0)
    if (n == 0L) return(row)
    r <- vapply(kept, `[[`, numeric(1), "r")
    # individuals in rows, draws in columns
    shuffled <- do.call(rbind, lapply(kept, `[[`, "shuffled"))
    resampled <- do.call(rbind, lapply(kept, `[[`, "resampled"))
    # Repeated blocks lower the correlation of a short path, so each
    # individual's draws are centred on its own correlation.
    resampled <- resampled + r - rowMeans(resampled, na.rm = TRUE)
    pick <- cbind(sample.int(n, n * n_draws, replace = TRUE),
                  sample.int(n_draws, n * n_draws, replace = TRUE))
    interval <- edges(rowMeans(matrix(resampled[pick], n_draws), na.rm = TRUE))
    null <- colMeans(shuffled, na.rm = TRUE)
    range <- edges(null)
    row[2:10] <- list(mean(r), interval[1], interval[2], mean(null), range[1], range[2],
                      mean(r) <= range[2], n, sum(vapply(kept, `[[`, numeric(1), "pairs")))
    row
  })
  do.call(rbind, rows)
}

# The first-crossing walk on straight lines between the recorded positions
# (x, y), from `start` along the path. `along` is the path length at each
# position. The step points and their path lengths.
crossings_from <- function(x, y, along, start, step_length) {
  n <- length(x)
  i <- min(findInterval(start, along), n - 1L)
  w <- (start - along[i]) / (along[i + 1L] - along[i])
  here_x <- x[i] + w * (x[i + 1L] - x[i])
  here_y <- y[i] + w * (y[i + 1L] - y[i])
  at <- start
  out <- list(c(here_x, here_y, at))
  repeat {
    # the first recorded position a step length away: the line that ends there
    # leaves the circle, because every line before it stays inside
    first <- i + 1L
    chunk <- 64L
    j <- NA_integer_
    while (first <= n) {
      k <- first:min(n, first + chunk - 1L)
      far <- which((x[k] - here_x)^2 + (y[k] - here_y)^2 >= step_length^2)
      if (length(far)) {
        j <- k[far[1]]
        break
      }
      first <- first + chunk
      chunk <- 2L * chunk
    }
    if (is.na(j)) return(do.call(rbind, out))
    if (j - 1L <= i) {
      from_x <- here_x
      from_y <- here_y
      from_at <- at
    } else {
      from_x <- x[j - 1L]
      from_y <- y[j - 1L]
      from_at <- along[j - 1L]
    }
    dx <- x[j] - from_x
    dy <- y[j] - from_y
    a <- dx^2 + dy^2
    b <- 2 * ((from_x - here_x) * dx + (from_y - here_y) * dy)
    c <- (from_x - here_x)^2 + (from_y - here_y)^2 - step_length^2
    t <- min((-b + sqrt(max(b^2 - 4 * a * c, 0))) / (2 * a), 1)
    here_x <- from_x + t * dx
    here_y <- from_y + t * dy
    at <- from_at + t * sqrt(a)
    i <- j - 1L
    out[[length(out) + 1L]] <- c(here_x, here_y, at)
  }
}

# The turns of one individual, cut into steps from each starting point: for each
# start the sine of every turn, where along the path it is (the pieces end to
# end), and whether the next turn comes from the same piece; and the length of
# the path.
turns_from_starts <- function(pieces, step_length, n_starts) {
  parts <- rep(list(list()), n_starts)
  offset <- 0
  for (p in pieces) {
    if (nrow(p) < 2L) next
    moved <- c(TRUE, rowSums(diff(p) != 0) > 0)  # not standing still
    x <- p[moved, 1]
    y <- p[moved, 2]
    if (length(x) < 2L) next
    along <- c(0, cumsum(sqrt(diff(x)^2 + diff(y)^2)))
    first <- crossings_from(x, y, along, 0, step_length)
    if (nrow(first) > 1L) for (k in seq_len(n_starts)) {
      path <- if (k == 1L) first else
        crossings_from(x, y, along, first[2, 3] * (k - 1) / n_starts, step_length)
      n <- nrow(path) - 2L  # turns
      if (n < 1L) next
      sine <- sin(diff(atan2(diff(path[, 2]), diff(path[, 1]))))
      parts[[k]][[length(parts[[k]]) + 1L]] <- data.frame(
        sine = sine, position = path[seq_len(n) + 1L, 3] + offset,
        followed = seq_len(n) < n)
    }
    offset <- offset + along[length(along)]
  }
  none <- data.frame(sine = numeric(), position = numeric(), followed = logical())
  list(turns = lapply(parts, function(t) if (length(t)) do.call(rbind, t) else none),
       path_length = offset)
}

# The turn of `reference` nearest to each `position` along the path, and whether
# it is the first one matched to that turn.
nearest_turns <- function(position, reference) {
  n <- length(reference)
  left <- pmin(pmax(findInterval(position, reference), 1L), n)
  right <- pmin(left + 1L, n)
  near <- ifelse(position - reference[left] < reference[right] - position, left, right)
  list(near = near, first = c(TRUE, diff(near) != 0))
}

# Pearson correlation from the number of pairs and the sums of the two
# variables, their squares and their product.
pearson_from_sums <- function(n, a, b, aa, bb, ab) {
  (ab - a * b / n) / suppressWarnings(sqrt((aa - a^2 / n) * (bb - b^2 / n)))
}

# The turning-angle correlation of one individual, averaged over its starting
# points, with `n_draws` values for shuffled turns and for resampled blocks of
# its path. NULL without a usable start.
individual_turn_correlation <- function(turns, path_length, min_pairs, block_steps, n_draws) {
  turns <- Filter(function(t) sum(t$followed) >= min_pairs, turns)
  if (!length(turns)) return(NULL)
  n_starts <- length(turns)
  sizes <- vapply(turns, nrow, integer(1))
  observed <- numeric(n_starts)
  shuffled <- resampled <- matrix(NA_real_, n_starts, n_draws)

  # One shuffle per draw for all starts: the turns of one start, the reference,
  # get random ranks, and a turn of another start takes the rank of the nearest
  # of them along the path. Draws are in rows.
  reference <- sample.int(n_starts, n_draws, replace = TRUE)
  ranks <- matrix(stats::runif(n_draws * max(sizes)), n_draws)
  # The same blocks of path for all starts, on a circle.
  n_blocks <- max(1, ceiling(mean(sizes) / block_steps))
  begin <- stats::runif(n_draws * n_blocks) * path_length
  end <- begin + path_length / n_blocks

  for (k in seq_len(n_starts)) {
    t <- turns[[k]]
    n <- nrow(t)
    i <- which(t$followed)
    a <- t$sine[i]
    b <- t$sine[i + 1L]
    observed[k] <- pearson_from_sums(length(i), sum(a), sum(b), sum(a^2), sum(b^2), sum(a * b))
    for (r in seq_len(n_starts)) {
      draws <- which(reference == r)
      m <- length(draws)
      if (!m) next
      match <- nearest_turns(t$position, turns[[r]]$position)
      key <- ranks[draws, match$near, drop = FALSE]
      again <- which(!match$first)
      if (length(again)) key[, again] <- stats::runif(m * length(again))
      # sort every row at once: by row, then by rank
      sorted <- order(rep(seq_len(m), n), key)
      order_ <- matrix(t$sine[rep(seq_len(n), each = m)[sorted]], m, byrow = TRUE)
      a_ <- order_[, i, drop = FALSE]
      b_ <- order_[, i + 1L, drop = FALSE]
      shuffled[k, draws] <- pearson_from_sums(length(i), rowSums(a_), rowSums(b_),
        rowSums(a_^2), rowSums(b_^2), rowSums(a_ * b_))
    }
    middle <- (t$position[i] + t$position[i + 1L]) / 2
    a <- a - mean(t$sine)  # so that the sums stay exact
    b <- b - mean(t$sine)
    up_to_end <- findInterval(end, middle, left.open = TRUE) + 1L
    up_to_begin <- findInterval(begin, middle, left.open = TRUE) + 1L
    wrapped <- findInterval(end - path_length, middle, left.open = TRUE) + 1L
    sums <- lapply(list(rep(1, length(a)), a, b, a^2, b^2, a * b), function(v) {
      total <- c(0, cumsum(v))
      rowSums(matrix(total[up_to_end] - total[up_to_begin] + total[wrapped], n_draws))
    })
    value <- do.call(pearson_from_sums, sums)
    resampled[k, ] <- ifelse(sums[[1]] >= 3, value, NA)
  }
  finite_mean <- function(m) {
    ok <- is.finite(m)
    m[!ok] <- 0
    colSums(m) / colSums(ok)
  }
  list(r = mean(observed), shuffled = finite_mean(shuffled), resampled = finite_mean(resampled))
}
