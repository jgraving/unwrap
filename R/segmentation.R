# Runs of consecutive steps of a trajectory that a model supports.

check_min_length <- function(min_length) {
  if (!is.numeric(min_length) || length(min_length) != 1L || is.na(min_length) ||
      min_length < 1 || min_length != round(min_length)) {
    stop("min_length must be a whole number of at least 1")
  }
  as.integer(min_length)
}

#' Average the scores of a trajectory over its most recent steps
#'
#' The score of a step becomes the weighted mean of that step and of the steps before it, up to
#' `window` steps. Later steps have more weight.
#'
#' @param scores Scores of the steps of one trajectory, in the order they were recorded: a
#'   vector, or a matrix with one row per step and one column per posterior draw.
#' @param valid One value per step. `FALSE` marks a step without a usable score. It keeps its
#'   score, and the average starts again after it. By default these are the steps with a missing
#'   score.
#' @param gap_before One value per step. `TRUE` marks a step whose heading spans a gap in the
#'   recording. It keeps its score and is never averaged, and the average starts again at the
#'   next step.
#' @param window The largest number of steps to average. `window = 1` returns the scores.
#' @return The smoothed scores, in the shape of `scores`.
#' @details
#' A step that lies `age` steps back has the weight `decay^age`, with
#' `decay = 1 - 2 / (1 + sqrt(window))`. To summarize posterior draws, smooth them first and
#' summarize them afterwards, so that every draw stays one trajectory.
#' @seealso [find_segments()]
#' @examples
#' smooth_scores(c(0, 0, 1, 1, 1), window = 3)
#' @export
smooth_scores <- function(scores, valid = NULL, gap_before = NULL, window = 10L) {
  if (!is.numeric(window) || length(window) != 1L || is.na(window) || window < 1 ||
      window != round(window)) {
    stop("window must be a whole number of at least 1")
  }
  table <- as.matrix(scores)
  steps <- nrow(table)
  finite <- rowSums(!is.finite(table)) == 0
  valid <- if (is.null(valid)) finite else as.logical(valid)
  gap_before <- if (is.null(gap_before)) logical(steps) else as.logical(gap_before)
  if (length(valid) != steps || length(gap_before) != steps) {
    stop("valid and gap_before need one value per step")
  }
  if (anyNA(valid) || anyNA(gap_before)) stop("valid and gap_before must not be missing")
  if (any(valid & !finite)) stop("valid steps must have finite scores")

  out <- table
  decay <- 1 - 2 / (1 + sqrt(window))
  recent <- integer(0)
  for (i in if (window > 1) seq_len(steps) else integer(0)) {
    if (!valid[i] || gap_before[i]) {
      recent <- integer(0)
      next
    }
    recent <- utils::tail(c(recent, i), window)
    w <- decay^rev(seq_along(recent) - 1L)
    out[i, ] <- colSums(table[recent, , drop = FALSE] * (w / sum(w)))
  }
  if (is.matrix(scores)) out else out[, 1L]
}

#' Find the runs of consecutive steps whose support reaches a threshold
#'
#' This is a rule for scores that a model already gave. It is not a model of when an individual
#' changes its behavior, and it does not estimate change points.
#'
#' @param support Support for each step, in the order the steps of a group were recorded, such as
#'   the posterior probability that its heading is directed. A step with missing support ends a
#'   segment.
#' @param group The trajectory of each step. A segment never spans two trajectories.
#' @param gap_before `TRUE` marks a step after a gap in the recording. A segment ends before it,
#'   and a new one can start at it.
#' @param threshold A step is supported if its support is at least this.
#' @param min_length The smallest number of steps in a segment.
#' @param average A named list of other values to average over each segment, with missing values
#'   left out.
#' @return A data frame with one row per segment:
#'
#'   - `group`: its trajectory, if `group` is given;
#'   - `start`, `end`: positions of its first and last step in `support`, from 1;
#'   - `length`: number of steps;
#'   - `at_start`: whether it starts at the first step of the trajectory, so that its true start
#'     may lie before the recording;
#'   - `mean_support`: mean support of its steps;
#'   - one column per entry of `average`.
#' @seealso [first_segment()] for posterior draws, [smooth_scores()]
#' @examples
#' support <- c(0.2, 0.9, 0.8, 0.9, 0.7, 0.1, 0.9, 0.3, 0.8, 0.9, 0.9)
#' find_segments(support, min_length = 3)
#' @export
find_segments <- function(support, group = NULL, gap_before = NULL, threshold = 0.5,
                          min_length = 5L, average = NULL) {
  min_length <- check_min_length(min_length)
  support <- as.numeric(support)
  n <- length(support)
  gaps <- if (is.null(gap_before)) logical(n) else as.logical(gap_before)
  groups <- if (is.null(group)) integer(n) else if (is.factor(group)) as.character(group) else group
  for (values in c(list(gaps, groups), average)) {
    if (length(values) != n) {
      stop("group, gap_before and average need one value per step")
    }
  }
  if (anyNA(groups)) stop("group has missing values")
  if (anyNA(gaps)) stop("gap_before has missing values")
  columns <- c("start", "end", "length", "at_start", "mean_support")
  if (length(average) && (is.null(names(average)) || any(names(average) == ""))) {
    stop("average must be a named list")
  }
  taken <- intersect(c("group", columns), names(average))
  if (length(taken)) {
    stop("average has ", paste(taken, collapse = ", "),
         ", which the result already has a column for")
  }

  first <- last <- integer(0)
  at_start <- logical(0)
  for (name in unique(groups)) {
    rows <- which(groups == name)
    supported <- !is.na(support[rows]) & support[rows] >= threshold
    # a run starts where the support starts, or at a gap
    starts <- supported & c(TRUE, !utils::head(supported, -1L) | gaps[rows][-1L])
    run <- cumsum(starts)
    for (number in seq_len(max(run))) {
      members <- rows[supported & run == number]
      if (length(members) < min_length) next
      first <- c(first, members[1L])
      last <- c(last, members[length(members)])
      at_start <- c(at_start, members[1L] == rows[1L])
    }
  }
  over_segments <- function(values) {
    vapply(seq_along(first), function(k) {
      inside <- seq.int(first[k], last[k])
      inside <- inside[groups[inside] == groups[first[k]]]
      mean(as.numeric(values[inside]), na.rm = TRUE)
    }, numeric(1))
  }
  size <- vapply(seq_along(first), function(k) {
    sum(groups[seq.int(first[k], last[k])] == groups[first[k]])
  }, integer(1))
  out <- data.frame(start = first, end = last, length = size, at_start = at_start,
                    mean_support = over_segments(support))
  for (name in names(average)) out[[name]] <- over_segments(average[[name]])
  if (!is.null(group)) out <- cbind(group = groups[first], out)
  out
}

#' Find where the first segment starts in every posterior draw
#'
#' @param supported A logical matrix with one row per step of a trajectory, in the order they
#'   were recorded, and one column per posterior draw. Set a step that cannot be used, such as
#'   one that spans a gap, to `FALSE`. It ends a segment.
#' @param min_length The smallest number of consecutive supported steps in a segment.
#' @return For every draw, the position of the first step of the first segment, from 1, or `NA`
#'   if there is no segment.
#' @seealso [summarize_first_segment()], [find_segments()]
#' @examples
#' supported <- cbind(c(FALSE, TRUE, TRUE, TRUE), c(TRUE, TRUE, TRUE, FALSE),
#'                    c(FALSE, FALSE, TRUE, FALSE))
#' first_segment(supported, min_length = 3)
#' @export
first_segment <- function(supported, min_length = 5L) {
  min_length <- check_min_length(min_length)
  if (!is.matrix(supported) || !is.logical(supported) || anyNA(supported)) {
    stop("supported must be a matrix of TRUE and FALSE, with a row per step and a column per draw")
  }
  starts <- rep(NA_integer_, ncol(supported))
  run <- integer(ncol(supported))
  for (i in seq_len(nrow(supported))) {
    run <- ifelse(supported[i, ], run + 1L, 0L)
    starts[is.na(starts) & run == min_length] <- i - min_length + 1L
  }
  starts
}

#' Summarize when the first segment starts
#'
#' @param starts Start of the first segment in each draw, from [first_segment()].
#' @param prob Probability mass of the highest density interval (HDI).
#' @return A list with `probability`, the share of draws with a segment, and over these draws the
#'   `median` start and its HDI, `lo` and `hi`, as steps of the trajectory. They are `NA` if no
#'   draw has a segment.
#' @seealso [first_segment()]
#' @examples
#' summarize_first_segment(c(2, 3, 3, 3, 4, NA, NA, 3, 2, 3))
#' @export
summarize_first_segment <- function(starts, prob = 0.90) {
  found <- starts[!is.na(starts)]
  if (!length(found)) {
    return(list(probability = 0, median = NA_integer_, lo = NA_integer_, hi = NA_integer_))
  }
  interval <- if (length(found) > 1L) linear_hdi(found, prob = prob) else rep(found, 2L)
  list(probability = length(found) / length(starts),
       median = as.integer(stats::quantile(found, 0.5, type = 1, names = FALSE)),
       lo = as.integer(interval[1L]), hi = as.integer(interval[2L]))
}
