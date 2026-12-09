rediscretize_trajectory <- function(x, y, step_length = 6 * 0.04, tolerance = 0.0001) {
  # One point per tolerance interval (ceil + endpoints), so consecutive dense
  # points are never more than `tolerance` apart and the walk cannot stall.
  counts <- as.integer(ceiling(sqrt(diff(x)^2 + diff(y)^2) / tolerance)) + 1L
  n_dense <- sum(counts) - length(counts) + 1L
  dense_x <- dense_y <- numeric(n_dense)
  cursor <- 1L
  for (i in seq_along(counts)) {
    sx <- seq(x[i], x[i + 1L], length.out = counts[i])
    sy <- seq(y[i], y[i + 1L], length.out = counts[i])
    if (i > 1L) {
      sx <- sx[-1L]
      sy <- sy[-1L]
    }
    take <- cursor + seq_along(sx) - 1L
    dense_x[take] <- sx
    dense_y[take] <- sy
    cursor <- cursor + length(sx)
  }
  new_x <- x[1]
  new_y <- y[1]
  while (length(dense_x) > 0L) {
    distances <- sqrt((dense_x - tail(new_x, 1))^2 +
                       (dense_y - tail(new_y, 1))^2)
    j <- which.min(abs(distances - step_length))
    if (distances[j] < step_length - tolerance) break
    new_x <- c(new_x, dense_x[j])
    new_y <- c(new_y, dense_y[j])
    keep <- seq.int(j, length(dense_x))
    dense_x <- dense_x[keep]
    dense_y <- dense_y[keep]
    if (j == 1L) break
  }
  remaining <- sqrt((tail(x, 1L) - tail(new_x, 1L))^2 +
                    (tail(y, 1L) - tail(new_y, 1L))^2)
  if (remaining > step_length) {
    warning(sprintf(paste("rediscretize_trajectory stopped early: the end of the",
                          "trajectory is still %s from the last point after %d",
                          "step(s) of length %s (tolerance=%s)"),
                    format(remaining, digits = 6), length(new_x) - 1L,
                    format(step_length), format(tolerance)), call. = FALSE)
  }
  data.frame(X = new_x, Y = new_y)
}
raw_ids <- unique(raw$fname)
rows_by_animal <- split(seq_len(nrow(raw)), factor(raw$fname, levels = raw_ids))
step_tables <- lapply(seq_along(raw_ids), function(i) {
  g <- raw[rows_by_animal[[i]], ]
  g <- g[complete.cases(g[c("X", "Y")]), ]
  if (nrow(g) < 2L) return(NULL)
  stopifnot(length(unique(g$order)) == 1L, length(unique(g$density)) == 1L)
  path <- rediscretize_trajectory(g$X, g$Y)
  if (nrow(path) < 2L) return(NULL)
  dx <- diff(path$X)
  dy <- diff(path$Y)
  data.frame(fname = raw_ids[i], order = g$order[1], density = g$density[1],
    X = path$X[-1], Y = path$Y[-1], dX = dx, dY = dy,
    direction = atan2(dy, dx))
})
merged_df <- do.call(rbind, Filter(Negate(is.null), step_tables))
merged_df$animal_id <- factor(match(merged_df$fname, unique(merged_df$fname)) - 1L)
rm(raw, rows_by_animal, step_tables)
invisible(gc())
cat("Modeling animals:", nlevels(merged_df$animal_id),
    " Steps:", nrow(merged_df), "\n")
# EQUIVALENCE NOTE: compare these counts and per-animal headings against
# Python's 444 recordings / 23,740 steps when baking. The R port intentionally
# reproduces the dense-point nearest-distance algorithm, not an alternative
# geometric approximation. Floating-point ties need local comparison.
stopifnot(nlevels(merged_df$animal_id) == 444L, nrow(merged_df) == 23740L)
