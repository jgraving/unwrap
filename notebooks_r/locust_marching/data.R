# Locust density/order: the raw tracks, their re-discretization into steps
# and the modelling table.
#
# Sourced by notebooks_r/locust_marching/locust_marching.ipynb. R twin of
# notebooks/locust_marching/data.py.

# The raw per-animal tracking parts (X, Y, file name, order, density) from
# the locust_marching data directory. Stops on an unreadable part.
locust_load_raw <- function(data_dir) {
  files <- sort(list.files(data_dir, pattern = "^XY_part_.*[.]parquet$", full.names = TRUE))
  # a missing part would drop its recordings; checkouts made before 2026-12-24 lack four
  missing <- setdiff(sprintf("XY_part_%05d.parquet", seq_len(111L) - 1L), basename(files))
  if (length(missing) > 0L) {
    stop(length(missing), " of 111 locust files are missing in ", data_dir, " (",
         paste(head(missing, 4L), collapse = ", "), "). Update the unwrap-data checkout with git pull.",
         call. = FALSE)
  }
  # an unreadable part stops here: leaving it out would drop its recordings
  parts <- lapply(files, function(f) as.data.frame(arrow::read_parquet(f,
    col_select = c("X", "Y", "fname", "order", "density"))))
  raw <- do.call(rbind, parts)
  raw$fname <- as.character(raw$fname)
  raw
}

# Step length of both locust studies: 9 body lengths of 4 cm, in the units of
# the recorded positions (m). Set it in Python (locust_marching/data.py) and in
# the data.R of both studies.
LOCUST_STEP_LENGTH <- 9 * 0.04

# Steps of LOCUST_STEP_LENGTH along every track. rediscretize_trajectory()
# (R/trajectory.R) fills in each track with points at most 0.1 mm apart and
# walks it: from the current point, the next is where the track first gets one
# step length away. One row per step with its condition, end point,
# displacement and direction; animal_id numbers the animals densely from 0.
locust_rediscretize <- function(raw) {
  raw_ids <- unique(raw$fname)
  rows_by_animal <- split(seq_len(nrow(raw)), factor(raw$fname, levels = raw_ids))
  step_tables <- lapply(seq_along(raw_ids), function(i) {
    g <- raw[rows_by_animal[[i]], ]
    g <- g[complete.cases(g[c("X", "Y")]), ]
    if (nrow(g) < 2L) return(NULL)
    stopifnot(length(unique(g$order)) == 1L, length(unique(g$density)) == 1L)
    path <- rediscretize_trajectory(g$X, g$Y, step_length = LOCUST_STEP_LENGTH, tolerance = 0.0001)
    if (nrow(path) < 2L) return(NULL)
    dx <- diff(path$X)
    dy <- diff(path$Y)
    data.frame(fname = raw_ids[i], order = g$order[1], density = g$density[1],
      X = path$X[-1], Y = path$Y[-1], dX = dx, dY = dy,
      direction = atan2(dy, dx))
  })
  merged_df <- do.call(rbind, Filter(Negate(is.null), step_tables))
  merged_df$animal_id <- factor(match(merged_df$fname, unique(merged_df$fname)) - 1L)
  merged_df
}

# The step-level modelling table of the hierarchical fits: the wrapped
# heading y and the predictors scaled to [-1, 1] (order linearly, density
# on the log2 scale).
locust_fit_table <- function(merged_df) {
  data <- merged_df
  # The saved fits store a heading of 180 degrees as +pi, and wrap_pi() gives -pi.
  data$y <- atan2(sin(data$direction), cos(data$direction))
  data$t_order <- 2 * data$order - 1
  data$t_density <- 2 * log2(data$density) / log2(64) - 1
  data
}

# One row per locust: the direction y of its mean step (the steps have equal
# length) and its scaled predictors.
mean_direction_table <- function(data) {
  ids <- droplevels(factor(data$animal_id))
  first <- match(levels(ids), as.character(data$animal_id))
  data.frame(animal_id = levels(ids),
    y = atan2(as.vector(rowsum(sin(data$y), ids)), as.vector(rowsum(cos(data$y), ids))),
    data[first, c("order", "density", "t_density", "t_order")], row.names = NULL)
}
