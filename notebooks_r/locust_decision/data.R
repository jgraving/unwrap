# Locust decision: the raw tracks and their re-discretization into steps.
#
# Sourced by notebooks_r/locust_decision/locust_decision.ipynb. R twin of
# the data loading in notebooks/locust_decision/ (load_locust_decision and
# locust_decision.data.decision_steps).

# The raw VR recordings in `data_dir` (X, Y, file name and source table),
# with an animal id per recording in file order. Stops on a missing or
# non-finite position: the Python twin does not drop invalid rows silently.
locust_decision_load_raw <- function(data_dir) {
  files <- sort(list.files(data_dir, pattern = "[.]parquet$", full.names = TRUE),
                method = "radix")
  parts <- lapply(files, function(file) {
    part <- as.data.frame(arrow::read_parquet(file, col_select = c("X", "Y", "fname")))
    part$fname <- as.character(part$fname)
    part$source_table <- if (startsWith(basename(file), "XY_raw_50cm_")) "XY_raw_50cm_" else "XY_raw_8cm_"
    part
  })
  raw <- do.call(rbind, parts)
  rownames(raw) <- NULL
  raw_ids <- unique(raw$fname)
  raw$animal_id <- match(raw$fname, raw_ids) - 1L
  cat("Raw files:", length(files), "recordings:", length(raw_ids), "rows:", nrow(raw), "\n")
  stopifnot(length(files) == 54L, length(raw_ids) == 54L,
            all(is.finite(raw$X)), all(is.finite(raw$Y)))
  raw
}

# Steps of 6 body lengths along every recording. rediscretize_trajectory()
# (R/trajectory.R) densifies each track to one point per tolerance
# (0.1 mm) and walks it: from the current point, the next is the dense
# point further along whose distance is closest to the step length. It runs
# compiled (Rcpp). Recordings without a step are dropped and the surviving
# animals numbered densely from 0 (animal_id, and the factor animal);
# iteration numbers the steps within an animal.
locust_decision_steps <- function(raw) {
  raw_ids <- unique(raw$fname)
  rows_by_animal <- split(seq_len(nrow(raw)), factor(raw$fname, levels = raw_ids))
  step_tables <- lapply(seq_along(raw_ids), function(i) {
    g <- raw[rows_by_animal[[i]], ]
    path <- rediscretize_trajectory(g$X, g$Y, step_length = 6 * 0.04, tolerance = 0.0001)
    if (nrow(path) < 2L) return(NULL)
    dx <- diff(path$X)
    dy <- diff(path$Y)
    data.frame(X = path$X[-1L], Y = path$Y[-1L], dX = dx, dY = dy,
      fname = raw_ids[i], direction = atan2(dy, dx),
      source_animal_id = i - 1L, file_path = g$source_table[1])
  })
  df <- do.call(rbind, Filter(Negate(is.null), step_tables))
  survivors <- sort(unique(df$source_animal_id))
  df$animal_id <- match(df$source_animal_id, survivors) - 1L
  df$animal <- factor(df$animal_id, levels = seq_along(survivors) - 1L)
  df$iteration <- ave(seq_len(nrow(df)), df$animal_id, FUN = seq_along)
  rownames(df) <- NULL
  df
}

# Steps per animal.
locust_decision_step_counts <- function(df) {
  data.frame(animal_id = seq_len(nlevels(df$animal)) - 1L,
             num_steps = as.integer(table(df$animal)))
}

# Each animal's observed heading histogram (16 bins over the circle) as a
# density per radian, for observed_polar_plot.
observed_direction_densities <- function(df, n_bins = 16L) {
  n_ind <- length(unique(df$animal_id))
  bins <- seq(-pi, pi, length.out = n_bins + 1L)
  out <- do.call(rbind, lapply(seq_len(n_ind), function(i) {
    y <- df$direction[df$animal_id == i - 1L]
    bin <- findInterval(wrap_pi(y), bins, rightmost.closed = TRUE)
    data.frame(individual = i, left = head(bins, -1L), right = tail(bins, -1L),
      density = tabulate(bin, nbins = n_bins) / (length(y) * diff(bins)))
  }))
  out$individual <- factor(out$individual, levels = seq_len(n_ind),
                           labels = paste("Individual", seq_len(n_ind)))
  out
}
