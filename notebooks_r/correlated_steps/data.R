# Correlated steps: the step tables.
#
# Sourced by notebooks_r/correlated_steps/correlated_steps.ipynb.
# R twin of notebooks/correlated_steps/data.py. Each loader builds the
# step table of one study the way that study's R notebook does (the code is
# taken from the notebook cells named in each function, which keep it inline)
# and adds three columns that define the serial structure:
#
#   animal  the unit of the permutation null and of the centring,
#   run     an uninterrupted stretch of one animal's steps,
#   pos     the step's position along its run (0, 1, 2, ...).
#
# Every trajectory loader takes the step length in the study's unit (body
# lengths, m), so that the step-length sweep (hac_step_length_sweep() in
# posthoc.R) rebuilds each table with the study's own code; the default is
# the study's step, whose table is checked against the study notebook's.
# hac_thin() keeps every k-th step of each run and hac_lag_pairs() finds the
# pairs of steps k apart along a run. Sourcing needs the package (R/)
# (ensure_data, wrap_pi), R/trajectory.R
# (rediscretize_trajectory) and the step tables of two studies,
# notebooks_r/bat_homing/data.R and notebooks_r/zebra_group_escape/data.R.

HAC_STUDIES <- data.frame(
  key = c("locust_marching", "locust_decision", "bat_homing",
          "zebra_group_escape", "beetle_light_pollution"),
  title = c("Locust density–order", "Locust mixture", "Bats",
            "Zebras", "Beetles"),
  spacing = c(9, 9, 20, 5, 1),
  unit = c("body lengths", "body lengths", "m", "m", "trials"),
  heading = c("y", "direction", "HeadingRadians", "Heading", "HeadingRadians"),
  stringsAsFactors = FALSE)
rownames(HAC_STUDIES) <- HAC_STUDIES$key

hac_with_runs <- function(df, animal, run, pos) {
  df$animal <- as.character(animal)
  key <- paste(df$animal, run, sep = "\r")
  df$run <- match(key, unique(key)) - 1L
  df$pos <- as.integer(pos)
  df
}

# lapply over animals in forked workers. Results come back in input order,
# and no random numbers are drawn, so the tables are the same as with lapply.
# options(unwrap.cores = 1) runs serially.
hac_cores <- function() {
  getOption("unwrap.cores", min(8L, max(1L, parallel::detectCores() - 1L)))
}

hac_lapply <- function(X, FUN, cores = hac_cores(), preschedule = TRUE) {
  if (.Platform$OS.type == "windows" || cores <= 1L || length(X) <= 1L) return(lapply(X, FUN))
  # Each result is wrapped in a list, because FUN may itself return NULL.
  out <- parallel::mclapply(X, function(x) list(FUN(x)), mc.cores = cores,
                            mc.preschedule = preschedule)
  failed <- vapply(out, inherits, logical(1), "try-error")
  if (any(failed)) stop(attr(out[[which(failed)[1]]], "condition"))
  # A worker that dies (for example killed for memory) leaves NULL with only a
  # warning from mclapply, and rbind would then drop its rows.
  lost <- vapply(out, is.null, logical(1))
  if (any(lost)) stop(sum(lost), " of ", length(out), " parallel results are missing ",
    "(a worker died, often for lack of memory); rerun with a smaller options(unwrap.cores)")
  lapply(out, `[[`, 1L)
}

# Fixed-length re-discretisation of a locust trajectory (the locust R
# notebooks' cell 8 / cell 13): rediscretize_trajectory() in
# R/trajectory.R, the same algorithm as the Python twin.
hac_rediscretize <- function(x, y, step_length, tolerance = 0.0001) {
  rediscretize_trajectory(x, y, step_length, tolerance)
}

# Locust body length in the trajectories' units (unwrap.trajectory.BODY_LENGTH).
HAC_BODY_LENGTH <- 0.04

# Locust density-order steps: locust_marching.ipynb cells 7, 8 and 20.
# One run per locust; `step_length` in body lengths.
hac_locust_marching_steps <- function(step_length = 9) {
  data_dir <- ensure_data("locust_marching")
  files <- sort(list.files(data_dir, pattern = "^XY_part_.*[.]parquet$", full.names = TRUE))
  parts <- lapply(files, function(f) tryCatch(as.data.frame(arrow::read_parquet(f,
    col_select = c("X", "Y", "fname", "order", "density"))),
    error = function(e) stop("reading ", f, ": ", conditionMessage(e), call. = FALSE)))
  raw <- do.call(rbind, parts)
  raw$fname <- as.character(raw$fname)
  raw_ids <- unique(raw$fname)
  rows <- split(seq_len(nrow(raw)), factor(raw$fname, levels = raw_ids))
  tables <- hac_lapply(seq_along(raw_ids), function(i) {
    g <- raw[rows[[i]], ]
    g <- g[complete.cases(g[c("X", "Y")]), ]
    if (nrow(g) < 2L) return(NULL)
    path <- hac_rediscretize(g$X, g$Y, step_length * HAC_BODY_LENGTH)
    if (nrow(path) < 2L) return(NULL)
    dx <- diff(path$X)
    dy <- diff(path$Y)
    data.frame(fname = raw_ids[i], order = g$order[1], density = g$density[1],
               direction = atan2(dy, dx))
  })
  df <- do.call(rbind, Filter(Negate(is.null), tables))
  df$animal_id <- factor(match(df$fname, unique(df$fname)) - 1L)
  # The saved fits store a heading of 180 degrees as +pi, and wrap_pi() gives -pi.
  df$y <- atan2(sin(df$direction), cos(df$direction))
  df$t_order <- 2 * df$order - 1
  df$t_density <- 2 * log2(df$density) / log2(64) - 1
  if (step_length == 9) stopifnot(nlevels(df$animal_id) == 454L, nrow(df) == 19015L)
  pos <- ave(seq_len(nrow(df)), df$animal_id, FUN = seq_along) - 1L
  hac_with_runs(df, df$animal_id, 0L, pos)
}

# Locust direction-choice steps: locust_decision.ipynb cells 12 and 13.
# One run per locust; `step_length` in body lengths.
hac_locust_decision_steps <- function(step_length = 9) {
  data_dir <- ensure_data("locust_decision")
  files <- sort(list.files(data_dir, pattern = "[.]parquet$", full.names = TRUE),
                method = "radix")
  raw <- do.call(rbind, lapply(files, function(file) {
    part <- as.data.frame(arrow::read_parquet(file, col_select = c("X", "Y", "fname")))
    part$fname <- as.character(part$fname)
    part
  }))
  raw_ids <- unique(raw$fname)
  rows <- split(seq_len(nrow(raw)), factor(raw$fname, levels = raw_ids))
  tables <- hac_lapply(seq_along(raw_ids), function(i) {
    g <- raw[rows[[i]], ]
    path <- hac_rediscretize(g$X, g$Y, step_length * HAC_BODY_LENGTH)
    if (nrow(path) < 2L) return(NULL)
    dx <- diff(path$X)
    dy <- diff(path$Y)
    data.frame(fname = raw_ids[i], direction = atan2(dy, dx), source_animal_id = i - 1L)
  })
  df <- do.call(rbind, Filter(Negate(is.null), tables))
  survivors <- sort(unique(df$source_animal_id))
  df$animal_id <- match(df$source_animal_id, survivors) - 1L
  df$animal <- factor(df$animal_id, levels = seq_along(survivors) - 1L)
  if (step_length == 9) stopifnot(length(survivors) == 51L, nrow(df) == 2383L)
  model_animal <- df$animal
  pos <- ave(seq_len(nrow(df)), df$animal_id, FUN = seq_along) - 1L
  out <- hac_with_runs(df, df$animal_id, 0L, pos)
  # brms reads the factor `animal`; the serial structure keeps its own copy
  out$animal_unit <- out$animal
  out$animal <- model_animal
  out
}

# Bat steps: the bat notebook's modelling table, built by
# notebooks_r/bat_homing/data.R (20 m chords, the harmonic lake field). A run
# is one tracking segment of a tag, and a step's position is its row in the
# tag's resampled track. As in the bat notebook's table, the first step of
# each later segment keeps its heading from the previous segment's last point
# (across the gap); that step starts its run, so it is paired only with the
# steps after it. `step_length` is the chord in m; `step_bearing` keeps each
# step's compass bearing (radians), the heading of the turning-angle
# correlation.
hac_bat_steps <- function(step_length = 20) {
  data_dir <- ensure_data("bat_homing")
  raw <- bat_load_raw(data_dir)
  tr <- bat_rediscretize(raw$raw_track_df, step_length)
  if (step_length == 20) stopifnot(nrow(tr) == 13646L)
  tr$resampled_row <- ave(seq_len(nrow(tr)), tr$tag, FUN = seq_along) - 1L
  tr <- bat_goal_bearings(bat_merge_metadata(tr, raw$meta_df), data_dir)$tracks
  df <- bat_model_table(tr)
  if (step_length == 20) stopifnot(nrow(df) == 13573L, nlevels(df$tag) == 67L)
  stopifnot(identical(levels(df$treatment), c("1", "2", "3", "4")))
  hac_with_runs(df, df$tag, df$segment_id, df$resampled_row)
}

# The zebra steps that the full model is fitted to: those that directly follow another
# step of the same zebra (zebra_with_previous_heading). Steps of 5 m unless `step_length`
# (in m) is given. A step continues the previous one when it starts at the frame where the
# previous one ended, so gaps in the tracking and the start of the approach begin a new run.
hac_zebra_steps <- function(step_length = 5) {
  df <- build_step_table(ensure_data("zebra_group_escape"), step_length = step_length)
  df <- zebra_with_previous_heading(df)
  if (step_length == 5) stopifnot(nrow(df) == 5652L, nlevels(df$Individual) == 59L)
  individual <- as.character(df$Individual)
  n <- nrow(df)
  new_run <- c(TRUE, individual[-1] != individual[-n] | df$FrameStart[-1] != df$FrameEnd[-n])
  run <- cumsum(new_run)
  pos <- ave(seq_len(n), run, FUN = seq_along) - 1L
  hac_with_runs(df, individual, run, pos)
}

# Beetle trials: beetle_light_pollution.ipynb cell 7. A beetle's trials
# under one light condition form a run, in trial order.
hac_beetle_steps <- function() {
  data_dir <- ensure_data("beetle_light_pollution")
  raw <- read.delim(file.path(data_dir, "SecurityLightBergsig.txt"),
                    stringsAsFactors = FALSE, check.names = FALSE)
  heading <- suppressWarnings(as.numeric(raw$Heading))
  df <- data.frame(Light = as.integer(grepl("ON", raw$Experiment, fixed = TRUE)),
    Individual = raw$Beetle, Trial = raw$Trial,
    # The saved fits store a heading of 180 degrees as +pi, and wrap_pi() gives -pi.
    HeadingRadians = atan2(sin(heading * pi / 180), cos(heading * pi / 180)))
  df <- df[complete.cases(df), ]
  df$Individual <- factor(df$Individual)
  rownames(df) <- NULL
  hac_with_runs(df, paste(df$Individual, df$Light, sep = "|"), df$Light,
                as.integer(df$Trial))
}

HAC_LOADERS <- list(
  locust_marching = hac_locust_marching_steps,
  locust_decision = hac_locust_decision_steps,
  bat_homing = hac_bat_steps,
  zebra_group_escape = hac_zebra_steps,
  beetle_light_pollution = hac_beetle_steps)

# The step table of study `key`, at `step_length` (in the study's unit) when
# given; the beetle trials have no step length.
hac_load_steps <- function(key, step_length = NULL) {
  if (is.null(step_length)) return(HAC_LOADERS[[key]]())
  if (key == "beetle_light_pollution") stop("the beetle trials have no step length")
  HAC_LOADERS[[key]](step_length)
}

# The recorded track of each animal of a trajectory study, as
# step_length_correlation() takes it, and `step_length` (in the study's unit) in
# the unit of the positions. The tracks are cut where the study cuts them before
# it takes steps: at the gaps of the bats, which depend on the step length, and
# at the tracking glitches and the approach of the zebras. R version of
# correlated_steps.data.trajectories.
hac_trajectories <- function(key, step_length) {
  if (key %in% c("locust_marching", "locust_decision")) {
    marching <- key == "locust_marching"
    files <- list.files(ensure_data(if (marching) "locust_marching" else "locust_decision"),
                        pattern = if (marching) "^XY_part_.*[.]parquet$" else "[.]parquet$",
                        full.names = TRUE)
    raw <- do.call(rbind, lapply(sort(files, method = "radix"), function(f)
      as.data.frame(arrow::read_parquet(f, col_select = c("X", "Y", "fname")))))
    raw <- raw[complete.cases(raw), ]
    raw$fname <- as.character(raw$fname)
    rows <- split(seq_len(nrow(raw)), factor(raw$fname, levels = unique(raw$fname)))
    xy <- as.matrix(raw[c("X", "Y")])
    return(list(tracks = lapply(rows, function(i) xy[i, , drop = FALSE]),
                step_length = step_length * HAC_BODY_LENGTH))
  }
  if (key == "bat_homing") {
    raw <- bat_load_raw(ensure_data("bat_homing"))$raw_track_df
    raw <- raw[is.finite(raw$lat) & is.finite(raw$lon) & is.finite(raw$time), ]
    tracks <- lapply(split(raw, factor(raw$tag, levels = unique(raw$tag))), function(g) {
      g <- g[order(g$time), ]
      xy <- sf::sf_project("EPSG:4326", "EPSG:32636", as.matrix(g[c("lon", "lat")]))
      gap <- sqrt(rowSums(diff(xy)^2)) > 10 * step_length | diff(g$time) > 120 / 86400
      lapply(split(seq_len(nrow(xy)), cumsum(c(0L, gap))), function(i) xy[i, , drop = FALSE])
    })
    return(list(tracks = tracks, step_length = step_length))
  }
  if (key != "zebra_group_escape") stop("no tracks for ", key)
  data_dir <- ensure_data("zebra_group_escape")
  tracks <- do.call(c, lapply(ZEBRA_OBSERVATIONS, function(obs) {
    flight <- zebra_flight_arrays(data_dir, obs)
    lapply(seq_along(flight$tracks), function(t) {
      xy <- cbind(flight$pos_x[t, ], flight$pos_y[t, ])
      seen <- which(is.finite(xy[, 1]) & is.finite(xy[, 2]))
      piece <- 2L * flight$segments[t, seen] + flight$approach[seen]
      lapply(split(seen, piece), function(i) xy[i, , drop = FALSE])
    })
  }))
  list(tracks = tracks, step_length = step_length)
}

# The unit of the serial structure (the locust-mixture table keeps brms's
# factor `animal` and stores the unit as `animal_unit`).
hac_unit <- function(df) if ("animal_unit" %in% names(df)) df$animal_unit else df$animal

# Every `every`-th step of each run, starting at position `offset`.
hac_thin <- function(df, every, offset = 0L) {
  out <- df[df$pos %% every == offset, , drop = FALSE]
  rownames(out) <- NULL
  out
}

# Row indices (i, j) of every pair of steps k apart along a run.
hac_lag_pairs <- function(df, k) {
  key <- paste(df$run, df$pos)
  j <- match(paste(df$run, df$pos + k), key)
  i <- which(!is.na(j))
  list(i = i, j = j[i])
}
