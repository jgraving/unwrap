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
# pairs of steps k apart along a run. Sourcing needs R/unwrap_helpers.R
# (ensure_data, wrap, mod_circular) and, for the zebras,
# notebooks_r/zebra_group_escape/data.R.

HAC_STUDIES <- data.frame(
  key = c("locust_marching", "locust_decision", "bat_homing",
          "zebra_group_escape", "beetle_light_pollution"),
  title = c("Locust density–order", "Locust mixture", "Bats",
            "Zebra, + neighbor alignment", "Beetles"),
  spacing = c(6, 6, 20, 5, 1),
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

# lapply over animals in forked workers (the rediscretisation is a
# per-trajectory loop, about 20 minutes serially for the density-order
# locusts at one step length; the sweep rebuilds each table many times).
# Results come back in input order, and no random numbers are drawn, so the
# tables are the same as with lapply. Each worker can hold a few GB (the
# densified track of a long trajectory), so the default is 4 workers;
# options(unwrap.cores = 1) runs serially.
hac_lapply <- function(X, FUN) {
  cores <- getOption("unwrap.cores", min(4L, max(1L, parallel::detectCores() - 1L)))
  if (.Platform$OS.type == "windows" || cores <= 1L) return(lapply(X, FUN))
  out <- parallel::mclapply(X, FUN, mc.cores = cores)
  failed <- vapply(out, inherits, logical(1), "try-error")
  if (any(failed)) stop(attr(out[[which(failed)[1]]], "condition"))
  out
}

# Fixed-length re-discretisation of a locust trajectory (the locust R
# notebooks' cell 8 / cell 13; the same algorithm as the Python twin).
hac_rediscretize <- function(x, y, step_length = 6 * 0.04, tolerance = 0.0001) {
  if (length(x) < 2L) return(data.frame(X = x, Y = y))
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
    distances <- sqrt((dense_x - tail(new_x, 1))^2 + (dense_y - tail(new_y, 1))^2)
    j <- which.min(abs(distances - step_length))
    if (distances[j] < step_length - tolerance) break
    new_x <- c(new_x, dense_x[j])
    new_y <- c(new_y, dense_y[j])
    keep <- seq.int(j, length(dense_x))
    dense_x <- dense_x[keep]
    dense_y <- dense_y[keep]
    if (j == 1L) break
  }
  data.frame(X = new_x, Y = new_y)
}

# Locust body length in the trajectories' units (unwrap.preprocess.BODY_LENGTH).
HAC_BODY_LENGTH <- 0.04

# Locust density-order steps: locust_marching.ipynb cells 7, 8 and 20.
# One run per locust; `step_length` in body lengths.
hac_locust_marching_steps <- function(step_length = 6) {
  data_dir <- ensure_data("density_order")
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
    path <- suppressWarnings(hac_rediscretize(g$X, g$Y, step_length * HAC_BODY_LENGTH))
    if (nrow(path) < 2L) return(NULL)
    dx <- diff(path$X)
    dy <- diff(path$Y)
    data.frame(fname = raw_ids[i], order = g$order[1], density = g$density[1],
               direction = atan2(dy, dx))
  })
  df <- do.call(rbind, Filter(Negate(is.null), tables))
  df$animal_id <- factor(match(df$fname, unique(df$fname)) - 1L)
  df$y <- mod_circular(df$direction)
  df$t_order <- 2 * df$order - 1
  df$t_density <- 2 * log2(df$density) / log2(64) - 1
  if (step_length == 6) stopifnot(nlevels(df$animal_id) == 444L, nrow(df) == 23740L)
  pos <- ave(seq_len(nrow(df)), df$animal_id, FUN = seq_along) - 1L
  hac_with_runs(df, df$animal_id, 0L, pos)
}

# Locust direction-choice steps: locust_decision.ipynb cells 12 and 13.
# One run per locust; `step_length` in body lengths.
hac_locust_decision_steps <- function(step_length = 6) {
  data_dir <- ensure_data("directional")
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
    path <- suppressWarnings(hac_rediscretize(g$X, g$Y, step_length * HAC_BODY_LENGTH))
    if (nrow(path) < 2L) return(NULL)
    dx <- diff(path$X)
    dy <- diff(path$Y)
    data.frame(fname = raw_ids[i], direction = atan2(dy, dx), source_animal_id = i - 1L)
  })
  df <- do.call(rbind, Filter(Negate(is.null), tables))
  survivors <- sort(unique(df$source_animal_id))
  df$animal_id <- match(df$source_animal_id, survivors) - 1L
  df$animal <- factor(df$animal_id, levels = seq_along(survivors) - 1L)
  if (step_length == 6) stopifnot(length(survivors) == 52L, nrow(df) == 2669L)
  model_animal <- df$animal
  pos <- ave(seq_len(nrow(df)), df$animal_id, FUN = seq_along) - 1L
  out <- hac_with_runs(df, df$animal_id, 0L, pos)
  # brms reads the factor `animal`; the serial structure keeps its own copy
  out$animal_unit <- out$animal
  out$animal <- model_animal
  out
}

# Bat steps: bat_homing.ipynb cells 10, 12, 14, 16 and 18 (20 m chords, the
# harmonic lake field and the modelling table). A run is one tracking
# segment of a tag, and a step's position is its row in the tag's resampled
# track. As in the bat notebook's table, the first step of each later segment
# keeps its heading from the previous segment's last point (across the gap);
# that step starts its run, so it is paired only with the steps after it.
# `step_length` is the chord in m; `step_bearing` keeps each step's compass
# bearing (radians), the heading of the turning-angle correlation.
hac_bat_steps <- function(step_length = 20) {
  data_dir <- ensure_data("goldshtein_bats")
  meta_df <- as.data.frame(readxl::read_xls(file.path(data_dir, "all_bats_info.xls")))
  raw_track_df <- as.data.frame(readxl::read_xls(file.path(data_dir, "dataAll_trackDest.xls")))

  resample_segment <- function(g, segment_id) {
    singleton <- function() data.frame(tag = g$tag[1], time = g$time[1],
      lat = g$lat[1], lon = g$lon[1], s_along_m = 0,
      segment_id = segment_id, gap_before = as.integer(segment_id > 0L),
      afterLocalization = g$afterLocalization[1])
    if (nrow(g) < 2L) return(singleton())
    p0 <- as.matrix(g[-nrow(g), c("lon", "lat")])
    p1 <- as.matrix(g[-1L, c("lon", "lat")])
    lengths <- geosphere::distGeo(p0, p1)
    azimuth <- geosphere::bearing(p0, p1)
    lengths[!is.finite(lengths) | lengths <= 0] <- 0
    cumulative <- c(0, cumsum(lengths))
    total <- tail(cumulative, 1)
    if (total <= 0) return(singleton())
    targets <- seq(0, floor((total + 1e-9) / 0.25) * 0.25, by = 0.25)
    index <- pmin(length(lengths), pmax(1L, findInterval(targets, cumulative)))
    fraction <- ifelse(lengths[index] > 0,
      (targets - cumulative[index]) / pmax(lengths[index], .Machine$double.eps), 0)
    fraction <- pmin(1, pmax(0, fraction))
    xy <- geosphere::destPoint(as.matrix(g[index, c("lon", "lat")]),
                               azimuth[index], fraction * lengths[index])
    out <- data.frame(tag = g$tag[1],
      time = (1 - fraction) * g$time[index] + fraction * g$time[index + 1L],
      lat = xy[, 2], lon = xy[, 1], s_along_m = targets,
      segment_id = segment_id, gap_before = 0L,
      afterLocalization = ifelse(fraction >= 0.5,
        g$afterLocalization[index + 1L], g$afterLocalization[index]))
    keep <- 1L; i <- 1L; n <- nrow(out)
    repeat {
      found <- NA_integer_; j0 <- i + 1L
      while (j0 <= n) {
        j1 <- min(n, j0 + 3999L)
        d <- geosphere::distGeo(c(out$lon[i], out$lat[i]),
                                cbind(out$lon[j0:j1], out$lat[j0:j1]))
        hit <- which(d >= step_length)
        if (length(hit)) { found <- j0 + hit[1] - 1L; break }
        j0 <- j1 + 1L
      }
      if (is.na(found)) break
      keep <- c(keep, found); i <- found
    }
    out <- out[keep, ]
    if (segment_id > 0L) out$gap_before[1] <- 1L
    out
  }
  resample_tag <- function(g) {
    g <- g[order(g$time), ]
    g <- g[is.finite(g$lat) & is.finite(g$lon) & is.finite(g$time), ]
    if (nrow(g) < 2L) return(resample_segment(g, 0L))
    d <- geosphere::distGeo(as.matrix(g[-nrow(g), c("lon", "lat")]),
                            as.matrix(g[-1L, c("lon", "lat")]))
    segment <- cumsum(c(0L, as.integer(d > 200 | diff(g$time) > 120 / 86400)))
    do.call(rbind, lapply(unique(segment), function(s) resample_segment(g[segment == s, ], s)))
  }
  raw_track_df$afterLocalization[is.na(raw_track_df$afterLocalization)] <- 0L
  tr <- do.call(rbind, lapply(split(raw_track_df, raw_track_df$tag), resample_tag))
  tr <- tr[order(tr$tag, tr$time), ]
  rownames(tr) <- NULL
  if (step_length == 20) stopifnot(nrow(tr) == 13646L)
  tr$resampled_row <- ave(seq_len(nrow(tr)), tr$tag, FUN = seq_along) - 1L

  to_flag <- function(x) {
    if (is.logical(x)) return(as.integer(replace(x, is.na(x), FALSE)))
    as.integer(tolower(trimws(as.character(x))) %in% c("1", "true", "t", "yes"))
  }
  stopifnot(!anyDuplicated(meta_df$tag))
  idx <- match(tr$tag, meta_df$tag)
  stopifnot(!anyNA(idx))
  tr <- cbind(tr, meta_df[idx, c("treatment", "treatmentName", "flyHome", "flyAgamon"),
                          drop = FALSE])
  tr$flyHome <- to_flag(tr$flyHome)
  tr$flyAgamon <- to_flag(tr$flyAgamon)
  tr$dest <- ifelse(tr$flyHome == 1 & tr$flyAgamon == 0, "Home",
    ifelse(tr$flyAgamon == 1 & tr$flyHome == 0, "Agamon",
      ifelse(tr$flyHome == 1 & tr$flyAgamon == 1, "Ambiguous", "Unknown")))

  lake <- sf::st_read(file.path(data_dir, "agamon_hula_lake_outline.geojson"), quiet = TRUE)
  lake_m <- sf::st_union(sf::st_transform(lake, 32636))
  roost_m <- sf::st_transform(sf::st_sfc(sf::st_point(c(35.584135, 33.112373)), crs = 4326),
                              32636)
  points_m <- sf::st_transform(sf::st_as_sf(tr, coords = c("lon", "lat"), crs = 4326,
                                            remove = FALSE), 32636)
  xy <- sf::st_coordinates(points_m)
  field <- hac_bat_lake_field(lake_m, xy)
  tx <- field$tx
  ty <- field$ty
  ray_distance <- function(i) {
    if (!is.finite(tx[i]) || !is.finite(ty[i])) return(NA_real_)
    origin <- sf::st_sfc(sf::st_point(xy[i, ]), crs = 32636)
    if (lengths(sf::st_intersects(origin, lake_m)) > 0L) return(0)
    end <- xy[i, ] + field$ray_max * c(tx[i], ty[i])
    ray <- sf::st_sfc(sf::st_linestring(rbind(xy[i, ], end)), crs = 32636)
    hit <- sf::st_intersection(ray, lake_m)
    if (!length(hit) || all(sf::st_is_empty(hit))) return(NA_real_)
    min(as.numeric(sf::st_distance(origin, hit)))
  }
  # only the Agamon steps use the distance to the lake
  dist_lake_grad <- rep(NA_real_, nrow(tr))
  agamon <- which(tr$dest == "Agamon")
  dist_lake_grad[agamon] <- vapply(agamon, ray_distance, numeric(1))
  roost_xy <- as.numeric(sf::st_coordinates(roost_m)[1, ])
  dx_roost <- roost_xy[1] - xy[, 1]
  dy_roost <- roost_xy[2] - xy[, 2]
  dist_roost <- sqrt(dx_roost^2 + dy_roost^2)
  tr$dist_to_dest_grad_m <- ifelse(tr$dest == "Home", dist_roost,
    ifelse(tr$dest == "Agamon", dist_lake_grad, NA_real_))
  dxs <- ave(xy[, 1], tr$tag, FUN = function(x) c(NA_real_, diff(x)))
  dys <- ave(xy[, 2], tr$tag, FUN = function(x) c(NA_real_, diff(x)))
  step_len <- sqrt(dxs^2 + dys^2)
  step_direction <- atan2(dxs, dys)
  step_direction[!is.finite(step_len) | step_len <= 0] <- NA_real_
  target <- ifelse(tr$dest == "Home", atan2(dx_roost, dy_roost),
    ifelse(tr$dest == "Agamon", atan2(tx, ty), NA_real_))
  tr$flightAngDiffDest_deg <- wrap(step_direction - target) * 180 / pi
  tr$step_bearing <- step_direction

  # As in the bat notebook: the along-field distance is not required
  # (bat_homing #376).
  need <- c("tag", "flightAngDiffDest_deg", "treatment")
  df <- tr[complete.cases(tr[need]), ]
  df$HeadingRadians <- wrap(df$flightAngDiffDest_deg * pi / 180)
  df$tag <- factor(df$tag, levels = sort(unique(df$tag)))
  df$treatment <- factor(df$treatment, levels = sort(unique(df$treatment)))
  for (t in 2:4) df[[paste0("treat", t)]] <- as.integer(df$treatment == as.character(t))
  rownames(df) <- NULL
  if (step_length == 20) stopifnot(nrow(df) == 13573L, nlevels(df$tag) == 67L)
  stopifnot(identical(levels(df$treatment), c("1", "2", "3", "4")))
  hac_with_runs(df, df$tag, df$segment_id, df$resampled_row)
}

# The harmonic lake field of bat_homing.ipynb cell 16: unit vectors (tx, ty)
# down the gradient of a harmonic function that is 0 on the lake and 1 on
# the edge of a 20 m grid, at the points xy (EPSG:32636).
hac_bat_lake_field <- function(lake_m, xy, resolution = 20) {
  cg_solve <- function(A, b, rtol = 1e-8, maxiter = 3000L) {
    x <- numeric(length(b)); residual <- b; direction <- residual
    rr <- sum(residual^2); threshold <- rtol^2 * sum(b^2)
    if (rr <= threshold) return(x)
    for (iter in seq_len(maxiter)) {
      product <- as.numeric(A %*% direction)
      step <- rr / sum(direction * product)
      x <- x + step * direction
      residual <- residual - step * product
      next_rr <- sum(residual^2)
      if (next_rr <= threshold) return(x)
      direction <- residual + (next_rr / rr) * direction
      rr <- next_rr
    }
    stop("Harmonic-field conjugate gradient did not converge.")
  }
  bb <- sf::st_bbox(lake_m)
  xr <- range(c(xy[, 1], bb[c("xmin", "xmax")]))
  yr <- range(c(xy[, 2], bb[c("ymin", "ymax")]))
  margin <- max(1000, 0.1 * max(diff(xr), diff(yr)))
  xs <- xr[1] - margin + (0:ceiling((diff(xr) + 2 * margin) / resolution)) * resolution
  ys <- yr[1] - margin + (0:ceiling((diff(yr) + 2 * margin) / resolution)) * resolution
  pts <- sf::st_as_sf(expand.grid(x = xs, y = ys), coords = c("x", "y"), crs = 32636)
  inside <- lengths(sf::st_within(pts, lake_m)) > 0L
  mask <- t(matrix(inside, nrow = length(xs), ncol = length(ys)))
  nr <- nrow(mask); nc <- ncol(mask)
  u <- matrix(1, nr, nc)
  u[mask] <- 0
  u[c(1L, nr), ] <- 1
  u[, c(1L, nc)] <- 1
  free <- !mask
  free[c(1L, nr), ] <- FALSE
  free[, c(1L, nc)] <- FALSE
  where <- which(free)
  index <- matrix(0L, nr, nc)
  index[where] <- seq_along(where)
  neighbors <- lapply(c(-1L, 1L, -nr, nr), function(delta) where + delta)
  row_i <- rep(seq_along(where), 4)
  neighbor_index <- unlist(lapply(neighbors, function(j) index[j]), use.names = FALSE)
  unknown <- neighbor_index > 0L
  A <- Matrix::sparseMatrix(i = c(seq_along(where), row_i[unknown]),
    j = c(seq_along(where), neighbor_index[unknown]),
    x = c(rep(4, length(where)), rep(-1, sum(unknown))),
    dims = c(length(where), length(where)))
  b <- numeric(length(where))
  for (j in neighbors) b <- b + ifelse(index[j] == 0L, u[j], 0)
  u[where] <- cg_solve(A, b)
  dx <- dy <- matrix(0, nr, nc)
  dx[, 2:(nc - 1L)] <- (u[, 3:nc] - u[, 1:(nc - 2L)]) / (2 * resolution)
  dy[2:(nr - 1L), ] <- (u[3:nr, ] - u[1:(nr - 2L), ]) / (2 * resolution)
  dx[, 1] <- (u[, 2] - u[, 1]) / resolution
  dx[, nc] <- (u[, nc] - u[, nc - 1L]) / resolution
  dy[1, ] <- (u[2, ] - u[1, ]) / resolution
  dy[nr, ] <- (u[nr, ] - u[nr - 1L, ]) / resolution
  norm <- sqrt(dx^2 + dy^2)
  gx <- -dx / norm
  gy <- -dy / norm
  gx[norm <= 0] <- NA_real_
  gy[norm <= 0] <- NA_real_
  bilinear <- function(F, x, y) {
    fx <- (x - xs[1]) / resolution
    fy <- (y - ys[1]) / resolution
    ix <- floor(fx) + 1L; iy <- floor(fy) + 1L
    wx <- fx - floor(fx); wy <- fy - floor(fy)
    ix1 <- pmin(ix + 1L, ncol(F)); iy1 <- pmin(iy + 1L, nrow(F))
    (1 - wx) * (1 - wy) * F[cbind(iy, ix)] + wx * (1 - wy) * F[cbind(iy, ix1)] +
      (1 - wx) * wy * F[cbind(iy1, ix)] + wx * wy * F[cbind(iy1, ix1)]
  }
  tx <- bilinear(gx, xy[, 1], xy[, 2])
  ty <- bilinear(gy, xy[, 1], xy[, 2])
  n <- sqrt(tx^2 + ty^2)
  list(tx = tx / n, ty = ty / n,
       ray_max = sqrt(diff(range(xs))^2 + diff(range(ys))^2))
}

# Zebra steps (5 m unless `step_length`, in m): zebra_group_escape.ipynb
# cell 6. A step continues the previous one when it starts at the frame
# where the previous one ended.
hac_zebra_steps <- function(step_length = 5) {
  df <- build_zebra_step_table(ensure_data("zebra_bearings"), step_length = step_length)
  df$Track <- factor(df$Track, levels = unique(df$Track))
  if (step_length == 5) stopifnot(nrow(df) == 5862L, nlevels(df$Track) == 59L)
  track <- as.character(df$Track)
  n <- nrow(df)
  new_run <- c(TRUE, track[-1] != track[-n] | df$FrameStart[-1] != df$FrameEnd[-n])
  run <- cumsum(new_run)
  pos <- ave(seq_len(n), run, FUN = seq_along) - 1L
  hac_with_runs(df, track, run, pos)
}

# Beetle trials: beetle_light_pollution.ipynb cell 7. A beetle's trials
# under one light condition form a run, in trial order.
hac_beetle_steps <- function() {
  data_dir <- ensure_data("beetle_security_light")
  raw <- read.delim(file.path(data_dir, "SecurityLightBergsig.txt"),
                    stringsAsFactors = FALSE, check.names = FALSE)
  heading <- suppressWarnings(as.numeric(raw$Heading))
  df <- data.frame(Light = as.integer(grepl("ON", raw$Experiment, fixed = TRUE)),
    Individual = raw$Beetle, Trial = raw$Trial,
    HeadingRadians = mod_circular(heading * pi / 180))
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
