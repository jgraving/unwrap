# Bats (Goldshtein): the published files, the 20 m re-discretization, the
# goal-relative bearings and the modelling table.
#
# Sourced by notebooks_r/bat_homing/bat_homing.ipynb. R twin of
# notebooks/bat_homing/data.py and posthoc.build_modeling_table.

BAT_FILE_NAMES <- c("all_bats_info.xls", "dataAll_trackDest.xls", "agamon_hula_lake_outline.geojson")

# The directory holding the three published bat files: UNWRAP_DATA_ROOT
# (a data checkout or the directory itself), else a sparse clone of
# jgraving/unwrap-data under the repository root.
bat_data_dir <- function(repo_root) {
  # A supplied root may be a data checkout or the directory holding the files.
  data_override <- Sys.getenv("UNWRAP_DATA_ROOT", unset = "")
  data_root <- if (nzchar(data_override)) data_override else file.path(repo_root, "unwrap-data")
  find_bat_files <- function(root) {
    candidates <- c(root, file.path(root, "goldshtein_bats"), file.path(root, "goldschtein_bats"))
    good <- vapply(candidates, function(p) all(file.exists(file.path(p, BAT_FILE_NAMES))), logical(1))
    if (any(good)) candidates[which(good)[1]] else NULL
  }
  data_dir <- find_bat_files(data_root)
  if (is.null(data_dir)) {
    if (nzchar(data_override)) stop("UNWRAP_DATA_ROOT does not contain the three published bat files.")
    if (!dir.exists(data_root)) {
      status <- system2("git", c("clone", "--depth", "1", "--filter=blob:none", "--sparse",
        "https://github.com/jgraving/unwrap-data.git", shQuote(data_root)))
      stopifnot(status == 0L)
    }
    # The published directory currently includes an extra 'c'; accept either
    # spelling locally while preserving the filenames and scientific dataset.
    status <- system2("git", c("-C", shQuote(data_root), "sparse-checkout", "add", "goldshtein_bats"))
    stopifnot(status == 0L)
    data_dir <- find_bat_files(data_root)
  }
  stopifnot(!is.null(data_dir))
  data_dir
}

# The bat metadata and the raw tracks (legacy BIFF .xls files, read with
# readxl::read_xls, not xlsx).
bat_load_raw <- function(data_dir) {
  meta_df <- as.data.frame(readxl::read_xls(file.path(data_dir, "all_bats_info.xls")))
  raw_track_df <- as.data.frame(readxl::read_xls(file.path(data_dir, "dataAll_trackDest.xls")))
  list(meta_df = meta_df, raw_track_df = raw_track_df)
}

resample_segment <- function(g, segment_id, step_length = 20) {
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
  # resample every 0.25 m along the track, then keep the first point at least
  # `step_length` m (geodesic) from the previous kept one ("first crossing", as
  # for the zebra steps), so successive positions are that far apart in a
  # straight line
  targets <- seq(0, floor((total + 1e-9) / 0.25) * 0.25, by = 0.25)
  # findInterval reproduces searchsorted(..., side="right") - 1.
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
      d <- geosphere::distGeo(c(out$lon[i], out$lat[i]), cbind(out$lon[j0:j1], out$lat[j0:j1]))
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
resample_tag <- function(g, step_length = 20) {
  g <- g[order(g$time), ]
  g <- g[is.finite(g$lat) & is.finite(g$lon) & is.finite(g$time), ]
  stopifnot(nrow(g) > 0L)
  if (nrow(g) < 2L) return(resample_segment(g, 0L, step_length))
  d <- geosphere::distGeo(as.matrix(g[-nrow(g), c("lon", "lat")]),
                          as.matrix(g[-1L, c("lon", "lat")]))
  segment <- cumsum(c(0L, as.integer(d > 200 | diff(g$time) > 120 / 86400)))
  do.call(rbind, lapply(unique(segment), function(s)
    resample_segment(g[segment == s, ], s, step_length)))
}

# Every tag's track re-discretized into steps of `step_length` m (first crossing, split
# at gaps over 200 m or 2 min, flagged by gap_before).
bat_rediscretize <- function(raw_track_df, step_length = 20) {
  raw_track_df$afterLocalization[is.na(raw_track_df$afterLocalization)] <- 0L
  rediscretized <- do.call(rbind, lapply(split(raw_track_df, raw_track_df$tag), resample_tag,
                                         step_length = step_length))
  rediscretized <- rediscretized[order(rediscretized$tag, rediscretized$time), ]
  rownames(rediscretized) <- NULL
  rediscretized
}

to_flag <- function(x) {
  if (is.logical(x)) return(as.integer(replace(x, is.na(x), FALSE)))
  z <- tolower(trimws(as.character(x)))
  as.integer(z %in% c("1", "true", "t", "yes"))
}

# The re-discretized steps with each tag's treatment and destination.
bat_merge_metadata <- function(rediscretized, meta_df) {
  stopifnot(!anyDuplicated(meta_df$tag))
  idx <- match(rediscretized$tag, meta_df$tag)
  stopifnot(!anyNA(idx))
  track_w_treat <- cbind(rediscretized,
    meta_df[idx, c("treatment", "treatmentName", "flyHome", "flyAgamon"), drop = FALSE])
  track_w_treat$flyHome <- to_flag(track_w_treat$flyHome)
  track_w_treat$flyAgamon <- to_flag(track_w_treat$flyAgamon)
  track_w_treat$dest <- ifelse(track_w_treat$flyHome == 1 & track_w_treat$flyAgamon == 0, "Home",
    ifelse(track_w_treat$flyAgamon == 1 & track_w_treat$flyHome == 0, "Agamon",
      ifelse(track_w_treat$flyHome == 1 & track_w_treat$flyAgamon == 1, "Ambiguous", "Unknown")))
  track_w_treat$destination <- ifelse(track_w_treat$dest == "Home", "Roost", track_w_treat$dest)
  track_w_treat
}

cg_solve <- function(A, b, rtol = 1e-8, maxiter = 3000L) {
  x <- numeric(length(b))
  residual <- b
  direction <- residual
  rr <- sum(residual^2)
  threshold <- rtol^2 * sum(b^2)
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
  stop("Harmonic-field conjugate gradient did not converge; inspect the grid.")
}
grid_geometry <- function(x, y, resolution, round_km = FALSE, lake_m) {
  bb <- sf::st_bbox(lake_m)
  xr <- range(c(x, bb[c("xmin", "xmax")]))
  yr <- range(c(y, bb[c("ymin", "ymax")]))
  margin <- max(1000, 0.1 * max(diff(xr), diff(yr)))
  if (round_km) {
    # The smoothed-distance grid is rounded outward to whole kilometres (as
    # in its Python twin), so it and its lake mask do not move with
    # sub-metre differences in the extreme resampled points.
    x0 <- floor((xr[1] - margin) / 1000) * 1000
    x1 <- ceiling((xr[2] + margin) / 1000) * 1000
    y0 <- floor((yr[1] - margin) / 1000) * 1000
    y1 <- ceiling((yr[2] + margin) / 1000) * 1000
    xs <- x0 + (0:round((x1 - x0) / resolution)) * resolution
    ys <- y0 + (0:round((y1 - y0) / resolution)) * resolution
  } else {
    xs <- xr[1] - margin + (0:ceiling((diff(xr) + 2 * margin) / resolution)) * resolution
    ys <- yr[1] - margin + (0:ceiling((diff(yr) + 2 * margin) / resolution)) * resolution
  }
  g <- expand.grid(x = xs, y = ys)
  pts <- sf::st_as_sf(g, coords = c("x", "y"), crs = 32636)
  # Grid matrices use [y x x]; map from expand.grid's x-fast order.
  inside <- lengths(sf::st_within(pts, lake_m)) > 0L
  mask <- t(matrix(inside, nrow = length(xs), ncol = length(ys)))
  list(xs = xs, ys = ys, mask = mask, resolution = resolution,
       ray_max = sqrt(diff(range(xs))^2 + diff(range(ys))^2))
}
solve_harmonic <- function(mask) {
  nr <- nrow(mask)
  nc <- ncol(mask)
  u <- matrix(1, nr, nc)
  u[mask] <- 0
  u[c(1L, nr), ] <- 1
  u[, c(1L, nc)] <- 1
  free <- !mask
  free[c(1L, nr), ] <- FALSE
  free[, c(1L, nc)] <- FALSE
  where <- which(free)
  if (!length(where)) return(u)
  index <- matrix(0L, nr, nc)
  index[where] <- seq_along(where)
  neighbors <- lapply(c(-1L, 1L, -nr, nr), function(delta) where + delta)
  row_i <- rep(seq_along(where), 4)
  neighbor_index <- unlist(lapply(neighbors, function(j) index[j]), use.names = FALSE)
  neighbor_values <- unlist(lapply(neighbors, function(j) u[j]), use.names = FALSE)
  unknown <- neighbor_index > 0L
  A <- Matrix::sparseMatrix(i = c(seq_along(where), row_i[unknown]),
    j = c(seq_along(where), neighbor_index[unknown]),
    x = c(rep(4, length(where)), rep(-1, sum(unknown))),
    dims = c(length(where), length(where)))
  b <- numeric(length(where))
  for (j in neighbors) b <- b + ifelse(index[j] == 0L, u[j], 0)
  u[where] <- cg_solve(A, b)
  u
}
edt_1d <- function(f) {
  # Squared distance transform of one line (Felzenszwalb & Huttenlocher).
  n <- length(f)
  d <- numeric(n)
  v <- integer(n)
  z <- numeric(n + 1L)
  k <- 1L
  v[1] <- 1L
  z[1] <- -Inf
  z[2] <- Inf
  if (n > 1L) for (q in 2:n) {
    repeat {
      p <- v[k]
      s <- ((f[q] + q * q) - (f[p] + p * p)) / (2 * (q - p))
      if (s <= z[k] && k > 1L) k <- k - 1L else break
    }
    if (s <= z[k]) {
      v[k] <- q
      z[k] <- -Inf
      z[k + 1L] <- Inf
    } else {
      k <- k + 1L
      v[k] <- q
      z[k] <- s
      z[k + 1L] <- Inf
    }
  }
  k <- 1L
  for (q in seq_len(n)) {
    while (z[k + 1L] < q) k <- k + 1L
    d[q] <- (q - v[k])^2 + f[v[k]]
  }
  d
}
distance_to_lake <- function(mask, resolution) {
  big <- (nrow(mask) + ncol(mask))^2
  f <- ifelse(mask, 0, big)
  for (j in seq_len(ncol(f))) f[, j] <- edt_1d(f[, j])
  for (i in seq_len(nrow(f))) f[i, ] <- edt_1d(f[i, ])
  dist <- sqrt(f) * resolution
  dist[mask] <- 0
  dist
}
gaussian_1d <- function(values, sigma, along_rows) {
  radius <- as.integer(4 * sigma + 0.5)
  w <- exp(-0.5 * ((-radius):radius)^2 / sigma^2)
  w <- w / sum(w)
  n <- if (along_rows) nrow(values) else ncol(values)
  index <- seq_len(n)
  out <- matrix(0, nrow(values), ncol(values))
  for (o in (-radius):radius) {
    shifted <- pmin(n, pmax(1L, index + o))
    out <- out + w[o + radius + 1L] *
      (if (along_rows) values[shifted, , drop = FALSE] else values[, shifted, drop = FALSE])
  }
  out
}
smoothed_distance <- function(g, sigma = 3) {
  # scipy filters axis 0 (y, the rows here) first, then axis 1 (x).
  gaussian_1d(gaussian_1d(distance_to_lake(g$mask, g$resolution), sigma, TRUE),
              sigma, FALSE)
}
field_vectors <- function(g, values) {
  nr <- nrow(values)
  nc <- ncol(values)
  dx <- dy <- matrix(0, nr, nc)
  dx[, 2:(nc - 1L)] <- (values[, 3:nc] - values[, 1:(nc - 2L)]) / (2 * g$resolution)
  dy[2:(nr - 1L), ] <- (values[3:nr, ] - values[1:(nr - 2L), ]) / (2 * g$resolution)
  dx[, 1] <- (values[, 2] - values[, 1]) / g$resolution
  dx[, nc] <- (values[, nc] - values[, nc - 1L]) / g$resolution
  dy[1, ] <- (values[2, ] - values[1, ]) / g$resolution
  dy[nr, ] <- (values[nr, ] - values[nr - 1L, ]) / g$resolution
  norm <- sqrt(dx^2 + dy^2)
  g$tx <- -dx / norm
  g$ty <- -dy / norm
  g$tx[norm <= 0] <- NA_real_
  g$ty[norm <= 0] <- NA_real_
  g$values <- values
  g
}
bilinear <- function(F, x, y, g) {
  fx <- (x - g$xs[1]) / g$resolution
  fy <- (y - g$ys[1]) / g$resolution
  ix <- floor(fx) + 1L
  iy <- floor(fy) + 1L
  wx <- fx - floor(fx)
  wy <- fy - floor(fy)
  ix1 <- pmin(ix + 1L, ncol(F))
  iy1 <- pmin(iy + 1L, nrow(F))
  (1 - wx) * (1 - wy) * F[cbind(iy, ix)] +
    wx * (1 - wy) * F[cbind(iy, ix1)] +
    (1 - wx) * wy * F[cbind(iy1, ix)] + wx * wy * F[cbind(iy1, ix1)]
}
# The lake's target field: "harmonic" (the main analysis) or
# "smoothed_distance" (steepest descent of the distance to the shore,
# smoothed with a 3-cell Gaussian; the sensitivity analysis).
lake_target_field <- function(kind, x, y, lake_m, resolution = 20) {
  if (identical(kind, "harmonic")) {
    g <- grid_geometry(x, y, resolution, lake_m = lake_m)
    return(field_vectors(g, solve_harmonic(g$mask)))
  }
  if (identical(kind, "smoothed_distance")) {
    g <- grid_geometry(x, y, resolution, round_km = TRUE, lake_m = lake_m)
    return(field_vectors(g, smoothed_distance(g, sigma = 3)))
  }
  stop("lake field must be 'harmonic' or 'smoothed_distance'")
}

# Distances and bearings to each step's destination: straight at the roost,
# or down the lake's target field ("harmonic", the main analysis, or
# "smoothed_distance", the sensitivity analysis); flightAngDiffDest_deg is
# the goal-relative step direction. Returns the steps with these columns,
# and the lake, the roost and the lake field for the maps.
bat_goal_bearings <- function(track_w_treat, data_dir, field = "harmonic") {
  lake <- sf::st_read(file.path(data_dir, "agamon_hula_lake_outline.geojson"), quiet = TRUE)
  lake_m <- sf::st_union(sf::st_transform(lake, 32636))
  lake_boundary <- sf::st_boundary(lake_m)
  roost <- sf::st_sfc(sf::st_point(c(35.584135, 33.112373)), crs = 4326)
  roost_m <- sf::st_transform(roost, 32636)
  points_m <- sf::st_transform(sf::st_as_sf(track_w_treat, coords = c("lon", "lat"),
                                           crs = 4326, remove = FALSE), 32636)
  xy <- sf::st_coordinates(points_m)
  track_w_treat$x_m <- xy[, 1]
  track_w_treat$y_m <- xy[, 2]
  lake_field <- lake_target_field(field, track_w_treat$x_m, track_w_treat$y_m, lake_m)
  tx <- bilinear(lake_field$tx, track_w_treat$x_m, track_w_treat$y_m, lake_field)
  ty <- bilinear(lake_field$ty, track_w_treat$x_m, track_w_treat$y_m, lake_field)
  norm <- sqrt(tx^2 + ty^2)
  tx <- tx / norm
  ty <- ty / norm
  lake_direction <- atan2(tx, ty)
  ray_distance <- function(i) {
    if (!is.finite(tx[i]) || !is.finite(ty[i])) return(NA_real_)
    origin <- sf::st_sfc(sf::st_point(xy[i, ]), crs = 32636)
    if (lengths(sf::st_intersects(origin, lake_m)) > 0L) return(0)
    end <- xy[i, ] + lake_field$ray_max * c(tx[i], ty[i])
    ray <- sf::st_sfc(sf::st_linestring(rbind(xy[i, ], end)), crs = 32636)
    hit <- sf::st_intersection(ray, lake_m)
    if (!length(hit) || all(sf::st_is_empty(hit))) return(NA_real_)
    min(as.numeric(sf::st_distance(origin, hit)))
  }
  track_w_treat$dist_to_lake_grad_m <- vapply(seq_len(nrow(track_w_treat)), ray_distance, numeric(1))
  roost_xy <- as.numeric(sf::st_coordinates(roost_m)[1, ])
  dx_roost <- roost_xy[1] - xy[, 1]
  dy_roost <- roost_xy[2] - xy[, 2]
  track_w_treat$dist_to_roost_m <- sqrt(dx_roost^2 + dy_roost^2)
  track_w_treat$dist_to_lake_m <- as.numeric(sf::st_distance(sf::st_geometry(points_m), lake_boundary))
  track_w_treat$dist_to_dest_grad_m <- ifelse(track_w_treat$dest == "Home",
    track_w_treat$dist_to_roost_m, ifelse(track_w_treat$dest == "Agamon",
    track_w_treat$dist_to_lake_grad_m, NA_real_))
  track_w_treat$dist_to_dest_m <- ifelse(track_w_treat$dest == "Home",
    track_w_treat$dist_to_roost_m, ifelse(track_w_treat$dest == "Agamon",
      track_w_treat$dist_to_lake_m, NA_real_))
  track_w_treat$dx_step_m <- ave(track_w_treat$x_m, track_w_treat$tag,
                                FUN = function(x) c(NA_real_, diff(x)))
  track_w_treat$dy_step_m <- ave(track_w_treat$y_m, track_w_treat$tag,
                                FUN = function(x) c(NA_real_, diff(x)))
  track_w_treat$step_len_m <- sqrt(track_w_treat$dx_step_m^2 + track_w_treat$dy_step_m^2)
  step_direction <- atan2(track_w_treat$dx_step_m, track_w_treat$dy_step_m)
  step_direction[!is.finite(track_w_treat$step_len_m) | track_w_treat$step_len_m <= 0] <- NA_real_
  target_direction <- ifelse(track_w_treat$dest == "Home", atan2(dx_roost, dy_roost),
    ifelse(track_w_treat$dest == "Agamon", lake_direction, NA_real_))
  track_w_treat$step_bearing <- step_direction
  track_w_treat$flightAngDiffDest_deg <- wrap_pi(step_direction - target_direction) * 180 / pi
  # Match Python's per-tag backward step differences, including its gap rows.
  # The map layers distinguish gap connectors from ordinary trajectory steps.
  list(tracks = track_w_treat, lake = lake, lake_m = lake_m, roost = roost,
       roost_xy = roost_xy, lake_field = lake_field)
}

# The modelling table: steps with their tag, treatment and goal-relative
# angle (HeadingRadians, wrapped), factor tag and treatment, the
# standardized log distance and the treatment dummies treat2..treat4.
bat_model_table <- function(track_w_treat) {
  # A step needs its tag, treatment and goal-relative angle. The along-field
  # distance is not required: it is NaN where the field's ray misses the lake,
  # although the target bearing there is defined, and no model uses it.
  need <- c("tag", "flightAngDiffDest_deg", "treatment")
  df_track <- track_w_treat[complete.cases(track_w_treat[need]), ]
  df_track$HeadingRadians <- wrap_pi(df_track$flightAngDiffDest_deg * pi / 180)
  df_track$tag <- factor(df_track$tag, levels = sort(unique(df_track$tag)))
  df_track$treatment <- factor(df_track$treatment, levels = sort(unique(df_track$treatment)))
  df_track$log_dist <- log1p(df_track$dist_to_dest_grad_m)
  log_mean <- mean(df_track$log_dist, na.rm = TRUE)
  log_sd <- sqrt(mean((df_track$log_dist - log_mean)^2, na.rm = TRUE))
  df_track$z_log_dist <- (df_track$log_dist - log_mean) / ifelse(log_sd > 0, log_sd, 1)
  rownames(df_track) <- NULL
  for (t in 2:4) df_track[[paste0("treat", t)]] <- as.integer(df_track$treatment == as.character(t))
  df_track
}
