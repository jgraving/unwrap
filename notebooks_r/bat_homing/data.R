# Bats (Goldshtein): the published files, the 20 m re-discretization, the
# goal-relative bearings and the modelling table.
#
# Sourced by notebooks_r/bat_homing/bat_homing.ipynb. R twin of
# notebooks/bat_homing/data.py.

BAT_FILE_NAMES <- c("all_bats_info.xls", "dataAll_trackDest.xls", "agamon_hula_lake_outline.geojson")

# The directory holding the three published bat files: UNWRAP_DATA_ROOT
# (a data checkout or the directory itself), else a sparse clone of
# jgraving/unwrap-data under the repository root.
bat_data_dir <- function(repo_root) {
  # A supplied root may be a data checkout or the directory holding the files.
  data_override <- Sys.getenv("UNWRAP_DATA_ROOT", unset = "")
  data_root <- if (nzchar(data_override)) data_override else file.path(repo_root, "unwrap-data")
  find_bat_files <- function(root) {
    # The folder's current name, its former name, and a spelling of some local copies.
    candidates <- c(root, file.path(root, c("bat_homing", "goldshtein_bats", "goldschtein_bats")))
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
    published <- system2("git", c("-C", shQuote(data_root), "ls-tree", "-d",
                                  "--name-only", "HEAD"), stdout = TRUE)
    folder <- if ("bat_homing" %in% published) "bat_homing" else "goldshtein_bats"
    status <- system2("git", c("-C", shQuote(data_root), "sparse-checkout", "add", folder))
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

# The direction to the lake (direction_field in R/targets.R) on the grid of the
# analysis: "harmonic" (the main analysis) or "smoothed_distance" (the
# sensitivity analysis).
lake_direction_field <- function(lake_m, x, y, lake_field = c("harmonic", "smoothed_distance"),
                                 resolution = 20) {
  lake_field <- match.arg(lake_field)
  box <- sf::st_bbox(lake_m)
  span <- max(diff(range(x, box[c("xmin", "xmax")])), diff(range(y, box[c("ymin", "ymax")])))
  # Rounded outward to whole kilometres, the grid of the smoothed distance
  # does not move with sub-metre differences in the outermost steps.
  direction_field(lake_m, x, y, method = lake_field, resolution = resolution,
                  margin = max(1000, 0.1 * span), smoothing = 3 * resolution,
                  round_to = if (lake_field == "smoothed_distance") 1000)
}

# Distances and bearings to each step's destination: straight at the roost,
# or down the lake's target field ("harmonic", the main analysis, or
# "smoothed_distance", the sensitivity analysis); flightAngDiffDest_deg is
# the goal-relative step direction. Returns the steps with these columns,
# and the lake, the roost and the lake field for the maps.
bat_goal_bearings <- function(track_w_treat, data_dir, field = "harmonic") {
  lake <- sf::st_read(file.path(data_dir, "agamon_hula_lake_outline.geojson"), quiet = TRUE)
  lake_m <- sf::st_union(sf::st_transform(lake, 32636))
  roost <- sf::st_sfc(sf::st_point(c(35.584135, 33.112373)), crs = 4326)
  roost_m <- sf::st_transform(roost, 32636)
  points_m <- sf::st_transform(sf::st_as_sf(track_w_treat, coords = c("lon", "lat"),
                                           crs = 4326, remove = FALSE), 32636)
  xy <- sf::st_coordinates(points_m)
  track_w_treat$x_m <- xy[, 1]
  track_w_treat$y_m <- xy[, 2]
  lake_field <- lake_direction_field(lake_m, track_w_treat$x_m, track_w_treat$y_m, field)
  to_lake <- direction_to_area(track_w_treat$x_m, track_w_treat$y_m, lake_field)
  roost_xy <- as.numeric(sf::st_coordinates(roost_m)[1, ])
  to_roost <- direction_to_point(track_w_treat$x_m, track_w_treat$y_m, roost_xy)
  track_w_treat$dist_to_lake_grad_m <- to_lake$distance_along
  track_w_treat$dist_to_roost_m <- to_roost$distance
  track_w_treat$dist_to_lake_m <- to_lake$distance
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
  target_direction <- ifelse(track_w_treat$dest == "Home", to_roost$bearing,
    ifelse(track_w_treat$dest == "Agamon", to_lake$bearing, NA_real_))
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

# The observed bearings of each treatment at two levels, as mean resultant
# lengths: the bearings within the lowest, median and highest bat, and the mean
# directions between individuals.
bat_observed_table <- function(df_track) {
  do.call(rbind, lapply(split(df_track, df_track$treatment), function(d) {
    bearings <- split(d$HeadingRadians, droplevels(d$tag))
    within <- vapply(bearings, resultant_length, numeric(1))
    means <- vapply(bearings, circular_mean, numeric(1))
    data.frame(treatment = treatment_names[[as.character(d$treatment[1])]],
               bearings = nrow(d), bats = length(bearings),
               "within individuals: lowest" = min(within), "within individuals: median" = median(within),
               "within individuals: highest" = max(within), "between individuals" = resultant_length(means),
               "mean direction (\u00b0)" = circular_mean(means) * 180 / pi,
               check.names = FALSE)
  })) |> `rownames<-`(NULL)
}
