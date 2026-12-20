# Zebra step table (R twin of notebooks/zebra_group_escape/data.py).
#
# Four flights over Grevy's zebra groups are pooled. Each zebra's path is
# cut at tracking glitches (moves faster than 15 m/s between tracked frames;
# pieces shorter than 1 s are dropped), smoothed, and resampled in space into
# 5 m steps within each piece (the first point where the path leaves a 5 m
# circle around the previous point, so steps stay in time order), and
# every step keeps the first and last video frame it spans. Over exactly
# that frame window the step's 3 nearest Grevy's zebras of the same flight
# (ZEBRA_NEIGHBOR_K; ranked by mean log distance over the window, all of
# them when fewer are tracked) give the group direction (circular mean of their mean body orientations), the
# group alignment (resultant length of those orientations), the
# neighbor distance (geometric-mean distance to them) and the neighbors'
# speed (their mean net displacement over the step's duration). The functions mirror the
# Python twin so both notebooks fit the same table; the constants are
# documented there.

ZEBRA_OBSERVATION <- "observation088"
ZEBRA_OBSERVATIONS <- c("observation066", "observation074", "observation083",
                        "observation088")
ZEBRA_FRAME_MAX <- 90698L   # observation088 only
ZEBRA_FPS <- 30
ZEBRA_STEP_LENGTH_M <- 5
ZEBRA_MAX_SPEED_MS <- 15
ZEBRA_MIN_SEGMENT_FRAMES <- 30L
ZEBRA_SMOOTH_FRAMES <- 15L
ZEBRA_TOLERANCE_M <- 0.01
ZEBRA_MIN_NEIGHBORS <- 3L
ZEBRA_ALIGN_CLIP <- c(1e-3, 0.99)
ZEBRA_DISTANCE_CLIP_M <- 0.1
# Shift (m) added to each neighbor's net displacement before the log in the
# neighbor speed, exp(mean(log((d + shift) / dt))), a shifted geometric mean
# (data.py, NEIGHBOR_DISPLACEMENT_SHIFT_M): the tracking jitter of a
# standing zebra, whose displacement can be exactly 0.
ZEBRA_NEIGHBOR_DISPLACEMENT_SHIFT_M <- 0.05
zebra_shifted_geometric_speed <- function(d, seconds,
                                          shift = ZEBRA_NEIGHBOR_DISPLACEMENT_SHIFT_M) {
  exp(mean(log((d + shift) / seconds)))
}
# Group predictors from each step's 3 nearest neighbors (data.py,
# NEIGHBOR_K; leave-one-zebra-out preferred 3 over all neighbors by about
# 1,000 ELPD, zebra_group_escape/knn_sweep.py). NULL uses every tracked
# group mate (the former table).
ZEBRA_NEIGHBOR_K <- 3L

zebra_read_parquet <- function(path, columns) {
  # all_of(): columns is an external character vector (tidyselect).
  as.data.frame(arrow::read_parquet(path, col_select = tidyselect::all_of(columns)))
}

# Centered rolling median over rows within one track (pandas
# rolling(window, center=True, min_periods=1).median(): NaN values are
# skipped, and a row gets the median of whatever is finite in its window).
rolling_median <- function(v, window) {
  n <- length(v)
  if (window <= 1L || n == 0L) return(v)
  half_lo <- (window - 1L) %/% 2L  # pandas centers an odd window exactly
  shifts <- seq(-half_lo, window - 1L - half_lo)
  m <- vapply(shifts, function(s) {
    i <- seq_len(n) + s
    out <- rep(NA_real_, n)
    ok <- i >= 1L & i <= n
    out[ok] <- v[i[ok]]
    out
  }, numeric(n))
  if (n == 1L) m <- matrix(m, nrow = 1L)
  m[!is.finite(m)] <- NA_real_
  k <- rowSums(!is.na(m))
  # Row-wise sort with NAs last, then the middle one or two values.
  o <- order(row(m), m, na.last = TRUE)
  sorted <- matrix(m[o], nrow = n, byrow = TRUE)
  lo <- pmax((k + 1L) %/% 2L, 1L)
  hi <- pmax(k %/% 2L + 1L, 1L)
  med <- (sorted[cbind(seq_len(n), lo)] + sorted[cbind(seq_len(n), hi)]) / 2
  med[k == 0L] <- NA_real_
  med
}

# Dense linear interpolation (unwrap.preprocess.densely_interpolate) plus
# the position of every dense point in units of input samples
# (unwrap.preprocess._dense_source_index).
densely_interpolate <- function(x, y, tolerance) {
  seg <- sqrt(diff(x)^2 + diff(y)^2)
  counts <- as.integer(ceiling(seg / tolerance)) + 1L
  kept <- counts
  kept[-1] <- kept[-1] - 1L
  seg_id <- rep(seq_along(counts) - 1L, kept)
  first <- rep(cumsum(kept) - kept, kept)
  k <- seq_along(seg_id) - 1L - first
  k[seg_id > 0L] <- k[seg_id > 0L] + 1L
  denom <- pmax(counts[seg_id + 1L] - 1L, 1L)
  # numpy.linspace: start + i * step, with the end point set exactly.
  step_x <- (x[seg_id + 2L] - x[seg_id + 1L]) / denom
  step_y <- (y[seg_id + 2L] - y[seg_id + 1L]) / denom
  dx <- k * step_x + x[seg_id + 1L]
  dy <- k * step_y + y[seg_id + 1L]
  end <- k == counts[seg_id + 1L] - 1L & counts[seg_id + 1L] > 1L
  dx[end] <- x[seg_id[end] + 2L]
  dy[end] <- y[seg_id[end] + 2L]
  list(x = dx, y = dy, src = seg_id + k / denom)
}

# unwrap.preprocess.rediscretize_trajectory(method = "first_crossing",
# return_index = TRUE): returns the step points and, for each, the index
# (1-based) of the nearest input sample.
rediscretize_first_crossing <- function(x, y, step_length, tolerance) {
  d <- densely_interpolate(x, y, tolerance)
  n_dense <- length(d$x)
  pos <- 1L
  out <- 1L
  chunk <- 4096L
  repeat {
    found <- NA_integer_
    start <- pos
    while (start <= n_dense) {
      j <- start:min(n_dense, start + chunk - 1L)
      hit <- which(sqrt((d$x[j] - d$x[pos])^2 + (d$y[j] - d$y[pos])^2) >= step_length)
      if (length(hit)) {
        found <- j[hit[1]]
        break
      }
      start <- start + chunk
    }
    if (is.na(found) || found == pos) break
    pos <- found
    out <- c(out, pos)
  }
  list(x = d$x[out], y = d$y[out], index = as.integer(round(d$src[out])) + 1L)
}

# Cumulative sum over frames (columns) with a leading zero column.
cumulative_frames <- function(a) {
  a[!is.finite(a)] <- 0
  cbind(0, t(apply(a, 1, cumsum)))
}

build_step_table_from_arrays <- function(tracks, pos_x, pos_y, bearings,
                                         approach,
                                         step_length = ZEBRA_STEP_LENGTH_M,
                                         tolerance = ZEBRA_TOLERANCE_M,
                                         observation = ZEBRA_OBSERVATION,
                                         segments = NULL) {
  # pos_x, pos_y, bearings: n_tracks x n_frames matrices (NA = untracked);
  # approach: logical per frame (TRUE after the approach began). segments
  # (n_tracks x n_frames integers, optional; zebra_mask_glitches) splits a
  # path where the tracking breaks: steps are built within each segment and
  # never bridge two, and Step keeps counting across a track's segments.
  n_tracks <- length(tracks)
  if (is.null(segments)) segments <- matrix(0L, n_tracks, ncol(pos_x))
  valid_b <- is.finite(bearings)
  cum_c <- cumulative_frames(ifelse(valid_b, cos(bearings), 0))
  cum_s <- cumulative_frames(ifelse(valid_b, sin(bearings), 0))
  cum_n <- cumulative_frames(valid_b * 1)
  rows <- list()
  step0 <- integer(n_tracks)
  pieces <- list()
  for (t in seq_len(n_tracks)) {
    ok_all <- which(is.finite(pos_x[t, ]) & is.finite(pos_y[t, ]))
    for (sg in sort(unique(segments[t, ok_all])))
      pieces[[length(pieces) + 1L]] <- list(t = t, ok = ok_all[segments[t, ok_all] == sg])
  }
  for (piece in pieces) {
    t <- piece$t
    ok <- piece$ok
    if (length(ok) < 2L) next
    r <- rediscretize_first_crossing(pos_x[t, ok], pos_y[t, ok],
                                     step_length, tolerance)
    if (length(r$x) < 2L) next
    frames <- ok[r$index]                # 1-based frame columns
    f0 <- frames[-length(frames)]
    f1 <- frames[-1]
    others <- setdiff(seq_len(n_tracks), t)
    win <- function(cum) cum[others, f1 + 1L, drop = FALSE] -
      cum[others, f0, drop = FALSE]
    c <- win(cum_c); s <- win(cum_s); n <- win(cum_n)
    norm <- sqrt(c^2 + s^2)
    good <- n > 0 & norm > 0
    ux <- ifelse(good, s / norm, NA_real_)   # east component
    uy <- ifelse(good, c / norm, NA_real_)   # north component
    n_nb <- colSums(!is.na(ux))
    mx <- colMeans(ux, na.rm = TRUE)
    my <- colMeans(uy, na.rm = TRUE)
    mx[n_nb == 0] <- NA_real_
    my[n_nb == 0] <- NA_real_
    post0 <- approach[f0]
    post1 <- approach[f1]
    rows[[length(rows) + 1L]] <- data.frame(
      Track = tracks[t], Observation = observation,
      Step = step0[t] + seq_along(f0) - 1L,
      FrameStart = f0 - 1L, FrameEnd = f1 - 1L,  # 0-based video frames
      X = r$x[-1], Y = r$y[-1],
      Approach = as.integer(post1),
      Heading = wrap(atan2(diff(r$x), diff(r$y))),
      GroupHeading = atan2(mx, my),
      GroupAlignment = sqrt(mx^2 + my^2),
      NNeighbors = n_nb,
      straddles = (post0 != post1) | (f1 <= f0),
      stringsAsFactors = FALSE)
    step0[t] <- step0[t] + length(f0)
  }
  df <- do.call(rbind, rows)
  df <- df[!df$straddles & is.finite(df$Heading) & is.finite(df$GroupHeading), ]
  df$straddles <- NULL
  df$Condition <- factor(ifelse(df$Approach == 1L, "post-approach", "pre-approach"),
                         levels = c("pre-approach", "post-approach"))
  df$RelHeading <- wrap(df$Heading - df$GroupHeading)
  df$StepSeconds <- (df$FrameEnd - df$FrameStart) / ZEBRA_FPS
  df$AlignmentZ <- (df$GroupAlignment - mean(df$GroupAlignment)) /
    sd(df$GroupAlignment)
  rownames(df) <- NULL
  df
}

# Geometric-mean distance (m) from each step's zebra to its tracked group
# mates (zebra_group_escape/data.py, step_group_distance): per frame of the step, the
# mean log distance to every other tracked zebra (clipped at
# ZEBRA_DISTANCE_CLIP_M), averaged over the step's frames with a frame,
# then exponentiated. NA when no other zebra is tracked during the step.
step_group_distance <- function(tracks, pos_x, pos_y, steps) {
  ti <- match(as.character(steps$Track), tracks)
  out <- rep(NA_real_, nrow(steps))
  for (r in seq_len(nrow(steps))) {
    fr <- (steps$FrameStart[r]:steps$FrameEnd[r]) + 1L
    t <- ti[r]
    dx <- pos_x[-t, fr, drop = FALSE] - matrix(pos_x[t, fr], nrow(pos_x) - 1L,
                                               length(fr), byrow = TRUE)
    dy <- pos_y[-t, fr, drop = FALSE] - matrix(pos_y[t, fr], nrow(pos_y) - 1L,
                                               length(fr), byrow = TRUE)
    d <- sqrt(dx^2 + dy^2)
    ok <- is.finite(d)
    good <- colSums(ok) > 0
    if (!any(good)) next
    logd <- ifelse(ok, log(pmax(d, ZEBRA_DISTANCE_CLIP_M)), 0)[, good, drop = FALSE]
    out[r] <- exp(mean(colSums(logd) / colSums(ok[, good, drop = FALSE])))
  }
  out
}

# Geometric-mean speed (m/s) of each step's tracked group mates
# (zebra_group_escape/data.py, step_neighbor_speed): each other zebra tracked at the
# step's first and last frame moves the straight-line distance between those
# positions over the step's duration (at least one frame); the step's value is
# the shifted geometric mean over those zebras (zebra_shifted_geometric_speed). NA when none is tracked at both ends.
step_neighbor_speed <- function(tracks, pos_x, pos_y, steps) {
  ti <- match(as.character(steps$Track), tracks)
  f0 <- steps$FrameStart + 1L
  f1 <- steps$FrameEnd + 1L
  dt <- pmax(f1 - f0, 1L) / ZEBRA_FPS
  out <- rep(NA_real_, nrow(steps))
  for (r in seq_len(nrow(steps))) {
    t <- ti[r]
    d <- sqrt((pos_x[-t, f1[r]] - pos_x[-t, f0[r]])^2 +
              (pos_y[-t, f1[r]] - pos_y[-t, f0[r]])^2)
    d <- d[is.finite(d)]
    if (length(d)) out[r] <- zebra_shifted_geometric_speed(d, dt[r])
  }
  out
}

# Split one track (rows sorted by frame) where the tracking jumps, and drop
# short pieces (zebra_group_escape/data.py, mask_glitches): a jump is a move of the
# centre faster than max_speed m/s from the previous tracked frame. Returns
# the kept rows with their segment number and the frames dropped (to mask
# the bearings at the same frames).
zebra_mask_glitches <- function(p, max_speed = ZEBRA_MAX_SPEED_MS,
                                min_frames = ZEBRA_MIN_SEGMENT_FRAMES,
                                fps = ZEBRA_FPS) {
  v <- sqrt(diff(p$kp0_x)^2 + diff(p$kp0_y)^2) / (diff(p$frame) / fps)
  seg <- c(0L, cumsum(v > max_speed))
  size <- tabulate(seg + 1L)[seg + 1L]
  keep <- size >= min_frames
  p$segment <- seg
  list(kept = p[keep, ], dropped = p$frame[!keep])
}

# {observation: approach frame} from scare_frames.csv (the frame when the
# first animal became aware of the observers; the raw pre_scare flag is not
# used, as in the Python twin).
zebra_scare_frames <- function(data_dir) {
  sf <- read.csv(file.path(data_dir, "scare_frames.csv"), fileEncoding = "UTF-8-BOM")
  setNames(as.integer(sf$scare_frame), as.character(sf$observation))
}

# Grevy's zebra (gz) track names of one observation, in track-number order.
zebra_grevys_tracks <- function(data_dir, observation) {
  sp <- read.csv(file.path(data_dir, "spp_ids.csv"), fileEncoding = "UTF-8-BOM")
  tr <- as.character(sp$track[sp$observation == observation & sp$species == "gz"])
  tr[order(as.integer(sub(".*-", "", tr)))]
}

# The four group predictors of every step from its k nearest neighbors
# (zebra_group_escape/knn_sweep.py, knn_features). Neighbors are the other
# zebras with a body orientation in the step's window and at least one frame
# where both are tracked, ranked by mean log distance over the window
# (clipped at ZEBRA_DISTANCE_CLIP_M; a stable order, as numpy's); the first
# min(k, available) give GroupHeading and GroupAlignment (circular mean and
# resultant length of their mean orientations), GroupDistance (per frame the
# mean log distance to those tracked, averaged over frames, exponentiated)
# and NeighborSpeed (shifted geometric mean, zebra_shifted_geometric_speed,
# of the net displacements of those tracked at both ends over the step's
# duration). Returns a data frame with those four columns.
zebra_knn_features <- function(tracks, pos_x, pos_y, bearings, steps, k) {
  valid_b <- is.finite(bearings)
  cum_c <- cumulative_frames(ifelse(valid_b, cos(bearings), 0))
  cum_s <- cumulative_frames(ifelse(valid_b, sin(bearings), 0))
  cum_n <- cumulative_frames(valid_b * 1)
  ti <- match(as.character(steps$Track), tracks)
  f0 <- steps$FrameStart + 1L
  f1 <- steps$FrameEnd + 1L
  dt <- pmax(f1 - f0, 1L) / ZEBRA_FPS
  out <- matrix(NA_real_, nrow(steps), 4L,
                dimnames = list(NULL, c("GroupHeading", "GroupAlignment",
                                        "GroupDistance", "NeighborSpeed")))
  for (r in seq_len(nrow(steps))) {
    t <- ti[r]
    others <- setdiff(seq_along(tracks), t)
    a <- f0[r]; b <- f1[r]
    c <- cum_c[others, b + 1L] - cum_c[others, a]
    s <- cum_s[others, b + 1L] - cum_s[others, a]
    n <- cum_n[others, b + 1L] - cum_n[others, a]
    norm <- sqrt(c^2 + s^2)
    fr <- a:b
    dx <- pos_x[others, fr, drop = FALSE] -
      matrix(pos_x[t, fr], length(others), length(fr), byrow = TRUE)
    dy <- pos_y[others, fr, drop = FALSE] -
      matrix(pos_y[t, fr], length(others), length(fr), byrow = TRUE)
    d <- sqrt(dx^2 + dy^2)
    ok <- is.finite(d)
    logd <- ifelse(ok, log(pmax(d, ZEBRA_DISTANCE_CLIP_M)), 0)
    n_ok <- rowSums(ok)
    mean_logd <- rowSums(logd) / n_ok
    pool <- which(n > 0 & norm > 0 & n_ok > 0)
    if (!length(pool)) next
    sel <- pool[order(mean_logd[pool])][seq_len(min(k, length(pool)))]
    mx <- mean(s[sel] / norm[sel])
    my <- mean(c[sel] / norm[sel])
    okk <- ok[sel, , drop = FALSE]
    good <- colSums(okk) > 0
    dist <- if (any(good)) {
      exp(mean(colSums(logd[sel, good, drop = FALSE]) / colSums(okk[, good, drop = FALSE])))
    } else NA_real_
    disp <- sqrt((pos_x[others[sel], b] - pos_x[others[sel], a])^2 +
                 (pos_y[others[sel], b] - pos_y[others[sel], a])^2)
    disp <- disp[is.finite(disp)]
    speed <- if (length(disp)) {
      zebra_shifted_geometric_speed(disp, dt[r])
    } else NA_real_
    out[r, ] <- c(atan2(mx, my), sqrt(mx^2 + my^2), dist, speed)
  }
  as.data.frame(out)
}

zscore <- function(v) (v - mean(v)) / sd(v)

# The centres, bearings and tracking pieces of one flight on its frame grid
# (tracks x frames, column f + 1 for frame f), built exactly as the step
# table builds them (twin of knn_sweep._flight_arrays): Grevy's centres
# with glitches cut (zebra_mask_glitches) and a rolling median within each
# piece, the bearings with the glitch frames masked, segments -1 where
# untracked, and the approach flag of every frame.
zebra_flight_arrays <- function(data_dir, obs, frame_max = ZEBRA_FRAME_MAX,
                                smooth_frames = ZEBRA_SMOOTH_FRAMES,
                                scare = zebra_scare_frames(data_dir)) {
  tracks <- zebra_grevys_tracks(data_dir, obs)
  stopifnot(length(tracks) > 0L)
  pos <- lapply(tracks, function(tr) {
    p <- zebra_read_parquet(file.path(data_dir, "postures", paste0(tr, ".parquet")),
                            c("frame", "kp0_x", "kp0_y"))
    p[is.finite(p$kp0_x) & is.finite(p$kp0_y), ]
  })
  last <- max(vapply(pos, function(p) max(p$frame), numeric(1)))
  if (obs == ZEBRA_OBSERVATION) last <- min(last, frame_max)
  n_frames <- as.integer(last) + 1L
  pos_x <- pos_y <- bearings <- matrix(NA_real_, length(tracks), n_frames)
  segments <- matrix(-1L, length(tracks), n_frames)
  for (t in seq_along(tracks)) {
    p <- pos[[t]]
    p <- p[p$frame <= last, ]
    p <- p[order(p$frame), ]
    # Cut the track at tracking jumps and drop short pieces, then smooth
    # within each piece, so no step, smoothing window or speed bridges a
    # jump.
    mg <- zebra_mask_glitches(p)
    p <- mg$kept
    if (smooth_frames > 1L) {
      for (sg in unique(p$segment)) {
        i <- which(p$segment == sg)
        p$kp0_x[i] <- rolling_median(p$kp0_x[i], smooth_frames)
        p$kp0_y[i] <- rolling_median(p$kp0_y[i], smooth_frames)
      }
    }
    p <- p[p$frame >= 0, ]
    pos_x[t, p$frame + 1L] <- p$kp0_x
    pos_y[t, p$frame + 1L] <- p$kp0_y
    segments[t, p$frame + 1L] <- p$segment
    b <- zebra_read_parquet(file.path(data_dir, "raw", paste0(tracks[t], ".parquet")),
                            c("frame", "compass_bearing"))
    # The bearings come from the same keypoints: mask the glitch frames.
    b <- b[b$frame >= 0 & b$frame < n_frames & !(b$frame %in% mg$dropped), ]
    bearings[t, b$frame + 1L] <- b$compass_bearing * pi / 180
  }
  approach <- (seq_len(n_frames) - 1L) >= scare[[obs]]
  list(tracks = tracks, pos_x = pos_x, pos_y = pos_y, bearings = bearings,
       segments = segments, approach = approach, n_frames = n_frames)
}

build_zebra_step_table <- function(data_dir,
                                   step_length = ZEBRA_STEP_LENGTH_M,
                                   observations = ZEBRA_OBSERVATIONS,
                                   frame_max = ZEBRA_FRAME_MAX,
                                   tolerance = ZEBRA_TOLERANCE_M,
                                   smooth_frames = ZEBRA_SMOOTH_FRAMES,
                                   min_neighbors = ZEBRA_MIN_NEIGHBORS,
                                   neighbor_k = ZEBRA_NEIGHBOR_K) {
  # neighbor_k: group predictors from each step's neighbor_k nearest
  # neighbors (zebra_knn_features); NULL for every tracked group mate.
  # data_dir is the zebra_bearings folder of unwrap-data
  # (ensure_data("zebra_bearings")): animal centres from postures/, the
  # per-frame body bearings from raw/, the approach frames from
  # scare_frames.csv and the species of each track from spp_ids.csv.
  scare <- zebra_scare_frames(data_dir)
  parts <- list()
  for (obs in observations) {
    fa <- zebra_flight_arrays(data_dir, obs, frame_max = frame_max,
                              smooth_frames = smooth_frames, scare = scare)
    tracks <- fa$tracks; pos_x <- fa$pos_x; pos_y <- fa$pos_y
    bearings <- fa$bearings; segments <- fa$segments; approach <- fa$approach
    part <- build_step_table_from_arrays(tracks, pos_x, pos_y, bearings, approach,
                                         step_length = step_length,
                                         tolerance = tolerance, observation = obs,
                                         segments = segments)
    part <- part[part$NNeighbors >= min_neighbors, ]
    part$GroupDistance <- step_group_distance(tracks, pos_x, pos_y, part)
    part$NeighborSpeed <- step_neighbor_speed(tracks, pos_x, pos_y, part)
    if (!is.null(neighbor_k)) {
      knn <- zebra_knn_features(tracks, pos_x, pos_y, bearings, part, neighbor_k)
      part[names(knn)] <- knn
      part$RelHeading <- wrap(part$Heading - part$GroupHeading)
    }
    parts[[obs]] <- part
  }
  df <- do.call(rbind, parts)
  rownames(df) <- NULL
  df$Observation <- factor(df$Observation, levels = observations)
  # Alignment enters the concentration model as the log of the group's own
  # concentration, log A^-1(alignment), clipped to [0.001, 0.99];
  # AlignmentZ standardizes it.
  a <- pmin(pmax(df$GroupAlignment, ZEBRA_ALIGN_CLIP[1]), ZEBRA_ALIGN_CLIP[2])
  df$LogGroupKappa <- log(vapply(a, inverse_A1, numeric(1)))
  df$AlignmentZ <- zscore(df$LogGroupKappa)
  # Step speed (m/s), at least one frame per step (never zero); SpeedZ
  # standardizes log(speed). DistanceZ standardizes log(group distance).
  df$Speed <- step_length / pmax(df$StepSeconds, 1 / ZEBRA_FPS)
  df$SpeedZ <- zscore(log(df$Speed))
  # The square of SpeedZ, standardized, lets the speed effect level off at
  # flight speeds, which the pre-approach steps hardly reach.
  df$SpeedSq <- zscore(df$SpeedZ^2)
  df$DistanceZ <- zscore(log(df$GroupDistance))
  # The neighbors' shifted geometric-mean speed, on the scale of the focal
  # speed: NeighborSpeedZ standardizes its log.
  df$NeighborSpeedZ <- zscore(log(df$NeighborSpeed))
  df
}

# Spatial steps centred on regular times, for the time series (twin of
# data.centered_steps). For each zebra (row of pos_x / pos_y) and each frame
# c on a sample_s grid, the frame window c - h .. c + h widens one frame on
# each side at a time until the straight-line distance between its two ends
# reaches step_length (the 5 m of the step table). There is no step at c
# when the window would leave the zebra's tracking piece (segments, -1
# untracked) or grow longer than max_step_s first: the zebra is standing.
# Frames are 0-based, as in the step table. Returns Track (row index),
# FrameCentre, FrameStart, FrameEnd, StepSeconds and Heading (radians
# clockwise from north).
zebra_centered_steps <- function(pos_x, pos_y, segments, sample_s = 1,
                                 step_length = ZEBRA_STEP_LENGTH_M, max_step_s = 60) {
  n_frames <- ncol(pos_x)
  every <- max(as.integer(round(sample_s * ZEBRA_FPS)), 1L)
  h_max <- as.integer(ceiling(max_step_s * ZEBRA_FPS / 2))
  rows <- list()
  for (k in seq_len(nrow(pos_x))) {
    seg <- segments[k, ]
    c0 <- seq(0L, n_frames - 1L, by = every)
    c0 <- c0[seg[c0 + 1L] >= 0 & is.finite(pos_x[k, c0 + 1L]) & is.finite(pos_y[k, c0 + 1L])]
    found <- integer(length(c0))
    alive <- rep(TRUE, length(c0))
    sc <- seg[c0 + 1L]
    for (h in seq_len(h_max)) {
      if (!any(alive)) break
      a <- c0 - h; b <- c0 + h
      ok <- alive & a >= 0 & b < n_frames
      i <- which(ok)
      ok[i] <- seg[a[i] + 1L] == sc[i] & seg[b[i] + 1L] == sc[i]
      alive <- alive & ok
      i <- which(alive)
      d <- rep(NA_real_, length(c0))
      d[i] <- sqrt((pos_x[k, b[i] + 1L] - pos_x[k, a[i] + 1L])^2 +
                   (pos_y[k, b[i] + 1L] - pos_y[k, a[i] + 1L])^2)
      hit <- alive & !is.na(d) & d >= step_length
      found[hit] <- h
      alive <- alive & !hit
    }
    sel <- found > 0L
    if (!any(sel)) next
    cc <- c0[sel]; h <- found[sel]
    dx <- pos_x[k, cc + h + 1L] - pos_x[k, cc - h + 1L]
    dy <- pos_y[k, cc + h + 1L] - pos_y[k, cc - h + 1L]
    rows[[length(rows) + 1L]] <- data.frame(Track = k, FrameCentre = cc,
      FrameStart = cc - h, FrameEnd = cc + h, StepSeconds = 2 * h / ZEBRA_FPS,
      Heading = atan2(dx, dy))
  }
  do.call(rbind, rows)
}

# Speed, neighbor distance, neighbor alignment and heading alignment over one
# flight, measured as the models measure a step (twin of
# data.flight_time_series; panel d of the publication figure). Every
# sample_s seconds each zebra gets a 5 m step centred on that moment
# (zebra_centered_steps), measured with the step table's code on the same
# masked and smoothed tracks: speed is the step length over its duration,
# and the neighbor direction, alignment, distance and speed come from the
# step's neighbor_k nearest neighbors (zebra_knn_features). max_step_s caps
# a step's duration (default: the longest step of step_table, the 5 m step
# table, and at least 60 s). In bin_s second bins, per zebra, speed and
# distance are averaged on the log scale (geometric means, m/s and m) and
# alignment as the log neighbor concentration log A^-1(R), returned as a
# resultant length; the pooled alignment is the median of the zebras.
# Heading alignment is the mean cosine of the relative heading over a
# centred follow_window_s window, per zebra and pooled (NA with fewer than
# follow_min_steps steps). Time is in seconds from the approach. Returns
# list(speeds = per zebra and bin, group = per bin, steps = the centred
# steps with their predictors).
zebra_flight_time_series <- function(data_dir, observation = ZEBRA_OBSERVATION,
                                     bin_s = 5, sample_s = 1, follow_window_s = 30,
                                     follow_min_steps = 5L, neighbor_k = ZEBRA_NEIGHBOR_K,
                                     max_step_s = NULL, step_table = NULL) {
  scare <- zebra_scare_frames(data_dir)
  fa <- zebra_flight_arrays(data_dir, observation, scare = scare)
  if (is.null(max_step_s)) {
    if (is.null(step_table))
      step_table <- build_zebra_step_table(data_dir, neighbor_k = neighbor_k)
    max_step_s <- max(max(step_table$StepSeconds), 60)
  }
  steps <- zebra_centered_steps(fa$pos_x, fa$pos_y, fa$segments, sample_s = sample_s,
                                max_step_s = max_step_s)
  steps$Track <- fa$tracks[steps$Track]
  k <- if (is.null(neighbor_k)) 1e6L else as.integer(neighbor_k)
  steps <- cbind(steps, zebra_knn_features(fa$tracks, fa$pos_x, fa$pos_y, fa$bearings,
                                           steps, k))
  steps$Speed <- ZEBRA_STEP_LENGTH_M / pmax(steps$StepSeconds, 1 / ZEBRA_FPS)
  steps$Following <- cos(wrap(steps$Heading - steps$GroupHeading))
  steps$time_s <- (steps$FrameCentre - scare[[observation]]) / ZEBRA_FPS
  steps$bin <- floor(steps$time_s / bin_s)
  # The model's alignment scale, inverted to a tighter tolerance than
  # inverse_A1 (which the step table uses) so the twins agree to 1e-9.
  inv_A1 <- function(r) vapply(r, function(x) {
    if (!is.finite(x)) return(NA_real_)
    uniroot(function(k) A1_safe(k) - x, c(0, max(2, 1 / (1 - x))), tol = 1e-14)$root
  }, numeric(1))
  steps$LogSpeed <- log(steps$Speed)
  steps$LogDistance <- log(steps$GroupDistance)
  steps$LogGroupKappa <- log(inv_A1(pmin(pmax(steps$GroupAlignment, ZEBRA_ALIGN_CLIP[1]),
                                         ZEBRA_ALIGN_CLIP[2])))
  all_bins <- seq(min(steps$bin), max(steps$bin))
  half <- max(as.integer(round(follow_window_s / bin_s / 2)), 0L)
  # Centred rolling sum over 2 * half + 1 bins, partial at the ends.
  roll_sum <- function(v) {
    cs <- c(0, cumsum(v)); n <- length(v); i <- seq_len(n)
    cs[pmin(i + half, n) + 1L] - cs[pmax(i - half, 1L)]
  }
  per_bin <- function(x, b, f) {
    out <- rep(NA_real_, length(all_bins))
    v <- tapply(x, b, f)
    out[match(as.numeric(names(v)), all_bins)] <- v
    out
  }
  rolling_cos <- function(sub) {
    # Steps without a neighbor direction add nothing but count, as in pandas.
    sc <- per_bin(sub$Following, sub$bin, function(v) sum(v, na.rm = TRUE)); sc[is.na(sc)] <- 0
    n <- per_bin(sub$Following, sub$bin, length); n[is.na(n)] <- 0
    sc <- roll_sum(sc); n <- roll_sum(n)
    ifelse(n >= follow_min_steps, sc / n, NA_real_)
  }
  A1_na <- function(k) { out <- rep(NA_real_, length(k)); i <- which(is.finite(k))
    out[i] <- A1_safe(k[i]); out }
  gmean <- function(v) { v <- v[!is.na(v)]; if (length(v)) mean(v) else NA_real_ }
  rows <- lapply(unique(steps$Track), function(tr) {
    sub <- steps[steps$Track == tr, ]
    data.frame(time_s = (all_bins + 0.5) * bin_s, Track = tr,
               speed = exp(per_bin(sub$LogSpeed, sub$bin, gmean)),
               distance = exp(per_bin(sub$LogDistance, sub$bin, gmean)),
               alignment = A1_na(exp(per_bin(sub$LogGroupKappa, sub$bin, gmean))),
               following = rolling_cos(sub))
  })
  speeds <- do.call(rbind, rows)
  med <- tapply(speeds$alignment, speeds$time_s, function(v) {
    v <- v[!is.na(v)]; if (length(v)) stats::median(v) else NA_real_ })
  group <- data.frame(time_s = (all_bins + 0.5) * bin_s)
  group$alignment <- as.numeric(med[match(group$time_s, as.numeric(names(med)))])
  group$following <- rolling_cos(steps)
  nt <- per_bin(steps$Track, steps$bin, function(v) length(unique(v)))
  group$n_tracked <- ifelse(is.na(nt), 0L, nt)
  list(speeds = speeds, group = group, steps = steps)
}

# Steps, zebras, median step duration and speeds, median neighbor distance
# and mean alignment per flight and period of the step table.
zebra_flight_table <- function(df_steps) {
  do.call(rbind, lapply(split(df_steps, list(df_steps$Observation, df_steps$Condition),
                              drop = TRUE), function(g) {
    data.frame(Observation = g$Observation[1], Condition = g$Condition[1],
               steps = nrow(g), zebras = length(unique(g$Track)),
               median_step_s = median(g$StepSeconds),
               median_speed = median(g$Speed),
               median_neighbor_speed = median(g$NeighborSpeed),
               median_neighbor_distance_m = median(g$GroupDistance),
               mean_alignment = mean(g$GroupAlignment))
  }))
}
