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
