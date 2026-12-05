# Zebra step table (R twin of notebooks/zebra_preprocess.py).
#
# Each zebra's path is resampled in space into 2 m steps (the first point
# where the path leaves a 2 m circle around the previous point, so steps
# stay in time order), and every step keeps the first and last video frame
# it spans. Over exactly that frame window the other 17 zebras give the
# group direction (circular mean of their mean body orientations) and the
# group alignment (resultant length of those orientations). The functions
# mirror the Python twin line for line so both notebooks fit the same
# table; the constants are documented there.

ZEBRA_OBSERVATION <- "observation088"
ZEBRA_FRAME_MAX <- 90698L
ZEBRA_FPS <- 30
ZEBRA_STEP_LENGTH_M <- 2
ZEBRA_SMOOTH_FRAMES <- 15L
ZEBRA_TOLERANCE_M <- 0.01

zebra_read_parquet <- function(path, columns) {
  as.data.frame(arrow::read_parquet(path, col_select = columns))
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
                                         observation = ZEBRA_OBSERVATION) {
  # pos_x, pos_y, bearings: n_tracks x n_frames matrices (NA = untracked);
  # approach: logical per frame (TRUE after the approach began).
  n_tracks <- length(tracks)
  valid_b <- is.finite(bearings)
  cum_c <- cumulative_frames(ifelse(valid_b, cos(bearings), 0))
  cum_s <- cumulative_frames(ifelse(valid_b, sin(bearings), 0))
  cum_n <- cumulative_frames(valid_b * 1)
  rows <- vector("list", n_tracks)
  for (t in seq_len(n_tracks)) {
    ok <- which(is.finite(pos_x[t, ]) & is.finite(pos_y[t, ]))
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
    rows[[t]] <- data.frame(
      Track = tracks[t], Observation = observation,
      Step = seq_along(f0) - 1L,
      FrameStart = f0 - 1L, FrameEnd = f1 - 1L,  # 0-based video frames
      X = r$x[-1], Y = r$y[-1],
      Approach = as.integer(post1),
      Heading = wrap(atan2(diff(r$x), diff(r$y))),
      GroupHeading = atan2(mx, my),
      GroupAlignment = sqrt(mx^2 + my^2),
      NNeighbors = n_nb,
      straddles = post0 != post1,
      stringsAsFactors = FALSE)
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

build_zebra_step_table <- function(data_dir,
                                   step_length = ZEBRA_STEP_LENGTH_M,
                                   observation = ZEBRA_OBSERVATION,
                                   frame_max = ZEBRA_FRAME_MAX,
                                   tolerance = ZEBRA_TOLERANCE_M,
                                   smooth_frames = ZEBRA_SMOOTH_FRAMES) {
  # data_dir is the zebra_bearings folder of unwrap-data
  # (ensure_data("zebra_bearings")): animal centres from postures/, the
  # per-frame body bearings and the approach flag from raw/.
  files <- sort(Sys.glob(file.path(data_dir, "postures",
                                   paste0(observation, "-*.parquet"))))
  stopifnot(length(files) > 0L)
  tracks <- sub("\\.parquet$", "", basename(files))
  tracks <- tracks[order(as.integer(sub(".*-", "", tracks)))]
  n_frames <- frame_max + 1L
  pos_x <- pos_y <- bearings <- matrix(NA_real_, length(tracks), n_frames)
  flag <- rep(NA, n_frames)
  for (t in seq_along(tracks)) {
    p <- zebra_read_parquet(file.path(data_dir, "postures",
                                      paste0(tracks[t], ".parquet")),
                            c("frame", "kp0_x", "kp0_y"))
    p <- p[p$frame <= frame_max, ]
    p <- p[order(p$frame), ]
    if (smooth_frames > 1L) {
      p$kp0_x <- rolling_median(p$kp0_x, smooth_frames)
      p$kp0_y <- rolling_median(p$kp0_y, smooth_frames)
    }
    p <- p[p$frame >= 0 & p$frame < n_frames, ]
    pos_x[t, p$frame + 1L] <- p$kp0_x
    pos_y[t, p$frame + 1L] <- p$kp0_y

    b <- zebra_read_parquet(file.path(data_dir, "raw",
                                      paste0(tracks[t], ".parquet")),
                            c("frame", "compass_bearing", "pre_scare"))
    b <- b[b$frame >= 0 & b$frame < n_frames, ]
    bearings[t, b$frame + 1L] <- b$compass_bearing * pi / 180
    b$pre_scare <- as.logical(b$pre_scare)
    seen <- flag[b$frame + 1L]
    if (any(!is.na(seen) & seen != b$pre_scare))
      stop("pre_scare differs between tracks within a frame")
    flag[b$frame + 1L] <- b$pre_scare
  }
  # Frames without any bearing inherit the previous frame's flag (and the
  # flight starts pre-approach).
  if (is.na(flag[1])) flag[1] <- TRUE
  known <- which(!is.na(flag))
  pre <- flag[known[findInterval(seq_len(n_frames), known)]]
  if (!pre[1] || pre[n_frames])
    stop("expected the flight to start pre-approach and end post-approach")
  build_step_table_from_arrays(tracks, pos_x, pos_y, bearings, !pre,
                               step_length = step_length,
                               tolerance = tolerance,
                               observation = observation)
}
