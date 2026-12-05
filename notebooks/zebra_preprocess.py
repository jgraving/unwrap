"""Data loading for notebooks/zebra_escape.ipynb.

The notebook models spatial steps with time-aligned group predictors,
built from the raw positions and bearings by :func:`build_zebra_step_table`
(see that function for the method). The block-averaged table below,
:func:`load_zebra_model_table`, is kept for the published escape-response
figure (``zebra_publication_figure.py``), which reads the original fit.

The study fits a hierarchical von Mises GLM to block-averaged body
orientations of a focal group of Grevy's zebra recorded by an overhead drone
at the Mpala Conservancy. The preprocessed table (one row per 10 s window,
per track and condition) is published in the ``jgraving/unwrap-data``
repository; :func:`load_zebra_model_table` pulls it end to end through
:func:`unwrap.datasets.load_zebra_bearings` (the data repository is
shallow-cloned to ``~/.cache/unwrap-data`` on first use; afterwards the load
resolves to local files with no network access).

The block averaging was done once when the table was published and is
documented here for provenance: body orientations are circularly averaged per
track and condition over non-overlapping 300-frame windows (10 s at 30 Hz),

    theta = atan2(mean_t(sin b_t), mean_t(cos b_t)),

giving approximately independent observations; each window is labelled
pre-approach (baseline) or post-approach (escape response); and tracks
appearing in only one condition are dropped. The raw source is still
available frame by frame through ``unwrap.datasets.load_zebra_bearings_raw``
(4 zebras, 59 tracks, 3,897,536 frames) if the averaging ever needs to be
reproduced.
"""

import numpy as np
import pandas as pd

from unwrap.circular import wrap_pi
from unwrap.datasets import (
    load_zebra_bearings,
    load_zebra_bearings_raw,
    load_zebra_postures,
)
from unwrap.preprocess import rediscretize_trajectory

#: The flight with the approach and the published map panels.
OBSERVATION = "observation088"
#: Last usable tracking frame of that flight (the recording runs a few
#: frames longer); the same cut-off as the notebook's map section.
FRAME_MAX = 90698
#: Video frame rate (frames per second).
FPS = 30.0
#: Spatial step length in meters (a little under one Grevy's zebra body
#: length). The notebook's sensitivity check refits the best model at 5 m.
STEP_LENGTH_M = 2.0
#: Centered rolling-median window (frames) applied to the animal centres
#: before rediscretizing. The tracks contain a few one- to three-frame
#: position glitches of up to tens of meters (at the same frames for many
#: animals, e.g. 30,441-30,442 and 62,127); a 0.5 s median removes them
#: while leaving real movement (at most ~0.2 m per frame) intact.
SMOOTH_FRAMES = 15
#: Dense-interpolation spacing for the rediscretization, in meters. Positions
#: are quantized at the mosaic's 0.027 m pixels, so 1 cm is ample.
TOLERANCE_M = 0.01


def load_zebra_model_table():
    """Load the block-averaged bearings table (end to end).

    Returns
    -------
    pandas.DataFrame
        Columns ``Track``, ``Observation``, ``Condition`` (ordered
        categorical pre-approach / post-approach, exactly as the notebook's
        models expect), ``HeadingRadians`` (in $(-\\pi, \\pi]$) and
        ``PostStimulus`` (0/1 flag).
    """
    df = load_zebra_bearings().copy()
    df.reset_index(drop=True, inplace=True)
    return df


# ----------------------------------------------------------------------
# Spatial steps with time-aligned group predictors
# ----------------------------------------------------------------------
def _frame_grid(df, value_cols, tracks, n_frames):
    """Stack per-frame values into ``(n_tracks, n_frames, ...)`` with NaN gaps."""
    out = np.full((len(tracks), n_frames, len(value_cols)), np.nan)
    for t, track in enumerate(tracks):
        g = df[df["track_number"] == track]
        g = g[(g["frame"] >= 0) & (g["frame"] < n_frames)]
        out[t, g["frame"].to_numpy(int)] = g[value_cols].to_numpy(float)
    return out


def _window_sums(cum, f0, f1):
    """Sums over inclusive frame windows ``[f0, f1]`` from a cumulative array.

    ``cum`` has a leading zero along the frame axis (axis 1), so the sum over
    frames ``f0..f1`` is ``cum[:, f1 + 1] - cum[:, f0]``.
    """
    return cum[:, f1 + 1] - cum[:, f0]


def _cumulative(a):
    """Cumulative sum along axis 1 with a leading zero (NaN counts as 0)."""
    a = np.nan_to_num(a, nan=0.0)
    pad = np.zeros((a.shape[0], 1) + a.shape[2:])
    return np.concatenate([pad, np.cumsum(a, axis=1)], axis=1)


def build_step_table_from_arrays(tracks, positions, bearings, post_stimulus, *,
                                 step_length=STEP_LENGTH_M,
                                 tolerance=TOLERANCE_M,
                                 observation=OBSERVATION):
    """Spatial steps per animal with group predictors over the same frames.

    Parameters
    ----------
    tracks : sequence of str
        Track names, one per animal.
    positions : ndarray, shape (n_tracks, n_frames, 2)
        Animal centre (x east, y north) per frame, NaN where untracked.
    bearings : ndarray, shape (n_tracks, n_frames)
        Body orientation per frame in compass radians (clockwise from
        north), NaN where missing.
    post_stimulus : ndarray of bool, shape (n_frames,)
        True for frames after the approach began.

    Each animal's path is rediscretized into steps of ``step_length``
    (``method="first_crossing"``, so steps stay in time order) and every
    step keeps the first and last frame it spans. Over exactly that frame
    window, the other animals (leave-one-out) give:

    * ``GroupHeading``: the circular mean of each neighbor's mean body
      orientation over the window (each neighbor weighted equally);
    * ``GroupAlignment``: the resultant length of those neighbor
      orientations (0 = facing every way, 1 = all the same way);
    * ``NNHeading``: the mean body orientation of the nearest neighbor at
      the window's middle frame;
    * ``NNDistance``: the focal animal's mean nearest-neighbor distance (m)
      over the window.

    The response ``Heading`` is the step's travel direction in compass
    radians (``atan2(dx, dy)``), the convention of the published
    ``HeadingRadians``; ``RelHeading`` and ``RelHeadingNN`` are it minus
    ``GroupHeading`` / ``NNHeading``, wrapped to ``[-pi, pi)``. Steps whose
    window spans the approach onset are dropped.
    """
    tracks = list(tracks)
    positions = np.asarray(positions, float)
    bearings = np.asarray(bearings, float)
    post_stimulus = np.asarray(post_stimulus, bool)
    n_tracks, n_frames = bearings.shape

    valid_b = np.isfinite(bearings)
    cum_c = _cumulative(np.where(valid_b, np.cos(bearings), 0.0))
    cum_s = _cumulative(np.where(valid_b, np.sin(bearings), 0.0))
    cum_n = _cumulative(valid_b.astype(float))

    # Nearest-neighbor distance per animal and frame.
    diff = positions[:, None, :, :] - positions[None, :, :, :]
    dist = np.hypot(diff[..., 0], diff[..., 1])           # (T, T, F)
    dist[np.arange(n_tracks), np.arange(n_tracks), :] = np.nan
    with np.errstate(all="ignore"):
        all_nan = np.all(np.isnan(dist), axis=1)
        nn_dist = np.where(all_nan, np.nan,
                           np.nanmin(np.where(np.isnan(dist), np.inf, dist), axis=1))
    valid_d = np.isfinite(nn_dist)
    cum_d = _cumulative(np.where(valid_d, nn_dist, 0.0))
    cum_dn = _cumulative(valid_d.astype(float))

    rows = []
    for t, track in enumerate(tracks):
        ok = np.flatnonzero(np.all(np.isfinite(positions[t]), axis=1))
        if ok.size < 2:
            continue
        x, y = positions[t, ok, 0], positions[t, ok, 1]
        xr, yr, idx = rediscretize_trajectory(
            x, y, step_length, tolerance, method="first_crossing",
            return_index=True)
        if xr.size < 2:
            continue
        frames = ok[idx]
        f0, f1 = frames[:-1], frames[1:]
        dx, dy = np.diff(xr), np.diff(yr)
        others = np.array([j for j in range(n_tracks) if j != t])

        # Per-neighbor mean orientation over each step window.
        c = _window_sums(cum_c[others], f0, f1)
        s = _window_sums(cum_s[others], f0, f1)
        n = _window_sums(cum_n[others], f0, f1)
        has = n > 0
        norm = np.hypot(c, s)
        with np.errstate(invalid="ignore", divide="ignore"):
            ux = np.where(has & (norm > 0), s / norm, np.nan)   # east component
            uy = np.where(has & (norm > 0), c / norm, np.nan)   # north component
        n_nb = np.sum(np.isfinite(ux), axis=0)
        with np.errstate(invalid="ignore"):
            mx, my = np.nanmean(ux, axis=0), np.nanmean(uy, axis=0)
        group_heading = np.arctan2(mx, my)
        alignment = np.hypot(mx, my)

        # Nearest neighbor at the window's middle frame.
        fm = (f0 + f1) // 2
        d_mid = dist[t][others][:, fm]                        # (T-1, steps)
        d_mid = np.where(np.isfinite(d_mid) & np.isfinite(ux), d_mid, np.inf)
        nn = np.argmin(d_mid, axis=0)
        cols = np.arange(f0.size)
        nn_ok = np.isfinite(d_mid[nn, cols])
        nn_heading = np.where(nn_ok, np.arctan2(ux[nn, cols], uy[nn, cols]), np.nan)

        dsum = _window_sums(cum_d[[t]], f0, f1)[0]
        dn = _window_sums(cum_dn[[t]], f0, f1)[0]
        with np.errstate(invalid="ignore", divide="ignore"):
            nn_distance = np.where(dn > 0, dsum / dn, np.nan)

        heading = np.arctan2(dx, dy)
        post0, post1 = post_stimulus[f0], post_stimulus[f1]
        rows.append(pd.DataFrame({
            "Track": track,
            "Observation": observation,
            "Step": np.arange(f0.size),
            "FrameStart": f0,
            "FrameEnd": f1,
            "X": xr[1:],
            "Y": yr[1:],
            "PostStimulus": post1.astype(int),
            "Heading": wrap_pi(heading),
            "GroupHeading": group_heading,
            "GroupAlignment": alignment,
            "NNHeading": nn_heading,
            "NNDistance": nn_distance,
            "NNeighbors": n_nb,
            "_straddles": post0 != post1,
        }))

    df = pd.concat(rows, ignore_index=True)
    df = df[~df.pop("_straddles")]
    df = df.dropna(subset=["Heading", "GroupHeading", "NNHeading", "NNDistance"])
    df = df[df["NNDistance"] > 0]
    df["Condition"] = pd.Categorical(
        np.where(df["PostStimulus"] == 1, "post-approach", "pre-approach"),
        categories=["pre-approach", "post-approach"], ordered=True)
    df["RelHeading"] = wrap_pi(df["Heading"] - df["GroupHeading"])
    df["RelHeadingNN"] = wrap_pi(df["Heading"] - df["NNHeading"])
    df["StepSeconds"] = (df["FrameEnd"] - df["FrameStart"]) / FPS
    # Standardized continuous predictors (z-scores over the table), so the
    # kappa intercept is the concentration at average alignment / distance.
    log_d = np.log(df["NNDistance"])
    df["AlignmentZ"] = (df["GroupAlignment"] - df["GroupAlignment"].mean()) / df["GroupAlignment"].std()
    df["LogNNDistanceZ"] = (log_d - log_d.mean()) / log_d.std()
    return df.reset_index(drop=True)


def smooth_positions(pos, window=SMOOTH_FRAMES):
    """Centered rolling median of ``kp0_x``/``kp0_y`` within each track."""
    pos = pos.sort_values(["track_number", "frame"]).copy()
    if window and window > 1:
        cols = ["kp0_x", "kp0_y"]
        pos[cols] = (pos.groupby("track_number", sort=False)[cols]
                     .transform(lambda c: c.rolling(window, center=True,
                                                    min_periods=1).median()))
    return pos


def build_zebra_step_table(step_length=STEP_LENGTH_M, *,
                           observation=OBSERVATION, frame_max=FRAME_MAX,
                           tolerance=TOLERANCE_M, smooth_frames=SMOOTH_FRAMES,
                           data_root=None):
    """Build the notebook's step table from the raw ``unwrap-data`` files.

    Loads the animal centres (posture keypoint 0, UTM meters) and the
    per-frame body bearings of every tracked animal in ``observation`` up
    to ``frame_max``, smooths the centres with a ``smooth_frames`` rolling
    median (:func:`smooth_positions`), then calls
    :func:`build_step_table_from_arrays`.
    The approach onset is the raw ``pre_scare`` flag, as in the map section
    and the published analysis.
    """
    pos = load_zebra_postures(data_root, observation=observation)
    pos = pos[["frame", "track_number", "kp0_x", "kp0_y"]]
    pos = smooth_positions(pos[pos["frame"] <= frame_max], smooth_frames)
    tracks = sorted(pos["track_number"].unique(),
                    key=lambda s: int(str(s).rsplit("-", 1)[1]))
    n_frames = int(frame_max) + 1
    positions = _frame_grid(pos, ["kp0_x", "kp0_y"], tracks, n_frames)

    raw = load_zebra_bearings_raw(data_root, sort=False, tracks=tracks)
    raw = raw.assign(b=np.deg2rad(raw["compass_bearing"].to_numpy(float)))
    bearings = _frame_grid(raw, ["b"], tracks, n_frames)[..., 0]

    flag = (raw[(raw["frame"] >= 0) & (raw["frame"] < n_frames)]
            .groupby("frame")["pre_scare"].agg(["min", "max"]))
    if (flag["min"] != flag["max"]).any():
        raise ValueError("pre_scare differs between tracks within a frame")
    pre = np.ones(n_frames, bool)
    pre[flag.index.to_numpy(int)] = flag["min"].to_numpy(bool)
    if not pre[0] or pre[-1]:
        raise ValueError("expected the flight to start pre-approach and end post-approach")
    # Frames without any bearing inherit the previous frame's flag.
    known = np.zeros(n_frames, bool)
    known[flag.index.to_numpy(int)] = True
    last = np.maximum.accumulate(np.where(known, np.arange(n_frames), 0))
    pre = pre[last]

    return build_step_table_from_arrays(
        tracks, positions, bearings, ~pre,
        step_length=step_length, tolerance=tolerance, observation=observation)
