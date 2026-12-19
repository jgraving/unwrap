"""Data loading for the zebra group-escape notebook
(notebooks/zebra_group_escape/zebra_group_escape.ipynb).

The notebook models spatial steps with time-aligned group predictors,
built from the raw positions and bearings by :func:`build_zebra_step_table`
(see that function for the method). The block-averaged table below,
:func:`load_zebra_model_table`, is the original escape-response table; the
notebook and the paper figures no longer read it.

The study fits a hierarchical von Mises GLM to block-averaged body
orientations of a focal group of Grevy's zebra recorded by an overhead drone
at the Mpala Conservancy. The preprocessed table (one row per 10 s window,
per track and condition) is published in the ``jgraving/unwrap-data``
repository; :func:`load_zebra_model_table` pulls it end to end through
:func:`unwrap.datasets.load_zebra_group_escape` (the data repository is
shallow-cloned to ``~/.cache/unwrap-data`` on first use; afterwards the load
resolves to local files with no network access).

The block averaging was done once when the table was published and is
documented here for provenance: body orientations are circularly averaged per
track and condition over non-overlapping 300-frame windows (10 s at 30 Hz),

    theta = atan2(mean_t(sin b_t), mean_t(cos b_t)),

giving approximately independent observations; each window is labelled
pre-approach (baseline) or post-approach (escape response); and tracks
appearing in only one condition are dropped. The raw source is still
available frame by frame through ``unwrap.datasets.load_zebra_group_escape_raw``
(4 zebras, 59 tracks, 3,897,536 frames) if the averaging ever needs to be
reproduced.
"""

import os

import numpy as np
import pandas as pd

from unwrap.circular import vonmises_kappa_from_R, wrap_pi
from unwrap.datasets import (
    load_zebra_group_escape,
    load_zebra_group_escape_raw,
    load_zebra_group_escape_postures,
)
from unwrap.preprocess import rediscretize_trajectory

#: The flight with the published map panels.
OBSERVATION = "observation088"
#: Every flight with Grevy's zebra positions and bearings in unwrap-data.
OBSERVATIONS = ("observation066", "observation074", "observation083",
                "observation088")
#: Steps need at least this many neighbors with a bearing in the step's
#: window: with one or two, alignment is 1 or a coin flip and says little
#: about the group. (Every observation088 step has 17.)
MIN_NEIGHBORS = 3

#: The group predictors (``GroupHeading``, ``GroupAlignment``,
#: ``GroupDistance``, ``NeighborSpeed``) come from each step's ``NEIGHBOR_K``
#: nearest neighbors (ranked by mean log distance over the step's frames;
#: a step with fewer uses all it has), not from every tracked group mate.
#: Leave-one-zebra-out cross-validation over k = 2-12 and all neighbors
#: (``knn_sweep.py``, ``assets/zebra_knn/``; seed 42, 4 x 2,000 draws,
#: target_accept 0.95, the final model): k = 3 gained +1,014 +/- 108 ELPD over
#: all neighbors (56 of 59 zebras better) and tied k = 2 (-20 +/- 45), and
#: most of the gain is in the group heading (heading alone from the 3
#: nearest: +696 +/- 99). The environment variable
#: ``UNWRAP_ZEBRA_NEIGHBOR_K`` overrides it; ``all`` gives the former
#: all-neighbor predictors (the sensitivity analysis).
_ENV_K = os.environ.get("UNWRAP_ZEBRA_NEIGHBOR_K", "").strip().lower()
NEIGHBOR_K = None if _ENV_K == "all" else (int(_ENV_K) if _ENV_K else 3)


def neighbor_suffix(k="default"):
    """Fit-cache suffix of a neighbor setting: ``"_k3"`` for 3 nearest
    neighbors, ``""`` for all neighbors (``k=None`` or ``"all"``)."""
    k = NEIGHBOR_K if k == "default" else k
    return "" if k in (None, "all") else f"_k{int(k)}"


#: Range group alignment is clipped to before it is turned into the group's
#: concentration (``LogGroupKappa``); 0.99 is a group kappa of about 50.
ALIGN_CLIP = (1e-3, 0.99)
#: Last usable tracking frame of that flight (the recording runs a few
#: frames longer); the same cut-off as the notebook's map section.
FRAME_MAX = 90698
#: Video frame rate (frames per second).
FPS = 30.0
#: Spatial step length in meters (a little under one Grevy's zebra body
#: length). The notebook's sensitivity check refits the best model at 5 m.
STEP_LENGTH_M = 5.0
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
    df = load_zebra_group_escape().copy()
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


#: Distances below this (metres) are clipped before taking logs in
#: :func:`step_group_distance` (a few frames have coincident positions).
DISTANCE_CLIP_M = 0.1
#: Shift (m) added to each neighbor's net displacement over a step before
#: the log in the neighbor speed, ``exp(mean(log((d + shift) / dt)))``, a
#: shifted geometric mean. A zebra standing still moves only by tracking
#: jitter: the smoothed centres move on a grid of about 0.026 m, and the
#: radial residual about a centred 1 s mean has median 0.022 m and 90th
#: percentile 0.056 m. 7 of the 17,548 neighbor displacements of the 5 m
#: k = 3 table are exactly 0 and 3.6% are under 0.1 m, so a plain log would
#: let jitter dominate the mean. The shift is that jitter, 0.05 m; the
#: standardized predictor at 0.025 m and 0.1 m correlates 0.9997 and 0.9994
#: with this one. The focal speed needs none: its displacement is always the
#: step length.
NEIGHBOR_DISPLACEMENT_SHIFT_M = 0.05
#: ``UNWRAP_ZEBRA_NEIGHBOR_SHIFT_M`` overrides the shift (the sensitivity
#: refit); the fit-cache names then record it (:func:`shift_suffix`).
_ENV_SHIFT = os.environ.get("UNWRAP_ZEBRA_NEIGHBOR_SHIFT_M", "").strip()
if _ENV_SHIFT:
    NEIGHBOR_DISPLACEMENT_SHIFT_M = float(_ENV_SHIFT)


def shift_suffix():
    """Fit-cache suffix of the neighbor-speed shift: ``""`` at the default
    0.05 m, else e.g. ``"_shift0p1"``."""
    if NEIGHBOR_DISPLACEMENT_SHIFT_M == 0.05:
        return ""
    return "_shift" + f"{NEIGHBOR_DISPLACEMENT_SHIFT_M:g}".replace(".", "p")


def shifted_geometric_speed(displacements, seconds,
                            shift=None):
    """``exp(mean(log((d + shift) / seconds)))`` (m/s) of net displacements
    ``d`` (m) over ``seconds``: the neighbor speed of a step
    (:data:`NEIGHBOR_DISPLACEMENT_SHIFT_M` by default)."""
    shift = NEIGHBOR_DISPLACEMENT_SHIFT_M if shift is None else shift
    d = np.asarray(displacements, float)
    return float(np.exp(np.log((d + shift) / seconds).mean()))


def step_group_distance(tracks, positions, steps):
    """Geometric-mean distance (m) from each step's animal to its tracked group mates.

    For every frame of the step (``FrameStart`` to ``FrameEnd``) the
    distances from the animal to every other animal tracked in that frame
    are averaged on the log scale (a geometric mean, so far individuals
    weigh less than in an arithmetic mean, and every tracked mate counts,
    unlike the nearest neighbour); the step's value is the mean over its
    frames. ``positions`` is ``(n_tracks, n_frames, 2)`` as in
    :func:`build_step_table_from_arrays`. Distances are clipped at
    :data:`DISTANCE_CLIP_M`. Steps with no other animal tracked get NaN.
    """
    index = {t: i for i, t in enumerate(tracks)}
    out = np.full(len(steps), np.nan)
    tr = steps["Track"].astype(str).to_numpy()
    f0 = steps["FrameStart"].to_numpy(int)
    f1 = steps["FrameEnd"].to_numpy(int)
    for r in range(len(steps)):
        t = index[tr[r]]
        focal = positions[t, f0[r]:f1[r] + 1]
        others = np.delete(positions[:, f0[r]:f1[r] + 1], t, axis=0)
        d = np.sqrt(((others - focal[None]) ** 2).sum(-1))       # (others, frames)
        ok = np.isfinite(d)
        good = ok.any(axis=0)
        if not good.any():
            continue
        logd = np.where(ok, np.log(np.maximum(d, DISTANCE_CLIP_M)), 0.0)[:, good]
        out[r] = float(np.exp((logd.sum(0) / ok[:, good].sum(0)).mean()))
    return out


def step_neighbor_speed(tracks, positions, steps):
    """Geometric-mean speed (m/s) of each step's tracked group mates over the step's frames.

    Each other animal tracked at the step's first and last frame
    (``FrameStart``, ``FrameEnd``) moves the straight-line distance between
    those positions over the step's duration (at least one frame), the same
    net-displacement speed as the focal animal's step speed; the step's value
    is the geometric mean over those animals of their displacement plus
    :data:`NEIGHBOR_DISPLACEMENT_SHIFT_M` (the tracking jitter, so a standing
    animal counts as slow, not as minus infinity on the log scale) over the
    step's duration. ``positions`` is ``(n_tracks,
    n_frames, 2)`` as in :func:`build_step_table_from_arrays`. Steps with
    no other animal tracked at both ends get NaN.
    """
    index = {t: i for i, t in enumerate(tracks)}
    tr = steps["Track"].astype(str).to_numpy()
    f0 = steps["FrameStart"].to_numpy(int)
    f1 = steps["FrameEnd"].to_numpy(int)
    dt = np.maximum(f1 - f0, 1) / FPS
    out = np.full(len(steps), np.nan)
    for r in range(len(steps)):
        others = np.delete(positions[:, [f0[r], f1[r]]], index[tr[r]], axis=0)
        d = np.sqrt(((others[:, 1] - others[:, 0]) ** 2).sum(-1))
        d = d[np.isfinite(d)]
        if d.size:
            out[r] = shifted_geometric_speed(d, dt[r])
    return out


def build_step_table_from_arrays(tracks, positions, bearings, approach, *,
                                 step_length=STEP_LENGTH_M,
                                 tolerance=TOLERANCE_M,
                                 observation=OBSERVATION, segments=None):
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
    approach : ndarray of bool, shape (n_frames,)
        True for frames after the approach began.

    Each animal's path is rediscretized into steps of ``step_length``
    (``method="first_crossing"``, so steps stay in time order) and every
    step keeps the first and last frame it spans. Over exactly that frame
    window, the other animals (leave-one-out) give:

    * ``GroupHeading``: the circular mean of each neighbor's mean body
      orientation over the window (each neighbor weighted equally);
    * ``GroupAlignment``: the resultant length of those neighbor
      orientations (0 = facing every way, 1 = all the same way).

    The response ``Heading`` is the step's travel direction in compass
    radians (``atan2(dx, dy)``), the convention of the published
    ``HeadingRadians``; ``RelHeading`` is it minus ``GroupHeading``,
    wrapped to ``[-pi, pi)``. Steps whose
    window spans the approach onset are dropped.

    ``segments`` (int, shape ``(n_tracks, n_frames)``, optional) splits a
    path where the tracking breaks (:func:`mask_glitches`): steps are built
    within each segment and never bridge two, and ``Step`` keeps counting
    across a track's segments.
    """
    tracks = list(tracks)
    positions = np.asarray(positions, float)
    bearings = np.asarray(bearings, float)
    approach = np.asarray(approach, bool)
    n_tracks, n_frames = bearings.shape

    valid_b = np.isfinite(bearings)
    cum_c = _cumulative(np.where(valid_b, np.cos(bearings), 0.0))
    cum_s = _cumulative(np.where(valid_b, np.sin(bearings), 0.0))
    cum_n = _cumulative(valid_b.astype(float))

    if segments is None:
        segments = np.zeros((n_tracks, n_frames), int)
    rows = []
    pieces = []
    for t in range(n_tracks):
        ok_all = np.flatnonzero(np.all(np.isfinite(positions[t]), axis=1))
        for seg in np.unique(segments[t, ok_all]):
            pieces.append((t, ok_all[segments[t, ok_all] == seg]))
    step0 = np.zeros(n_tracks, int)
    for t, ok in pieces:
        track = tracks[t]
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

        heading = np.arctan2(dx, dy)
        post0, post1 = approach[f0], approach[f1]
        rows.append(pd.DataFrame({
            "Track": track,
            "Observation": observation,
            "Step": step0[t] + np.arange(f0.size),
            "FrameStart": f0,
            "FrameEnd": f1,
            "X": xr[1:],
            "Y": yr[1:],
            "Approach": post1.astype(int),
            "Heading": wrap_pi(heading),
            "GroupHeading": group_heading,
            "GroupAlignment": alignment,
            "NNeighbors": n_nb,
            "_straddles": (post0 != post1) | (f1 <= f0),
        }))
        step0[t] += f0.size

    df = pd.concat(rows, ignore_index=True)
    df = df[~df.pop("_straddles")]
    df = df.dropna(subset=["Heading", "GroupHeading"])
    df["Condition"] = pd.Categorical(
        np.where(df["Approach"] == 1, "post-approach", "pre-approach"),
        categories=["pre-approach", "post-approach"], ordered=True)
    df["RelHeading"] = wrap_pi(df["Heading"] - df["GroupHeading"])
    df["StepSeconds"] = (df["FrameEnd"] - df["FrameStart"]) / FPS
    # Standardized alignment (z-score over the table), so the kappa
    # intercept is the concentration at average alignment.
    df["AlignmentZ"] = (df["GroupAlignment"] - df["GroupAlignment"].mean()) / df["GroupAlignment"].std()
    return df.reset_index(drop=True)


#: Fastest plausible zebra movement between two tracked frames (m/s). A
#: centre that moves faster than this is a tracking glitch: positions that
#: jump tens to hundreds of meters for a few frames, often at the same frame
#: for several animals (frame 33,008 of observation083 moves nine zebras at
#: once) and at the start or end of some tracks. Grevy's zebras gallop at up
#: to about 15 m/s. Before masking, 31 of 5,914 5 m steps spanned such a
#: frame (26 pre-approach), with implied speeds up to 19 m/s.
MAX_SPEED_MS = 15.0
#: Pieces of a track shorter than this (frames, 1 s) between two jumps are
#: dropped as glitches (:func:`mask_glitches`).
MIN_SEGMENT_FRAMES = 30


def mask_glitches(pos, max_speed=MAX_SPEED_MS, min_frames=MIN_SEGMENT_FRAMES,
                  fps=FPS):
    """Split each track where the tracking jumps, and drop short pieces.

    A jump is a move of the centre faster than ``max_speed`` m/s from the
    previous tracked frame (time from the frame numbers at ``fps``). The
    track is cut at every jump into segments (column ``segment``, numbered
    within the track), so a later step never bridges a jump: this handles a
    glitch that jumps away and back (a short segment) and a lasting shift of
    the georeferencing (the path continues in a new segment). Segments of
    fewer than ``min_frames`` frames are dropped. Returns the kept rows and
    a DataFrame of the dropped ``track_number``/``frame`` pairs (to mask the
    bearings at the same frames).
    """
    pos = pos.sort_values(["track_number", "frame"])
    keep_parts, drop_parts = [], []
    for _, g in pos.groupby("track_number", sort=False):
        f = g["frame"].to_numpy(int)
        xy = g[["kp0_x", "kp0_y"]].to_numpy(float)
        v = np.hypot(*np.diff(xy, axis=0).T) / (np.diff(f) / fps)
        seg = np.concatenate([[0], np.cumsum(v > max_speed)])
        size = np.bincount(seg)[seg]
        keep = size >= min_frames
        keep_parts.append(g[keep].assign(segment=seg[keep]))
        drop_parts.append(g.loc[~keep, ["track_number", "frame"]])
    return (pd.concat(keep_parts), pd.concat(drop_parts, ignore_index=True))


def smooth_positions(pos, window=SMOOTH_FRAMES):
    """Centered rolling median of ``kp0_x``/``kp0_y`` within each track
    (and each of its ``segment``s, when :func:`mask_glitches` added them)."""
    pos = pos.sort_values(["track_number", "frame"]).copy()
    if window and window > 1:
        cols = ["kp0_x", "kp0_y"]
        keys = ["track_number"] + (["segment"] if "segment" in pos else [])
        pos[cols] = (pos.groupby(keys, sort=False)[cols]
                     .transform(lambda c: c.rolling(window, center=True,
                                                    min_periods=1).median()))
    return pos


def load_scare_frames(data_root=None):
    """``{observation: frame}`` of the approach from ``scare_frames.csv``.

    The frame marks when the first animal became aware of the observers.
    The raw bearings' ``pre_scare`` flag is not used: it was built from
    observation053's frame (53,903) for every observation.
    """
    from unwrap.datasets import _resolve_dir
    path = _resolve_dir("zebra_bearings", data_root) / "scare_frames.csv"
    df = pd.read_csv(path, encoding="utf-8-sig")
    return {str(o): int(f) for o, f in zip(df["observation"], df["scare_frame"])}


def grevys_tracks(observation, data_root=None):
    """Grevy's zebra (``gz``) track names of ``observation`` from ``spp_ids.csv``."""
    from unwrap.datasets import _resolve_dir
    sp = pd.read_csv(_resolve_dir("zebra_bearings", data_root) / "spp_ids.csv",
                     encoding="utf-8-sig")
    sel = sp[(sp["observation"] == observation) & (sp["species"] == "gz")]
    return sorted(sel["track"].astype(str), key=lambda s: int(s.rsplit("-", 1)[1]))


def build_zebra_step_table(step_length=STEP_LENGTH_M, *,
                           observations=OBSERVATIONS, frame_max=None,
                           tolerance=TOLERANCE_M, smooth_frames=SMOOTH_FRAMES,
                           min_neighbors=MIN_NEIGHBORS, data_root=None,
                           neighbor_k="default"):
    """Build the notebook's step table from the raw ``unwrap-data`` files.

    For each observation, loads the Grevy's zebra centres (posture
    keypoint 0, UTM meters) and per-frame body bearings, smooths the
    centres with a ``smooth_frames`` rolling median
    (:func:`smooth_positions`), and calls :func:`build_step_table_from_arrays`
    with the approach at the observation's own frame from
    ``scare_frames.csv`` (:func:`load_scare_frames`). Group features use the
    other Grevy's of the same observation only. Steps with fewer than
    ``min_neighbors`` neighbors are dropped. ``frame_max`` caps the frames
    of observation088 (default :data:`FRAME_MAX`); the other flights use
    every tracked frame. ``AlignmentZ`` is standardized over the pooled
    table.

    The four group predictors come from each step's ``neighbor_k`` nearest
    neighbors (default :data:`NEIGHBOR_K`, 3; by mean log distance over the
    step's frames, or all of them when a step has fewer;
    ``knn_sweep.knn_features``); ``neighbor_k=None`` or ``"all"`` uses every
    tracked group mate, as :func:`build_step_table_from_arrays` does. The
    steps are the same either way.
    """
    neighbor_k = NEIGHBOR_K if neighbor_k == "default" else neighbor_k
    if neighbor_k == "all":
        neighbor_k = None
    if isinstance(observations, str):
        observations = (observations,)
    scare = load_scare_frames(data_root)
    parts = []
    for obs in observations:
        tracks = grevys_tracks(obs, data_root)
        idx = [int(t.rsplit("-", 1)[1]) for t in tracks]
        pos = load_zebra_group_escape_postures(data_root, observation=obs, tracks=idx)
        pos = pos[["frame", "track_number", "kp0_x", "kp0_y"]]
        pos = pos[np.isfinite(pos["kp0_x"]) & np.isfinite(pos["kp0_y"])]
        last = int(pos["frame"].max())
        if obs == OBSERVATION:
            last = min(last, int(FRAME_MAX if frame_max is None else frame_max))
        pos, glitches = mask_glitches(pos[pos["frame"] <= last])
        pos = smooth_positions(pos, smooth_frames)
        n_frames = last + 1
        positions = _frame_grid(pos, ["kp0_x", "kp0_y"], tracks, n_frames)
        segments = np.nan_to_num(_frame_grid(pos, ["segment"], tracks, n_frames)[..., 0],
                                 nan=-1).astype(int)
        raw = load_zebra_group_escape_raw(data_root, sort=False, tracks=tracks)
        # The bearings come from the same keypoints: mask the glitch frames.
        bad = pd.MultiIndex.from_frame(glitches[["track_number", "frame"]])
        raw = raw[~pd.MultiIndex.from_arrays(
            [raw["track_number"].astype(str), raw["frame"]]).isin(bad)]
        raw = raw.assign(b=np.deg2rad(raw["compass_bearing"].to_numpy(float)))
        bearings = _frame_grid(raw, ["b"], tracks, n_frames)[..., 0]
        approach = np.arange(n_frames) >= scare[obs]
        part = build_step_table_from_arrays(
            tracks, positions, bearings, approach,
            step_length=step_length, tolerance=tolerance, observation=obs,
            segments=segments)
        part = part[part["NNeighbors"] >= min_neighbors]
        part = part.assign(GroupDistance=step_group_distance(tracks, positions, part),
                           NeighborSpeed=step_neighbor_speed(tracks, positions, part))
        if neighbor_k is not None:
            from zebra_group_escape.knn_sweep import FEATURES, knn_features
            feats, _ = knn_features(tracks, positions, bearings, part, (int(neighbor_k),))
            part = part.assign(**{c: feats[int(neighbor_k)][c] for c in FEATURES})
            part["RelHeading"] = wrap_pi(part["Heading"] - part["GroupHeading"])
        parts.append(part)
    df = pd.concat(parts, ignore_index=True)
    df["Observation"] = pd.Categorical(df["Observation"], categories=list(observations))
    # Alignment enters the concentration model as the log of the group's own
    # concentration, log A^-1(alignment): a zebra's concentration then scales
    # as a power of the group's, so its mean resultant length can track the
    # group alignment almost one to one. Alignment is clipped to [0.001, 0.99]
    # (group kappa up to about 50) so a few near-perfectly aligned frames do
    # not get extreme leverage. AlignmentZ standardizes it.
    a = np.clip(df["GroupAlignment"].to_numpy(float), ALIGN_CLIP[0], ALIGN_CLIP[1])
    df["LogGroupKappa"] = np.log(vonmises_kappa_from_R(a))
    df["AlignmentZ"] = (df["LogGroupKappa"] - df["LogGroupKappa"].mean()) / df["LogGroupKappa"].std()
    # Step speed (m/s): the step length over the step's duration, at least
    # one frame (a few steps cross the step length within a single frame,
    # tracking jumps). SpeedZ standardizes log(speed), the scale it enters
    # the concentration model on: a slope is per doubling of speed whatever
    # the unit. Speed is never zero (every step covers the step length).
    df["Speed"] = step_length / np.maximum(df["StepSeconds"].to_numpy(float), 1.0 / FPS)
    log_speed = np.log(df["Speed"])
    df["SpeedZ"] = (log_speed - log_speed.mean()) / log_speed.std()
    # The square of SpeedZ, standardized, lets the speed effect level off:
    # pre-approach steps are almost all slow, and a straight line on
    # SpeedZ fitted to them overshoots at flight speeds.
    speed_sq = df["SpeedZ"] ** 2
    df["SpeedSq"] = (speed_sq - speed_sq.mean()) / speed_sq.std()
    # Local group density as the geometric-mean distance (m) to the
    # neighbors over the step's frames, on the same scale as speed:
    # DistanceZ standardizes log(distance). Larger is a looser group.
    log_dist = np.log(df["GroupDistance"])
    df["DistanceZ"] = (log_dist - log_dist.mean()) / log_dist.std()
    # The neighbors' shifted geometric-mean speed over the same frames
    # (step_neighbor_speed), on the scale of the focal speed: NeighborSpeedZ
    # standardizes its log, the mean of log((d + shift) / dt).
    log_nspeed = np.log(df["NeighborSpeed"])
    df["NeighborSpeedZ"] = (log_nspeed - log_nspeed.mean()) / log_nspeed.std()
    return df.reset_index(drop=True)


def flight_time_series(observation=OBSERVATION, *, bin_s=5.0, speed_window_s=1.0,
                       frame_max=None, smooth_frames=SMOOTH_FRAMES, data_root=None,
                       follow_sample_s=1.0, follow_window_s=30.0, follow_min_steps=5,
                       neighbor_k=None):
    """Speed, neighbor distance and group alignment over time for one flight.

    Per frame, each Grevy's zebra's speed is the distance its smoothed
    centre moves over ``speed_window_s`` seconds (centred), its neighbor
    distance is the geometric-mean distance (m) to the other tracked
    Grevy's (as in :func:`step_group_distance`), and the group
    alignment is the resultant length of every tracked Grevy's body
    orientation. All are averaged in ``bin_s`` second bins. Time is in
    seconds from the flight's approach frame (``scare_frames.csv``), so
    negative times are before the approach.

    Following is the resultant length of relative headings (heading minus
    group direction) of 2 m steps started every ``follow_sample_s`` seconds
    (:func:`following_samples`), over a centred ``follow_window_s`` window
    (windows with fewer than ``follow_min_steps`` steps are NaN), per
    animal and pooled. It is for illustration: the models use the spatial
    step table.

    Each animal's neighbor alignment is, by default, the resultant length
    of the other animals' orientations (leave-one-out, as in the step
    table). With ``neighbor_k`` (the models use :data:`NEIGHBOR_K`, 3)
    every neighbor quantity comes from the animal's ``neighbor_k`` nearest
    neighbors instead, as the model's predictors do: per frame, the
    neighbor distance is the geometric-mean distance to them and the
    neighbor alignment the resultant length of their orientations (by
    centre distance; NaN when fewer than ``neighbor_k`` are tracked), the
    pooled alignment is the per-bin median of the animals' values, and
    each following step is measured against the mean direction of the
    step's ``neighbor_k`` nearest neighbors (by mean log distance over its
    frames, as in ``knn_sweep.knn_features``).

    Returns ``(speeds, group)``: a long table (``time_s``, ``Track``,
    ``speed``, m/s, ``distance``, m, ``alignment`` of the animal's neighbors,
    ``following``) and a per-bin table (``time_s``, ``alignment``,
    ``following``, pooled over animals, ``n_tracked``).
    """
    scare = load_scare_frames(data_root)[observation]
    tracks = grevys_tracks(observation, data_root)
    idx = [int(t.rsplit("-", 1)[1]) for t in tracks]
    pos = load_zebra_group_escape_postures(data_root, observation=observation, tracks=idx)
    pos = pos[["frame", "track_number", "kp0_x", "kp0_y"]]
    pos = pos[np.isfinite(pos["kp0_x"]) & np.isfinite(pos["kp0_y"])]
    last = int(pos["frame"].max())
    if observation == OBSERVATION:
        last = min(last, int(FRAME_MAX if frame_max is None else frame_max))
    pos, glitches = mask_glitches(pos[pos["frame"] <= last])
    pos = smooth_positions(pos, smooth_frames)
    n_frames = last + 1
    xy = _frame_grid(pos, ["kp0_x", "kp0_y"], tracks, n_frames)          # (T, F, 2)
    h = max(int(round(speed_window_s * FPS / 2)), 1)
    speed = np.full(xy.shape[:2], np.nan)
    speed[:, h:-h] = np.hypot(*(xy[:, 2 * h:] - xy[:, :-2 * h]).transpose(2, 0, 1)) \
        / (2 * h / FPS)
    # No speed across a tracking jump (mask_glitches segments).
    seg = np.nan_to_num(_frame_grid(pos, ["segment"], tracks, n_frames)[..., 0], nan=-1)
    speed[:, h:-h][seg[:, 2 * h:] != seg[:, :-2 * h]] = np.nan
    dist = np.full(xy.shape[:2], np.nan)
    for k in range(xy.shape[0]):
        others = np.delete(xy, k, axis=0)
        d = np.hypot(*(others - xy[k][None]).transpose(2, 0, 1))         # (T-1, F)
        ok = np.isfinite(d)
        with np.errstate(invalid="ignore", divide="ignore"):
            logd = np.where(ok, np.log(np.maximum(d, DISTANCE_CLIP_M)), 0.0)
            dist[k] = np.exp(logd.sum(0) / ok.sum(0))
        dist[k, ~ok.any(axis=0) | ~np.isfinite(xy[k, :, 0])] = np.nan
    if neighbor_k is not None:
        dist = _knn_distance(xy, int(neighbor_k))
    raw = load_zebra_group_escape_raw(data_root, sort=False, tracks=tracks)
    bad = pd.MultiIndex.from_frame(glitches[["track_number", "frame"]])
    raw = raw[~pd.MultiIndex.from_arrays(
        [raw["track_number"].astype(str), raw["frame"]]).isin(bad)]
    raw = raw.assign(b=np.deg2rad(raw["compass_bearing"].to_numpy(float)))
    b = _frame_grid(raw, ["b"], tracks, n_frames)[..., 0]                # (T, F)
    with np.errstate(invalid="ignore"):
        n = np.sum(np.isfinite(b), axis=0)
        cb, sb = np.nan_to_num(np.cos(b)), np.nan_to_num(np.sin(b))
        align = np.hypot(cb.sum(0), sb.sum(0)) / n
        # Each animal's neighbor alignment: the resultant length of the
        # other animals' orientations (leave-one-out), as in the step table.
        n_oth = n[None] - np.isfinite(b)
        align_k = np.where(n_oth >= 2, np.hypot(cb.sum(0)[None] - cb, sb.sum(0)[None] - sb)
                           / np.maximum(n_oth, 1), np.nan)
    if neighbor_k is not None:
        align_k = _knn_alignment(xy, b, int(neighbor_k))

    t = (np.arange(n_frames) - scare) / FPS
    bins = np.floor(t / bin_s).astype(int)
    grp = pd.DataFrame({"bin": bins, "alignment": np.where(n >= 2, align, np.nan),
                        "n_tracked": n}).groupby("bin")
    group = grp.agg(alignment=("alignment", "mean"), n_tracked=("n_tracked", "median"))
    group = group.reset_index()
    group["time_s"] = (group.pop("bin") + 0.5) * bin_s
    # Following over time: relative headings of spatial steps taken at regular
    # times (for illustration; the models use the spatial steps).
    rel_t, rel_k, rel_z, rel_w = following_samples(xy, b, sample_s=follow_sample_s,
                                                   segments=seg, neighbor_k=neighbor_k)
    rel_bin = np.floor((rel_t - scare) / FPS / bin_s).astype(int)
    half = max(int(round(follow_window_s / bin_s / 2)), 0)

    def rolling_R(bins_k, z_k, w_k, index):
        roll = dict(window=2 * half + 1, center=True, min_periods=1)
        # Mean cosine of the relative heading: the resultant length along
        # the neighbor direction, so a zebra that keeps a steady heading at
        # an angle to its neighbors does not count as following them (the
        # plain resultant length measures persistence instead, and is near
        # 1 for almost every zebra over 30 s). The pooled line is then the
        # step-weighted average of the individual ones.
        parts = [pd.Series(v).groupby(bins_k).sum().reindex(index, fill_value=0)
                 for v in (z_k.real, w_k, np.ones(z_k.size))]
        sc, sw, nz = (x.rolling(**roll).sum().to_numpy() for x in parts)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(nz >= follow_min_steps, sc / sw, np.nan)

    group["following"] = rolling_R(rel_bin, rel_z, rel_w, group["time_s"].pipe(
        lambda x: np.floor(x / bin_s).astype(int)))
    rows = []
    for k, track in enumerate(tracks):
        s = pd.Series(speed[k]).groupby(bins).mean()
        nd = pd.Series(dist[k]).groupby(bins).mean().reindex(s.index)
        na = pd.Series(align_k[k]).groupby(bins).mean().reindex(s.index)
        sel = rel_k == k
        fol = rolling_R(rel_bin[sel], rel_z[sel], rel_w[sel], s.index)
        rows.append(pd.DataFrame({"time_s": (s.index.to_numpy() + 0.5) * bin_s,
                                  "Track": track, "speed": s.to_numpy(),
                                  "distance": nd.to_numpy(), "alignment": na.to_numpy(),
                                  "following": fol}))
    speeds = pd.concat(rows, ignore_index=True).dropna(subset=["speed"])
    if neighbor_k is not None:
        # Pooled alignment: the median of the animals' own k-nearest values.
        med = speeds.groupby("time_s")["alignment"].median()
        group["alignment"] = med.reindex(group["time_s"]).to_numpy()
    return speeds, group[["time_s", "alignment", "following", "n_tracked"]]


def _knn_alignment(xy, b, k):
    """Resultant length of each animal's ``k`` nearest neighbors' orientations.

    ``xy`` is (T, F, 2) centres and ``b`` (T, F) orientations (radians).
    Neighbors are ranked by centre distance per frame among animals with
    both a centre and an orientation; NaN when fewer than ``k`` exist.
    """
    n_tracks, n_frames = b.shape
    ok = np.isfinite(xy[..., 0]) & np.isfinite(b)                     # (T, F)
    d = np.hypot(*(xy[:, None] - xy[None]).transpose(3, 0, 1, 2))     # (T, T, F)
    d = np.where(ok[None] & ~np.eye(n_tracks, dtype=bool)[..., None], d, np.inf)
    order = np.argsort(d, axis=1)[:, :k]                              # (T, k, F)
    near = np.take_along_axis(d, order, axis=1)
    bb = b[order, np.arange(n_frames)[None, None]]                    # (T, k, F)
    with np.errstate(invalid="ignore"):
        R = np.hypot(np.cos(bb).sum(1), np.sin(bb).sum(1)) / k
    good = np.isfinite(near).all(1) & np.isfinite(xy[..., 0])
    return np.where(good, R, np.nan)


def _window_mean_log_distance(xy, k, others, f0, f1):
    """Mean log distance (clipped at :data:`DISTANCE_CLIP_M`) from animal
    ``k`` to each of ``others`` over frames ``f0..f1`` of each step:
    (len(others), len(f0)), NaN where a pair never shares a frame."""
    d = np.hypot(*(xy[others] - xy[k][None]).transpose(2, 0, 1))      # (O, F)
    ok = np.isfinite(d)
    logd = np.where(ok, np.log(np.maximum(np.where(ok, d, 1.0), DISTANCE_CLIP_M)), 0.0)
    cum_l, cum_n = _cumulative(logd), _cumulative(ok.astype(float))
    with np.errstate(invalid="ignore", divide="ignore"):
        return _window_sums(cum_l, f0, f1) / _window_sums(cum_n, f0, f1)


def _knn_distance(xy, k):
    """Geometric-mean distance (m) from each animal to its ``k`` nearest
    neighbors, per frame (by centre distance; NaN when fewer than ``k``
    are tracked). ``xy`` is (T, F, 2) centres."""
    n_tracks = xy.shape[0]
    ok = np.isfinite(xy[..., 0])
    d = np.hypot(*(xy[:, None] - xy[None]).transpose(3, 0, 1, 2))     # (T, T, F)
    d = np.where(ok[None] & ok[:, None] & ~np.eye(n_tracks, dtype=bool)[..., None], d, np.inf)
    near = np.sort(d, axis=1)[:, :k]                                  # (T, k, F)
    good = np.isfinite(near).all(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        g = np.exp(np.log(np.maximum(np.where(good[:, None], near, 1.0),
                                     DISTANCE_CLIP_M)).mean(1))
    return np.where(good, g, np.nan)


def following_samples(xy, bearings, *, sample_s=1.0, step_length=STEP_LENGTH_M,
                      max_step_s=30.0, segments=None, neighbor_k=None):
    """Relative headings of spatial steps started at regular times, for plots.

    Every ``sample_s`` seconds each tracked animal's step is the straight
    line from its position to the first later frame at least
    ``step_length`` metres along its path (steps longer than ``max_step_s``
    are dropped: the animal is standing). The group direction is taken as
    in :func:`build_step_table_from_arrays`: the circular mean of the
    other animals' mean body orientations over the step's frames. Returns
    the step's mid frame, the animal index, ``w * exp(i * relative
    heading)`` and the weight ``w``, the steps per second (1 / duration),
    so that time-sampled steps are weighted as the spatial step table
    weights them. With ``segments`` (:func:`mask_glitches` pieces on the
    frame grid) a step must start and end in the same piece. With
    ``neighbor_k`` the group direction comes from the step's ``neighbor_k``
    nearest neighbors (by mean log distance over its frames, all of them
    when fewer have a bearing), as the model's ``GroupHeading`` does.
    """
    n_tracks, n_frames = bearings.shape
    valid_b = np.isfinite(bearings)
    cum_c = _cumulative(np.where(valid_b, np.cos(bearings), 0.0))
    cum_s = _cumulative(np.where(valid_b, np.sin(bearings), 0.0))
    cum_n = _cumulative(valid_b.astype(float))
    every = max(int(round(sample_s * FPS)), 1)
    out_t, out_k, out_z, out_w = [], [], [], []
    for k in range(n_tracks):
        ok = np.flatnonzero(np.all(np.isfinite(xy[k]), axis=1))
        if ok.size < 2:
            continue
        p = xy[k, ok]
        arc = np.r_[0.0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]
        start = np.flatnonzero(ok % every == 0)
        end = np.searchsorted(arc, arc[start] + step_length)
        keep = end < ok.size
        start, end = start[keep], end[keep]
        f0, f1 = ok[start], ok[end]
        keep = (f1 - f0) <= max_step_s * FPS
        if segments is not None:
            keep &= segments[k, f0] == segments[k, f1]
        start, end, f0, f1 = start[keep], end[keep], f0[keep], f1[keep]
        if not f0.size:
            continue
        d = p[end] - p[start]
        heading = np.arctan2(d[:, 0], d[:, 1])
        others = np.array([j for j in range(n_tracks) if j != k])
        c = _window_sums(cum_c[others], f0, f1)
        s = _window_sums(cum_s[others], f0, f1)
        n = _window_sums(cum_n[others], f0, f1)
        norm = np.hypot(c, s)
        with np.errstate(invalid="ignore", divide="ignore"):
            ux = np.where((n > 0) & (norm > 0), s / norm, np.nan)
            uy = np.where((n > 0) & (norm > 0), c / norm, np.nan)
            if neighbor_k is not None:
                # Keep only each step's k nearest neighbors (by mean log
                # distance over the step's frames) among those with a bearing.
                logd = _window_mean_log_distance(xy, k, others, f0, f1)
                logd = np.where(np.isfinite(ux), logd, np.inf)
                rank = np.argsort(np.argsort(logd, axis=0, kind="stable"), axis=0)
                keep_n = (rank < int(neighbor_k)) & np.isfinite(logd)
                ux, uy = np.where(keep_n, ux, np.nan), np.where(keep_n, uy, np.nan)
            gh = np.arctan2(np.nanmean(ux, axis=0), np.nanmean(uy, axis=0))
        good = np.isfinite(gh)
        out_t.append(((f0 + f1) / 2)[good])
        out_k.append(np.full(good.sum(), k))
        # Weight by steps per second, so time samples count as the spatial
        # steps would (a fast animal makes more 2 m steps per second).
        out_w.append((FPS / np.maximum(f1 - f0, 1))[good])
        out_z.append(np.exp(1j * (heading - gh))[good])
    return (np.concatenate(out_t), np.concatenate(out_k),
            np.concatenate(out_w) * np.concatenate(out_z), np.concatenate(out_w))
