"""Data loading for the zebra group-escape notebook
(notebooks/zebra_group_escape/zebra_group_escape.ipynb).

The notebook models spatial steps with time-aligned group predictors,
built from the raw positions and bearings by :func:`build_step_table`
(see that function for the method). The block-averaged table below,
:func:`load_model_table`, is the original escape-response table; the
notebook and the paper figures no longer read it.

The study fits a hierarchical von Mises GLM to block-averaged body
orientations of a focal group of Grevy's zebra recorded by an overhead drone
at the Mpala Conservancy. The preprocessed table (one row per 10 s window,
per track and condition) is published in the ``jgraving/unwrap-data``
repository; :func:`load_model_table` pulls it end to end through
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
(4 flights, 59 tracks, 3,897,536 frames) and
``tools/label_zebra_approach.py`` reproduces the averaging.
"""

import os

import numpy as np
import pandas as pd

from unwrap.circular import wrap_pi
from unwrap.datasets import (
    load_zebra_group_escape,
    load_zebra_group_escape_raw,
    load_zebra_group_escape_postures,
)
from unwrap.neighbors import geometric_speed, neighbor_measures
from unwrap.trajectory import rediscretize_trajectory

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
#: (``checks/neighbors.py``; seed 42, 4 x 2,000 draws,
#: target_accept 0.95, the final model, log-scale predictors and linear
#: speed): k = 3 gained +1,031 +/- 106 ELPD over all neighbors (56 of 59
#: zebras better) and tied k = 2 (-15 +/- 44), and most of the gain is in the
#: group heading (heading alone from the 3 nearest: +717 +/- 98). The
#: environment variable ``UNWRAP_ZEBRA_NEIGHBOR_K`` overrides it; ``all``
#: gives the all-neighbor predictors (the sensitivity analysis).
_ENV_K = os.environ.get("UNWRAP_ZEBRA_NEIGHBOR_K", "").strip().lower()
NEIGHBOR_K = None if _ENV_K == "all" else (int(_ENV_K) if _ENV_K else 3)


def neighbor_suffix(k="default"):
    """Fit-cache suffix of a neighbor setting: ``"_k3"`` for 3 nearest
    neighbors, ``""`` for all neighbors (``k=None`` or ``"all"``)."""
    k = NEIGHBOR_K if k == "default" else k
    return "" if k in (None, "all") else f"_k{int(k)}"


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


def alignment_predictor(alignment):
    """Neighbor alignment on the scale it enters the models, before standardizing.

    The angular spread (mean angular deviation, ``sqrt(2 (1 - R))`` in
    radians) of the neighbors' headings, with its sign reversed so that
    larger is more aligned. ``R`` is the 0 to 1 alignment
    (``GroupAlignment``). It is finite over the whole range: 0 when the
    neighbors are perfectly aligned, -1.41 when their headings cancel out.
    """
    return -np.sqrt(2.0 * (1.0 - np.minimum(np.asarray(alignment, float), 1.0)))


def standardized_alignment(alignment):
    """``AlignmentZ``: :func:`alignment_predictor` standardized over the table."""
    v = alignment_predictor(alignment)
    return (v - v.mean()) / v.std(ddof=1)


def load_model_table():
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
def frame_grid(df, value_cols, tracks, n_frames):
    """Stack per-frame values into ``(n_tracks, n_frames, ...)`` with NaN gaps."""
    out = np.full((len(tracks), n_frames, len(value_cols)), np.nan)
    for t, track in enumerate(tracks):
        g = df[df["track_number"] == track]
        g = g[(g["frame"] >= 0) & (g["frame"] < n_frames)]
        out[t, g["frame"].to_numpy(int)] = g[value_cols].to_numpy(float)
    return out


def window_sums(cum, f0, f1):
    """Sums over inclusive frame windows ``[f0, f1]`` from a cumulative array.

    ``cum`` has a leading zero along the frame axis (axis 1), so the sum over
    frames ``f0..f1`` is ``cum[:, f1 + 1] - cum[:, f0]``.
    """
    return cum[:, f1 + 1] - cum[:, f0]


def cumulative_sum(a):
    """Cumulative sum along axis 1 with a leading zero (NaN counts as 0)."""
    a = np.nan_to_num(a, nan=0.0)
    pad = np.zeros((a.shape[0], 1) + a.shape[2:])
    return np.concatenate([pad, np.cumsum(a, axis=1)], axis=1)


#: Distances below this (metres) are clipped before taking logs in
#: :func:`neighbor_features` (a few frames have coincident positions).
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
    return geometric_speed(displacements, seconds, shift)


#: The group predictors of a step that depend on the choice of neighbors.
NEIGHBOR_FEATURES = ("GroupHeading", "GroupAlignment", "GroupDistance", "NeighborSpeed")


def neighbor_features(tracks, positions, steps, *, bearings=None, k=None):
    """The neighbor measures of every step (:func:`unwrap.neighbors.neighbor_measures`)
    under the step table's names, with the study's distance limit
    (:data:`DISTANCE_CLIP_M`) and displacement shift
    (:data:`NEIGHBOR_DISPLACEMENT_SHIFT_M`). ``positions`` is
    ``(n_tracks, n_frames, 2)`` as in :func:`build_step_table_from_arrays`.

    ``k=None`` uses every group mate. With ``bearings``, a neighbor needs a
    body orientation in the step's window; without them, a tracked position
    is enough and there are no direction columns. ``NAvailable`` counts the
    zebras that the neighbors were chosen from."""
    index = {t: i for i, t in enumerate(tracks)}
    table = neighbor_measures(
        positions, [index[t] for t in steps["Track"].astype(str)],
        steps["FrameStart"], steps["FrameEnd"], directions=bearings, k=k, frame_rate=FPS,
        min_distance=DISTANCE_CLIP_M, speed_offset=NEIGHBOR_DISPLACEMENT_SHIFT_M)
    return table.set_index(steps.index).rename(columns={
        "direction": "GroupHeading", "alignment": "GroupAlignment", "distance": "GroupDistance",
        "speed": "NeighborSpeed", "available": "NAvailable"})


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

    Each animal's path is rediscretized into steps of ``step_length`` and every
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
    cum_c = cumulative_sum(np.where(valid_b, np.cos(bearings), 0.0))
    cum_s = cumulative_sum(np.where(valid_b, np.sin(bearings), 0.0))
    cum_n = cumulative_sum(valid_b.astype(float))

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
            x, y, step_length, tolerance, return_index=True)
        if xr.size < 2:
            continue
        frames = ok[idx]
        f0, f1 = frames[:-1], frames[1:]
        dx, dy = np.diff(xr), np.diff(yr)
        others = np.array([j for j in range(n_tracks) if j != t])

        # Per-neighbor mean orientation over each step window.
        c = window_sums(cum_c[others], f0, f1)
        s = window_sums(cum_s[others], f0, f1)
        n = window_sums(cum_n[others], f0, f1)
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
    df["AlignmentZ"] = standardized_alignment(df["GroupAlignment"])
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
    :func:`unwrap.datasets.load_zebra_group_escape_raw` sets ``pre_scare``
    from the same file.
    """
    from unwrap.datasets import _resolve_dir
    path = _resolve_dir("zebra_group_escape", data_root) / "scare_frames.csv"
    df = pd.read_csv(path, encoding="utf-8-sig")
    return {str(o): int(f) for o, f in zip(df["observation"], df["scare_frame"])}


def grevys_individuals(observation, data_root=None):
    """Grevy's zebra (``gz``) track names of ``observation`` from ``spp_ids.csv``."""
    from unwrap.datasets import _resolve_dir
    sp = pd.read_csv(_resolve_dir("zebra_group_escape", data_root) / "spp_ids.csv",
                     encoding="utf-8-sig")
    sel = sp[(sp["observation"] == observation) & (sp["species"] == "gz")]
    return sorted(sel["track"].astype(str), key=lambda s: int(s.rsplit("-", 1)[1]))


def flight_arrays(obs, data_root=None, *, frame_max=None, smooth_frames=SMOOTH_FRAMES):
    """One flight as arrays over its frames: the Grevy's track names, their
    smoothed positions ``(n_tracks, n_frames, 2)`` (m), body bearings
    (radians), the pieces between tracking glitches (``segments``) and
    whether the frame is after the approach. ``frame_max`` caps the frames of
    observation088 (default :data:`FRAME_MAX`)."""
    tracks = grevys_individuals(obs, data_root)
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
    positions = frame_grid(pos, ["kp0_x", "kp0_y"], tracks, n_frames)
    segments = np.nan_to_num(frame_grid(pos, ["segment"], tracks, n_frames)[..., 0],
                             nan=-1).astype(int)
    raw = load_zebra_group_escape_raw(data_root, sort=False, tracks=tracks)
    # The bearings come from the same keypoints: mask the glitch frames.
    bad = pd.MultiIndex.from_frame(glitches[["track_number", "frame"]])
    raw = raw[~pd.MultiIndex.from_arrays(
        [raw["track_number"].astype(str), raw["frame"]]).isin(bad)]
    raw = raw.assign(b=np.deg2rad(raw["compass_bearing"].to_numpy(float)))
    bearings = frame_grid(raw, ["b"], tracks, n_frames)[..., 0]
    approach = np.arange(n_frames) >= load_scare_frames(data_root)[obs]
    return tracks, positions, bearings, segments, approach


def build_step_table(step_length=STEP_LENGTH_M, *,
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
    ``neighbor_features``); ``neighbor_k=None`` or ``"all"`` uses every
    tracked group mate, as :func:`build_step_table_from_arrays` does. The
    steps are the same either way.
    """
    neighbor_k = NEIGHBOR_K if neighbor_k == "default" else neighbor_k
    if neighbor_k == "all":
        neighbor_k = None
    if isinstance(observations, str):
        observations = (observations,)
    parts = []
    for obs in observations:
        tracks, positions, bearings, segments, approach = flight_arrays(
            obs, data_root, frame_max=frame_max, smooth_frames=smooth_frames)
        part = build_step_table_from_arrays(
            tracks, positions, bearings, approach,
            step_length=step_length, tolerance=tolerance, observation=obs,
            segments=segments)
        part = part[part["NNeighbors"] >= min_neighbors]
        if neighbor_k is None:
            measures = neighbor_features(tracks, positions, part)
            part = part.assign(**measures[["GroupDistance", "NeighborSpeed"]])
        else:
            measures = neighbor_features(tracks, positions, part, bearings=bearings,
                                         k=int(neighbor_k))
            part = part.assign(**measures[list(NEIGHBOR_FEATURES)])
            part["RelHeading"] = wrap_pi(part["Heading"] - part["GroupHeading"])
        parts.append(part)
    df = pd.concat(parts, ignore_index=True)
    df["Observation"] = pd.Categorical(df["Observation"], categories=list(observations))
    # Alignment enters the concentration model as the angular spread of the
    # neighbors' headings (alignment_predictor), centered and scaled.
    df["AlignmentZ"] = standardized_alignment(df["GroupAlignment"])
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
    # (neighbor_features), on the scale of the focal speed: NeighborSpeedZ
    # standardizes its log, the mean of log((d + shift) / dt).
    log_nspeed = np.log(df["NeighborSpeed"])
    df["NeighborSpeedZ"] = (log_nspeed - log_nspeed.mean()) / log_nspeed.std()
    return df.reset_index(drop=True)


def with_previous_heading(df):
    """The steps of ``df`` (:func:`build_step_table`) that directly follow another step of the
    same zebra, with the heading of that step (``PreviousHeading``) and its angle to the
    neighbor direction (``OwnRel``). The predictors are standardized again over these steps.
    """
    before = df.set_index(["Track", "Step"])[["Heading", "FrameEnd"]].reindex(
        list(zip(df["Track"], df["Step"] - 1)))
    found = before["FrameEnd"].to_numpy(float) == df["FrameStart"].to_numpy(float)
    out = df[found].reset_index(drop=True)
    out["PreviousHeading"] = before["Heading"].to_numpy(float)[found]
    out["OwnRel"] = wrap_pi(out["PreviousHeading"] - out["GroupHeading"])
    out["AlignmentZ"] = standardized_alignment(out["GroupAlignment"])
    for raw, z in (("Speed", "SpeedZ"), ("GroupDistance", "DistanceZ"), ("NeighborSpeed", "NeighborSpeedZ")):
        v = np.log(out[raw])
        out[z] = (v - v.mean()) / v.std()
    sq = out["SpeedZ"] ** 2
    out["SpeedSq"] = (sq - sq.mean()) / sq.std()
    return out


def centered_steps(positions, segments, *, sample_s=1.0, step_length=STEP_LENGTH_M,
                   max_step_s=60.0):
    """Spatial steps centred on regular times, for the time series.

    For each animal (row of ``positions``, (T, F, 2) on the frame grid) and
    each frame ``c`` on a ``sample_s`` grid, a frame window ``c - h .. c + h``
    is widened one frame on each side at a time until the straight-line
    distance between its two ends reaches ``step_length`` (the 5 m of the
    step table). There is no step at ``c`` when the window would leave the
    animal's tracking piece (``segments``, the :func:`mask_glitches` pieces on
    the frame grid; -1 untracked) or grow longer than ``max_step_s`` before
    reaching the step length: the animal is standing.

    Returns a table with ``Track`` (row index), ``FrameCentre``,
    ``FrameStart``, ``FrameEnd``, ``StepSeconds`` and ``Heading`` (the
    direction of the window's displacement, radians clockwise from north as
    in the step table).
    """
    n_tracks, n_frames = positions.shape[:2]
    every = max(int(round(sample_s * FPS)), 1)
    h_max = int(np.ceil(max_step_s * FPS / 2))
    rows = []
    for k in range(n_tracks):
        seg = segments[k]
        c = np.arange(0, n_frames, every)
        c = c[(seg[c] >= 0) & np.all(np.isfinite(positions[k, c]), axis=1)]
        found = np.zeros(c.size, int)
        alive = np.ones(c.size, bool)
        for h in range(1, h_max + 1):
            if not alive.any():
                break
            a, b = c - h, c + h
            inside = (a >= 0) & (b < n_frames)
            ok = alive & inside
            ok[ok] &= (seg[a[ok]] == seg[c[ok]]) & (seg[b[ok]] == seg[c[ok]])
            alive &= ok
            d = np.full(c.size, np.nan)
            d[alive] = np.hypot(*(positions[k, b[alive]] - positions[k, a[alive]]).T)
            hit = alive & (d >= step_length)
            found[hit] = h
            alive &= ~hit
        sel = found > 0
        if not sel.any():
            continue
        c, h = c[sel], found[sel]
        disp = positions[k, c + h] - positions[k, c - h]
        rows.append(pd.DataFrame({
            "Track": k, "FrameCentre": c, "FrameStart": c - h, "FrameEnd": c + h,
            "StepSeconds": 2 * h / FPS,
            "Heading": np.arctan2(disp[:, 0], disp[:, 1])}))
    cols = ["Track", "FrameCentre", "FrameStart", "FrameEnd", "StepSeconds", "Heading"]
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=cols)


def flight_time_series(observation=OBSERVATION, *, bin_s=5.0, sample_s=1.0,
                       data_root=None, follow_window_s=30.0, follow_min_steps=5,
                       neighbor_k=NEIGHBOR_K, max_step_s=None):
    """Speed, neighbor distance, neighbor alignment and heading alignment
    over time for one flight, measured as the models measure a step.

    Every ``sample_s`` seconds each tracked Grevy's zebra gets a 5 m step
    centred on that moment (:func:`centered_steps`; none while it stands, or
    across a tracking gap). Each step is measured with the step table's
    code, on the same masked and smoothed tracks: speed is the step length
    over its duration (as in :func:`build_step_table`), and the
    neighbor direction, alignment, distance and speed come from the step's
    ``neighbor_k`` nearest neighbors, ranked by mean log distance over the
    step's frames (:func:`neighbor_features`, which also computes the
    step table's predictors). The relative heading is the step's direction minus
    its neighbor direction. ``max_step_s`` (default: the longest step of
    the 5 m step table, at least 60 s) caps a step's duration.

    Speed, distance and alignment are averaged per zebra in ``bin_s``
    second bins on the model's scale and converted back to real units: the
    mean of log speed and of log distance, exponentiated (geometric means,
    m/s and m), and the plain mean of the alignment (0 to 1). The pooled line is the median of the zebras. Heading alignment is
    the mean cosine of the relative heading over a centred
    ``follow_window_s`` window, per zebra and pooled over zebras (NaN with
    fewer than ``follow_min_steps`` steps): 1 when steps follow the
    neighbor direction, 0 when unrelated to it, negative when they point
    away. Time is in seconds from the flight's approach frame
    (``scare_frames.csv``), so negative times are before the approach.

    Returns ``(speeds, group)``: a long table (``time_s``, ``Track``,
    ``speed``, m/s, ``distance``, m, ``alignment``, ``following``) and a
    per-bin table (``time_s``, ``alignment``, ``following``, ``n_tracked``).
    """
    scare = load_scare_frames(data_root)[observation]
    tracks, positions, bearings, segments, _ = flight_arrays(observation, data_root)
    if max_step_s is None:
        table = build_step_table(data_root=data_root, neighbor_k=neighbor_k)
        max_step_s = max(float(table["StepSeconds"].max()), 60.0)
    steps = centered_steps(positions, segments, sample_s=sample_s, max_step_s=max_step_s)
    steps["Track"] = np.asarray(tracks, dtype=object)[steps["Track"].to_numpy(int)]
    measures = neighbor_features(tracks, positions, steps, bearings=bearings, k=neighbor_k)
    steps = steps.join(measures[list(NEIGHBOR_FEATURES)])
    steps["Speed"] = STEP_LENGTH_M / np.maximum(steps["StepSeconds"].to_numpy(float),
                                                1.0 / FPS)
    steps["Following"] = np.cos(wrap_pi(steps["Heading"] - steps["GroupHeading"]))
    steps["time_s"] = (steps["FrameCentre"] - scare) / FPS
    steps["bin"] = np.floor(steps["time_s"] / bin_s).astype(int)
    half = max(int(round(follow_window_s / bin_s / 2)), 0)
    roll = dict(window=2 * half + 1, center=True, min_periods=1)
    all_bins = np.arange(steps["bin"].min(), steps["bin"].max() + 1)

    def rolling_cos(sub):
        g = sub.groupby("bin")["Following"]
        sc = g.sum().reindex(all_bins, fill_value=0).rolling(**roll).sum()
        n = g.size().reindex(all_bins, fill_value=0).rolling(**roll).sum()
        with np.errstate(invalid="ignore", divide="ignore"):
            return pd.Series(np.where(n >= follow_min_steps, sc / n, np.nan), index=all_bins)

    # Bins average on the model's scale and are converted back to real units:
    # log speed and log distance (so a bin's value is a geometric mean), and
    # the alignment itself.
    steps["LogSpeed"] = np.log(steps["Speed"])
    steps["LogDistance"] = np.log(steps["GroupDistance"])
    rows = []
    for track, sub in steps.groupby("Track", sort=False):
        b = sub.groupby("bin")
        out = pd.DataFrame({"speed": np.exp(b["LogSpeed"].mean()),
                            "distance": np.exp(b["LogDistance"].mean()),
                            "alignment": b["GroupAlignment"].mean()})
        # Every bin of the flight, so that lines break where the zebra stands.
        out = out.reindex(all_bins)
        out["following"] = rolling_cos(sub).to_numpy()
        out["time_s"] = (out.index.to_numpy() + 0.5) * bin_s
        out["Track"] = track
        rows.append(out.reset_index(drop=True))
    speeds = pd.concat(rows, ignore_index=True)
    group = pd.DataFrame({"bin": all_bins})
    group["time_s"] = (all_bins + 0.5) * bin_s
    group["alignment"] = (speeds.groupby("time_s")["alignment"].median()
                          .reindex(group["time_s"]).to_numpy())
    group["following"] = rolling_cos(steps).to_numpy()
    group["n_tracked"] = (steps.groupby("bin")["Track"].nunique()
                          .reindex(all_bins, fill_value=0).to_numpy())
    speeds = speeds[["time_s", "Track", "speed", "distance", "alignment", "following"]]
    return speeds, group[["time_s", "alignment", "following", "n_tracked"]]


# ----------------------------------------------------------------------
# Maps of the steps
# ----------------------------------------------------------------------
#: The zebra drawn in the period colors on the map of each flight: in flight 088, that of
#: the paper figure, and in the others, the zebra with the most steps in the
#: period in which it has fewer.
FOCAL_INDIVIDUALS = {
    "observation066": "observation066-3",
    "observation074": "observation074-7",
    "observation083": "observation083-8",
    "observation088": "observation088-5",
}
#: The flight with an aerial image in unwrap-data, and its map window (UTM 37N, m).
MAP_OBSERVATION = "observation088"
MAP_XLIM = (267525.0, 267680.0)
MAP_YLIM = (37300.0, 37770.0)


def map_window(steps, observation, margin=12.0):
    """Limits ``(xlim, ylim)`` (m) of the map of one flight: the published window
    for the flight with an aerial image, else ``margin`` m around its ``steps``."""
    if observation == MAP_OBSERVATION:
        return MAP_XLIM, MAP_YLIM
    return tuple((steps[c].min() - margin, steps[c].max() + margin) for c in ("X", "Y"))


def load_map_image(max_side_px=2600):
    """The aerial image of flight 088 and its ``(left, right, bottom, top)``
    in UTM 37N meters."""
    from unwrap.datasets import load_zebra_group_escape_mosaic

    return load_zebra_group_escape_mosaic(xlim=MAP_XLIM, ylim=MAP_YLIM,
                                          max_side_px=max_side_px)
