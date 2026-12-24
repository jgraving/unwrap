"""The group predictors of a step from its nearest neighbors.

The study takes the group heading, the group alignment, the neighbor distance
and the neighbors' speed of every step from the :data:`data.NEIGHBOR_K` nearest
neighbors (:func:`knn_features`). ``checks/neighbors.py`` compares numbers of
neighbors.

Neighbors of a step are the other Grevy's zebras with a body orientation in
the step's window (the ones counted in ``NNeighbors``) and at least one frame
where both animals are tracked. They are ranked by their mean log distance
to the focal animal over the step's frames, and the ``k`` nearest are kept.
A step with fewer than ``k`` such neighbors uses all of them.

Over the chosen neighbors:

* ``GroupHeading`` / ``GroupAlignment``: circular mean and resultant length
  of each neighbor's mean orientation over the window (as in
  :func:`data.build_step_table_from_arrays`);
* ``GroupDistance``: per frame the mean log distance to the chosen neighbors
  tracked in that frame, averaged over frames and exponentiated (as in
  :func:`data.step_group_distance`);
* ``NeighborSpeed``: shifted geometric mean of the chosen neighbors' net
  displacement over the step's duration, of those tracked at both ends
  (:func:`data.shifted_geometric_speed`, as in :func:`data.step_neighbor_speed`).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from zebra_group_escape import data

FEATURES = ("GroupHeading", "GroupAlignment", "GroupDistance", "NeighborSpeed")


def flight_arrays(obs, data_root=None):
    """The positions, bearings, segments and approach of one flight, built
    exactly as :func:`data.build_zebra_step_table` builds them."""
    from unwrap.datasets import (load_zebra_group_escape_postures,
                                 load_zebra_group_escape_raw)
    scare = data.load_scare_frames(data_root)
    tracks = data.grevys_tracks(obs, data_root)
    idx = [int(t.rsplit("-", 1)[1]) for t in tracks]
    pos = load_zebra_group_escape_postures(data_root, observation=obs, tracks=idx)
    pos = pos[["frame", "track_number", "kp0_x", "kp0_y"]]
    pos = pos[np.isfinite(pos["kp0_x"]) & np.isfinite(pos["kp0_y"])]
    last = int(pos["frame"].max())
    if obs == data.OBSERVATION:
        last = min(last, int(data.FRAME_MAX))
    pos, glitches = data.mask_glitches(pos[pos["frame"] <= last])
    pos = data.smooth_positions(pos, data.SMOOTH_FRAMES)
    n_frames = last + 1
    positions = data.frame_grid(pos, ["kp0_x", "kp0_y"], tracks, n_frames)
    segments = np.nan_to_num(data.frame_grid(pos, ["segment"], tracks, n_frames)[..., 0],
                             nan=-1).astype(int)
    raw = load_zebra_group_escape_raw(data_root, sort=False, tracks=tracks)
    bad = pd.MultiIndex.from_frame(glitches[["track_number", "frame"]])
    raw = raw[~pd.MultiIndex.from_arrays(
        [raw["track_number"].astype(str), raw["frame"]]).isin(bad)]
    raw = raw.assign(b=np.deg2rad(raw["compass_bearing"].to_numpy(float)))
    bearings = data.frame_grid(raw, ["b"], tracks, n_frames)[..., 0]
    approach = np.arange(n_frames) >= scare[obs]
    return tracks, positions, bearings, segments, approach


def knn_features(tracks, positions, bearings, steps, ks):
    """The four neighbor predictors of every step from its ``k`` nearest
    neighbors, for each ``k`` in ``ks``. Returns ``{k: DataFrame}`` indexed
    like ``steps``, plus a Series of each step's available neighbors."""
    index = {t: i for i, t in enumerate(tracks)}
    n_tracks = len(tracks)
    valid_b = np.isfinite(bearings)
    cum_c = data.cumulative_sum(np.where(valid_b, np.cos(bearings), 0.0))
    cum_s = data.cumulative_sum(np.where(valid_b, np.sin(bearings), 0.0))
    cum_n = data.cumulative_sum(valid_b.astype(float))
    tr = steps["Track"].astype(str).to_numpy()
    f0 = steps["FrameStart"].to_numpy(int)
    f1 = steps["FrameEnd"].to_numpy(int)
    dt = np.maximum(f1 - f0, 1) / data.FPS
    out = {k: np.full((len(steps), 4), np.nan) for k in ks}
    n_avail = np.zeros(len(steps), int)
    for r in range(len(steps)):
        t = index[tr[r]]
        others = np.array([j for j in range(n_tracks) if j != t])
        a, b = f0[r], f1[r]
        c = cum_c[others, b + 1] - cum_c[others, a]
        s = cum_s[others, b + 1] - cum_s[others, a]
        n = cum_n[others, b + 1] - cum_n[others, a]
        norm = np.hypot(c, s)
        focal = positions[t, a:b + 1]
        d = np.sqrt(((positions[others, a:b + 1] - focal[None]) ** 2).sum(-1))  # (others, frames)
        ok = np.isfinite(d)
        logd = np.where(ok, np.log(np.maximum(d, data.DISTANCE_CLIP_M)), 0.0)
        n_ok = ok.sum(1)
        with np.errstate(invalid="ignore", divide="ignore"):
            mean_logd = logd.sum(1) / n_ok
        pool = np.flatnonzero((n > 0) & (norm > 0) & (n_ok > 0))
        n_avail[r] = pool.size
        if not pool.size:
            continue
        order = pool[np.argsort(mean_logd[pool], kind="stable")]
        ux_all = s / np.where(norm > 0, norm, 1.0)
        uy_all = c / np.where(norm > 0, norm, 1.0)
        disp = np.sqrt(((positions[others, b] - positions[others, a]) ** 2).sum(-1))
        for k in ks:
            sel = order[:k]
            mx, my = ux_all[sel].mean(), uy_all[sel].mean()
            okk = ok[sel]
            good = okk.any(axis=0)
            dist = (float(np.exp((logd[sel][:, good].sum(0) / okk[:, good].sum(0)).mean()))
                    if good.any() else np.nan)
            dd = disp[sel]
            dd = dd[np.isfinite(dd)]
            speed = data.shifted_geometric_speed(dd, dt[r]) if dd.size else np.nan
            out[k][r] = (np.arctan2(mx, my), np.hypot(mx, my), dist, speed)
    frames = {k: pd.DataFrame(v, columns=list(FEATURES), index=steps.index)
              for k, v in out.items()}
    return frames, pd.Series(n_avail, index=steps.index, name="NAvailable")
