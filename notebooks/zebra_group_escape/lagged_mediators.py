"""Experiment: mediators measured before the step whose heading they predict.

In the study's step table (:func:`data.build_zebra_step_table`) the four
mediators of the approach effect, the focal zebra's speed, the neighbors'
speed, the neighbor distance and the neighbor alignment, are measured over
the same frames as the step's heading. This script measures them over a
window that ends when the step starts, so that they precede the outcome.
The outcome is unchanged: the step's heading relative to the neighbor
direction (``GroupHeading``) over the step's own frames.

Lag windows (:data:`WINDOWS`):

* ``"2s"``, ``"5s"``, ``"10s"``: a fixed window of that many seconds ending
  at the step's first frame. The focal speed is the zebra's net displacement
  over the window plus :data:`data.NEIGHBOR_DISPLACEMENT_SHIFT_M`, over the
  window (:func:`data.shifted_geometric_speed`, the neighbor-speed rule),
  so a standing zebra counts as slow.
* ``"prev"``: the zebra's previous 5 m step (same track, the step that ends
  at this step's first frame). Every mediator is measured exactly as in the
  study table, one step earlier; the focal speed is 5 m over that step's
  duration.

Neighbors are the 3 nearest over the lag window (:func:`knn_sweep.knn_features`).
A step is dropped when its lag window starts before the recording, leaves
the focal zebra's tracking piece, crosses the approach onset, or has fewer
than :data:`data.MIN_NEIGHBORS` neighbors with a body orientation.

Stages::

    python notebooks/zebra_group_escape/lagged_mediators.py tables --out DIR
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd

from zebra_group_escape import data
from zebra_group_escape.knn_sweep import FEATURES, _flight_arrays, knn_features

#: Lag windows: seconds before the step, or "prev" for the previous step.
WINDOWS = {"2s": 2.0, "5s": 5.0, "10s": 10.0, "prev": None}
K = 3
#: Mediator columns replaced by their lagged values (raw scale).
RAW = ("Speed", "NeighborSpeed", "GroupDistance", "GroupAlignment")


def standardize(df):
    """The derived predictor columns of :func:`data.build_zebra_step_table`,
    recomputed from the raw mediator columns of ``df``."""
    df = df.copy()
    a = np.clip(df["GroupAlignment"].to_numpy(float), *data.ALIGN_CLIP)
    df["LogGroupKappa"] = np.log(data.vonmises_kappa_from_R(a))
    for raw, z in (("LogGroupKappa", "AlignmentZ"), ("Speed", "SpeedZ"),
                   ("GroupDistance", "DistanceZ"), ("NeighborSpeed", "NeighborSpeedZ")):
        v = df[raw].to_numpy(float)
        v = v if raw == "LogGroupKappa" else np.log(v)
        df[z] = (v - v.mean()) / v.std(ddof=1)
    sq = df["SpeedZ"] ** 2
    df["SpeedSq"] = (sq - sq.mean()) / sq.std(ddof=1)
    return df


def lag_windows(steps, segments, approach, tracks, window):
    """Frame windows ``(start, end)`` before each step, and a validity mask."""
    index = {t: i for i, t in enumerate(tracks)}
    t = np.array([index[s] for s in steps["Track"].astype(str)])
    f0 = steps["FrameStart"].to_numpy(int)
    if window == "prev":
        prev = steps.set_index(["Track", "Step"])
        key = list(zip(steps["Track"], steps["Step"] - 1))
        found = prev.reindex(key)
        a = found["FrameStart"].to_numpy(float)
        b = found["FrameEnd"].to_numpy(float)
        ok = np.isfinite(a) & (b == f0)
        a = np.where(ok, a, 0).astype(int)
        return a, f0, ok
    a = f0 - int(round(WINDOWS[window] * data.FPS))
    ok = a >= 0
    a = np.maximum(a, 0)
    seg_a, seg_b = segments[t, a], segments[t, f0]
    ok &= (seg_a == seg_b) & (seg_b >= 0)
    ok &= approach[a] == approach[f0]
    return a, f0, ok


def lagged_table(window, study, data_root=None):
    """The study table with the four mediators measured over ``window``,
    and the study table (same rows) for comparison."""
    parts = []
    for obs in data.OBSERVATIONS:
        tracks, positions, bearings, segments, approach = _flight_arrays(obs, data_root)
        steps = study[study["Observation"].astype(str) == obs]
        a, b, ok = lag_windows(steps, segments, approach, tracks, window)
        lag = steps[["Track"]].assign(FrameStart=a, FrameEnd=b)[ok]
        feats, n_avail = knn_features(tracks, positions, bearings, lag, (K,))
        f = feats[K].join(n_avail)
        index = {t: i for i, t in enumerate(tracks)}
        ti = np.array([index[s] for s in lag["Track"].astype(str)])
        la, lb = lag["FrameStart"].to_numpy(), lag["FrameEnd"].to_numpy()
        if window == "prev":
            f["Speed"] = data.STEP_LENGTH_M / np.maximum((lb - la) / data.FPS, 1.0 / data.FPS)
        else:
            d = np.hypot(*(positions[ti, lb] - positions[ti, la]).T)
            f["Speed"] = [data.shifted_geometric_speed([x], WINDOWS[window]) for x in d]
        f = f[(f["NAvailable"] >= data.MIN_NEIGHBORS) & f[list(RAW)].notna().all(axis=1)
              & np.isfinite(f["Speed"])]
        part = steps.loc[f.index].copy()
        for c in RAW:
            part[c] = f[c]
        part["LagStart"], part["LagEnd"] = lag.loc[f.index, "FrameStart"], lag.loc[f.index, "FrameEnd"]
        parts.append(part)
    df = standardize(pd.concat(parts))
    return df.reset_index(drop=True), study.loc[pd.concat(parts).index]


def build_tables(out, windows=tuple(WINDOWS), data_root=None):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    study = data.build_zebra_step_table(data_root=data_root, neighbor_k=K)
    counts = lambda d: (d.groupby([d["Observation"].astype(str), "Condition"], observed=True)
                        .size().unstack().to_dict(orient="index"))
    report = {"study": {"n_steps": int(len(study)), "by_flight": counts(study)}}
    for w in windows:
        df, same = lagged_table(w, study, data_root)
        df.to_parquet(out / f"table_{w}.parquet")
        corr = {c: float(np.corrcoef(np.log(df[c]) if c != "GroupAlignment" else df[c],
                                     np.log(same[c].to_numpy()) if c != "GroupAlignment"
                                     else same[c].to_numpy())[0, 1]) for c in RAW}
        report[w] = {"n_steps": int(len(df)),
                     "share_kept": float(len(df) / len(study)),
                     "by_flight": counts(df),
                     "corr_with_current": corr,
                     "lag_seconds_median": float(np.median((df["LagEnd"] - df["LagStart"]) / data.FPS))}
        print(w, json.dumps(report[w], indent=2))
    (out / "tables.json").write_text(json.dumps(report, indent=2))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="stage", required=True)
    t = sub.add_parser("tables")
    t.add_argument("--out", required=True)
    t.add_argument("--windows", nargs="*", default=list(WINDOWS))
    t.add_argument("--data-root", default=None)
    args = p.parse_args(argv)
    if args.stage == "tables":
        build_tables(args.out, tuple(args.windows), args.data_root)


if __name__ == "__main__":
    main()
