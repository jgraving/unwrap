"""Experiment: how many nearest neighbors should the group predictors use?

The final zebra model ("+ neighbor alignment", :data:`models.MODELS`) takes
four predictors from a zebra's group mates over each step's frames: the group
heading (the mean-direction offset), the group alignment, the neighbor
distance and the neighbors' speed. The study now takes them from the 3
nearest neighbors (:data:`data.NEIGHBOR_K`), chosen with this sweep; it was
every other tracked Grevy's zebra of the flight. This script rebuilds those four predictors from
each step's ``k`` nearest neighbors, refits the same model for every ``k``
(same priors, sampler settings and seed) and compares the fits by
leave-one-zebra-out ELPD (:func:`posthoc.loio_comparison`).

Neighbors of a step are the other Grevy's zebras with a body orientation in
the step's window (the ones counted in ``NNeighbors``) and at least one frame
where both animals are tracked. They are ranked by their mean log distance
to the focal animal over the step's frames, and the ``k`` nearest are kept.
A step with fewer than ``k`` such neighbors uses all of them
(``min(available, k)``), so every ``k`` is fitted to the same 5,862 steps as
the paper's model and the ELPDs are directly comparable. With
``k = "all"`` the all-neighbor table (:func:`data.build_zebra_step_table`
with ``neighbor_k="all"``) is used unchanged.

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

The derived columns (``LogGroupKappa``, ``AlignmentZ``, ``DistanceZ``,
``NeighborSpeedZ``, and the unchanged speed terms) are standardized exactly
as in :func:`data.build_zebra_step_table`.

Stages::

    python notebooks/zebra_group_escape/knn_sweep.py tables --out DIR
    python notebooks/zebra_group_escape/knn_sweep.py fit --out DIR --k 4 [--sampler numpyro]
    python notebooks/zebra_group_escape/knn_sweep.py loio --out DIR
    python notebooks/zebra_group_escape/knn_sweep.py figure --out DIR
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd

from zebra_group_escape import data, models

#: Neighbor counts tried, plus the paper's "all".
K_GRID = (2, 3, 4, 6, 8, 12)
MODEL = "+ neighbor alignment"
SEED = 42
FEATURES = ("GroupHeading", "GroupAlignment", "GroupDistance", "NeighborSpeed")


# ----------------------------------------------------------------------
# Tables
# ----------------------------------------------------------------------
def _flight_arrays(obs, data_root=None):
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
    positions = data._frame_grid(pos, ["kp0_x", "kp0_y"], tracks, n_frames)
    segments = np.nan_to_num(data._frame_grid(pos, ["segment"], tracks, n_frames)[..., 0],
                             nan=-1).astype(int)
    raw = load_zebra_group_escape_raw(data_root, sort=False, tracks=tracks)
    bad = pd.MultiIndex.from_frame(glitches[["track_number", "frame"]])
    raw = raw[~pd.MultiIndex.from_arrays(
        [raw["track_number"].astype(str), raw["frame"]]).isin(bad)]
    raw = raw.assign(b=np.deg2rad(raw["compass_bearing"].to_numpy(float)))
    bearings = data._frame_grid(raw, ["b"], tracks, n_frames)[..., 0]
    approach = np.arange(n_frames) >= scare[obs]
    return tracks, positions, bearings, segments, approach


def knn_features(tracks, positions, bearings, steps, ks):
    """The four neighbor predictors of every step from its ``k`` nearest
    neighbors, for each ``k`` in ``ks``. Returns ``{k: DataFrame}`` indexed
    like ``steps``, plus a Series of each step's available neighbors."""
    index = {t: i for i, t in enumerate(tracks)}
    n_tracks = len(tracks)
    valid_b = np.isfinite(bearings)
    cum_c = data._cumulative(np.where(valid_b, np.cos(bearings), 0.0))
    cum_s = data._cumulative(np.where(valid_b, np.sin(bearings), 0.0))
    cum_n = data._cumulative(valid_b.astype(float))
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


def derive_columns(df, step_length=data.STEP_LENGTH_M):
    """The standardized columns of :func:`data.build_zebra_step_table`,
    recomputed from ``FEATURES`` (and the unchanged speed)."""
    df = df.copy()
    df["RelHeading"] = data.wrap_pi(df["Heading"] - df["GroupHeading"])
    a = np.clip(df["GroupAlignment"].to_numpy(float), *data.ALIGN_CLIP)
    df["LogGroupKappa"] = np.log(data.vonmises_kappa_from_R(a))
    df["AlignmentZ"] = (df["LogGroupKappa"] - df["LogGroupKappa"].mean()) / df["LogGroupKappa"].std()
    df["Speed"] = step_length / np.maximum(df["StepSeconds"].to_numpy(float), 1.0 / data.FPS)
    log_speed = np.log(df["Speed"])
    df["SpeedZ"] = (log_speed - log_speed.mean()) / log_speed.std()
    speed_sq = df["SpeedZ"] ** 2
    df["SpeedSq"] = (speed_sq - speed_sq.mean()) / speed_sq.std()
    log_dist = np.log(df["GroupDistance"])
    df["DistanceZ"] = (log_dist - log_dist.mean()) / log_dist.std()
    log_nspeed = np.log(df["NeighborSpeed"])
    df["NeighborSpeedZ"] = (log_nspeed - log_nspeed.mean()) / log_nspeed.std()
    return df


def build_tables(out, data_root=None, ks=K_GRID):
    """Write ``table_all.parquet`` (the paper's table) and ``table_k<k>.parquet``."""
    from unwrap import fit_cache, pinned
    from zebra_group_escape import fit as zfit

    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    paper = data.build_zebra_step_table(data_root=data_root, neighbor_k="all")
    try:
        pinned.check_table(zfit._pinned_root(), paper, zfit.ZEBRA_STEP_TABLE_SHA256_ALL,
                           rows_hashes=zfit.PIN_ROWS_SHA256, revision=zfit.ROWS_REVISION,
                           download=True, label="paper step table", repo=pinned.FITS_REPO)
    except fit_cache.CacheMismatch as exc:
        raise SystemExit(f"all-neighbor step table differs from the pinned one: {exc}") from None
    print(f"all-neighbor step table: {len(paper)} rows, matches the pinned table")

    pieces = {k: [] for k in ks}
    avail = []
    for obs in data.OBSERVATIONS:
        tracks, positions, bearings, segments, approach = _flight_arrays(obs, data_root)
        steps = paper[paper["Observation"].astype(str) == obs]
        feats, n_avail = knn_features(tracks, positions, bearings, steps, (*ks, 10**6))
        # Self-check: with every neighbor kept, heading and alignment are the
        # paper's wherever the pool is the paper's neighbor set.
        full, same = feats[10**6], n_avail == steps["NNeighbors"]
        dh = np.abs(data.wrap_pi(full["GroupHeading"] - steps["GroupHeading"]))[same]
        da = np.abs(full["GroupAlignment"] - steps["GroupAlignment"])[same]
        print(f"{obs}: {len(steps)} steps, pool = paper neighbors on {int(same.sum())}; "
              f"max |d heading| {dh.max():.2e}, max |d alignment| {da.max():.2e}")
        if dh.max() > 1e-9 or da.max() > 1e-9:
            raise SystemExit(f"{obs}: kNN code does not reproduce the paper's predictors")
        for k in ks:
            pieces[k].append(feats[k])
        avail.append(n_avail)
    n_avail = pd.concat(avail).reindex(paper.index)
    # Self-check: the k = 3 features are the study's own 3-nearest-neighbor
    # predictors (data.build_zebra_step_table's default).
    if 3 in ks:
        study = data.build_zebra_step_table(data_root=data_root, neighbor_k=3)
        k3 = pd.concat(pieces[3]).reindex(paper.index)
        dh = np.abs(data.wrap_pi(k3["GroupHeading"].to_numpy()
                                 - study["GroupHeading"].to_numpy())).max()
        dr = max(float(np.max(np.abs(k3[c].to_numpy() / study[c].to_numpy() - 1)))
                 for c in FEATURES[1:])
        print(f"k = 3 against the study table: max |d heading| {dh:.2e}, "
              f"max relative difference {dr:.2e}")
        if dh > 1e-9 or dr > 1e-9:
            raise SystemExit("kNN code does not reproduce the study's 3-nearest predictors")
    # Every step must have its paper neighbors in the pool.
    if not (n_avail >= data.MIN_NEIGHBORS).all():
        raise SystemExit(f"{int((n_avail < data.MIN_NEIGHBORS).sum())} steps have fewer "
                         f"than {data.MIN_NEIGHBORS} neighbors in the kNN pool")
    report = {"n_steps": int(len(paper)),
              "available_neighbors": {
                  "overall": n_avail.describe().round(2).to_dict(),
                  "by_flight": {o: n_avail[paper["Observation"].astype(str) == o]
                                .describe().round(2).to_dict() for o in data.OBSERVATIONS}},
              "share_of_steps_with_fewer_than_k": {
                  str(k): float((n_avail < k).mean()) for k in ks}}
    paper.assign(NAvailable=n_avail.to_numpy()).to_parquet(out / "table_all.parquet")
    for k in ks:
        f = pd.concat(pieces[k]).reindex(paper.index)
        bad = f.isna().any(axis=1)
        if bad.any():
            raise SystemExit(f"k={k}: {int(bad.sum())} steps with a missing neighbor feature")
        df = paper.drop(columns=list(FEATURES)).join(f)
        df = derive_columns(df)
        df = df.assign(NAvailable=n_avail.to_numpy())
        df.to_parquet(out / f"table_k{k}.parquet")
        report[f"k{k}_corr_with_all"] = {
            col: float(np.corrcoef(df[col], paper[col])[0, 1])
            for col in ("AlignmentZ", "DistanceZ", "NeighborSpeedZ")}
        report[f"k{k}_heading_mean_cos_with_all"] = float(
            np.cos(df["GroupHeading"] - paper["GroupHeading"]).mean())
    (out / "tables.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


def load_table(out, k):
    name = k if isinstance(k, str) and not k.isdigit() else f"k{k}"
    df = pd.read_parquet(Path(out) / f"table_{name}.parquet")
    df["Observation"] = pd.Categorical(df["Observation"].astype(str),
                                       categories=list(data.OBSERVATIONS))
    df["Condition"] = pd.Categorical(df["Condition"].astype(str),
                                     categories=["pre-approach", "post-approach"], ordered=True)
    return df


def build_hybrids(out, k=3):
    """Tables that take the group heading and the concentration predictors
    from different neighbor sets, to split the gain of ``k`` between them:
    ``table_head<k>.parquet`` (heading from the ``k`` nearest, alignment,
    distance and speed from all neighbors) and ``table_conc<k>.parquet``
    (the reverse)."""
    out = Path(out)
    paper, knn = load_table(out, "all"), load_table(out, k)
    conc = ["GroupAlignment", "GroupDistance", "NeighborSpeed"]
    head = paper.copy()
    head["GroupHeading"] = knn["GroupHeading"]
    derive_columns(head).to_parquet(out / f"table_head{k}.parquet")
    c = paper.copy()
    c[conc] = knn[conc]
    derive_columns(c).to_parquet(out / f"table_conc{k}.parquet")
    print(f"wrote table_head{k}.parquet and table_conc{k}.parquet")


def duplicate_check(out, data_root=None, close_m=1.0):
    """Is the nearest neighbor sometimes the focal zebra itself (a duplicate
    or swapped track)? Writes ``duplicates.json``.

    Per flight, for every pair of Grevy's tracks: frames where both are
    tracked, the median distance and the share of those frames closer than
    ``close_m``. Per step: the distance to its nearest neighbor (mean over
    the step's frames) and, over the step's window, the mean resultant
    length of the focal animal's own body orientation minus that
    neighbor's (1 = they turn in lockstep, as a duplicate would).
    """
    out = Path(out)
    paper = load_table(out, "all")
    report = {"close_m": close_m, "pairs": [], "steps": {}}
    nn_dist, nn_lock = [], []
    for obs in data.OBSERVATIONS:
        tracks, positions, bearings, _, _ = _flight_arrays(obs, data_root)
        T = len(tracks)
        for i in range(T):
            for j in range(i + 1, T):
                d = np.hypot(*(positions[i] - positions[j]).T)
                d = d[np.isfinite(d)]
                if d.size < 30:
                    continue
                report["pairs"].append({
                    "observation": obs, "a": tracks[i], "b": tracks[j],
                    "overlap_frames": int(d.size), "median_m": float(np.median(d)),
                    "min_m": float(d.min()), "share_below": float((d < close_m).mean())})
        steps = paper[paper["Observation"].astype(str) == obs]
        index = {t: n for n, t in enumerate(tracks)}
        for _, r in steps.iterrows():
            t, a, b = index[str(r["Track"])], int(r["FrameStart"]), int(r["FrameEnd"])
            others = np.array([j for j in range(T) if j != t])
            dd = np.hypot(*(positions[others, a:b + 1] - positions[t, a:b + 1][None]).transpose(2, 0, 1))
            with np.errstate(invalid="ignore"):
                m = np.nanmean(dd, axis=1)
            if not np.isfinite(m).any():
                nn_dist.append(np.nan); nn_lock.append(np.nan); continue
            j = others[int(np.nanargmin(m))]
            nn_dist.append(float(np.nanmin(m)))
            diff = bearings[t, a:b + 1] - bearings[j, a:b + 1]
            diff = diff[np.isfinite(diff)]
            nn_lock.append(float(np.abs(np.exp(1j * diff).mean())) if diff.size >= 5 else np.nan)
    nn_dist, nn_lock = np.array(nn_dist), np.array(nn_lock)
    pairs = pd.DataFrame(report["pairs"]).sort_values("median_m")
    pairs.to_csv(out / "duplicate_pairs.csv", index=False)
    report["pairs"] = pairs.head(15).to_dict("records")
    report["steps"] = {
        "nearest_m_quantiles": {q: float(np.nanquantile(nn_dist, q))
                                for q in (0.0, 0.01, 0.05, 0.25, 0.5)},
        "share_nearest_below_close_m": float(np.nanmean(nn_dist < close_m)),
        "share_nearest_below_2m": float(np.nanmean(nn_dist < 2.0)),
        "lockstep_R_quantiles": {q: float(np.nanquantile(nn_lock, q))
                                 for q in (0.5, 0.9, 0.99)},
        "share_close_and_lockstep": float(np.nanmean((nn_dist < close_m) & (nn_lock > 0.99))),
    }
    (out / "duplicates.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


# ----------------------------------------------------------------------
# Fits
# ----------------------------------------------------------------------
def fit_one(out, k, sampler="numpyro", chain_method="vectorized"):
    """Fit the final model on the ``k`` table and save ``fit_<k>.nc`` and its gate."""
    from zebra_group_escape import posthoc

    out = Path(out)
    df = load_table(out, k)
    model = models.build_model(MODEL, df)
    kw = dict(random_seed=SEED, progressbar=False, **models.MODEL_SAMPLING)
    if sampler == "numpyro":
        kw.update(nuts_sampler="numpyro",
                  nuts_sampler_kwargs={"chain_method": chain_method})
    t0 = time.time()
    idata = model.fit(**kw)
    secs = time.time() - t0
    gate = posthoc.fit_gate(idata)
    gate.update(k=str(k), seconds=round(secs, 1), sampler=sampler, n_obs=int(len(df)),
                **models.MODEL_SAMPLING, seed=SEED)
    idata.to_netcdf(out / f"fit_{k}.nc")
    (out / f"gate_{k}.json").write_text(json.dumps(gate, indent=2))
    print(json.dumps(gate, indent=2))


def _load_fit(out, k):
    import xarray
    obj = xarray.open_datatree(Path(out) / f"fit_{k}.nc")
    try:
        return obj.load()
    finally:
        obj.close()


# ----------------------------------------------------------------------
# Leave-one-zebra-out comparison
# ----------------------------------------------------------------------
def loio(out, ks=None, backend=None):
    """Leave-one-zebra-out ELPD of every fitted ``k``, and paired differences
    against the paper's "all" fit and against the best ``k``."""
    from zebra_group_escape import posthoc

    out = Path(out)
    ks = ks or [k for k in ["all", *K_GRID, "head3", "conc3"] if (out / f"fit_{k}.nc").exists()]
    elpd_i, rows = {}, []
    for k in ks:
        df = load_table(out, k)
        model = models.build_model(MODEL, df)
        model.build()
        idata = _load_fit(out, k)
        t0 = time.time()
        table = posthoc.loio_comparison({MODEL: (model, idata)}, df, backend=backend)
        e = table.attrs["elpd_i"][MODEL]
        pk = table.attrs["pareto_k"][MODEL]
        elpd_i[str(k)] = e
        rows.append({"k": str(k), "elpd_loio": float(e.sum()),
                     "se": float(np.sqrt(len(e) * e.var(ddof=1))),
                     "n_k_over_0.7": int((pk > 0.7).sum()),
                     "zebras_k_over_0.7": ", ".join(pk.index[pk > 0.7]),
                     "seconds": round(time.time() - t0, 1)})
        print(rows[-1])
    E = pd.DataFrame(elpd_i)
    E.to_csv(out / "loio_elpd_i.csv")
    res = pd.DataFrame(rows)
    best = res.loc[res["elpd_loio"].idxmax(), "k"]
    for ref, label in (("all", "vs_all"), (best, "vs_best")):
        if ref not in E:
            continue
        diff = E.sub(E[ref], axis=0)
        res[f"delta_{label}"] = [float(diff[k].sum()) for k in res["k"]]
        res[f"se_delta_{label}"] = [float(np.sqrt(len(diff) * diff[k].var(ddof=1)))
                                    for k in res["k"]]
        res[f"zebras_better_{label}"] = [int((diff[k] > 0).sum()) for k in res["k"]]
    res.attrs["best"] = best
    res.to_csv(out / "loio_summary.csv", index=False)
    print(res.to_string())


# ----------------------------------------------------------------------
# Figure
# ----------------------------------------------------------------------
def figure(out):
    """ELPD difference from the paper's all-neighbor model against k, and the
    k = 3 heading/concentration split, with SEs of the paired per-zebra
    differences."""
    import matplotlib.pyplot as plt

    out = Path(out)
    res = pd.read_csv(out / "loio_summary.csv", dtype={"k": str}).set_index("k")
    plt.rcParams.update({"font.family": "Arial", "font.size": 8,
                         "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                         "ytick.major.width": 0.6, "xtick.direction": "out",
                         "ytick.direction": "out", "pdf.fonttype": 42})
    blue, grey, dark = "#2f64ad", "#9e9e9e", "#3a3a3a"
    ks = sorted((k for k in res.index if k.isdigit()), key=int)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(5.4, 2.5), sharey=True,
                                 gridspec_kw={"width_ratios": [2.2, 1.2]})
    x = np.array([int(k) for k in ks])
    y, e = res.loc[ks, "delta_vs_all"].to_numpy(), res.loc[ks, "se_delta_vs_all"].to_numpy()
    for a_ in (ax, bx):
        a_.axhline(0, color=grey, lw=0.8, zorder=0)
        for side in ("top", "right"):
            a_.spines[side].set_visible(False)
    ax.plot(x, y, color=blue, lw=0.8)
    ax.errorbar(x, y, yerr=e, fmt="o", color=blue, ms=4, lw=1, capsize=2)
    ax.set_xscale("log", base=2)
    ax.set_xticks(x)
    ax.set_xticklabels(ks)
    ax.minorticks_off()
    ax.set_xlabel("Nearest neighbors used (k)")
    ax.set_ylabel("ELPD difference from all neighbors\n(leave one zebra out)")
    ax.text(x[-1], 25, "all neighbors", ha="right", va="bottom",
            color=grey, fontsize=7)
    hyb = [("3", "both"), ("head3", "heading\nonly"), ("conc3", "κ terms\nonly")]
    hyb = [(k, lab) for k, lab in hyb if k in res.index]
    xs = np.arange(len(hyb))
    for i, (k, lab) in enumerate(hyb):
        bx.errorbar(i, res.loc[k, "delta_vs_all"], yerr=res.loc[k, "se_delta_vs_all"],
                    fmt="o", color=blue if k == "3" else dark, ms=4, lw=1, capsize=2)
    bx.set_xticks(xs)
    bx.set_xticklabels([lab for _, lab in hyb])
    bx.set_xlim(-0.5, len(hyb) - 0.5)
    bx.set_xlabel("From the 3 nearest (k = 3)")
    bx.tick_params(axis="y", left=False)
    bx.spines["left"].set_visible(False)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out / f"zebra_knn_elpd.{ext}", dpi=300)
    print("wrote", out / "zebra_knn_elpd.png")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("stage", choices=("tables", "hybrids", "duplicates", "fit", "loio", "figure"))
    p.add_argument("--out", required=True)
    p.add_argument("--k", default=None, help="neighbor count, or 'all'")
    p.add_argument("--sampler", choices=("numpyro", "pymc"), default="numpyro")
    p.add_argument("--chain-method", default="vectorized")
    p.add_argument("--data-root", default=None)
    p.add_argument("--backend", default=None, help="loo_group_marginal backend")
    a = p.parse_args(argv)
    k = None if a.k is None else (int(a.k) if a.k.isdigit() else a.k)
    if a.stage == "hybrids":
        build_hybrids(a.out)
    elif a.stage == "duplicates":
        duplicate_check(a.out, None if a.data_root is None else Path(a.data_root))
    elif a.stage == "tables":
        build_tables(a.out, None if a.data_root is None else Path(a.data_root))
    elif a.stage == "fit":
        fit_one(a.out, k, a.sampler, a.chain_method)
    elif a.stage == "loio":
        loio(a.out, backend=a.backend)
    else:
        figure(a.out)


if __name__ == "__main__":
    main()
