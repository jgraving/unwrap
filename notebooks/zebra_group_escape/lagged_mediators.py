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

A window name with ``"_h"`` appended (``"5s_h"``) also takes the neighbor
direction from the lag window, so the outcome is the step's heading
relative to where the neighbors faced before the step.

Neighbors are the 3 nearest over the lag window (:func:`knn_sweep.knn_features`).
A step is dropped when its lag window starts before the recording, leaves
the focal zebra's tracking piece, crosses the approach onset, or has fewer
than :data:`data.MIN_NEIGHBORS` neighbors with a body orientation.

Stages::

    python notebooks/zebra_group_escape/lagged_mediators.py tables --out DIR
    python notebooks/zebra_group_escape/lagged_mediators.py fit --out DIR --window 5s [--only NAME ...]
    python notebooks/zebra_group_escape/lagged_mediators.py loio --out DIR --window 5s [--only NAME ...]
    python notebooks/zebra_group_escape/lagged_mediators.py combine --out DIR --window 5s
    python notebooks/zebra_group_escape/lagged_mediators.py decompose --out DIR --window 5s

``fit`` refits the five models of :data:`models.MODELS` on the lagged
table with the study's priors, sampler settings and seed; ``loio`` is the
study's leave-one-zebra-out comparison (:func:`posthoc.loio_comparison`,
:func:`posthoc.loio_steps`), also split by flight; ``decompose`` runs the
study's :func:`posthoc.approach_decomposition` on the lagged full model.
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

from zebra_group_escape import data, models
from zebra_group_escape.knn_sweep import FEATURES, _flight_arrays, knn_features

#: Lag windows: seconds before the step, or "prev" for the previous step.
WINDOWS = {"2s": 2.0, "5s": 5.0, "10s": 10.0, "prev": None}
#: The same windows with the neighbor direction also taken from the lag
#: window (:func:`lagged_table`).
WINDOW_NAMES = (*WINDOWS, *(w + "_h" for w in WINDOWS))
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
    and the study table (same rows) for comparison.

    A window name ending in ``"_h"`` (``"5s_h"``) also takes the neighbor
    direction (``GroupHeading``, and so ``RelHeading``) from the lag window,
    so that the outcome is the step's heading relative to where the
    neighbors faced before it and every predictor precedes the step."""
    base, lag_heading = window.removesuffix("_h"), window.endswith("_h")
    window = base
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
              & np.isfinite(f["Speed"]) & np.isfinite(f["GroupHeading"])]
        part = steps.loc[f.index].copy()
        for c in RAW:
            part[c] = f[c]
        if lag_heading:
            part["GroupHeading"] = f["GroupHeading"]
            part["RelHeading"] = data.wrap_pi(part["Heading"] - part["GroupHeading"])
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
                     "group_heading_mean_cos_with_current": float(np.mean(np.cos(
                         df["GroupHeading"].to_numpy() - same["GroupHeading"].to_numpy()))),
                     "lag_seconds_median": float(np.median((df["LagEnd"] - df["LagStart"]) / data.FPS))}
        print(w, json.dumps(report[w], indent=2))
    (out / "tables.json").write_text(json.dumps(report, indent=2))


SEED = 42
FULL = "+ neighbor alignment"


def load_table(out, window):
    df = pd.read_parquet(Path(out) / f"table_{window}.parquet")
    df["Observation"] = pd.Categorical(df["Observation"].astype(str),
                                       categories=list(data.OBSERVATIONS))
    df["Condition"] = pd.Categorical(df["Condition"].astype(str),
                                     categories=["pre-approach", "post-approach"], ordered=True)
    return df


def _code(name):
    return models.CACHE_CODES[name]


def fit_models(out, window, names=None, sampler="numpyro", chain_method="vectorized"):
    """Fit the models on the lagged table; save ``fit_<window>_<code>.nc`` and gates."""
    import time
    from zebra_group_escape import posthoc

    out = Path(out)
    df = load_table(out, window)
    for name in names or list(models.MODELS):
        model = models.build_model(name, df)
        kw = dict(random_seed=SEED, progressbar=False, **models.MODEL_SAMPLING)
        if sampler == "numpyro":
            kw.update(inference_method="numpyro", nuts={"chain_method": chain_method})
        t0 = time.time()
        idata = model.fit(**kw)
        gate = posthoc.fit_gate(idata)
        gate.update(model=name, window=window, seconds=round(time.time() - t0, 1),
                    sampler=sampler, n_obs=int(len(df)), seed=SEED, **models.MODEL_SAMPLING)
        idata.to_netcdf(out / f"fit_{window}_{_code(name)}.nc")
        (out / f"gate_{window}_{_code(name)}.json").write_text(json.dumps(gate, indent=2))
        print(json.dumps(gate, indent=2))


def _load_fit(out, window, name):
    import xarray
    obj = xarray.open_datatree(Path(out) / f"fit_{window}_{_code(name)}.nc")
    try:
        return obj.load()
    finally:
        obj.close()


def loio(out, window, names=None, backend=None):
    """Leave-one-zebra-out ELPD of the lagged fits ``names`` (default all five).

    Each model's per-zebra ELPD and Pareto k do not depend on the other
    models, so fits on different machines can be scored where they were
    fitted: this writes ``loio_elpd_i_<window>_<code>.csv`` and
    ``loio_pareto_k_<window>_<code>.csv`` per model, and :func:`combine`
    turns the five into the comparison."""
    from zebra_group_escape import posthoc

    out = Path(out)
    df = load_table(out, window)
    for name in names or list(models.MODELS):
        model = models.build_model(name, df)
        model.build()
        table = posthoc.loio_comparison({name: (model, _load_fit(out, window, name))},
                                        df, backend=backend)
        for key in ("elpd_i", "pareto_k"):
            s = table.attrs[key][name].rename(name)
            s.to_csv(out / f"loio_{key}_{window}_{_code(name)}.csv", index_label="Track")
        e = table.attrs["elpd_i"][name]
        k = table.attrs["pareto_k"][name]
        print(f"{name}: ELPD {e.sum():.1f}, zebras with Pareto k > 0.7: {list(k.index[k > 0.7])}")
    if all((out / f"loio_elpd_i_{window}_{_code(n)}.csv").exists() for n in models.MODELS):
        combine(out, window)


def combine(out, window):
    """The ladder of paired LOIO gains from the five per-model CSVs, overall and by flight."""
    from zebra_group_escape import posthoc

    out = Path(out)
    df = load_table(out, window)
    read = lambda key, n: pd.read_csv(out / f"loio_{key}_{window}_{_code(n)}.csv",
                                      index_col="Track", dtype={"Track": str})[n]
    E = pd.DataFrame({n: read("elpd_i", n) for n in models.MODELS})
    K = pd.DataFrame({n: read("pareto_k", n) for n in models.MODELS})
    table = pd.DataFrame(index=list(models.MODELS))
    table.attrs["elpd_i"] = {n: E[n] for n in E}
    steps = posthoc.loio_steps(table)
    flight = df.groupby("Track", observed=True)["Observation"].first().astype(str)
    flight.index = flight.index.astype(str)
    names = list(models.MODELS)
    by_flight = []
    for small, large in zip(names, names[1:]):
        d = E[large] - E[small]
        for f, g in d.groupby(flight.reindex(d.index)):
            by_flight.append({"step": f"{small} -> {large}", "flight": f,
                              "delta_elpd": float(g.sum()),
                              "se": float(np.sqrt(len(g)) * g.std(ddof=1)),
                              "zebras_better": int((g > 0).sum()), "zebras": len(g)})
    steps.to_csv(out / f"loio_steps_{window}.csv", index=False)
    pd.DataFrame(by_flight).to_csv(out / f"loio_steps_by_flight_{window}.csv", index=False)
    print(E.sum().to_string())
    print(steps.to_string())
    print(pd.DataFrame(by_flight).to_string())
    print("zebras with Pareto k > 0.7:", {m: list(K.index[K[m] > 0.7]) for m in K})


def decompose(out, window, backend=None):
    """The study's approach decomposition on the lagged full model."""
    from zebra_group_escape import posthoc

    out = Path(out)
    df = load_table(out, window)
    res = posthoc.approach_decomposition(_load_fit(out, window, FULL), df, backend=backend)
    res["contrib"].to_csv(out / f"decomposition_{window}.csv", index=False)
    (out / f"decomposition_{window}_R.json").write_text(json.dumps(res["R"], indent=2))
    print(res["contrib"].to_string())
    print(json.dumps(res["R"], indent=2))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="stage", required=True)
    t = sub.add_parser("tables")
    t.add_argument("--out", required=True)
    t.add_argument("--windows", nargs="*", default=list(WINDOWS), choices=WINDOW_NAMES)
    t.add_argument("--data-root", default=None)
    for stage in ("fit", "loio", "combine", "decompose"):
        q = sub.add_parser(stage)
        q.add_argument("--out", required=True)
        q.add_argument("--window", default="5s", choices=WINDOW_NAMES)
        if stage in ("fit", "loio"):
            q.add_argument("--only", nargs="*", default=None)
        if stage == "fit":
            q.add_argument("--sampler", default="numpyro")
    args = p.parse_args(argv)
    if args.stage == "tables":
        build_tables(args.out, tuple(args.windows), args.data_root)
    elif args.stage == "fit":
        fit_models(args.out, args.window, args.only, args.sampler)
    elif args.stage == "loio":
        loio(args.out, args.window, args.only)
    elif args.stage == "combine":
        combine(args.out, args.window)
    else:
        decompose(args.out, args.window)


if __name__ == "__main__":
    main()
