"""Do the results hold when the predictors are measured before the heading?

Answer: mostly. With speed, distance and alignment measured before the step,
the approach still aligns the zebras with their neighbors, mostly through their
speed, but the effect is smaller (total 0.48 to 0.64, against 0.91 in the study,
which also has the steps dropped here). The earlier measurements predict the
headings much worse than those from the same step (final model: ELPD -780 to
-927, SE 94 to 100). With the neighbors' direction taken from before the step
as well, the total effect is smaller again and the direct effect is negative.

In the study's step table (:func:`data.build_step_table`) the four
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

A window name with ``"_same_step"`` appended (``"5s_same_step"``) keeps the study's
same-step predictors on exactly the steps that window keeps. Its fits are
the reference for the lagged ones: both predict the same headings, so their
leave-one-zebra-out ELPDs can be compared zebra by zebra (``compare``).

Neighbors are the 3 nearest over the lag window (:func:`data.neighbor_features`).
A step is dropped when its lag window starts before the recording, leaves
the focal zebra's tracking piece, crosses the approach onset, or has fewer
than :data:`data.MIN_NEIGHBORS` neighbors with a body orientation.

Stages::

    python notebooks/zebra_group_escape/checks/lagged_predictors.py tables --out DIR
    python notebooks/zebra_group_escape/checks/lagged_predictors.py fit --out DIR --window 5s [--only NAME ...]
    python notebooks/zebra_group_escape/checks/lagged_predictors.py group-loo --out DIR --window 5s [--only NAME ...]
    python notebooks/zebra_group_escape/checks/lagged_predictors.py combine --out DIR --window 5s
    python notebooks/zebra_group_escape/checks/lagged_predictors.py decompose --out DIR --window 5s
    python notebooks/zebra_group_escape/checks/lagged_predictors.py compare --out DIR --scores DIR --window 5s
    python notebooks/zebra_group_escape/checks/lagged_predictors.py collect --out notebooks/zebra_group_escape/checks/results/lagged_predictors --scores DIR

``fit`` refits the five models of :data:`models.MODELS` on the lagged
table with the study's priors, sampler settings and seed; ``group_loo`` is the
study's leave-one-zebra-out comparison (:func:`posthoc.group_loo_comparison`,
:func:`posthoc.group_loo_steps`), also split by flight; ``decompose`` runs the
study's :func:`posthoc.approach_decomposition` on the lagged full model;
``compare`` is each lagged model's ELPD minus that of the same model with
same-step predictors, on the same steps. These stages write one file per
window or model, so that fits can run on different machines; ``collect``
merges the files of all of them into the tables in ``results/lagged_predictors/``.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import pandas as pd

from zebra_group_escape import data, models

#: Lag windows: seconds before the step, or "prev" for the previous step.
WINDOWS = {"2s": 2.0, "5s": 5.0, "10s": 10.0, "prev": None}
#: The last half second before the step, used by ``previous_heading.py`` and ``consensus.py``.
JUST_BEFORE = {"0.5s": 0.5}
#: The same windows with the neighbor direction also taken from the lag
#: window (:func:`lagged_table`).
#: and with the same-step predictors on the window's steps.
WINDOW_NAMES = (*WINDOWS, *(w + "_h" for w in WINDOWS), *(w + "_same_step" for w in WINDOWS))
K = 3
#: Mediator columns replaced by their lagged values (raw scale).
RAW = ("Speed", "NeighborSpeed", "GroupDistance", "GroupAlignment")


def standardize(df):
    """The derived predictor columns of :func:`data.build_step_table`,
    recomputed from the raw mediator columns of ``df``."""
    df = df.copy()
    df["AlignmentZ"] = data.standardized_alignment(df["GroupAlignment"])
    for raw, z in (("Speed", "SpeedZ"), ("GroupDistance", "DistanceZ"),
                   ("NeighborSpeed", "NeighborSpeedZ")):
        v = np.log(df[raw].to_numpy(float))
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
    a = f0 - int(round({**WINDOWS, **JUST_BEFORE}[window] * data.FPS))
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
    neighbors faced before it and every predictor precedes the step.

    A name ending in ``"_same_step"`` (``"5s_same_step"``) keeps the study's same-step
    values of every column, on the rows of ``"5s"``."""
    if window.endswith("_same_step"):
        _, same = lagged_table(window.removesuffix("_same_step"), study, data_root)
        df = standardize(same).reset_index(drop=True)
        df["LagStart"], df["LagEnd"] = df["FrameStart"], df["FrameEnd"]
        return df, same
    base, lag_heading = window.removesuffix("_h"), window.endswith("_h")
    window = base
    parts = []
    for obs in data.OBSERVATIONS:
        tracks, positions, bearings, segments, approach = data.flight_arrays(obs, data_root)
        steps = study[study["Observation"].astype(str) == obs]
        a, b, ok = lag_windows(steps, segments, approach, tracks, window)
        lag = steps[["Track"]].assign(FrameStart=a, FrameEnd=b)[ok]
        f = data.neighbor_features(tracks, positions, lag, bearings=bearings, k=K)
        index = {t: i for i, t in enumerate(tracks)}
        ti = np.array([index[s] for s in lag["Track"].astype(str)])
        la, lb = lag["FrameStart"].to_numpy(), lag["FrameEnd"].to_numpy()
        if window == "prev":
            f["Speed"] = data.STEP_LENGTH_M / np.maximum((lb - la) / data.FPS, 1.0 / data.FPS)
        else:
            d = np.hypot(*(positions[ti, lb] - positions[ti, la]).T)
            f["Speed"] = [data.shifted_geometric_speed([x], {**WINDOWS, **JUST_BEFORE}[window]) for x in d]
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
    study = data.build_step_table(data_root=data_root, neighbor_k=K)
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


def cache_code(name):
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
        idata.to_netcdf(out / f"fit_{window}_{cache_code(name)}.nc")
        (out / f"gate_{window}_{cache_code(name)}.json").write_text(json.dumps(gate, indent=2))
        print(json.dumps(gate, indent=2))


def load_fit(out, window, name):
    import xarray
    obj = xarray.open_datatree(Path(out) / f"fit_{window}_{cache_code(name)}.nc")
    try:
        return obj.load()
    finally:
        obj.close()


def group_loo(out, window, names=None, backend=None):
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
        table = posthoc.group_loo_comparison({name: (model, load_fit(out, window, name))},
                                        df, backend=backend)
        for key in ("elpd_i", "pareto_k"):
            s = table.attrs[key][name].rename(name)
            s.to_csv(out / f"loio_{key}_{window}_{cache_code(name)}.csv", index_label="Track")
        e = table.attrs["elpd_i"][name]
        k = table.attrs["pareto_k"][name]
        print(f"{name}: ELPD {e.sum():.1f}, zebras with Pareto k > 0.7: {list(k.index[k > 0.7])}")
    if all((out / f"loio_elpd_i_{window}_{cache_code(n)}.csv").exists() for n in models.MODELS):
        combine(out, window)


def combine(out, window):
    """The ladder of paired LOIO gains from the five per-model CSVs, overall and by flight."""
    from zebra_group_escape import posthoc

    out = Path(out)
    df = load_table(out, window)
    read = lambda key, n: pd.read_csv(out / f"loio_{key}_{window}_{cache_code(n)}.csv",
                                      index_col="Track", dtype={"Track": str})[n]
    E = pd.DataFrame({n: read("elpd_i", n) for n in models.MODELS})
    K = pd.DataFrame({n: read("pareto_k", n) for n in models.MODELS})
    table = pd.DataFrame(index=list(models.MODELS))
    table.attrs["elpd_i"] = {n: E[n] for n in E}
    steps = posthoc.group_loo_steps(table)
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
    res = posthoc.approach_decomposition(load_fit(out, window, FULL), df, backend=backend)
    res["contrib"].to_csv(out / f"decomposition_{window}.csv", index=False)
    (out / f"decomposition_{window}_R.json").write_text(json.dumps(res["R"], indent=2))
    print(res["contrib"].to_string())
    print(json.dumps(res["R"], indent=2))


def compare(scores, out, window):
    """Each lagged model against the same model with same-step predictors.

    Per model, the paired ELPD difference (lagged minus same-step) summed over
    zebras, its standard error, and how many zebras the lagged model predicts
    better, also without the zebras whose Pareto k is above 0.7 in either
    model. The predicted headings and steps are the same, also when the
    neighbor direction is lagged: subtracting a reference direction from a
    heading does not change its density. "Approach only" has no lagged
    predictor, so its same-step scores are those of ``window`` itself.
    ``scores`` holds the ``loio_elpd_i_*`` and ``loio_pareto_k_*`` CSVs, or
    the ``loio_by_zebra.csv`` that :func:`collect` makes from them; models
    without both scores are skipped."""
    scores = Path(scores)
    base = window.removesuffix("_h")
    merged = scores / "loio_by_zebra.csv"
    merged = pd.read_csv(merged, converters={"elpd_i": float, "pareto_k": float}) \
        if merged.exists() else None

    def read(key, w, name):
        if merged is not None:
            rows = merged[(merged[list(WINDOW_KEYS)] == list(window_key(w))).all(axis=1)
                          & (merged["model"] == name)]
            return rows.set_index("Track")[key].rename(name) if len(rows) else None
        path = scores / f"loio_{key}_{w}_{cache_code(name)}.csv"
        return pd.read_csv(path, index_col="Track", dtype={"Track": str})[name] \
            if path.exists() else None

    rows = []
    for name in models.MODELS:
        same = base if name == "Approach only" else f"{base}_same_step"
        if window == same:
            continue
        lag_e, same_e = read("elpd_i", window, name), read("elpd_i", same, name)
        if lag_e is None or same_e is None:
            continue
        if set(lag_e.index) != set(same_e.index):
            raise ValueError(f"{window} and {same} score different zebras")
        k = pd.DataFrame({w: read("pareto_k", w, name) for w in (window, same)})
        flagged = list(k.index[(k > 0.7).any(axis=1)])
        d = lag_e - same_e
        kept = d.drop(index=flagged)
        rows.append({"model": name, "elpd_lagged": float(lag_e.sum()),
                     "elpd_same_step": float(same_e.sum()),
                     "delta_elpd": float(d.sum()),
                     "se": float(np.sqrt(len(d)) * d.std(ddof=1)),
                     "zebras_better": int((d > 0).sum()), "zebras": len(d),
                     "pareto_k_above_0.7": " ".join(flagged),
                     "delta_elpd_without": float(kept.sum()),
                     "se_without": float(np.sqrt(len(kept)) * kept.std(ddof=1))})
    table = pd.DataFrame(rows)
    table.to_csv(Path(out) / f"lagged_vs_same_step_{window}.csv", index=False)
    print(table.to_string())
    return table


#: The columns that identify a window name in the merged tables.
WINDOW_KEYS = ("window", "predictors", "neighbor_direction")


def window_key(name):
    """``name`` as :data:`WINDOW_KEYS`: ``"5s_h"`` is ``("5s", "lagged", "lagged")``."""
    if name.endswith("_same_step"):
        return name.removesuffix("_same_step"), "same_step", "same_step"
    if name.endswith("_h"):
        return name.removesuffix("_h"), "lagged", "lagged"
    return name, "lagged", "same_step"


def collect(scores, out):
    """Merge the files in ``scores``, one per window or model, into a few tables.

    ``gates.csv``, ``loio_by_zebra.csv``, ``loio_steps.csv`` (overall, as
    flight "all", and by flight) and ``decomposition.csv`` start with the
    :data:`WINDOW_KEYS` columns. ``lagged_vs_same_step.json`` is a list of
    rows. ``decomposition_R.json`` is keyed by window name. The CSV values are
    copied as text, so no digit changes. Files that do not exist are skipped,
    so ``scores`` must hold the files of every window that the tables cover."""
    scores, out = Path(scores), Path(out)
    tables = {"gates": [], "loio_by_zebra": [], "loio_steps": [], "decomposition": []}
    versus, resultants = [], {}

    def read(name):
        path = scores / name
        return pd.read_csv(path, dtype=str, keep_default_na=False) if path.exists() else None

    def add(table, window, frame, **first):
        columns = {**dict(zip(WINDOW_KEYS, window_key(window))), **first}
        for i, (column, value) in enumerate(columns.items()):
            frame.insert(i, column, value)
        tables[table].append(frame)

    for window in WINDOW_NAMES:
        for name in models.MODELS:
            gate = scores / f"gate_{window}_{cache_code(name)}.json"
            if gate.exists():
                values = json.loads(gate.read_text(), parse_float=str)
                if (values.pop("window"), values.pop("model")) != (window, name):
                    raise ValueError(f"{gate} is for another window or model")
                add("gates", window, pd.DataFrame([values]), model=name)
            elpd = read(f"loio_elpd_i_{window}_{cache_code(name)}.csv")
            k = read(f"loio_pareto_k_{window}_{cache_code(name)}.csv")
            if elpd is not None and k is not None:
                both = elpd.rename(columns={name: "elpd_i"}).merge(
                    k.rename(columns={name: "pareto_k"}), on="Track", validate="1:1")
                if not len(both) == len(elpd) == len(k):
                    raise ValueError(f"{window}, {name}: the two scores cover different zebras")
                add("loio_by_zebra", window, both, model=name)
        steps = read(f"loio_steps_{window}.csv")
        if steps is not None:
            add("loio_steps", window, steps, flight="all")
        steps = read(f"loio_steps_by_flight_{window}.csv")
        if steps is not None:
            add("loio_steps", window, steps.drop(columns="flight"), flight=steps["flight"])
        parts = read(f"decomposition_{window}.csv")
        if parts is not None:
            add("decomposition", window, parts)
        path = scores / f"decomposition_{window}_R.json"
        if path.exists():
            resultants[window] = json.loads(path.read_text())
        rows = read(f"lagged_vs_same_step_{window}.csv")
        if rows is not None:
            base, _, direction = window_key(window)
            kinds = {"model": str, "zebras_better": int, "zebras": int,
                     "pareto_k_above_0.7": str.split}
            number = lambda v: float(v) if v else None  # no SE from a single zebra
            versus += [{"window": base, "neighbor_direction": direction,
                        **{c: kinds.get(c, number)(v) for c, v in row.items()}}
                       for row in rows.to_dict(orient="records")]
    if not any(tables.values()):
        raise SystemExit(f"no files to collect in {scores}")
    out.mkdir(parents=True, exist_ok=True)
    for name, frames in tables.items():
        if frames:
            pd.concat(frames).to_csv(out / f"{name}.csv", index=False)
    for name, value in (("lagged_vs_same_step", versus), ("decomposition_R", resultants)):
        if value:
            (out / f"{name}.json").write_text(json.dumps(value, indent=2) + "\n")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="stage", required=True)
    t = sub.add_parser("tables")
    t.add_argument("--out", required=True)
    t.add_argument("--windows", nargs="*", default=list(WINDOWS), choices=WINDOW_NAMES)
    t.add_argument("--data-root", default=None)
    for stage in ("fit", "group-loo", "combine", "decompose"):
        q = sub.add_parser(stage)
        q.add_argument("--out", required=True)
        q.add_argument("--window", default="5s", choices=WINDOW_NAMES)
        if stage in ("fit", "group-loo"):
            q.add_argument("--only", nargs="*", default=None)
        if stage == "fit":
            q.add_argument("--sampler", default="numpyro")
    c = sub.add_parser("compare")
    c.add_argument("--out", required=True)
    c.add_argument("--scores", required=True, help="folder with the loio_*.csv scores")
    c.add_argument("--window", default="5s", choices=[w for w in WINDOW_NAMES if "_same_step" not in w])
    m = sub.add_parser("collect")
    m.add_argument("--out", required=True)
    m.add_argument("--scores", required=True, help="folder with the files of the other stages")
    args = p.parse_args(argv)
    if args.stage == "tables":
        build_tables(args.out, tuple(args.windows), args.data_root)
    elif args.stage == "fit":
        fit_models(args.out, args.window, args.only, args.sampler)
    elif args.stage == "group-loo":
        group_loo(args.out, args.window, args.only)
    elif args.stage == "combine":
        combine(args.out, args.window)
    elif args.stage == "compare":
        compare(args.scores, args.out, args.window)
    elif args.stage == "collect":
        collect(args.scores, args.out)
    else:
        decompose(args.out, args.window)


if __name__ == "__main__":
    main()
