"""Do the results of the full zebra model depend on choices made before fitting it?

Every variant (:data:`VARIANTS`) fits the full model (:data:`consensus.SPEC`) with one
choice changed, with the priors, sampler settings and seed of the study:

* ``k2`` ... ``k12``, ``all``: the number of nearest neighbors that the neighbor direction,
  alignment, speed and distance come from (3 in the study). ``heading3`` takes only the
  neighbor direction from the three nearest, and the rest from all;
* ``every2_0`` ... ``every8_7``: every second, fourth or eighth step, from each starting
  step. The previous heading stays that of the step right before;
* ``step2m``: steps of 2 m instead of 5 m;
* ``softplus``: a softplus link for the concentrations of following and persistence, with
  priors matched by the concentrations that they imply (:meth:`consensus.Spec.prior`);
* ``alignment_spread``: following depends on the angular spread of the neighbors'
  headings as a predictor, instead of being multiplied by their alignment R;
* ``speed_squared``: adds the square of the zebra's speed to both concentrations;
* ``shift10cm``: 0.1 m instead of 0.05 m added to each neighbor's displacement.

``study`` is the model of the study itself. The variants with the same held-out headings
(all but ``every*`` and ``step2m``) are compared by leave-one-individual-out ELPD.

Each variant writes its files to ``--out`` and is skipped if ``gate_<variant>.json`` exists.
A saved fit is not sampled again, so a stopped run continues where it was and the variants can be split between machines::

    python notebooks/zebra_group_escape/checks/full_model.py run --out DIR --only k2 k4 ...
    python notebooks/zebra_group_escape/checks/full_model.py collect --out DIR
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import replace
from functools import partial
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import pandas as pd

from unwrap.loo import compare_elpd
from zebra_group_escape import data, models
from zebra_group_escape.checks.previous_heading import left_over_correlation, load_fit
from zebra_group_escape.consensus import (
    NEIGHBOR_TERMS, SEED, SPEC, build_model, gate, group_loo, sample, step_parameters,
)
from zebra_group_escape.consensus_results import approach_effect, coefficient_table, weight_effect

RESULTS = Path(__file__).parent / "results" / "full_model"
NEIGHBORS = {**{f"k{k}": k for k in (2, 4, 6, 8, 12)}, "all": "all"}
THINNED = {f"every{n}_{start}": (n, start) for n in (2, 4, 8) for start in range(n)}
SPECS = {"softplus": replace(SPEC, link="softplus"),
         "alignment_spread": replace(SPEC, nbr=(*NEIGHBOR_TERMS, "AlignmentZ"), each_neighbor=False),
         "speed_squared": replace(SPEC, nbr=(*NEIGHBOR_TERMS, "SpeedSq"), own=("SpeedZ", "SpeedSq"))}
VARIANTS = ("study", *NEIGHBORS, "heading3", "step2m", *SPECS, "shift10cm", *THINNED)
#: The variants whose held-out headings are those of the study.
COMPARED = ("study", *NEIGHBORS, "heading3", *SPECS, "shift10cm")
#: Convergence criteria of every fit.
MAX_RHAT, MIN_ESS = 1.01, 400


def position_in_run(df):
    """The position of each step in its uninterrupted sequence of steps, from 0."""
    track, start, end = (df[c].to_numpy() for c in ("Track", "FrameStart", "FrameEnd"))
    new = np.r_[True, (track[1:] != track[:-1]) | (start[1:] != end[:-1])]
    return df.groupby(np.cumsum(new)).cumcount().to_numpy()


def step_table(variant, data_root=None):
    """The steps that ``variant`` is fitted to."""
    settings = {"data_root": data_root}
    if variant in NEIGHBORS:
        settings["neighbor_k"] = NEIGHBORS[variant]
    elif variant == "heading3":
        settings["neighbor_k"] = "all"
    elif variant == "step2m":
        settings["step_length"] = 2.0
    usual = data.NEIGHBOR_DISPLACEMENT_SHIFT_M
    try:
        if variant == "shift10cm":
            data.NEIGHBOR_DISPLACEMENT_SHIFT_M = 0.1
        steps = data.build_step_table(**settings)
    finally:
        data.NEIGHBOR_DISPLACEMENT_SHIFT_M = usual
    if variant == "heading3":
        steps["GroupHeading"] = data.build_step_table(data_root=data_root)["GroupHeading"].to_numpy()
    df = data.with_previous_heading(steps)
    if variant in THINNED:
        every, start = THINNED[variant]
        df = df[position_in_run(df) % every == start].reset_index(drop=True)
    return df


def run(out, variant, data_root=None, sampling=None):
    """Fit one variant and write its summaries."""
    start, out = time.time(), Path(out)
    spec, df = SPECS.get(variant, SPEC), step_table(variant, data_root)
    settings = {**models.MODEL_SAMPLING, "random_seed": SEED, **(sampling or {})}
    saved = out / f"fit_{variant}.nc"
    if not saved.exists():
        sample(build_model(df, spec), **settings).to_netcdf(saved)
    idata = load_fit(out, variant)
    checks = {"steps": len(df), "zebras": int(df["Track"].nunique()), **gate(idata), **settings,
              "seconds": round(time.time() - start)}
    checks["passed"] = bool(checks["divergences"] == 0 and checks["max_r_hat"] <= MAX_RHAT
                            and checks["min_ess_bulk"] >= MIN_ESS)
    tables = {"parameters": coefficient_table(idata, spec), "weights": weight_effect(idata, df, spec),
              "effect": approach_effect(idata, df, spec),
              # steps in a thinned table do not follow each other
              **({} if variant in THINNED else {"correlation": left_over_correlation(
                  idata, df, parameters_of=partial(step_parameters, spec=spec))})}
    for name, table in tables.items():
        table.to_csv(out / f"{name}_{variant}.csv", index=False)
    if variant in COMPARED:
        group_loo(idata, df, spec).to_csv(out / f"loio_{variant}.csv")
    # written last: a variant with this file is complete
    (out / f"gate_{variant}.json").write_text(json.dumps(checks, indent=2, default=float) + "\n")
    print(f"{variant}: {checks}\n{tables['effect'].round(3).to_string()}", flush=True)


def collect(out, results=RESULTS):
    """Put the files of ``out`` into one table per summary, and compare the ELPDs."""
    out, results = Path(out), Path(results)
    results.mkdir(parents=True, exist_ok=True)
    done = [v for v in VARIANTS if (out / f"gate_{v}.json").exists()]
    pd.DataFrame([{"variant": v, **json.loads((out / f"gate_{v}.json").read_text())} for v in done]
                 ).to_csv(results / "gates.csv", index=False)
    for name in ("parameters", "weights", "effect", "correlation"):
        tables = [pd.read_csv(out / f"{name}_{v}.csv").assign(variant=v) for v in done
                  if (out / f"{name}_{v}.csv").exists()]
        pd.concat(tables).round(5).set_index("variant").to_csv(results / f"{name}.csv")
    scores = {v: pd.read_csv(out / f"loio_{v}.csv", index_col="Track", dtype={"Track": str})
              for v in done if v in COMPARED}
    table = compare_elpd({v: s["elpd_i"] for v, s in scores.items()}, reference="study").set_index("model")
    table["pareto_k_above_0.7"] = [" ".join(scores[v].index[scores[v]["pareto_k"] > 0.7]) for v in table.index]
    table.round(3).to_csv(results / "comparison.csv")
    print(table.round(2).to_string())


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("stage", choices=("run", "collect"))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--only", nargs="+", choices=VARIANTS, default=list(VARIANTS))
    p.add_argument("--data-root", default=None)
    p.add_argument("--draws", type=int, default=None, help="fewer draws and tuning steps, for a test run")
    a = p.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)
    if a.stage == "collect":
        return collect(a.out)
    for variant in a.only:
        if not (a.out / f"gate_{variant}.json").exists():
            run(a.out, variant, a.data_root, None if a.draws is None else {"draws": a.draws, "tune": a.draws})


if __name__ == "__main__":
    main()
