"""Does the full zebra model find an increase in following when there is none?

Headings are simulated along the observed steps, with the observed speeds, distances and
neighbor directions, from three sets of known parameters (:data:`SCENARIOS`):

* ``following``: the full model (:data:`consensus.SPEC`) with its estimates. Following
  increases after the approach;
* ``constant_following``: the same, but every zebra follows its neighbors with the same
  concentration before and after the approach, at any speed and distance;
* ``no_following``: the model ``+ focal speed`` with its estimates. The zebras only keep to
  their previous heading and to the group mean direction.

Three models are fitted to each simulated data set (:data:`FITTED`): the full model, and the
full model without the group mean direction and without the previous heading. The result is
the concentration of following before and after the approach, for the average zebra and the
predictors of the steps of each period (:func:`consensus_results.weight_effect`).

The fits have the priors, sampler settings and convergence criteria of the study. Each fit
writes its files to ``--out`` and is skipped if its ``gate_*.json`` exists::

    python notebooks/zebra_group_escape/checks/recovery.py run --out DIR --fits FITS --seeds 1 2 3 4 5
    python notebooks/zebra_group_escape/checks/recovery.py collect --out DIR

``FITS`` is a folder with ``fit_same_predictors_course.nc`` and
``fit_same_persistence_speed_course.nc`` of ``checks/consensus.py``.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import pandas as pd

from zebra_group_escape import models
from zebra_group_escape.checks.full_model import MAX_RHAT, MIN_ESS, step_table
from zebra_group_escape.checks.previous_heading import load_fit
from zebra_group_escape.consensus import (
    MODELS, build_model, course_code, draws_of, gate, log_concentrations, neighbor_vector, sample, unit,
)
from zebra_group_escape.consensus_results import weight_effect

RESULTS = Path(__file__).resolve().parent / "results" / "recovery"
#: The fit that each scenario takes its parameters from, and its model.
SCENARIOS = {"following": "predictors_course", "constant_following": "predictors_course",
             "no_following": "persistence_speed_course"}
#: The models that are fitted to each simulated data set.
FITTED = {"full": "predictors_course", "without group mean direction": "predictors",
          "without previous heading": "without_previous_heading"}


def truth_of(fits, scenario, df):
    """The model of a scenario and its parameters: mean and SD between zebras of each
    coefficient, and the group mean direction (a complex number) of each step."""
    spec = MODELS[SCENARIOS[scenario]]
    idata = load_fit(fits, f"same_{SCENARIOS[scenario]}")
    terms = spec.coefficients()
    mean = np.array([draws_of(idata, f"{p}_{t}").mean() for p, t in terms])
    sd = np.array([draws_of(idata, f"{p}_{t}_sd").mean() if spec.varies(t) else 0.0 for p, t in terms])
    if scenario == "constant_following":
        following = np.array([p == "nbr" for p, _ in terms])
        eta = log_concentrations(mean, df, spec)["nbr"]
        before = eta[df["Approach"].to_numpy() == 0].mean()
        mean[following] = [before if t == "Intercept" else 0.0 for p, t in terms if p == "nbr"]
        sd[following & np.array([t != "Intercept" for _, t in terms])] = 0.0
    labels = [str(v) for v in idata.posterior["course"].to_numpy()]
    code, names = course_code(df)
    vector = draws_of(idata, "course_vector").mean(0)[[labels.index(n) for n in names]][code]
    strength = np.exp(draws_of(idata, "course_SpeedZ").mean() * df["SpeedZ"].to_numpy(float))
    return spec, mean, sd, (vector[:, 0] + 1j * vector[:, 1]) * strength


def simulate(df, truth, seed):
    """``df`` with headings simulated from ``truth``, one step after another.

    The first step of each uninterrupted sequence starts from the observed previous heading,
    and the others from the simulated one. Every zebra has its own coefficients."""
    spec, mean, sd, course = truth
    rng = np.random.default_rng(seed)
    zebra, tracks = pd.factorize(df["Track"].astype(str), sort=True)
    b = mean + sd * rng.standard_normal((len(tracks), len(mean)))
    eta = log_concentrations(b[zebra], df, spec)
    fixed = spec.concentration(eta["nbr"]) * neighbor_vector(df, spec) + course
    own = np.broadcast_to(spec.concentration(eta["own"]), len(df)) * (spec.own is not None)
    y, previous = np.empty(len(df)), df["PreviousHeading"].to_numpy(float).copy()
    track, start, end = (df[c].to_numpy() for c in ("Track", "FrameStart", "FrameEnd"))
    for t in range(len(df)):
        if t and track[t] == track[t - 1] and start[t] == end[t - 1]:
            previous[t] = y[t - 1]
        V = fixed[t] + own[t] * unit(previous[t])
        y[t] = rng.vonmises(np.angle(V), np.abs(V))
    return df.assign(Heading=y, PreviousHeading=previous)


def true_following(df, truth):
    """Following before and after the approach in a scenario, as :func:`weight_effect` has it."""
    spec, mean, _, _ = truth
    if spec.nbr is None:
        return 0.0, 0.0
    eta, x = log_concentrations(mean, df, spec)["nbr"], df["Approach"].to_numpy()
    return tuple(float(np.exp(eta[x == a].mean())) for a in (0, 1))


def run(out, fits, scenario, seed, sampling=None):
    """Simulate one data set and fit every model of :data:`FITTED` to it."""
    df = step_table("study")
    truth = truth_of(fits, scenario, df)
    simulated = simulate(df, truth, seed)
    before, after = true_following(df, truth)
    settings = {**models.MODEL_SAMPLING, "random_seed": seed, **(sampling or {})}
    for label, model in FITTED.items():
        name = f"{scenario}_{model}_{seed}"
        if (out / f"gate_{name}.json").exists():
            continue
        start, spec = time.time(), MODELS[model]
        idata = sample(build_model(simulated, spec), **settings)
        checks = {"scenario": scenario, "model": label, "seed": seed, **gate(idata)}
        checks["passed"] = bool(checks["divergences"] == 0 and checks["max_r_hat"] <= MAX_RHAT
                                and checks["min_ess_bulk"] >= MIN_ESS)
        checks["seconds"] = round(time.time() - start)
        table = weight_effect(idata, simulated, spec).assign(
            scenario=scenario, model=label, seed=seed, true_before=before, true_after=after)
        table.to_csv(out / f"weights_{name}.csv", index=False)
        # written last: a fit with this file is complete
        (out / f"gate_{name}.json").write_text(json.dumps(checks, indent=2, default=float) + "\n")
        print(f"{checks}\n{table.round(3).to_string()}", flush=True)


def collect(out, results=RESULTS):
    """The estimates of every fit, and following in each scenario and model over the data sets."""
    results.mkdir(parents=True, exist_ok=True)
    gates = pd.DataFrame([json.loads(f.read_text()) for f in sorted(out.glob("gate_*.json"))])
    gates.to_csv(results / "gates.csv", index=False)
    weights = pd.concat([pd.read_csv(f) for f in sorted(out.glob("weights_*.csv"))], ignore_index=True)
    weights.round(5).to_csv(results / "weights.csv", index=False)
    keys = ["scenario", "model"]
    w = weights[weights["part"] == "following"]
    values = w.pivot_table(index=[*keys, "seed"], columns="quantity", values="mean")
    change = w[w["quantity"] == "Total"].set_index([*keys, "seed"])
    table = values[["kappa before", "kappa after"]].groupby(level=keys).agg(["mean", "min", "max"])
    table.columns = [" ".join(c) for c in table.columns]
    by = change.groupby(level=keys)
    table["true before"], table["true after"] = by["true_before"].first(), by["true_after"].first()
    table["data sets"] = by.size()
    table["increase"] = by["lo"].agg(lambda v: int((v > 0).sum()))
    table["decrease"] = by["hi"].agg(lambda v: int((v < 0).sum()))
    table["passed"] = gates.groupby(keys)["passed"].sum()
    table.round(4).to_csv(results / "summary.csv")
    print(table.round(2).T.to_string())


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("stage", choices=("run", "collect"))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--fits", type=Path, default=None)
    p.add_argument("--scenarios", nargs="+", choices=tuple(SCENARIOS), default=list(SCENARIOS))
    p.add_argument("--seeds", nargs="+", type=int, default=[1, 2, 3, 4, 5])
    p.add_argument("--draws", type=int, default=None, help="fewer draws and tuning steps, for a test run")
    a = p.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)
    if a.stage == "collect":
        return collect(a.out)
    if a.fits is None:
        p.error("run needs --fits")
    sampling = None if a.draws is None else {"draws": a.draws, "tune": a.draws}
    for seed in a.seeds:
        for scenario in a.scenarios:
            run(a.out, a.fits, scenario, seed, sampling)


if __name__ == "__main__":
    main()
