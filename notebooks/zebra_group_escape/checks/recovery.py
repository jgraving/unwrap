"""Does the full model find an increase in ``kappa_neighbor`` when there is none?

Headings are simulated along the observed steps, with the observed predictors and neighbor
directions, from three sets of known parameters (:data:`SCENARIOS`):

* ``increase``: the full model (:data:`consensus.FULL_MODEL`) with its estimates.
  ``kappa_neighbor`` increases after the approach;
* ``constant``: the same, but ``kappa_neighbor`` is the same before and after the approach, and
  does not depend on the predictors;
* ``without_neighbors``: the model ``+ focal speed`` with its estimates. The headings depend on the previous
  heading and the group mean direction only.

Three models are fitted to each simulated data set (:data:`FITTED`): the full model, and the full
model without the group mean direction and without the previous heading. The result is
``kappa_neighbor`` before and after the approach, for the average individual and the predictors of
the steps before and after the approach (:func:`consensus_results.concentration_effect`).

The fits have the priors, sampler settings and convergence criteria of the study. Each fit
writes its files to ``--out`` and is skipped if its ``gate_*.json`` exists::

    python notebooks/zebra_group_escape/checks/recovery.py run --out DIR --seeds 1 2 3 4 5
    python notebooks/zebra_group_escape/checks/recovery.py collect --out DIR

The parameters come from the pinned fits, or from those in ``--fits``.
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

from zebra_group_escape import data
from zebra_group_escape.checks.full_model import MAX_RHAT, MIN_ESS
from zebra_group_escape.consensus import (
    FULL, FULL_MODEL, MODELS, SAMPLING, WITHOUT, build_model, draws_of, fetch_fits, flight_approach,
    gate, linear_predictors, neighbor_vector, read_fit, sample, unit,
)
from zebra_group_escape.consensus_results import concentration_effect

RESULTS = Path(__file__).resolve().parent / "results" / "recovery"
#: The model of each scenario, which is simulated with the estimates of its fit.
SCENARIOS = {"increase": FULL, "constant": FULL, "without_neighbors": "+ focal speed"}
#: The models that are fitted to each simulated data set.
FITTED = {"full": FULL_MODEL,
          "without group mean direction": WITHOUT["Without group mean direction"],
          "without previous heading": WITHOUT["Without previous heading"]}


def true_parameters(fits, scenario, df):
    """The model of a scenario, the mean and the SD between individuals of each coefficient, and
    the group vector (a complex number) of each step."""
    name = SCENARIOS[scenario]
    model, idata = MODELS[name], read_fit(name, fits)
    coefficients = model.coefficients()
    mean = np.array([draws_of(idata, f"{k}_{term}").mean() for k, term in coefficients])
    sd = np.array([draws_of(idata, f"{k}_{term}_sd").mean() if model.differs(k, term) else 0.0
                   for k, term in coefficients])
    if scenario == "constant":
        eta = linear_predictors(mean, df, model)["kappa_neighbor"]
        before = eta[df["Approach"].to_numpy() == 0].mean()
        for i, (k, term) in enumerate(coefficients):
            if k == "kappa_neighbor":
                mean[i], sd[i] = (before, sd[i]) if term == "Intercept" else (0.0, 0.0)
    labels = [str(v) for v in idata.posterior["flight_approach"].to_numpy()]
    code, names = flight_approach(df)
    vector = draws_of(idata, "group_vector").mean(0)[[labels.index(n) for n in names]][code]
    speed = np.exp(draws_of(idata, "kappa_group_FocalSpeed").mean() * df["FocalSpeed"].to_numpy(float))
    return model, mean, sd, (vector[:, 0] + 1j * vector[:, 1]) * speed


def simulate(df, parameters, seed):
    """``df`` with headings simulated from ``parameters``, one step after another.

    The first step of each uninterrupted sequence starts from the observed previous heading,
    and the others from the simulated one. Every individual has its own coefficients."""
    model, mean, sd, group_vector = parameters
    rng = np.random.default_rng(seed)
    code, individuals = pd.factorize(df["Individual"].astype(str), sort=True)
    b = mean + sd * rng.standard_normal((len(individuals), len(mean)))
    eta = linear_predictors(b[code], df, model)
    others = model.concentration(eta["kappa_neighbor"]) * neighbor_vector(df, model) + group_vector
    kappa_previous = np.broadcast_to(model.concentration(eta["kappa_previous"]), len(df))
    heading, previous = np.empty(len(df)), df["PreviousHeading"].to_numpy(float).copy()
    individual, start, end = (df[c].to_numpy() for c in ("Individual", "FrameStart", "FrameEnd"))
    for t in range(len(df)):
        if t and individual[t] == individual[t - 1] and start[t] == end[t - 1]:
            previous[t] = heading[t - 1]
        V = others[t] + kappa_previous[t] * unit(previous[t])
        heading[t] = rng.vonmises(np.angle(V), np.abs(V))
    return df.assign(Heading=heading, PreviousHeading=previous)


def true_kappa_neighbor(df, parameters):
    """``kappa_neighbor`` before and after the approach in a scenario, as in
    :func:`consensus_results.concentration_effect`."""
    model, mean, *_ = parameters
    if model.kappa_neighbor is None:
        return 0.0, 0.0
    eta, approach = linear_predictors(mean, df, model)["kappa_neighbor"], df["Approach"].to_numpy()
    return tuple(float(np.exp(eta[approach == a].mean())) for a in (0, 1))


def run(out, fits, scenario, seed, sampling=None):
    """Simulate one data set and fit every model of :data:`FITTED` to it."""
    df = data.with_previous_heading(data.build_step_table())
    parameters = true_parameters(fits, scenario, df)
    simulated = simulate(df, parameters, seed)
    before, after = true_kappa_neighbor(df, parameters)
    settings = {**SAMPLING, "random_seed": seed, **(sampling or {})}
    for name, model in FITTED.items():
        file = f"{scenario}_{name.replace(' ', '_')}_{seed}"
        if (out / f"gate_{file}.json").exists():
            continue
        start = time.time()
        idata = sample(build_model(simulated, model), **settings)
        checks = {"scenario": scenario, "model": name, "seed": seed, **gate(idata)}
        checks["passed"] = bool(checks["divergences"] == 0 and checks["max_r_hat"] <= MAX_RHAT
                                and checks["min_ess_bulk"] >= MIN_ESS)
        checks["seconds"] = round(time.time() - start)
        table = concentration_effect(idata, simulated, model).assign(
            scenario=scenario, model=name, seed=seed, true_before=before, true_after=after)
        table.to_csv(out / f"concentrations_{file}.csv", index=False)
        # written last: a fit with this file is complete
        (out / f"gate_{file}.json").write_text(json.dumps(checks, indent=2, default=float) + "\n")
        print(f"{checks}\n{table.round(3).to_string()}", flush=True)


def collect(out, results=RESULTS):
    """The estimates of every fit, and ``kappa_neighbor`` in each scenario and model over the
    simulated data sets."""
    results.mkdir(parents=True, exist_ok=True)
    gates = pd.DataFrame([json.loads(f.read_text()) for f in sorted(out.glob("gate_*.json"))])
    gates.to_csv(results / "gates.csv", index=False)
    estimates = pd.concat([pd.read_csv(f) for f in sorted(out.glob("concentrations_*.csv"))], ignore_index=True)
    estimates.round(5).to_csv(results / "concentrations.csv", index=False)
    keys = ["scenario", "model"]
    neighbor = estimates[estimates["concentration"] == "kappa_neighbor"]
    values = neighbor.pivot_table(index=[*keys, "seed"], columns="quantity", values="mean")
    change = neighbor[neighbor["quantity"] == "Total"].set_index([*keys, "seed"])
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
    p.add_argument("--fits", type=Path, default=None, help="folder with the fits (default: the pinned ones)")
    p.add_argument("--scenarios", nargs="+", choices=tuple(SCENARIOS), default=list(SCENARIOS))
    p.add_argument("--seeds", nargs="+", type=int, default=[1, 2, 3, 4, 5])
    p.add_argument("--draws", type=int, default=None, help="fewer draws and tuning steps, for a test run")
    a = p.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)
    if a.stage == "collect":
        return collect(a.out)
    fits = a.fits or fetch_fits() / "fit_cache"
    sampling = None if a.draws is None else {"draws": a.draws, "tune": a.draws}
    for seed in a.seeds:
        for scenario in a.scenarios:
            run(a.out, fits, scenario, seed, sampling)


if __name__ == "__main__":
    main()
