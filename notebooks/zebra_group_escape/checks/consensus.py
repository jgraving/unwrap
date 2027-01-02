"""Do zebras follow their neighbors, or keep to a direction of their own? A consensus model of the zebras.

The models are those of ``consensus.py`` in the study folder, with and without the direction that
all zebras of a flight share (``_course``) and with a slope per zebra for every predictor (``_slopes``).

Fits (:data:`FITS`), all to the same steps as ``previous_heading.py``, with the neighbors
during the step (``same``), in the last half second before it (``just_before``) or during
the previous step (``before``).

Answer: with the neighbors during the step or in the half second before it, zebras follow
their neighbors more closely after the approach in every model. In ``predictors_course``
the change in log following is 1.40 [1.23, 1.57] and 1.21 [0.96, 1.48]. With the neighbors
of the previous step it is not clear: 0.44 [-0.10, 1.08]. Most of the increase goes with the
zebras' speed. ``same_predictors_course`` is the full model of the study. It predicts a held-out
zebra better than the earlier Bambi model ``+ neighbor alignment`` of ``fit.py`` by 1,212 ELPD
(SE 129, 58 of 59 zebras), and the total effect of the approach is
nearly the same (+0.91 and +0.93).

Recovery: a model without the group direction finds an increase in following in 5 of 5 data
sets that have none, only a direction that the zebras of a flight share. The model with it
finds none. 8 of the 40 fits to simulated data failed a convergence gate (at most 6
divergences, R-hat 1.021), and the pattern is the same without them.

The fits to the observed steps have 4 x 2,000 draws, tune 2,000, target_accept 0.95 and seed
42: 0 divergences, max R-hat 1.0053, min bulk ESS 678 over all 32.

Stages::

    python notebooks/zebra_group_escape/checks/consensus.py recover --out DIR --scenario both --seed 1
    python notebooks/zebra_group_escape/checks/consensus.py fit --out DIR --name same_consensus
    python notebooks/zebra_group_escape/checks/consensus.py summarize --out DIR --name same_consensus
    python notebooks/zebra_group_escape/checks/consensus.py collect --out DIR [--results DIR]

``recover`` simulates headings from known coefficients (:data:`SCENARIOS`) along the
observed neighbor directions, and fits the models with and without the group direction.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from functools import partial
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import pandas as pd

from unwrap.circular import circular_mean
from zebra_group_escape import model_comparison, models
from zebra_group_escape.checks import previous_heading
from zebra_group_escape.consensus import (
    MODELS, PARTS, SEED, Spec, build_model, course_code, gate, group_loo, new_zebra_parameters, sample,
    step_parameters, unit,
)
from zebra_group_escape.consensus_results import approach_effect, coefficient_table, weight_effect


#: name -> (steps of ``previous_heading.VERSIONS``, model)
FITS = {f"{timing}_{model}": (timing, model)
        for model in ("approach_only", *MODELS) for timing in ("same", "just_before", "before")}
FITS["same_group_direction"] = ("same", "group_direction")
#: The coefficients of ``consensus``.
COEFFICIENTS = tuple(f"{part}_{term}" for part in PARTS for term in ("Intercept", "Approach"))

#: Simulated coefficients, in the order of :data:`COEFFICIENTS`. The levels are near the
#: maximum likelihood estimates for the observed steps without differences between
#: zebras (0.3, 1.1, 0.9, 0.6). ``shared_course``: no following at all, and a course per
#: flight and period, of length :data:`COURSE_LENGTH`, in the observed mean direction.
SCENARIOS = {"both": (0.3, 1.1, 0.9, 0.6), "following_only": (0.3, 1.1, 0.9, 0.0),
             "persistence_only": (0.3, 0.0, 0.9, 1.1), "shared_course": (-np.inf, 0.0, 0.9, 0.6)}
COURSE_LENGTH = (1.35, 4.0)
#: Simulated SDs between zebras.
SIMULATED_SD = (0.4, 0.3, 0.4, 0.3)
RECOVERY_SAMPLING = {"draws": 1000, "tune": 1000, "chains": 4, "target_accept": 0.95}


# --- recovery -------------------------------------------------------------


def simulate(df, scenario, seed):
    """``df`` with headings simulated from :data:`SCENARIOS`, one step after another.

    The neighbor directions are the observed ones. The first step of each uninterrupted
    sequence starts from the observed previous heading, and the others from the simulated one."""
    rng = np.random.default_rng(seed)
    df = df.sort_values(["Track", "Step"]).reset_index(drop=True)
    zebra, tracks = pd.factorize(df["Track"].astype(str), sort=True)
    b = np.array(SCENARIOS[scenario]) + np.array(SIMULATED_SD) * rng.standard_normal((len(tracks), 4))
    course = np.zeros(len(df), complex)
    if scenario == "shared_course":
        code, labels = course_code(df)
        direction = np.array([circular_mean(df["Heading"].to_numpy()[code == k]) for k in range(len(labels))])
        course = np.array(COURSE_LENGTH)[df["Approach"].to_numpy(int)] * unit(direction)[code]
    x, step = df["Approach"].to_numpy(float), df["Step"].to_numpy(int)
    nbr = np.exp(b[zebra, 0] + b[zebra, 1] * x) * unit(df["GroupHeading"]) + course
    own = np.exp(b[zebra, 2] + b[zebra, 3] * x)
    y, previous = np.empty(len(df)), df["PreviousHeading"].to_numpy(float).copy()
    for t in range(len(df)):
        if t and zebra[t] == zebra[t - 1] and step[t] == step[t - 1] + 1:
            previous[t] = y[t - 1]
        V = nbr[t] + own[t] * unit(previous[t])
        y[t] = rng.vonmises(np.angle(V), np.abs(V))
    return df.assign(Heading=y, PreviousHeading=previous)


def recover(out, df, scenario, seed, sampling=None):
    """Fit both consensus models to one simulated data set and save the estimates."""
    simulated, tables = simulate(df, scenario, seed), []
    for course in (False, True):
        start = time.time()
        idata = sample(build_model(simulated, Spec(course=course)), random_seed=seed,
                       **{**RECOVERY_SAMPLING, **(sampling or {})})
        table = coefficient_table(idata, Spec(course=course)).set_index("quantity").loc[list(COEFFICIENTS)].reset_index()
        table["truth"] = SCENARIOS[scenario]
        table["covered"] = (table["lo"] <= table["truth"]) & (table["truth"] <= table["hi"])
        tables.append(table.assign(scenario=scenario, seed=seed, course=course, **gate(idata),
                                   seconds=round(time.time() - start, 1)))
    table = pd.concat(tables, ignore_index=True)
    table.to_csv(Path(out) / f"recovery_{scenario}_{seed}.csv", index=False)
    print(table.round(3).to_string())


# --- fits to the observed headings -----------------------------------------


def step_table(timing, data_root=None):
    return previous_heading.step_table(timing, data_root=data_root)


def fit(out, name, df, sampling=None):
    """Sample the fit ``name`` and save it with its convergence gate."""
    from zebra_group_escape import posthoc

    settings = {**models.MODEL_SAMPLING, "random_seed": SEED, **(sampling or {})}
    kind, start = FITS[name][1], time.time()
    if kind in ("approach_only", "group_direction"):
        model = models.build_model("Approach only", df) if kind == "approach_only" else models.group_direction_model(df)
        idata = model.fit(progressbar=False, inference_method="numpyro",
                          nuts={"chain_method": "vectorized"}, **settings)
        checks = posthoc.fit_gate(idata)
    else:
        idata = sample(build_model(df, MODELS[kind]), **settings)
        checks = gate(idata)
    checks.update(name=name, n_obs=len(df), seconds=round(time.time() - start, 1), **settings)
    idata.to_netcdf(Path(out) / f"fit_{name}.nc")
    (Path(out) / f"gate_{name}.json").write_text(json.dumps(checks, indent=2, default=float) + "\n")
    print(json.dumps(checks, indent=2, default=float))


def group_direction_parameters(idata, df, draws, seed=None):
    """``(draws, steps)`` mean direction and concentration of every step for
    :func:`models.group_direction_model`: of the observed zebras, or with ``seed`` of zebras
    drawn from the population."""
    post = idata.posterior
    mu, eta = (v[draws] for v in model_comparison.group_direction_parts(post, df))
    zebra, tracks = pd.factorize(df["Track"].astype(str))
    rng = None if seed is None else np.random.default_rng(seed)
    for term, x in (("1", 1.0), ("Approach", df["Approach"].to_numpy(float))):
        name = f"kappa_{term}|Track"
        if rng is None:
            effect = post[name].stack(sample=("chain", "draw")).transpose("sample", ...).to_numpy()
            labels = [str(t) for t in post[name][post[name].dims[-1]].to_numpy()]
            offset = effect[draws][:, [labels.index(t) for t in tracks]]
        else:
            sd = post[f"{name}_sigma"].stack(sample=("chain", "draw")).to_numpy()[draws]
            offset = sd[:, None] * rng.standard_normal((len(draws), len(tracks)))
        eta = eta + offset[:, zebra] * x
    return mu, np.exp(eta)


def summarize(out, name, df):
    """Write every summary of one fit as ``<summary>_<name>.csv``."""
    from zebra_group_escape import posthoc

    out, kind = Path(out), FITS[name][1]
    idata = previous_heading.load_fit(out, name)
    if kind == "approach_only":
        tables = {"parameters": previous_heading.parameters(idata),
                  "correlation": previous_heading.left_over_correlation(idata, df),
                  "checks": previous_heading.predictive_checks(idata, df)}
        scores = posthoc.group_loo_comparison({"Approach only": (None, idata)}, df).attrs
        loio = pd.DataFrame({k: scores[k]["Approach only"] for k in ("elpd_i", "pareto_k")})
        loio.index.name = "Track"
    elif kind == "group_direction":
        tables = {"parameters": previous_heading.parameters(idata),
                  "correlation": previous_heading.left_over_correlation(
                      idata, df, parameters_of=group_direction_parameters),
                  "checks": previous_heading.predictive_checks(
                      idata, df, parameters_of=group_direction_parameters)}
        loio = model_comparison.group_direction_loo(idata, df)
    else:
        spec = MODELS[kind]
        tables = {"parameters": coefficient_table(idata, spec), "weights": weight_effect(idata, df, spec),
                  "effect": approach_effect(idata, df, spec),
                  "correlation": previous_heading.left_over_correlation(
                      idata, df, parameters_of=partial(step_parameters, spec=spec)),
                  "checks": previous_heading.predictive_checks(
                      idata, df, parameters_of=partial(new_zebra_parameters, spec=spec))}
        loio = None
    for key, table in tables.items():
        table.to_csv(out / f"{key}_{name}.csv", index=False)
        print(f"\n{name}: {key}\n{table.round(3).to_string()}")
    if loio is None:
        score(out, name, df)
    else:
        loio.to_csv(out / f"loio_{name}.csv")


def score(out, name, df):
    """Write the leave-one-zebra-out scores of a consensus fit."""
    loio = group_loo(previous_heading.load_fit(out, name), df, MODELS[FITS[name][1]])
    loio.to_csv(Path(out) / f"loio_{name}.csv")
    print(f"{name}: ELPD {loio['elpd_i'].sum():.1f}, Pareto k > 0.7: "
          f"{list(loio.index[loio['pareto_k'] > 0.7])}")


def collect(out, reference="same"):
    """One row per fit, with those of ``previous_heading.py`` in the same folder, and the
    recovery of each coefficient by scenario."""
    from unwrap.loo import compare_elpd

    out = Path(out)
    found = [n for n in (*previous_heading.VERSIONS, *FITS) if (out / f"loio_{n}.csv").exists()]
    if found:
        scores = {n: pd.read_csv(out / f"loio_{n}.csv", index_col="Track", dtype={"Track": str}) for n in found}
        reference = reference if reference in found else found[0]
        elpd = compare_elpd({n: s["elpd_i"] for n, s in scores.items()}, reference=reference).set_index("model")
        rows = []
        for n in found:
            checks = pd.read_csv(out / f"checks_{n}.csv")
            g = json.loads((out / f"gate_{n}.json").read_text())
            inside = checks.groupby(["statistic", "Condition"])["inside"].sum()
            k = scores[n]["pareto_k"]
            rows.append({"fit": n, **{c: g[c] for c in ("n_obs", "divergences", "max_r_hat", "min_ess_bulk")},
                         **{c: elpd.loc[n, c] for c in ("elpd", "delta_elpd", "se_delta", "n_better")},
                         "pareto_k_above_0.7": " ".join(k.index[k > 0.7]),
                         "correlation_lag1": pd.read_csv(out / f"correlation_{n}.csv")["mean"].iloc[0],
                         **{f"{s}, {c}, bins inside of 8": int(v) for (s, c), v in inside.items()}})
        table = pd.DataFrame(rows)
        table.to_csv(out / "comparison_all.csv", index=False)
        print(table.T.to_string())
    files = sorted(out.glob("recovery_*_*.csv"))
    if files:
        r = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
        r.to_csv(out / "recovery.csv", index=False)
        s = r.groupby(["scenario", "course", "quantity"], sort=False).agg(
            truth=("truth", "first"), mean=("mean", "mean"), lowest=("mean", "min"), highest=("mean", "max"),
            covered=("covered", "sum"), increase_certain=("lo", lambda v: int((v > 0).sum())),
            datasets=("seed", "nunique"), divergences=("divergences", "max"), max_r_hat=("max_r_hat", "max"))
        s.to_csv(out / "recovery_summary.csv")
        print(s.round(3).to_string())


#: Summaries of the fits, each one file per fit in a working folder and one table in the results.
SUMMARIES = ("parameters", "weights", "effect", "disagreement", "correlation", "checks", "loio")


def merge(out, results):
    """Put the files of the working folder ``out`` into one table per summary in ``results``,
    with the fit in the first column. The rows are copied as text, so no digit changes."""
    out, results = Path(out), Path(results)
    results.mkdir(parents=True, exist_ok=True)
    names = (*previous_heading.VERSIONS, *FITS)
    for summary in SUMMARIES:
        tables = [(n, pd.read_csv(out / f"{summary}_{n}.csv", dtype=str, keep_default_na=False))
                  for n in names if (out / f"{summary}_{n}.csv").exists()]
        for n, table in tables:
            table.rename(columns={"parameter": "quantity", "factor": "quantity"}, inplace=True)
            table.insert(0, "fit", n)
        pd.concat([t for _, t in tables]).to_csv(results / f"{summary}.csv", index=False)
    gates = [{"fit": n, **json.loads((out / f"gate_{n}.json").read_text())}
             for n in names if (out / f"gate_{n}.json").exists()]
    pd.DataFrame(gates).drop(columns=["name", "version"], errors="ignore").to_csv(results / "gates.csv", index=False)
    for name in ("comparison_all.csv", "recovery.csv", "recovery_summary.csv"):
        (results / name.replace("_all", "")).write_bytes((out / name).read_bytes())


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("stage", choices=("recover", "fit", "summarize", "score", "collect"))
    p.add_argument("--out", required=True)
    p.add_argument("--results", default=None, help="with collect: folder for the merged tables")
    p.add_argument("--name", choices=tuple(FITS), default="same_consensus")
    p.add_argument("--scenario", choices=tuple(SCENARIOS), default="both")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--data-root", default=None)
    p.add_argument("--draws", type=int, default=None, help="fewer draws and tuning steps, for a test run")
    a = p.parse_args(argv)
    Path(a.out).mkdir(parents=True, exist_ok=True)
    short = None if a.draws is None else {"draws": a.draws, "tune": a.draws}
    if a.stage == "collect":
        collect(a.out)
        if a.results:
            merge(a.out, a.results)
        return
    df = step_table("same" if a.stage == "recover" else FITS[a.name][0], data_root=a.data_root)
    if a.stage == "recover":
        recover(a.out, df, a.scenario, a.seed, short)
    elif a.stage == "fit":
        fit(a.out, a.name, df, short)
    elif a.stage == "score":
        score(a.out, a.name, df)
    else:
        summarize(a.out, a.name, df)


if __name__ == "__main__":
    main()
