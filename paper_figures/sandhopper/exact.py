"""Exact scores for the sandhoppers whose approximate held-out score is unreliable.

``fit.py`` approximates the score of a left-out individual (PSIS). This script finds
every individual whose Pareto k is above 0.7 in any of its main fits, refits each model
without that individual, scores the individual exactly, and repeats the comparison of the
models. Run ``fit.py`` first: its saved fits are read from this folder::

    python paper_figures/sandhopper/exact.py
"""
import arviz as az
import numpy as np
import pandas as pd
import pymc as pm
from scipy.special import logsumexp

from unwrap.diagnostics import check_convergence
from unwrap.loo import compare_elpd

from data import load
from fit import HERE, MODELS, SAMPLER, SEEDS, build, group_loo


def without(d, individual):
    """The data without one individual. ``trial`` has one row for all individuals."""
    return {k: v if k == "trial" else np.delete(v, individual, axis=0) for k, v in d.items()}


def only(d, individual):
    return {k: v if k == "trial" else v[[individual]] for k, v in d.items()}


def held_out_score(name, idata, d):
    """Log predictive density of the headings of the one individual in ``d``."""
    log_lik = group_loo(name, idata, d).log_lik.values.ravel()
    return logsumexp(log_lik) - np.log(log_lik.size)


def main():
    d = load()
    scores = {}
    for name in MODELS:
        for seed in SEEDS:
            idata = az.from_netcdf(HERE / f"fits_{name}_{seed}_accept99_scale1.nc")
            scores[name, seed] = group_loo(name, idata, d)
    individuals = sorted({int(a) for s in scores.values() for a in s.needs_refit})
    print("individuals (row, from 0):", individuals, flush=True)
    rows, exact = [], {}
    for individual in individuals:
        for name in MODELS:
            with build(name, without(d, individual)):
                idata = pm.sample(**SAMPLER, random_seed=SEEDS[0], progressbar=False)
            check = check_convergence(idata, max_rhat=1.01, min_ess=400)
            exact[name, individual] = held_out_score(name, idata, only(d, individual))
            row = {"individual": individual, "model": name, "elpd_exact": exact[name, individual],
                   "rhat_max": check.max_rhat, "ess_bulk_min": check.min_ess_bulk,
                   "divergences": check.divergences}
            for seed in SEEDS:
                i = list(scores[name, seed].groups).index(individual)
                row |= {f"elpd_psis_{seed}": scores[name, seed].elpd_i[i],
                        f"pareto_k_{seed}": scores[name, seed].pareto_k[i]}
            rows.append(row)
            print(row, flush=True)
    tables = []
    for seed in SEEDS:
        elpd = {}
        for name in MODELS:
            elpd[name] = scores[name, seed].elpd_i.copy()
            for individual in individuals:
                elpd[name][list(scores[name, seed].groups).index(individual)] = exact[name, individual]
        for reference in ("constant", "softplus"):
            tables.append(compare_elpd(elpd, reference=reference).assign(
                seed=seed, reference=reference))
    out = HERE / "results" / "exact"
    out.mkdir(parents=True, exist_ok=True)
    columns = ["individual", "model", "elpd_exact"] if not rows else None
    pd.DataFrame(rows, columns=columns).round(4).to_csv(out / "individuals.csv", index=False)
    table = pd.concat(tables).round(4)
    table.to_csv(out / "elpd.csv", index=False)
    print(table.to_string())


if __name__ == "__main__":
    main()
