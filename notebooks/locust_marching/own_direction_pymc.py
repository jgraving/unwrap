#!/usr/bin/env python3
"""The own-direction locust model written out in plain PyMC.

The same model as :func:`own_direction.build`, with each locust's direction as
a parameter instead of integrated out, so that every line is a standard PyMC
distribution:

    direction_i ~ vonMises(mu, kappa_mu(x_i))
    y_it ~ vonMises(direction_i, kappa_i)

Unlike :mod:`own_direction_bambi`, it has one direction per locust. Bambi's
``(0 + order_level | animal_id)`` adds one for each of the five levels that a
locust was not tested at, and where ``kappa_mu`` is near 0 those are flat on
the circle, so NUTS trajectories run to the maximum tree depth.

    python own_direction_pymc.py --out DIR

This script is a comparison: it changes none of the study's pinned fits.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from locust_marching import own_direction as own
from unwrap.link import inverse_softplus


def own_direction_model(df, terms):
    """The step-level model. ``df`` has one row per step."""
    import pymc as pm
    import pytensor.tensor as pt

    t = own.locust_table(df)
    locust = t.index.get_indexer(df["animal_id"])
    X = (t[terms] - own.centre(t, terms)).to_numpy()
    with pm.Model(coords={"locust": t.index.astype(str), "term": terms}) as model:
        # how consistently each locust keeps its own direction
        kappa_intercept = pm.Normal("kappa_intercept", inverse_softplus(2.0), 0.5)
        kappa_slope = pm.Normal("kappa_slope", 0.0, own.KAPPA_SD, dims="term")
        sigma = pm.HalfNormal("sigma", own.SIGMA_SD)
        z = pm.Normal("z", 0.0, 1.0, dims="locust")
        kappa = pt.softplus(kappa_intercept + pt.dot(X, kappa_slope) + sigma * z)

        # how closely the locusts' own directions agree
        kmu_intercept = pm.Normal("kmu_intercept", inverse_softplus(2.0), 1.0)
        kmu_slope = pm.Normal("kmu_slope", 0.0, own.KAPPA_SD, dims="term")
        kappa_mu = pt.softplus(kmu_intercept + pt.dot(X, kmu_slope))

        mu = pm.VonMises("mu", 0.0, 3.0)
        direction = pm.VonMises("direction", mu, kappa_mu, dims="locust")
        pm.VonMises("y", direction[locust], kappa[locust], observed=df["y"].to_numpy())
    return model


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--only", choices=[k for k in own.RHS if own.RHS[k]],
                   default="Density × Order")
    args = p.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)

    from locust_marching import fit
    from unwrap.circular import circular_summary

    df = fit.load_steps()
    t, terms = own.locust_table(df), own.RHS[args.only]
    idata = own.sample(own_direction_model(df, terms))
    post = idata.posterior
    idata.to_netcdf(args.out / "own_direction_pymc.nc")

    s = circular_summary(idata, circ_var_names=["mu", "direction"])
    failed = (s["r_hat"] > 1.01) | (s["ess_bulk"] < 400) | (s["ess_tail"] < 400)
    stats = idata.sample_stats
    result = {"model": args.only, "sampler": own.SAMPLER, "seed": own.SEED, "gate": {
        "divergences": int(stats["diverging"].sum()), "n": len(s), "n_failed": int(failed.sum()),
        "max_rhat": float(s["r_hat"].max()), "worst": str(s["r_hat"].idxmax()),
        "min_ess_bulk": float(s["ess_bulk"].min()), "min_ess_tail": float(s["ess_tail"].min()),
        "steps_per_draw": float(stats["n_steps"].mean())}}
    print(json.dumps(result["gate"], indent=1), flush=True)

    X = (t[terms] - own.centre(t, terms)).to_numpy()
    flat = post.to_dataset().stack(d=("chain", "draw"))

    def lp(name):
        slope = flat[f"{name}_slope"].transpose("d", "term").values
        return flat[f"{name}_intercept"].values[:, None] + slope @ X.T

    par = dict(mu=np.repeat(flat["mu"].values[:, None], len(t), 1), eta=lp("kappa"),
               sigma=flat["sigma"].values, kmu=own.softplus(lp("kmu")))
    e, k = own.loio(own.marginal_log_lik(t, **par), post.sizes["chain"])
    result |= {"elpd": float(e.sum()), "max_k": float(k.max()),
               "n_k_over_0_7": int((k > 0.7).sum()),
               "summary": {v: own.hdi(post[v].values) for v in post if post[v].ndim == 2} | {
                   f"{v}[{c}]": own.hdi(post[v].sel(term=c).values)
                   for v in ("kappa_slope", "kmu_slope") for c in terms}}
    pd.DataFrame({"elpd": e, "k": k}, index=t.index).to_csv(args.out / "scores_pymc.csv")
    (args.out / "summary_pymc.json").write_text(
        json.dumps(result, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print("ELPD", round(result["elpd"], 2), json.dumps(result["summary"], indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
