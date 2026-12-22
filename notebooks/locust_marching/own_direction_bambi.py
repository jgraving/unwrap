#!/usr/bin/env python3
"""The own-direction locust model as a plain Bambi formula.

:mod:`own_direction` lets the agreement between locusts vary smoothly with the
stimulus, which a Bambi formula cannot express. With the six order levels as a
factor it can: each locust has an offset for its own level, and each level has
its own von Mises concentration, so the pooling differs between levels.

    y ~ 1 + (0 + order_level | animal_id)
    kappa ~ t_density * t_order + (1 | animal_id)

``--pooling shared`` uses ``(1 | animal_id)`` for the direction instead, with
one concentration for every level. Both are sampled with the direction offsets
as parameters and scored with the integrals of :mod:`own_direction`.

    python own_direction_bambi.py --out DIR
    python own_direction_bambi.py --out DIR --pooling shared

This script is a comparison: it changes none of the study's pinned fits.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import bambi as bmb
import numpy as np
import pandas as pd

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from locust_marching import own_direction as own
from locust_marching.models import SIGMA_PRIOR, SLOPE_PRIORS
from unwrap.link import BAMBI_LINKS, inverse_softplus

GROUP = {"by-order": "order_level|animal_id", "shared": "1|animal_id"}
FORMULA = {"by-order": "y ~ 1 + (0 + order_level | animal_id)",
           "shared": "y ~ 1 + (1 | animal_id)"}
TERMS = own.RHS["Density × Order"]
KMU_SD = 5.0


def with_levels(df):
    """``df`` with the order level as a factor, labelled by its position."""
    levels = np.unique(df["t_order"].round(6))
    codes = np.searchsorted(levels, df["t_order"].round(6))
    return df.assign(order_level=pd.Categorical([f"L{c}" for c in codes]))


def own_direction_model(df, pooling="by-order"):
    model = bmb.Model(
        bmb.Formula(FORMULA[pooling], "kappa ~ t_density * t_order + (1 | animal_id)"),
        with_levels(df),
        family="vonmises",
        link={"mu": "identity", "kappa": BAMBI_LINKS["softplus"]},
        priors={
            "Intercept": bmb.Prior("VonMises", mu=0.0, kappa=3.0),
            GROUP[pooling]: bmb.Prior(
                "VonMises", mu=0.0, kappa=bmb.Prior("HalfNormal", sigma=KMU_SD)),
            "kappa": {
                "Intercept": bmb.Prior("Normal", mu=inverse_softplus(2.0), sigma=0.5),
                **{t: bmb.Prior("Normal", mu=0.0, sigma=SLOPE_PRIORS[t][1]) for t in TERMS},
                "1|animal_id": bmb.Prior(
                    "Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=SIGMA_PRIOR),
                    noncentered=True),
            },
        },
        categorical="animal_id",
        center_predictors=True,
        noncentered=False,  # Bambi has no non-centred form of a von Mises prior
        dropna=True,
    )
    model.build()
    return model


def used_offsets(post, t, pooling):
    """The direction offsets that have data, (chain, draw, locust), and the
    order-level index of each locust."""
    name = GROUP[pooling]
    level = np.unique(t["t_order"].round(6), return_inverse=True)[1]
    b = post[name].transpose("chain", "draw", "animal_id__factor_dim", ...)
    row = b.get_index("animal_id__factor_dim").astype(str).get_indexer(t.index.astype(str))
    assert (row >= 0).all()
    if pooling == "shared":
        return b.values[:, :, row], level
    names = list(b.get_index("order_level__expr_dim").astype(str))
    assert names == [f"L{i}" for i in range(len(names))], names
    return b.values[:, :, row, level], level


def gate(idata, t, pooling):
    """Diagnostics over every parameter that the data inform: the offsets of a
    locust for the levels that it was not tested at are draws from the prior."""
    import arviz as az

    from unwrap.circular import circular_summary

    post = idata.posterior
    b, _ = used_offsets(post, t, pooling)
    keep = {v: post[v] for v in post.data_vars
            if v != GROUP[pooling] and "__obs__" not in post[v].dims}
    data = {v: x.values for v, x in keep.items()} | {"direction_offset": b}
    s = circular_summary(az.from_dict({"posterior": data}),
                         circ_var_names=["Intercept", "direction_offset"])
    worst = s["r_hat"].astype(float).nlargest(8)
    out = {"divergences": int(idata.sample_stats.diverging.sum()), "n": len(s),
           "max_rhat": float(s["r_hat"].max()), "worst": worst.to_dict(),
           "min_ess_bulk": float(s["ess_bulk"].min()),
           "min_ess_tail": float(s["ess_tail"].min()),
           "n_failed": int(((s["r_hat"] > 1.01) | (s["ess_bulk"] < 400)
                            | (s["ess_tail"] < 400)).sum())}
    out["passed"] = out["divergences"] == 0 and out["n_failed"] == 0
    return out


def parameters(post, t, pooling):
    """Arguments of :func:`own_direction.marginal_log_lik`."""
    _, level = used_offsets(post, t, pooling)
    flat = {v: post[v].values.reshape(-1, *post[v].shape[2:])
            for v in ["Intercept", "kappa_Intercept", "kappa_1|animal_id_sigma",
                      f"{GROUP[pooling]}_kappa", *(f"kappa_{c}" for c in TERMS)]}
    kmu = flat[f"{GROUP[pooling]}_kappa"]
    kmu = kmu[:, level] if pooling == "by-order" else np.repeat(kmu.reshape(-1, 1), len(t), 1)
    eta = flat["kappa_Intercept"].reshape(-1, 1) + sum(
        flat[f"kappa_{c}"].reshape(-1, 1) * t[c].to_numpy() for c in TERMS)
    return dict(mu=np.repeat(flat["Intercept"].reshape(-1, 1), len(t), 1), eta=eta,
                sigma=flat["kappa_1|animal_id_sigma"].ravel(), kmu=kmu)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--every", type=int, default=1, help="use every k-th step of each locust")
    p.add_argument("--pooling", choices=list(GROUP), default="by-order")
    p.add_argument("--draws", type=int, default=own.SAMPLER["draws"])
    p.add_argument("--tune", type=int, default=own.SAMPLER["tune"])
    args = p.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)

    import nutpie

    from locust_marching import fit

    df = fit.load_steps()
    if args.every > 1:
        df = df[df.groupby("animal_id", observed=True).cumcount() % args.every == 0]
    t = own.locust_table(df)
    model = own_direction_model(df, args.pooling)
    pm_model = model.backend.model
    names = [v.name for v in pm_model.free_RVs] + [
        v.name for v in pm_model.deterministics
        if "__obs__" not in (pm_model.named_vars_to_dims.get(v.name) or ())]
    settings = own.SAMPLER | dict(draws=args.draws, tune=args.tune)
    idata = nutpie.sample(nutpie.compile_pymc_model(pm_model, var_names=names), seed=own.SEED,
                          progress_bar=False, save_warmup=False, **settings)
    idata = fit.uncentre_intercepts(model, idata)
    idata.to_netcdf(args.out / f"own_direction_bambi_{args.pooling}.nc")
    post = idata.posterior
    result = {"formula": FORMULA[args.pooling], "every": args.every, "sampler": settings,
              "seed": own.SEED, "gate": gate(idata, t, args.pooling)}
    print(json.dumps(result["gate"], indent=1), flush=True)
    result["summary"] = {v: own.hdi(post[v].values) for v in post.data_vars if post[v].ndim == 2}
    if args.pooling == "by-order":
        k = post[f"{GROUP['by-order']}_kappa"].values
        result["agreement_by_order"] = [own.hdi(k[..., i]) for i in range(k.shape[-1])]
    par = parameters(post, t, args.pooling)
    e, k = own.loio(own.marginal_log_lik(t, **par), post.sizes["chain"])
    m, q = own.simulate(t, **par)
    result |= {"elpd": float(e.sum()), "max_k": float(k.max()), "ppc_mean": m.tolist(),
               "ppc_90": q.tolist(), "observed_by_order": own.by_order(
                   t, t.C.to_numpy(), t.S.to_numpy()).tolist()}
    pd.DataFrame({"elpd": e, "k": k}, index=t.index).to_csv(
        args.out / f"scores_bambi_{args.pooling}.csv")
    (args.out / f"summary_bambi_{args.pooling}.json").write_text(
        json.dumps(result, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print("ELPD", round(result["elpd"], 2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
