#!/usr/bin/env python3
"""The own-direction locust model as a plain Bambi formula.

:mod:`own_direction` lets the agreement between locusts vary smoothly with the
stimulus, which a Bambi formula cannot express. With the six order levels as a
factor it can: each locust has an offset for its own level, and each level has
its own von Mises concentration, so the pooling differs between levels.

    y ~ 1 + (0 + order_level | animal_id)
    kappa ~ t_density * t_order + (1 | animal_id)

That form also gives each locust an offset for each of the five levels that it
was not tested at. ``--pooling nested`` is the same model without them: one
term per level, whose group factor holds the locusts tested at that level and
puts all others in one group, ``none``, multiplied by an indicator that is 0
for them,

    y ~ 1 + (0 + is_L0 | locust_L0) + ... + (0 + is_L5 | locust_L5)

so only the six ``none`` offsets have no data instead of 5 x 444.

``--pooling shared`` uses ``(1 | animal_id)`` for the direction instead, with
one concentration for every level. Both are sampled with the direction offsets
as parameters and scored with the integrals of :mod:`own_direction`.

An intercept plus an offset for each locust mixes slowly: the intercept and the
offsets drift together, while their sums, the directions, are well determined.
With 3,000 draws the intercept misses the gate in both versions (R-hat 1.036
and bulk ESS 226 with ``shared``, 1.023 and 276 with ``nested``). ``--direct``
drops the intercept, so each group effect is a locust's direction itself, and
puts the population direction into its prior,

    y ~ 0 + (1 | animal_id),  1|animal_id ~ vonMises(mu, kappa_mu)

``shared`` estimates ``mu``. In ``nested`` the six terms cannot share an
unknown mean, so it is fixed at 0, the direction of the march (the fit with an
intercept estimates 0.022 [-0.041, 0.086]). With 3,000 draws both pass the gate
(max R-hat 1.004; min bulk ESS 1,202 and 1,050).

    python own_direction_bambi.py --out DIR
    python own_direction_bambi.py --out DIR --pooling nested
    python own_direction_bambi.py --out DIR --pooling shared
    python own_direction_bambi.py --out DIR --pooling shared --direct --draws 3000
    python own_direction_bambi.py --out DIR --pooling nested --direct --draws 3000

``--posterior FILE`` scores a saved fit of the same model instead of sampling.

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

LEVELS = [f"L{i}" for i in range(6)]
GROUP = {"by-order": "order_level|animal_id", "shared": "1|animal_id"}
NESTED = [f"is_{v}|locust_{v}" for v in LEVELS]
FORMULA = {"by-order": "y ~ 1 + (0 + order_level | animal_id)",
           "nested": "y ~ 1 + " + " + ".join(f"(0 + is_{v} | locust_{v})" for v in LEVELS),
           "shared": "y ~ 1 + (1 | animal_id)"}
TERMS = own.RHS["Density × Order"]
KMU_SD = 5.0


def with_levels(df):
    """``df`` with the order level as a factor, labelled by its position."""
    levels = np.unique(df["t_order"].round(6))
    codes = np.searchsorted(levels, df["t_order"].round(6))
    df = df.assign(order_level=pd.Categorical([f"L{c}" for c in codes]))
    for i, v in enumerate(LEVELS):
        here = codes == i
        df[f"is_{v}"] = here.astype(float)
        df[f"locust_{v}"] = pd.Categorical(
            np.where(here, df["animal_id"].astype(str), "none"))
    return df


def formula(pooling, direct=False):
    """Formula of the direction; ``direct`` leaves out the intercept."""
    return FORMULA[pooling].replace("y ~ 1 +", "y ~ 0 +") if direct else FORMULA[pooling]


def direction_prior(pooling, direct=False):
    """Prior of the group effects: offsets around 0, or with ``direct`` the
    directions around the population direction."""
    mu = bmb.Prior("VonMises", mu=0.0, kappa=3.0) if direct and pooling == "shared" else 0.0
    return bmb.Prior("VonMises", mu=mu, kappa=bmb.Prior("HalfNormal", sigma=KMU_SD))


def own_direction_model(df, pooling="by-order", direct=False):
    groups = NESTED if pooling == "nested" else [GROUP[pooling]]
    common = {} if direct else {"Intercept": bmb.Prior("VonMises", mu=0.0, kappa=3.0)}
    model = bmb.Model(
        bmb.Formula(formula(pooling, direct), "kappa ~ t_density * t_order + (1 | animal_id)"),
        with_levels(df),
        family="vonmises",
        link={"mu": "identity", "kappa": BAMBI_LINKS["softplus"]},
        priors={
            **common,
            **{g: direction_prior(pooling, direct) for g in groups},
            "kappa": {
                "Intercept": bmb.Prior("Normal", mu=inverse_softplus(2.0), sigma=0.5),
                **{t: bmb.Prior("Normal", mu=0.0, sigma=SLOPE_PRIORS[t][1]) for t in TERMS},
                "1|animal_id": bmb.Prior(
                    "Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=SIGMA_PRIOR),
                    noncentered=True),
            },
        },
        categorical=["animal_id", *(f"locust_{v}" for v in LEVELS)],
        center_predictors=True,
        noncentered=False,  # Bambi has no non-centred form of a von Mises prior
        dropna=True,
    )
    model.build()
    return model


def used_offsets(post, t, pooling):
    """The direction offsets that have data, (chain, draw, locust), and the
    order-level index of each locust."""
    level = np.unique(t["t_order"].round(6), return_inverse=True)[1]
    if pooling == "nested":
        out = None
        for i, v in enumerate(LEVELS):
            b = post[NESTED[i]].transpose("chain", "draw", ...)
            b = b.transpose(..., f"locust_{v}__factor_dim").values.reshape(
                *b.shape[:2], -1, b.sizes[f"locust_{v}__factor_dim"])[:, :, 0]
            ids = post[f"locust_{v}__factor_dim"].to_index().astype(str)
            row = ids.get_indexer(t.index.astype(str)[level == i])
            assert (row >= 0).all()
            out = np.empty((*b.shape[:2], len(t))) if out is None else out
            out[:, :, level == i] = b[:, :, row]
        return out, level
    name = GROUP[pooling]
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
            if v not in (NESTED if pooling == "nested" else [GROUP[pooling]])
            and "__obs__" not in post[v].dims}
    effect = "direction_offset" if "Intercept" in post else "direction"
    data = {v: x.values for v, x in keep.items()} | {effect: b}
    s = circular_summary(az.from_dict({"posterior": data}), circ_var_names=[
        v for v in ("Intercept", f"{GROUP['shared']}_mu", effect) if v in data])
    worst = s["r_hat"].astype(float).nlargest(8)
    out = {"divergences": int(idata.sample_stats.diverging.sum()), "n": len(s),
           "max_rhat": float(s["r_hat"].max()), "worst": worst.to_dict(),
           "min_ess_bulk": float(s["ess_bulk"].min()),
           "min_ess_tail": float(s["ess_tail"].min()),
           "n_failed": int(((s["r_hat"] > 1.01) | (s["ess_bulk"] < 400)
                            | (s["ess_tail"] < 400)).sum())}
    out["passed"] = out["divergences"] == 0 and out["n_failed"] == 0
    return out


def agreement(post, pooling):
    """The concentration(s) of the direction offsets, (draw,) or (draw, level)."""
    if pooling == "nested":
        return np.stack([post[f"{g}_kappa"].values.ravel() for g in NESTED], -1)
    k = post[f"{GROUP[pooling]}_kappa"].values
    return k.reshape(-1, *k.shape[2:])


def population_direction(post):
    """Draws of the population direction: the intercept, the mean of the
    directions, or 0 where it is fixed."""
    for v in ("Intercept", f"{GROUP['shared']}_mu"):
        if v in post:
            return post[v].values.ravel()
    return np.zeros(post.sizes["chain"] * post.sizes["draw"])


def parameters(post, t, pooling):
    """Arguments of :func:`own_direction.marginal_log_lik`."""
    _, level = used_offsets(post, t, pooling)
    flat = {v: post[v].values.reshape(-1, *post[v].shape[2:])
            for v in ["kappa_Intercept", "kappa_1|animal_id_sigma",
                      *(f"kappa_{c}" for c in TERMS)]}
    kmu = agreement(post, pooling)
    kmu = kmu[:, level] if pooling != "shared" else np.repeat(kmu.reshape(-1, 1), len(t), 1)
    eta = flat["kappa_Intercept"].reshape(-1, 1) + sum(
        flat[f"kappa_{c}"].reshape(-1, 1) * t[c].to_numpy() for c in TERMS)
    return dict(mu=np.repeat(population_direction(post).reshape(-1, 1), len(t), 1), eta=eta,
                sigma=flat["kappa_1|animal_id_sigma"].ravel(), kmu=kmu)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--every", type=int, default=1, help="use every k-th step of each locust")
    p.add_argument("--pooling", choices=list(FORMULA), default="by-order")
    p.add_argument("--direct", action="store_true",
                   help="no intercept: the group effects are the directions themselves")
    p.add_argument("--posterior", type=Path, help="score this saved fit instead of sampling")
    p.add_argument("--draws", type=int, default=own.SAMPLER["draws"])
    p.add_argument("--tune", type=int, default=own.SAMPLER["tune"])
    args = p.parse_args(argv)
    if args.direct and args.pooling == "by-order":
        p.error("--direct needs --pooling shared or nested")
    tag = args.pooling + ("_direct" if args.direct else "")
    args.out.mkdir(parents=True, exist_ok=True)

    from locust_marching import fit

    df = fit.load_steps()
    if args.every > 1:
        df = df[df.groupby("animal_id", observed=True).cumcount() % args.every == 0]
    t = own.locust_table(df)
    settings = own.SAMPLER | dict(draws=args.draws, tune=args.tune)
    if args.posterior:
        import xarray as xr

        idata = xr.open_datatree(args.posterior).load()
        if idata.posterior.sizes["draw"] != args.draws:
            p.error(f"{args.posterior} has {idata.posterior.sizes['draw']} draws per chain")
    else:
        import nutpie

        model = own_direction_model(df, args.pooling, args.direct)
        pm_model = model.backend.model
        names = [v.name for v in pm_model.free_RVs] + [
            v.name for v in pm_model.deterministics
            if "__obs__" not in (pm_model.named_vars_to_dims.get(v.name) or ())]
        idata = nutpie.sample(nutpie.compile_pymc_model(pm_model, var_names=names),
                              seed=own.SEED, progress_bar=False, save_warmup=False, **settings)
        idata = fit.uncentre_intercepts(model, idata)
        idata.to_netcdf(args.out / f"own_direction_bambi_{tag}.nc")
    post = idata.posterior
    result = {"formula": formula(args.pooling, args.direct), "every": args.every, "sampler": settings,
              "seed": own.SEED, "gate": gate(idata, t, args.pooling)}
    print(json.dumps(result["gate"], indent=1), flush=True)
    result["summary"] = {v: own.hdi(post[v].values) for v in post.data_vars if post[v].ndim == 2}
    if args.pooling != "shared":
        k = agreement(post, args.pooling)
        result["agreement_by_order"] = [own.hdi(k[:, i]) for i in range(k.shape[-1])]
    par = parameters(post, t, args.pooling)
    e, k = own.loio(own.marginal_log_lik(t, **par), post.sizes["chain"])
    m, q = own.simulate(t, **par)
    result |= {"elpd": float(e.sum()), "max_k": float(k.max()), "ppc_mean": m.tolist(),
               "ppc_90": q.tolist(), "observed_by_order": own.by_order(
                   t, t.C.to_numpy(), t.S.to_numpy()).tolist()}
    pd.DataFrame({"elpd": e, "k": k}, index=t.index).to_csv(
        args.out / f"scores_bambi_{tag}.csv")
    (args.out / f"summary_bambi_{tag}.json").write_text(
        json.dumps(result, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print("ELPD", round(result["elpd"], 2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
