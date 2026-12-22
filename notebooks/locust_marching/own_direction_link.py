#!/usr/bin/env python3
"""Softplus or log link in the own-direction locust model.

The density x order model of :mod:`own_direction`, with the locusts' mean
directions integrated out, has ``softplus`` on both concentrations: ``kappa``
(a locust's headings) and ``kappa_mu`` (the agreement between locusts). This
script fits it with ``exp`` for both instead and compares the two with the
same leave-one-locust-out scores. Data, sampler and seed are the same.

The coefficients are on another scale with the log link, so there are two
versions of the priors:

``matched``
    Intercepts centred on log(2), where ``kappa`` is 2 as with softplus. Every
    SD is the softplus one times ``d log(kappa) / d eta`` of softplus at
    ``kappa = 2``, ``(1 - exp(-2)) / 2 = 0.432``.
``wide``
    Intercepts centred on log(2), with the SDs of the softplus model as they
    are. A large effect on ``kappa_mu`` may lie far out in the matched prior.

    python own_direction_link.py --out DIR --prior matched
    python own_direction_link.py --out DIR --prior wide
    python own_direction_link.py --out DIR --compare SOFTPLUS.nc

``--compare`` scores a saved softplus fit (``own_direction_model(...,
integrate=True)``) and every log-link fit in ``DIR``.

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
from unwrap.bessel import log_i0

TERMS = own.RHS["Density × Order"]
MATCH = (1 - np.exp(-2.0)) / 2
#: SDs of the softplus model's priors.
SOFTPLUS_SD = {"kappa_intercept": 0.5, "kmu_intercept": 1.0, "slopes": 2.0, "sigma": 2.0}
PRIORS = {"matched": {k: MATCH * v for k, v in SOFTPLUS_SD.items()}, "wide": SOFTPLUS_SD}
#: Grid of the concentration's linear predictor: finer than the softplus one,
#: because the between-locust SD is smaller on the log scale.
LOG_GRID = np.arange(-20.0, 20.0, 0.04)
LINKS = {"softplus": (own.softplus, own.GRID), "log": (np.exp, LOG_GRID)}


def build(t, sd):
    """The integrated density x order model with ``exp`` for both links."""
    import pymc as pm
    import pytensor.tensor as pt

    X = (t[TERMS] - own.centre(t, TERMS)).to_numpy()
    n, C, S = (t[c].to_numpy(float) for c in ("n", "C", "S"))

    def logi0(x):
        return pt.log(pt.ive(0, x)) + x

    with pm.Model(coords={"locust": t.index.astype(str), "term": TERMS}) as model:
        def predictor(name):
            a = pm.Normal(f"{name}_intercept", np.log(2.0), sd[f"{name}_intercept"])
            return a + pt.dot(X, pm.Normal(f"{name}_slope", 0.0, sd["slopes"], dims="term"))

        eta = predictor("kappa")
        sigma = pm.HalfNormal("sigma", sd["sigma"])
        kappa = pt.exp(eta + sigma * pm.Normal("z", 0.0, 1.0, dims="locust"))
        kmu = pt.exp(predictor("kmu"))
        mu = pm.VonMises("mu", 0.0, 3.0)
        length = pt.sqrt((kappa * C + kmu * pt.cos(mu)) ** 2
                         + (kappa * S + kmu * pt.sin(mu)) ** 2 + 1e-12)
        pm.Potential("headings", logi0(length) - logi0(kmu)
                     - n * (logi0(kappa) + np.log(2 * np.pi)))
    return model


def gate(idata):
    from unwrap.circular import circular_summary

    s = circular_summary(idata, circ_var_names=["mu"])
    out = {"divergences": int(idata.sample_stats.diverging.sum()),
           "max_rhat": float(s["r_hat"].max()), "worst": str(s["r_hat"].idxmax()),
           "min_ess_bulk": float(s["ess_bulk"].min()), "min_ess_tail": float(s["ess_tail"].min())}
    out["passed"] = bool(out["divergences"] == 0 and out["max_rhat"] <= 1.01
                         and min(out["min_ess_bulk"], out["min_ess_tail"]) >= 400)
    return out


def parameters(post, t, link):
    """Arguments of :func:`marginal_log_lik`."""
    X = (t[TERMS] - own.centre(t, TERMS)).to_numpy()

    def predictor(name):
        slope = post[f"{name}_slope"].sel(term=TERMS).values.reshape(-1, len(TERMS))
        return post[f"{name}_intercept"].values.reshape(-1, 1) + slope @ X.T

    return dict(mu=np.repeat(post["mu"].values.reshape(-1, 1), len(t), 1),
                eta=predictor("kappa"), sigma=post["sigma"].values.ravel(),
                kmu=LINKS[link][0](predictor("kmu")))


def marginal_log_lik(t, mu, eta, sigma, kmu, link, every=1, chunk=100):
    """:func:`own_direction.marginal_log_lik` for either link: the direction
    integrated exactly, the concentration offset on a grid."""
    inverse, grid = LINKS[link]
    grid = grid[::every]
    n, C, S = (t[c].to_numpy(float) for c in ("n", "C", "S"))
    k = inverse(grid)
    base = (-np.outer(n, log_i0(k) + np.log(2 * np.pi)) + np.log(grid[1] - grid[0]))[None]
    out = np.empty((len(sigma), len(t)))
    for i in range(0, len(sigma), chunk):
        s = slice(i, i + chunk)
        m, e, q = (x[s][:, :, None] for x in (mu, eta, kmu))
        sd = sigma[s][:, None, None]
        ll = (log_i0(np.hypot(k * C[:, None] + q * np.cos(m), k * S[:, None] + q * np.sin(m)))
              - log_i0(q) + base - 0.5 * ((grid - e) / sd) ** 2 - np.log(sd)
              - 0.5 * np.log(2 * np.pi))
        top = ll.max(-1, keepdims=True)
        out[s] = np.log(np.exp(ll - top).sum(-1)) + top[..., 0]
    return out


def effects(post, t, link):
    """Mean resultant lengths at the lowest and highest level of density (at
    each order, and at the mean order) and of order (at each density, and at
    the mean density), with their paired difference, as [mean, low, high]
    (90% HDI). ``kappa`` is a typical locust's concentration."""
    from scipy.special import i0e, i1e

    centre = own.centre(t, TERMS)
    levels = {c: np.unique(t[c].round(9)) for c in ("t_density", "t_order")}
    out = {}
    for name in ("kappa", "kmu"):
        a = post[f"{name}_intercept"].values.ravel()
        b = post[f"{name}_slope"].sel(term=TERMS).values.reshape(-1, len(TERMS))

        def R(d, o):
            k = LINKS[link][0](a + b @ (np.array([d, o, d * o]) - centre.to_numpy()))
            return i1e(k) / i0e(k)

        for moved, fixed in (("t_density", "t_order"), ("t_order", "t_density")):
            rows = {}
            for label, at in [("mean", centre[fixed]), *((f"{v:.3f}", v) for v in levels[fixed])]:
                lo, hi = levels[moved][[0, -1]]
                x = [R(v, at) if moved == "t_density" else R(at, v) for v in (lo, hi)]
                rows[label] = {"lowest": own.hdi(x[0]), "highest": own.hdi(x[1]),
                               "difference": own.hdi(x[1] - x[0])}
            out[f"R_{name}, {moved[2:]} effect at each {fixed[2:]}"] = rows
    return out


def score(post, t, link):
    par = parameters(post, t, link)
    ll = marginal_log_lik(t, **par, link=link)
    some = {k: v[::200] for k, v in par.items()}
    error = float(np.abs(marginal_log_lik(t, **some, link=link, every=2) - ll[::200]).max())
    return (*own.loio(ll, post.sizes["chain"]), error)


def compare(out, softplus, t):
    import xarray as xr

    fits = {"softplus": (softplus, "softplus"),
            **{f"log, {p} priors": (out / f"own_direction_log_{p}.nc", "log") for p in PRIORS
               if (out / f"own_direction_log_{p}.nc").exists()}}
    scores, result = pd.DataFrame(index=t.index), {}
    for name, (path, link) in fits.items():
        idata = xr.open_datatree(path).load()
        post = idata.posterior
        e, k, error = score(post, t, link)
        scores[f"elpd_{name}"], scores[f"k_{name}"] = e, k
        r = {"gate": gate(idata), "elpd": float(e.sum()), "max_k": float(k.max()),
             "quadrature_error": error,
             "summary": {v: own.hdi(post[v].values) for v in post.data_vars if post[v].ndim == 2}
             | {f"{v}[{c}]": own.hdi(post[v].sel(term=c).values)
                for v in ("kappa_slope", "kmu_slope") for c in TERMS},
             "effects": effects(post, t, link)}
        if link == "log":
            d = scores[f"elpd_{name}"] - scores["elpd_softplus"]
            r["priors"] = {"intercept_mean": "log(2)", "sd": PRIORS[name.split()[1]]}
            r["minus_softplus"] = {"elpd": float(d.sum()),
                                   "se": float(np.sqrt(len(d) * d.var(ddof=1))),
                                   "locusts_better": int((d > 0).sum()), "locusts": len(d)}
            r["effects_that_change"] = changes(result["softplus"]["effects"], r["effects"])
        result[name] = r
        print(name, json.dumps({k: v for k, v in r.items() if k not in ("effects", "summary")}),
              flush=True)
    scores.to_csv(out / "scores_link.csv")
    (out / "summary_link.json").write_text(json.dumps(
        {"sampler": own.SAMPLER, "seed": own.SEED, "prior_factor_matched": MATCH,
         "models": result}, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


def changes(a, b):
    """Effects whose sign, or whether their interval excludes zero, differs."""
    def state(x):
        return np.sign(x[0]), x[1] > 0 or x[2] < 0

    return [{"effect": e, "at": at, "softplus": a[e][at]["difference"],
             "log": b[e][at]["difference"],
             "sign": bool(state(a[e][at]["difference"])[0] != state(b[e][at]["difference"])[0])}
            for e in a for at in a[e]
            if state(a[e][at]["difference"]) != state(b[e][at]["difference"])]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--prior", choices=list(PRIORS), nargs="*", default=[])
    p.add_argument("--compare", type=Path, help="the saved softplus fit")
    args = p.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)

    from locust_marching import fit

    t = own.locust_table(fit.load_steps())
    for prior in args.prior:
        idata = own.sample(build(t, PRIORS[prior]))
        idata.to_netcdf(args.out / f"own_direction_log_{prior}.nc")
        print(prior, json.dumps(gate(idata)), flush=True)
    if args.compare:
        compare(args.out, args.compare, t)
    return 0


if __name__ == "__main__":
    sys.exit(main())
