#!/usr/bin/env python3
"""The locust order--density models with a direction of its own for each locust.

The study's models (:mod:`models`) give every locust under the same stimulus
the same mean direction, so a locust that walks straight, but not with the
march, can only be described by a low concentration. Here locust ``i`` has

    y_it ~ vonMises(mu + b_i, kappa_i)
    b_i  ~ vonMises(0, kappa_mu(x_i))
    kappa_i = softplus(eta(x_i) + u_i),  u_i ~ Normal(0, sigma)
    kappa_mu(x_i) = softplus(zeta(x_i))

``kappa_i`` is how consistently a locust keeps its own direction, and
``kappa_mu`` how closely the locusts' own directions agree. Both depend on the
same stimulus terms, with the five right-hand sides of the study. The
population direction ``mu`` is one constant: headings are measured from the
march direction, so a slope there would mean that a stronger stimulus turns
locusts consistently to one side of the march. ``--mu-terms`` adds those
slopes, as in the study's current models, to check that they do not matter.

The direction offsets ``b_i`` integrate out exactly: with ``C_i`` and ``S_i``
the sums of the cosines and sines of locust ``i``'s ``n_i`` headings,

    p(y_i | mu, kappa, kappa_mu)
        = I0(z_i) / ((2 pi I0(kappa))^n_i I0(kappa_mu)),
    z_i = |kappa (C_i, S_i) + kappa_mu (cos mu, sin mu)|,

so the sampler sees one term per locust. Leave-one-locust-out scores integrate
``u_i`` as well, on a grid.

    python own_direction.py --out DIR              # fit, score and summarise
    python own_direction.py --out DIR --every 2    # on every second step
    python own_direction.py --out DIR --kmu-scale 2   # wider agreement priors
    python own_direction.py --out DIR --mu-terms      # stimulus terms on the direction too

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

from unwrap.bessel import log_i0
from unwrap.link import inverse_softplus

SEED = 123
RHS = {
    "Intercept-only": [],
    "Density": ["t_density"],
    "Order": ["t_order"],
    "Density + Order": ["t_density", "t_order"],
    "Density × Order": ["t_density", "t_order", "t_density:t_order"],
}
SAMPLER = dict(draws=1000, tune=2000, chains=4, target_accept=0.9, adaptation="low_rank")
MU_SD = {"t_density": 0.5 * np.pi, "t_order": 0.5 * np.pi, "t_density:t_order": 0.25 * np.pi}
KAPPA_SD = 2.0
SIGMA_SD = 2.0
GRID = np.arange(-15.0, 60.0, 0.125)  # of the concentration's linear predictor


def softplus(x):
    return np.logaddexp(0.0, x)


def locust_table(df):
    """One row per locust: its stimulus and the sums its likelihood needs."""
    g = df.assign(C=np.cos(df["y"]), S=np.sin(df["y"])).groupby("animal_id", observed=True)
    t = g.agg(n=("y", "size"), C=("C", "sum"), S=("S", "sum"),
              t_density=("t_density", "first"), t_order=("t_order", "first"))
    t["t_density:t_order"] = t["t_density"] * t["t_order"]
    return t


def build(t, terms, *, kmu_scale=1.0, mu_terms=False):
    import pymc as pm
    import pytensor.tensor as pt

    def lp(name, prior, sds, terms=terms):
        a = prior(f"{name}_intercept")
        if not terms:
            return a * pt.ones(len(t))
        b = pt.stack([pm.Normal(f"{name}_{c}", 0.0, sds[c]) for c in terms])
        return a + pt.dot(X, b)

    def logi0(x):
        return pt.log(pt.ive(0, x)) + x

    # centred predictors, weighted by steps as in the study's step-level models
    X = (t[terms] - centre(t, terms)).to_numpy() if terms else None
    n, C, S = (t[c].to_numpy(float) for c in ("n", "C", "S"))
    with pm.Model() as model:
        mu = lp("mu", lambda k: pm.VonMises(k, 0.0, 3.0), MU_SD,
                terms if mu_terms else [])
        eta = lp("kappa", lambda k: pm.Normal(k, inverse_softplus(2.0), 0.5),
                 dict.fromkeys(MU_SD, KAPPA_SD))
        zeta = lp("kmu", lambda k: pm.Normal(k, inverse_softplus(2.0), 1.0 * kmu_scale),
                  dict.fromkeys(MU_SD, KAPPA_SD * kmu_scale))
        sigma = pm.HalfNormal("sigma", SIGMA_SD)
        u = pm.Normal("u_raw", 0.0, 1.0, shape=len(t)) * sigma
        kappa, kmu = pt.softplus(eta + u), pt.softplus(zeta)
        z = pt.sqrt((kappa * C + kmu * pt.cos(mu)) ** 2
                    + (kappa * S + kmu * pt.sin(mu)) ** 2 + 1e-12)
        pm.Potential("headings", pt.sum(
            logi0(z) - logi0(kmu) - n * (logi0(kappa) + np.log(2 * np.pi))))
    return model


def centre(t, terms):
    return pd.Series({c: np.average(t[c], weights=t["n"]) for c in terms}, dtype=float)


def sample(model, seed=SEED):
    import nutpie

    return nutpie.sample(nutpie.compile_pymc_model(model), seed=seed, progress_bar=False,
                         save_warmup=False, **SAMPLER)


def gate(idata):
    """Divergences, max R-hat and min ESS over every parameter."""
    from unwrap.circular import circular_summary

    s = circular_summary(idata, circ_var_names=["mu_intercept"])
    out = {"divergences": int(idata.sample_stats.diverging.sum()),
           "max_rhat": float(s["r_hat"].max()), "worst": str(s["r_hat"].idxmax()),
           "min_ess_bulk": float(s["ess_bulk"].min()), "min_ess_tail": float(s["ess_tail"].min())}
    out["passed"] = bool(out["divergences"] == 0 and out["max_rhat"] <= 1.01
                         and min(out["min_ess_bulk"], out["min_ess_tail"]) >= 400)
    return out


def predictors(post, t, terms, name):
    """Linear predictor ``name`` per draw and locust, without the offsets."""
    a = post[f"{name}_intercept"].values.reshape(-1, 1)
    X = (t[terms] - centre(t, terms)) if terms else None
    return a + sum((post[f"{name}_{c}"].values.reshape(-1, 1) * X[c].to_numpy() for c in terms),
                   np.zeros((1, len(t))))


def marginal_log_lik(t, mu, eta, sigma, kmu=None, grid=GRID, chunk=100):
    """Log likelihood of each locust's headings, (draw, locust), with its
    direction offset integrated exactly (``kmu=None``: no offset) and its
    concentration offset on ``grid``."""
    n, C, S = (t[c].to_numpy(float) for c in ("n", "C", "S"))
    k = softplus(grid)
    # log I0(k)^-n (2 pi)^-n per locust and node, and the trapezoid weight
    base = (-np.outer(n, log_i0(k) + np.log(2 * np.pi)) + np.log(grid[1] - grid[0]))[None]
    out = np.empty((len(sigma), len(t)))
    for i in range(0, len(sigma), chunk):
        s = slice(i, i + chunk)
        m, e = mu[s][:, :, None], eta[s][:, :, None]
        sd = sigma[s][:, None, None]
        if kmu is None:
            ll = k * (C[:, None] * np.cos(m) + S[:, None] * np.sin(m))
        else:
            q = kmu[s][:, :, None]
            ll = log_i0(np.hypot(k * C[:, None] + q * np.cos(m),
                                 k * S[:, None] + q * np.sin(m))) - log_i0(q)
        ll = ll + base - 0.5 * ((grid - e) / sd) ** 2 - np.log(sd) - 0.5 * np.log(2 * np.pi)
        top = ll.max(-1, keepdims=True)
        out[s] = np.log(np.exp(ll - top).sum(-1)) + top[..., 0]
    return out


def loio(log_lik, chains):
    """PSIS leave-one-locust-out scores and Pareto k from ``log_lik``."""
    import arviz as az

    from unwrap.inference import loo_pointwise

    ll = log_lik.reshape(chains, -1, log_lik.shape[-1])
    tmp = az.from_dict({"posterior": {"_": np.zeros(ll.shape[:2])},
                        "log_likelihood": {"locust": ll}})
    elpd_i, k, _ = loo_pointwise(tmp, var_name="locust")
    return np.asarray(elpd_i), np.asarray(k)


def simulate(t, mu, eta, sigma, kmu=None, n_rep=400, seed=SEED):
    """Replicated new locusts: by order, the median mean resultant length of a
    locust's headings and the share with a mean heading within 45 degrees."""
    rng = np.random.default_rng(seed)
    rows = []
    n = t["n"].to_numpy()
    who = np.repeat(np.arange(len(t)), n)
    for s in rng.choice(len(sigma), n_rep, replace=n_rep > len(sigma)):
        kappa = softplus(eta[s] + sigma[s] * rng.standard_normal(len(t)))
        b = 0.0 if kmu is None else rng.vonmises(0.0, kmu[s])
        y = rng.vonmises((mu[s] + b)[who], kappa[who])
        rows.append(by_order(t, np.bincount(who, np.cos(y)), np.bincount(who, np.sin(y))))
    a = np.stack(rows)
    return a.mean(0), np.quantile(a, [0.05, 0.95], axis=0)


def by_order(t, C, S):
    R = np.hypot(C, S) / t["n"].to_numpy()
    near = np.abs(np.arctan2(S, C)) <= np.pi / 4
    order = t["t_order"].round(6).to_numpy()
    return np.array([[np.median(R[order == o]), near[order == o].mean()]
                     for o in np.unique(order)])


def hdi(x, prob=0.9):
    x = np.sort(np.ravel(x))
    m = int(np.floor(prob * len(x)))
    i = np.argmin(x[m:] - x[:-m])
    return [float(np.mean(x)), float(x[i]), float(x[i + m])]


def summarise(post, t, terms):
    """Coefficients, and by order level (at the mean density) the consistency
    of a typical locust and the agreement between locusts as mean resultant
    lengths."""
    from scipy.special import i0e, i1e

    out = {v: hdi(post[v].values) for v in post.data_vars if post[v].ndim == 2}
    if terms:
        c = centre(t, terms)
        levels = np.unique(t["t_order"])
        d = np.average(t["t_density"], weights=t["n"])
        for name in ("kappa", "kmu"):
            rows = []
            for o in levels:
                x = {"t_density": d, "t_order": o, "t_density:t_order": d * o}
                k = softplus(post[f"{name}_intercept"].values.ravel()
                             + sum(post[f"{name}_{v}"].values.ravel() * (x[v] - c[v])
                                   for v in terms))
                rows.append(hdi(i1e(k) / i0e(k)))
            out[f"R_{name}_by_order"] = rows
    return out


def current_model(t, df):
    """The study's pinned density x order fit as arguments of
    :func:`marginal_log_lik` (it has no direction offsets)."""
    from locust_marching import fit

    post = fit.load_pinned(fit.FINAL, meta=fit.final_meta(), data=df[fit.FIT_COLUMNS]).posterior
    x = t[RHS["Density × Order"]]

    def lin(prefix):
        return (post[f"{prefix}Intercept"].values.reshape(-1, 1)
                + sum(post[f"{prefix}{c}"].values.reshape(-1, 1) * x[c].to_numpy() for c in x))

    return dict(mu=lin(""), eta=lin("kappa_"),
                sigma=post["kappa_1|animal_id_sigma"].values.ravel())


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--every", type=int, default=1, help="use every k-th step of each locust")
    p.add_argument("--kmu-scale", type=float, default=1.0,
                   help="multiply the prior SDs of the agreement between locusts")
    p.add_argument("--mu-terms", action="store_true",
                   help="also put the stimulus terms on the population direction")
    p.add_argument("--only", nargs="+", choices=list(RHS), default=list(RHS))
    args = p.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)

    from locust_marching import fit

    df = fit.load_steps()
    if args.every > 1:
        df = df[df.groupby("animal_id", observed=True).cumcount() % args.every == 0]
    t = locust_table(df)
    print(f"{len(t)} locusts, {int(t.n.sum())} headings")
    result = {"every": args.every, "kmu_scale": args.kmu_scale, "mu_terms": args.mu_terms, "sampler": SAMPLER, "seed": SEED,
              "observed_by_order": by_order(t, t.C.to_numpy(), t.S.to_numpy()).tolist(),
              "models": {}}
    # the locusts' mean headings, pooled within each order level (degrees, and
    # their resultant length): near 0 degrees if the stimulus does not turn them
    z = np.exp(1j * np.arctan2(t.S, t.C)).groupby(t.t_order.round(6)).mean()
    result["observed_direction_by_order"] = [[float(np.degrees(np.angle(v))), float(abs(v))]
                                             for v in z]
    scores = pd.DataFrame({c: t[c] for c in ("n", "t_density", "t_order")})
    if args.every == 1:
        cur = current_model(t, df)
        e, k = loio(marginal_log_lik(t, **cur), 4)
        scores["elpd_current"], scores["k_current"] = e, k
        m, q = simulate(t, **cur)
        result["current"] = {"elpd": float(e.sum()), "max_k": float(k.max()),
                             "ppc_mean": m.tolist(), "ppc_90": q.tolist()}
        print("current model, density x order: ELPD", round(e.sum(), 2))
    for name in args.only:
        terms = RHS[name]
        idata = sample(build(t, terms, kmu_scale=args.kmu_scale,
                             mu_terms=args.mu_terms))
        post = idata.posterior
        g = gate(idata)
        par = dict(mu=predictors(post, t, terms if args.mu_terms else [], "mu"),
                   eta=predictors(post, t, terms, "kappa"),
                   sigma=post["sigma"].values.ravel(),
                   kmu=softplus(predictors(post, t, terms, "kmu")))
        ll = marginal_log_lik(t, **par)
        # quadrature check: every second node must give the same answer
        some = {a: v[::200] for a, v in par.items()}
        err = float(np.abs(marginal_log_lik(t, **some, grid=GRID[::2]) - ll[::200]).max())
        e, k = loio(ll, post.sizes["chain"])
        scores[f"elpd_{name}"], scores[f"k_{name}"] = e, k
        m, q = simulate(t, **par)
        stem = name.replace(" ", "").replace("×", "x").replace("+", "p").lower()
        idata.to_netcdf(args.out / f"own_direction_{stem}.nc")
        result["models"][name] = {
            "gate": g, "elpd": float(e.sum()), "max_k": float(k.max()),
            "n_k_over_0_7": int((k > 0.7).sum()), "quadrature_error": err,
            "summary": summarise(post, t, terms), "ppc_mean": m.tolist(), "ppc_90": q.tolist()}
        print(name, json.dumps(g), "ELPD", round(e.sum(), 2), "quadrature error", err, flush=True)
    cols = [c for c in scores if c.startswith("elpd_")]
    result["differences"] = {
        f"{a[5:]} minus {b[5:]}": [float((scores[a] - scores[b]).sum()),
                                   float(np.sqrt(len(t) * (scores[a] - scores[b]).var(ddof=1)))]
        for i, a in enumerate(cols) for b in cols[:i]}
    scores.to_csv(args.out / "scores.csv")
    (args.out / "summary.json").write_text(json.dumps(result, indent=1, ensure_ascii=False) + "\n",
                                           encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
