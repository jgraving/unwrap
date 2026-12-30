"""Do sandhoppers differ in how consistent their headings are?

Rivest and Kato (2019, doi:10.1002/cjs.11520, section 6) fitted 59 sandhoppers
with five headings each. Their model has one within-individual concentration for
all individuals, and they report that the residual mean resultant lengths of the
individuals (0.40 to 0.99) vary more than it expects. This script fits, with the
same formula for the mean direction (their equation 11):

* ``constant``: their model, with one within-individual concentration;
* ``softplus``: individual-level effects on the concentration, softplus link;
* ``log``: the same with a log link.

Every individual's direction offset is integrated out of the likelihood. The
models are compared by leaving out one individual at a time (PSIS), and by the
spread of the individual residual mean resultant lengths.

``data.py`` downloads the data. Needs unwrap and pyreadr::

    python paper_figures/sandhopper/fit.py
    python paper_figures/sandhopper/fit.py --wide-priors   # twice the prior SDs of the concentration
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pymc as pm
from pytensor import tensor as pt

from unwrap.diagnostics import check_convergence
from unwrap.intervals import linear_hdi_mean
from unwrap.link.numpy import softplus
from unwrap.loo import compare_elpd, loo_group_marginal

from data import TRIALS, load, mean_direction

HERE = Path(__file__).parent
MODELS = ("constant", "softplus", "log")
SEEDS = (42, 43)
#: With target_accept=0.95, five of the six fits had 2 to 9 divergent transitions in
#: 8,000 draws (R-hat up to 1.003, bulk ESS at least 2,601), so it was raised to 0.99.
#: Those results are in ``results/target_accept_95/``.
SAMPLER = dict(tune=2000, draws=2000, chains=4, cores=4, target_accept=0.99)


def log_i0(x):
    return pt.log(pt.ive(0, x)) + x


def build(name, d, scale=1):
    """The model ``name``. ``scale`` widens the priors of the concentration."""
    n = len(d["y"])
    with pm.Model(coords={"individual": np.arange(n), "coef": np.arange(1, 7)}) as model:
        b = pm.Normal("b", 0, 1, dims="coef")
        kappa_mu = pm.HalfNormal("kappa_mu", 10)
        if name == "constant":
            kappa = pm.LogNormal("kappa", np.log(4), 1) * pt.ones(n)
        else:
            z = pm.Normal("z", 0, 1, dims="individual")
            if name == "softplus":
                eta0, sigma = pm.Normal("eta0", 4, 3 * scale), pm.HalfNormal("sigma", 3 * scale)
                kappa = pt.softplus(eta0 + sigma * z)
            else:
                eta0, sigma = (pm.Normal("eta0", np.log(4), scale),
                               pm.HalfNormal("sigma", scale))
                kappa = pt.exp(eta0 + sigma * z)
        r = d["y"] - mean_direction(b, d, pt)
        length = pt.sqrt((kappa * pt.cos(r).sum(1) + kappa_mu) ** 2
                         + (kappa * pt.sin(r).sum(1)) ** 2 + 1e-12)
        pm.Potential("headings", log_i0(length) - TRIALS * log_i0(kappa) - log_i0(kappa_mu)
                     - TRIALS * np.log(2 * np.pi))
    return model


def draws(idata, name):
    return idata.posterior[name].stack(s=("chain", "draw")).transpose("s", ...).values


def predictor(name, idata):
    """Concentration predictor of a new individual without its offset, and its link."""
    if name == "constant":
        return idata.posterior["kappa"].values, "identity"
    return idata.posterior["eta0"].values, "softplus" if name == "softplus" else "exp"


def group_loo(name, idata, d):
    b = np.moveaxis(idata.posterior["b"].transpose("chain", "draw", "coef").values, -1, 0)
    data = {k: np.broadcast_to(v, d["y"].shape).ravel() for k, v in d.items()}
    mu = mean_direction(b[..., None], data, np)
    eta, link = predictor(name, idata)
    eta = np.broadcast_to(eta[..., None], mu.shape)
    individual = np.repeat(np.arange(len(d["y"])), TRIALS)
    concentration = ({"kappa": eta} if name == "constant"
                     else {"eta": eta, "kappa_link": link, "concentration_sigma": "sigma"})
    return loo_group_marginal(idata, individual, mu=mu, y=data["y"], direction_kappa="kappa_mu",
                              **concentration)


def resultant_spread(name, idata, d, rng, n_draws=2000):
    """Mean resultant length of each individual's headings around its own mean
    (after removing the trial trend) in the data and in simulated new individuals.
    Returns posterior predictive p-values of its SD, minimum and maximum."""
    b = draws(idata, "b")
    pick = rng.choice(len(b), n_draws, replace=False)
    eta, link = predictor(name, idata)
    eta = eta.reshape(-1)[pick]
    n = len(d["y"])
    if name != "constant":
        eta = eta[:, None] + draws(idata, "sigma")[pick, None] * rng.standard_normal((n_draws, n))
        kappa = softplus(eta) if link == "softplus" else np.exp(eta)
    else:
        kappa = np.broadcast_to(eta[:, None], (n_draws, n))
    stats = {"sd": np.std, "min": np.min, "max": np.max}
    out = {k: [] for k in stats}
    for i, p in enumerate(pick):
        observed = d["y"] - mean_direction(b[p], d, np)
        simulated = rng.vonmises(0, np.maximum(kappa[i], 1e-6)[:, None], (n, TRIALS))
        lengths = [np.abs(np.exp(1j * r).mean(1)) for r in (observed, simulated)]
        for k, f in stats.items():
            out[k].append([f(r) for r in lengths])
    row = {}
    for k, pairs in out.items():
        pairs = np.array(pairs)
        row |= {f"R_{k}_observed": pairs[:, 0].mean(), f"R_{k}_simulated": pairs[:, 1].mean(),
                f"R_{k}_p": np.mean(pairs[:, 1] >= pairs[:, 0])}
    return row


def main(scale=1):
    d = load()
    fits, estimates, comparisons = [], [], []
    for seed in SEEDS:
        scores = {}
        for name in MODELS:
            with build(name, d, scale):
                idata = pm.sample(**SAMPLER, random_seed=seed, progressbar=False)
            check = check_convergence(idata, max_rhat=1.01, min_ess=400)
            scores[name] = group_loo(name, idata, d)
            fits.append({"model": name, "seed": seed, "rhat_max": check.max_rhat,
                         "rhat_param": check.max_rhat_param, "ess_bulk_min": check.min_ess_bulk,
                         "divergences": check.divergences, "passed": check.passed,
                         "pareto_k_max": scores[name].pareto_k.max(),
                         "needs_refit": len(scores[name].needs_refit),
                         **resultant_spread(name, idata, d, np.random.default_rng(seed))})
            print(fits[-1], flush=True)
            values = {f"b{i + 1}": draws(idata, "b")[:, i] for i in range(6)}
            values |= {v: draws(idata, v) for v in ("kappa_mu", "kappa", "eta0", "sigma")
                       if v in idata.posterior}
            for parameter, x in values.items():
                mean, low, high = linear_hdi_mean(x, hdi_prob=0.9)
                estimates.append({"model": name, "seed": seed, "parameter": parameter,
                                  "mean": mean, "hdi_low": low, "hdi_high": high})
            idata.to_netcdf(HERE / f"fits_{name}_{seed}_accept99_scale{scale}.nc")
        table = compare_elpd(scores, reference="constant")
        print(table.to_string(), flush=True)
        comparisons.append(table.assign(seed=seed))
    out = HERE / "results" / ("wide_priors" if scale > 1 else "main")
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(fits).round(4).to_csv(out / "fits.csv", index=False)
    pd.DataFrame(estimates).round(4).to_csv(out / "estimates.csv", index=False)
    pd.concat(comparisons).round(4).to_csv(out / "elpd.csv", index=False)


if __name__ == "__main__":
    main(scale=2 if "--wide-priors" in sys.argv else 1)
