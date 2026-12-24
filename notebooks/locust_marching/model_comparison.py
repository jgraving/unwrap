"""The sampling gates and the leave-one-individual-out model comparisons."""
from __future__ import annotations

import numpy as np
import pandas as pd
import arviz as az

from unwrap.diagnostics import check_convergence, circular_summary
from unwrap.intervals import linear_hdi_mean

from .own_direction import _agreement_by_animal, _own_direction_eta, own_directions

#: Hard gates on every free parameter of every fit.
GATES = dict(max_rhat=1.01, min_ess=400, max_divergences=0)
#: The angles among the parameters, which need the circular diagnostics.
ANGLES = ("Intercept", "mu", "direction")


def sampling_gates(idata):
    """The convergence check of a fit (:func:`unwrap.diagnostics.check_convergence`)
    as a dict: the worst R-hat and ESS over every parameter and the parameters
    that hold them, the divergences, ``passed``, and in ``failed`` every
    quantity outside :data:`GATES`. The angles are :data:`ANGLES`."""
    check = check_convergence(idata, [v for v in ANGLES if v in idata.posterior], **GATES)
    return {**check.as_dict(), "failed": check.failed.to_dict("index")}


def own_direction_log_lik(idata, df, step=0.04, chunk=100):
    """Log likelihood of each animal's headings as a new animal, (draw,
    animal). The direction integrates out in closed form,

        p(y_i | mu, kappa, kappa_mu)
            = I0(|kappa (C_i, S_i) + kappa_mu (cos mu, sin mu)|)
              / ((2 pi I0(kappa))^n_i I0(kappa_mu)),

    with ``C_i`` and ``S_i`` the sums of the cosines and sines of the
    ``n_i`` headings, and the concentration offset on a grid of the linear
    predictor with spacing ``step``."""
    from unwrap.vonmises import log_i0

    g = df.assign(C=np.cos(df["y"]), S=np.sin(df["y"])).groupby("animal_id", observed=True)
    C, S = (g[c].sum().to_numpy()[:, None] for c in ("C", "S"))
    n = g.size().to_numpy(float)
    eta = _own_direction_eta(idata, df, "kappa")
    post = idata.posterior
    kmu = (_agreement_by_animal(post, df) if "agreement" in post
           else np.logaddexp(0.0, _own_direction_eta(idata, df, "kmu")))
    sigma = post["sigma"].values.ravel()
    mu = post["mu"].values.ravel() if "mu" in post else np.zeros(len(sigma))
    if sigma.min() < step:
        raise ValueError(f"the smallest between-animal SD ({sigma.min():.3g}) is below the "
                         f"grid spacing ({step:g}); pass a smaller step")
    grid = np.arange(-12.0, 12.0, step)
    k = np.exp(grid)
    base = -np.outer(n, log_i0(k) + np.log(2 * np.pi)) + np.log(step)
    out = np.empty(eta.shape)
    for i in range(0, len(eta), chunk):
        s = slice(i, i + chunk)
        m, sd, q = mu[s, None, None], sigma[s, None, None], kmu[s][:, :, None]
        ll = (log_i0(np.hypot(k * C + q * np.cos(m), k * S + q * np.sin(m))) - log_i0(q) + base
              - 0.5 * ((grid - eta[s][:, :, None]) / sd) ** 2 - np.log(sd)
              - 0.5 * np.log(2 * np.pi))
        top = ll.max(-1, keepdims=True)
        out[s] = np.log(np.exp(ll - top).sum(-1)) + top[..., 0]
    return out


def compare_versions(sampled, integrated, df, hdi_prob=0.9):
    """The sampled and the integrated fit of one own-direction model side by
    side: mean and HDI of every population parameter. ``difference`` is in
    posterior SDs of the sampled fit. ``attrs["directions"]`` is the largest
    difference between the two in the posterior mean vector of an animal's
    direction (0: identical, 2: opposite and certain)."""
    rows = {}
    for label, idata in (("sampled", sampled), ("integrated", integrated)):
        s = circular_summary(idata, var_names=[v for v in idata.posterior.data_vars
                                               if v not in ("z", "direction")],
                             circ_var_names=["mu"], hdi_prob=hdi_prob)
        rows[label] = s.iloc[:, :4].set_axis(["mean", "sd", "low", "high"], axis=1)
    out = pd.concat(rows, axis=1)
    out["difference"] = ((out[("integrated", "mean")] - out[("sampled", "mean")])
                         / out[("sampled", "sd")])
    a = sampled.posterior["direction"].values
    a = np.exp(1j * a.reshape(-1, a.shape[-1])).mean(0)
    b = np.exp(1j * own_directions(integrated, df)).mean(0)
    out.attrs["directions"] = float(np.abs(a - b).max())
    return out


def own_direction_loio(idata, df):
    """PSIS leave-one-individual-out of an own-direction model, one row per
    animal with ``elpd_i`` and ``pareto_k``."""
    from unwrap.loo import loo_pointwise

    ll = own_direction_log_lik(idata, df)
    ll = ll.reshape(idata.posterior.sizes["chain"], -1, ll.shape[1])
    tree = az.from_dict({"posterior": {"_": np.zeros(ll.shape[:2])},
                         "log_likelihood": {"animal": ll}})
    elpd_i, k, _ = loo_pointwise(tree, var_name="animal")
    ids = df.groupby("animal_id", observed=True).size().index.astype(str)
    return pd.DataFrame({"elpd_i": np.asarray(elpd_i), "pareto_k": np.asarray(k)}, index=ids)


def own_direction_comparison(fits, df, hdi_prob=0.9):
    """PSIS leave-one-individual-out of the own-direction candidates
    (``fit.fit_own_direction``), ranked by ELPD with paired differences
    across animals, and the between-animal SD ``sigma`` of the concentration
    with its HDI. Returns ``(table, results)`` with one table of
    :func:`own_direction_loio` per candidate in ``results``."""
    results = {name: own_direction_loio(idata, df) for name, idata in fits.items()}
    best = max(results, key=lambda name: results[name]["elpd_i"].sum())
    rows = []
    for name, r in results.items():
        d = (r["elpd_i"] - results[best]["elpd_i"]).to_numpy()
        sigma, low, high = linear_hdi_mean(fits[name].posterior["sigma"].values.ravel(), hdi_prob)
        rows.append({"model": name, "elpd": r["elpd_i"].sum(), "delta": d.sum(),
                     "se_delta": np.sqrt(len(d) * d.var(ddof=1)),
                     "pareto_k_max": r["pareto_k"].max(),
                     "n_k_over_0_7": int((r["pareto_k"] > 0.7).sum()),
                     "sigma": sigma, "sigma_low": low, "sigma_high": high})
    return (pd.DataFrame(rows).sort_values("elpd", ascending=False, ignore_index=True), results)


def step_comparison(scores):
    """What each model adds to the one before it. ``scores`` maps the models'
    names, in that order, to the scores of the animals (a Series by animal).
    One row per model with ``elpd``, the paired ``gain`` over the previous
    model with its standard error, and the number of animals it predicts
    ``better``."""
    rows, before = [], None
    for name, s in scores.items():
        row = {"model": name, "elpd": s.sum()}
        if before is not None:
            d = s - before.reindex(s.index)
            assert d.notna().all()
            row |= {"gain": d.sum(), "se_gain": np.sqrt(len(d) * d.var(ddof=1)),
                    "better": int((d > 0).sum()), "n": len(d)}
        rows.append(row)
        before = s
    return pd.DataFrame(rows)
