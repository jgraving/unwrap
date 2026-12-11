"""Simulation recovery check for the paper's main model forms.

Simulates headings with known parameters, fits them with the same model
forms as the case studies, and records (a) whether the 90% highest-density
intervals cover the true values, with the bias of the posterior means, and
(b) whether PSIS leave-one-individual-out (LOIO) cross-validation ranks the
data-generating model first among the candidates.

Two studies:

* ``glmm``: hierarchical von Mises GLM in Bambi. Identity mean link,
  softplus concentration link, a between-individual covariate ``x`` on
  either, and a random intercept per individual on the concentration
  linear predictor (the locust order-density model form). Four candidates
  (intercept-only, ``x`` on the mean, ``x`` on the concentration, ``x`` on
  both); data are simulated from each candidate in turn, every candidate is
  fitted to every dataset, and LOIO integrates each held-out individual's
  random intercept out (``unwrap.inference.loo_group_marginal``).
* ``mixture``: von Mises-Uniform mixture (the bat model form) in PyMC,
  against a single von Mises. Data are simulated from each; LOIO scores
  each individual's headings jointly.

Usage::

    python notebooks/simulation_recovery.py run --study glmm --reps 30 --out DIR
    python notebooks/simulation_recovery.py run --study mixture --reps 100 --out DIR

Each replicate writes one JSON file to ``DIR``, so a run can be split across
machines (``--start``) and resumed; ``simulation_recovery_figure.py`` reads
the JSON files.
"""
from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd

SEED = 20261210

# ----------------------------------------------------------------------
# Hierarchical von Mises GLM
# ----------------------------------------------------------------------
#: Design: individuals, headings per individual. The covariate is constant
#: within an individual (like order or density in the locust study), so its
#: effects are estimated between individuals.
N_IND, N_PER = 40, 15

#: True values. The mean intercept (2.8 rad, 160 deg) puts the headings
#: across the +-pi seam, so recovery does not rely on an origin far from it.
TRUE_GLMM = {
    "Intercept": 2.8,           # mean direction at x = 0 (rad)
    "x": 0.6,                   # mean-direction slope (rad per unit x)
    "kappa_Intercept": 1.5,     # concentration linear predictor at x = 0 (kappa = softplus(1.5) = 1.70)
    "kappa_x": 1.0,             # concentration slope (pre-softplus scale)
    "kappa_1|ind_sigma": 0.6,   # SD of the individual concentration intercepts
}

#: Candidates: which terms carry x. The name of the data-generating model
#: sets the truth to zero for the terms it lacks.
GLMM_MODELS = {
    "Intercept-only": (False, False),
    "x on mean": (True, False),
    "x on concentration": (False, True),
    "x on both": (True, True),
}


def softplus(x):
    return np.logaddexp(0.0, x)


def simulate_glmm(truth_model, rng):
    on_mu, on_k = GLMM_MODELS[truth_model]
    x_ind = np.linspace(-1.0, 1.0, N_IND)
    rng.shuffle(x_ind)
    u = rng.normal(0.0, TRUE_GLMM["kappa_1|ind_sigma"], N_IND)
    ind = np.repeat(np.arange(N_IND), N_PER)
    x = x_ind[ind]
    mu = TRUE_GLMM["Intercept"] + (TRUE_GLMM["x"] * x if on_mu else 0.0)
    eta = TRUE_GLMM["kappa_Intercept"] + (TRUE_GLMM["kappa_x"] * x if on_k else 0.0) + u[ind]
    y = rng.vonmises(mu, softplus(eta))
    df = pd.DataFrame({"y": y, "x": x, "ind": pd.Categorical([f"i{j:02d}" for j in ind])})
    truth = {k: v for k, v in TRUE_GLMM.items()}
    if not on_mu:
        truth["x"] = 0.0
    if not on_k:
        truth["kappa_x"] = 0.0
    truth["u"] = u.tolist()
    return df, truth


def glmm_model(df, name):
    import bambi as bmb
    from unwrap.link.bambi import LINKS as BAMBI_LINKS
    from unwrap.prior import CircularUniformPrior

    on_mu, on_k = GLMM_MODELS[name]
    rhs_mu = "x" if on_mu else "1"
    rhs_k = ("x + " if on_k else "") + "(1 | ind)"
    priors = {
        "Intercept": CircularUniformPrior(),
        "kappa": {
            "Intercept": bmb.Prior("Normal", mu=0.0, sigma=1.5),
            "1|ind": bmb.Prior("Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=1.0)),
        },
    }
    if on_mu:
        priors["x"] = bmb.Prior("Normal", mu=0.0, sigma=0.5 * np.pi)
    if on_k:
        priors["kappa"]["x"] = bmb.Prior("Normal", mu=0.0, sigma=1.0)
    model = bmb.Model(
        formula=bmb.Formula(f"y ~ {rhs_mu}", f"kappa ~ {rhs_k}"),
        data=df, family="vonmises", priors=priors,
        link={"mu": "identity", "kappa": BAMBI_LINKS["softplus"]},
        center_predictors=False, categorical="ind",
    )
    model.build()
    return model


SAMPLER = dict(draws=1000, tune=1000, chains=4, target_accept=0.9)


def sample_nutpie(pm_model, seed):
    import nutpie

    keep = [v.name for v in pm_model.free_RVs]
    keep += [v.name for v in pm_model.deterministics
             if not any(str(d).startswith("__obs__")
                        for d in pm_model.named_vars_to_dims.get(v.name, ()))]
    compiled = nutpie.compile_pymc_model(pm_model, var_names=keep)
    return nutpie.sample(compiled, seed=seed, cores=int(os.environ.get("SIM_CORES", 4)),
                         progress_bar=False, **SAMPLER)


def gates(idata, circular=()):
    """Worst R-hat and bulk/tail ESS over the free parameters (circular
    R-hat/ESS for the angular ones), and the divergence count."""
    import arviz as az
    from unwrap.circular import circular_ess, circular_rhat

    rh, eb, et = [], [], []
    for v in idata.posterior.data_vars:
        da = idata.posterior[v]
        if any(d.startswith("__obs__") for d in da.dims):
            continue
        x = da.values.reshape(da.sizes["chain"], da.sizes["draw"], -1)
        for j in range(x.shape[2]):
            xj = x[..., j]
            if v in circular:
                rh.append(float(circular_rhat(xj)))
                eb.append(float(circular_ess(xj, method="bulk")))
                et.append(float(circular_ess(xj, method="tail")))
            else:
                rh.append(float(az.rhat(xj)))
                eb.append(float(az.ess(xj, method="bulk")))
                et.append(min(float(az.ess(xj, method="quantile", prob=q))
                              for q in (0.05, 0.95)))
    return {"max_rhat": max(rh), "min_ess_bulk": min(eb), "min_ess_tail": min(et),
            "divergences": int(idata.sample_stats.diverging.sum())}


def summarise(draws, true, angular=False, prob=0.9):
    """Posterior mean, 90% HDI, coverage and error of one scalar parameter."""
    from unwrap.circular import circ_hdi, circ_mean, wrap_pi

    d = np.asarray(draws, float).ravel()
    if angular:
        m = float(wrap_pi(circ_mean(d)))
        lo, hi = circ_hdi(d, prob=prob)
        err = float(wrap_pi(m - true))      # signed circular error
        # covered if the true value lies on the arc from lo to hi
        covered = bool(((true - lo) % (2 * np.pi)) <= ((hi - lo) % (2 * np.pi)))
    else:
        import arviz as az
        m = float(d.mean())
        lo, hi = (float(v) for v in np.ravel(az.hdi(d, prob=prob)))
        err = m - true
        covered = bool(lo <= true <= hi)
    return {"mean": m, "lo": lo, "hi": hi, "true": float(true), "error": err,
            "covered": covered}


def glmm_loio(model, idata, df):
    from unwrap.inference import loo_group_marginal

    ids = df["ind"].astype(str).to_numpy()
    pred = model.predict(idata, kind="response_params", include_group_specific=False,
                         inplace=False)
    return loo_group_marginal(
        idata, ids, mu=pred.posterior["mu"].values, kappa=pred.posterior["kappa"].values,
        y=df["y"].to_numpy(), concentration_sigma="kappa_1|ind_sigma")


def run_glmm_rep(truth_model, rep, seed):
    from unwrap.inference import compare_group_loo

    rng = np.random.default_rng(seed)
    df, truth = simulate_glmm(truth_model, rng)
    out = {"study": "glmm", "truth_model": truth_model, "rep": rep, "seed": seed,
           "truth": truth, "fits": {}, "params": {}}
    results = {}
    for k, name in enumerate(GLMM_MODELS):
        t0 = time.time()
        model = glmm_model(df, name)
        idata = sample_nutpie(model.backend.model, seed + 1 + k)
        g = gates(idata, circular=("Intercept",))
        results[name] = glmm_loio(model, idata, df)
        g["seconds"] = time.time() - t0
        g["k_over_0.7"] = int(np.sum(results[name].pareto_k > 0.7))
        out["fits"][name] = g
        if name == truth_model:
            post = idata.posterior
            par = {}
            for p in ("Intercept", "x", "kappa_Intercept", "kappa_x", "kappa_1|ind_sigma"):
                if p in post:
                    par[p] = summarise(post[p].values, truth[p], angular=(p == "Intercept"))
            # Individual concentration intercepts: pooled coverage across individuals.
            u_post = post["kappa_1|ind"].values.reshape(-1, N_IND)
            levels = list(post["kappa_1|ind"].coords[post["kappa_1|ind"].dims[-1]].values)
            order = [int(str(lv)[1:]) for lv in levels]
            u_true = np.asarray(truth["u"])[order]
            cov = [summarise(u_post[:, j], u_true[j])["covered"] for j in range(N_IND)]
            par["u_coverage"] = float(np.mean(cov))
            out["params"] = par
    table = compare_group_loo(results)
    out["loio"] = table.to_dict(orient="records")
    return out


# ----------------------------------------------------------------------
# von Mises-Uniform mixture
# ----------------------------------------------------------------------
N_IND_MIX, N_PER_MIX = 30, 20
TRUE_MIX = {"mu": -2.5, "kappa": 4.0, "w": 0.6}
MIX_MODELS = ("von Mises", "von Mises-Uniform")
LOG_UNIF = -np.log(2 * np.pi)


def simulate_mixture(truth_model, rng):
    n = N_IND_MIX * N_PER_MIX
    w = TRUE_MIX["w"] if truth_model == "von Mises-Uniform" else 1.0
    directed = rng.random(n) < w
    y = np.where(directed, rng.vonmises(TRUE_MIX["mu"], TRUE_MIX["kappa"], n),
                 rng.uniform(-np.pi, np.pi, n))
    ind = np.repeat(np.arange(N_IND_MIX), N_PER_MIX)
    truth = dict(TRUE_MIX, w=w)
    return pd.DataFrame({"y": y, "ind": [f"i{j:02d}" for j in ind]}), truth


def mixture_model(y, name):
    import pymc as pm
    import pytensor.tensor as pt
    from unwrap.distributions import CircularUniform
    from unwrap.link.pymc import softplus as pt_softplus

    with pm.Model() as m:
        mu = CircularUniform("mu")
        eta = pm.Normal("kappa_eta", 0.0, 1.5)
        kappa = pm.Deterministic("kappa", pt_softplus(eta))
        if name == "von Mises":
            pm.VonMises("y", mu=mu, kappa=kappa, observed=y)
        else:
            w = pm.Beta("w", 2.0, 2.0)

            def logp(value, mu, kappa, w):
                lvm = pm.logp(pm.VonMises.dist(mu=mu, kappa=kappa), value)
                return pt.logaddexp(pt.log(w) + lvm, pt.log1p(-w) + LOG_UNIF)

            pm.CustomDist("y", mu, kappa, w, logp=logp, observed=y)
    return m


def mixture_loglik(post, y, name):
    from scipy.special import i0e

    mu = post["mu"].values.reshape(-1, 1)
    kappa = post["kappa"].values.reshape(-1, 1)
    lvm = kappa * (np.cos(y[None] - mu) - 1.0) - np.log(2 * np.pi * i0e(kappa))
    if name == "von Mises":
        return lvm
    w = post["w"].values.reshape(-1, 1)
    return np.logaddexp(np.log(w) + lvm, np.log1p(-w) + LOG_UNIF)


def group_loo(ll_obs, ind, shape):
    """PSIS-LOO over individuals from per-observation log-likelihoods."""
    import arviz as az
    from unwrap.inference import GroupLOO, loo_pointwise

    labels, inv = np.unique(ind, return_inverse=True)
    ll = np.zeros((ll_obs.shape[0], labels.size))
    np.add.at(ll.T, inv, ll_obs.T)
    ll = ll.reshape(*shape, labels.size)
    tmp = az.from_dict({"posterior": {"_": np.zeros(shape)}, "log_likelihood": {"group": ll}},
                       dims={"group": ["group"]}, coords={"group": labels})
    elpd_i, k, loo = loo_pointwise(tmp, var_name="group")
    return GroupLOO(elpd_i, k, labels, None, loo, 0.7)


def run_mixture_rep(truth_model, rep, seed):
    from unwrap.inference import compare_group_loo

    rng = np.random.default_rng(seed)
    df, truth = simulate_mixture(truth_model, rng)
    y = df["y"].to_numpy()
    out = {"study": "mixture", "truth_model": truth_model, "rep": rep, "seed": seed,
           "truth": truth, "fits": {}, "params": {}}
    results = {}
    for k, name in enumerate(MIX_MODELS):
        t0 = time.time()
        idata = sample_nutpie(mixture_model(y, name), seed + 1 + k)
        g = gates(idata, circular=("mu",))
        post = idata.posterior
        results[name] = group_loo(mixture_loglik(post, y, name), df["ind"].to_numpy(),
                                  (post.sizes["chain"], post.sizes["draw"]))
        g["seconds"] = time.time() - t0
        g["k_over_0.7"] = int(np.sum(results[name].pareto_k > 0.7))
        out["fits"][name] = g
        if name == "von Mises-Uniform" and truth_model == name:
            out["params"] = {
                "mu": summarise(post["mu"].values, truth["mu"], angular=True),
                "kappa": summarise(post["kappa"].values, truth["kappa"]),
                "w": summarise(post["w"].values, truth["w"]),
            }
        elif name == "von Mises" and truth_model == name:
            out["params"] = {
                "mu": summarise(post["mu"].values, truth["mu"], angular=True),
                "kappa": summarise(post["kappa"].values, truth["kappa"]),
            }
    out["loio"] = compare_group_loo(results).to_dict(orient="records")
    return out


# ----------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run"])
    ap.add_argument("--study", choices=["glmm", "mixture"], required=True)
    ap.add_argument("--reps", type=int, default=25)
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--truth", default=None, help="only this data-generating model")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    models = list(GLMM_MODELS) if a.study == "glmm" else list(MIX_MODELS)
    if a.truth:
        models = [a.truth]
    runner = run_glmm_rep if a.study == "glmm" else run_mixture_rep
    for rep in range(a.start, a.start + a.reps):
        for t_i, truth_model in enumerate(models):
            all_models = list(GLMM_MODELS) if a.study == "glmm" else list(MIX_MODELS)
            tag = f"{a.study}_{all_models.index(truth_model)}_{rep:03d}"
            path = a.out / f"{tag}.json"
            if path.exists():
                continue
            seed = SEED + 1000 * rep + 100 * all_models.index(truth_model) + (0 if a.study == "glmm" else 50)
            res = runner(truth_model, rep, seed)
            path.write_text(json.dumps(res, indent=1, default=float))
            best = res["loio"][0]["model"]
            secs = sum(f["seconds"] for f in res["fits"].values())
            print(f"{tag}: truth {truth_model!r}, LOIO best {best!r}, {secs:.0f} s", flush=True)


if __name__ == "__main__":
    main()
