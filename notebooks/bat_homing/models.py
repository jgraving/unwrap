"""The two models of the bat homing study, as the pinned fits were sampled.

* :func:`vm_model`: the von Mises GLMM in Bambi (treatment and a per-bat
  intercept in both the mean direction and the concentration).
* :func:`vmu_model`: the von Mises–uniform mixture in PyMC (treatment and
  per-bat effects on the directed component's direction and concentration
  and on the mixture weight).

The notebook writes both models out; :mod:`bat_homing.fit` checks them
against these definitions before it loads a fit
(:func:`check_same_model` for the PyMC model, Bambi's printed model for the
GLMM), so the written-out model is the one behind the stored draws.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd

#: log density of the uniform circle, the mixture's undirected component
LOG_UNIF = -np.log(2 * np.pi)

#: Median and log-scale SD of the LogNormal prior on the between-bat
#: concentration of directions in the mixture. Until jgraving/unwrap#563 the
#: SD was 0.1 (95% between 25 and 36), which held the concentration at 16
#: when the data support about 6. The beetle models use the same 0.5.
MU_TAG_KAPPA_PRIOR = (30.0, 0.5)
#: The same prior as the vMU snapshots' metadata records it.
MU_TAG_KAPPA_META = {"mu_tag_kappa_prior": "LogNormal(log {:g}, {:g})".format(*MU_TAG_KAPPA_PRIOR)}


def vm_model(df_track):
    """The von Mises GLMM (``bats_vm_h2``), built."""
    import bambi as bmb

    from unwrap.link.bambi import LINKS
    from unwrap.link.numpy import inverse_softplus

    formula = bmb.Formula(
        "HeadingRadians ~ 1 + treatment + (1 | tag)",
        "kappa ~ 1 + treatment + (1 | tag)",
    )
    priors = {
        "Intercept": bmb.Prior("VonMises", mu=0, kappa=1.0),
        "treatment": bmb.Prior("VonMises", mu=0, kappa=2.0),
        "1|tag": bmb.Prior("Normal", mu=0.0,
                           sigma=bmb.Prior("HalfNormal", sigma=1.0 / np.sqrt(30.0))),
        "kappa": {
            "Intercept": bmb.Prior("Normal", mu=inverse_softplus(3), sigma=1.0),
            "treatment": bmb.Prior("Normal", mu=0, sigma=1.0),
            "1|tag": bmb.Prior("Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=1.0)),
        },
    }
    model = bmb.Model(
        formula,
        df_track,
        family="vonmises",
        priors=priors,
        link={"mu": "identity", "kappa": LINKS["softplus"]},
        center_predictors=False,
        categorical=["tag", "treatment"],
        dropna=True,
    )
    model.build()
    return model


def indices(df_track):
    """Per-step bat and treatment indices, and the treatment levels
    (reference first), as both models code them."""
    _tags, tag_idx = np.unique(df_track["tag"].to_numpy(), return_inverse=True)
    treat_cat = pd.Categorical(df_track["treatment"])
    return tag_idx, treat_cat.codes, list(treat_cat.categories)


def uniform_circle():
    """The mixture's undirected component: the uniform circle, density 1 / (2 pi)."""
    import pymc as pm
    import pytensor.tensor as pt

    # DensityDist still builds correctly (CustomDist is a signature
    # refactor, not a drop-in); keep the notebook free of its deprecation
    # notice for this one call.
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="DensityDist has been deprecated.*",
                                category=FutureWarning)
        return pm.DensityDist.dist(logp=lambda v: pt.full_like(v, LOG_UNIF))


def vmu_model(df_track, *, direction_prior=MU_TAG_KAPPA_PRIOR, concentration_sd=1.0,
              concentration_link="softplus"):
    """The von Mises–uniform mixture (``bats_vmu_h2``), unsampled.

    The keywords are for the checks in ``checks/``: the median and log-scale
    SD of the prior on the between-bat concentration of directions
    (``direction_prior.py``), and the prior SD shared by the concentration's
    intercept, treatment effects and between-bat SD, with its link,
    ``"softplus"`` or ``"log"`` (``link.py``)."""
    import pymc as pm
    import pytensor.tensor as pt
    from scipy.special import logit

    from unwrap.link.numpy import inverse_softplus
    from unwrap.link.pymc import circular_modulo

    link, inverse_link = {"softplus": (inverse_softplus, pt.softplus),
                          "log": (np.log, pt.exp)}[concentration_link]
    y = df_track["HeadingRadians"].to_numpy()
    tag_idx, treat_idx, treat_levels = indices(df_track)
    n_tag, n_treat = int(tag_idx.max()) + 1, len(treat_levels)

    with pm.Model() as model:
        y_obs = pm.Data("y_obs", y)
        tag = pm.Data("tag", tag_idx)
        treat = pm.Data("treat", treat_idx)

        mu0 = pm.VonMises("mu0", mu=0.0, kappa=1.0)
        mu_tag_kappa = pm.LogNormal("mu_tag_kappa", mu=np.log(direction_prior[0]),
                                    sigma=direction_prior[1])
        mu_tag = pm.VonMises("mu_tag", mu=0.0, kappa=mu_tag_kappa, shape=n_tag)
        mu_treat = pm.VonMises("mu_treat", mu=0.0, kappa=2.0, shape=n_treat - 1)
        eta_mu = mu0 + pt.concatenate([pt.zeros((1,)), mu_treat])[treat] + mu_tag[tag]
        pm.Deterministic("mu", circular_modulo(eta_mu))

        eta_kappa0 = pm.Normal("eta_kappa0", mu=link(5.0), sigma=concentration_sd)
        sigma_kappa_tag = pm.HalfNormal("sigma_kappa_tag", sigma=concentration_sd)
        eta_kappa_tag = pm.Normal("eta_kappa_tag", mu=0.0, sigma=1.0, shape=n_tag)
        kappa_treat = pm.Normal("kappa_treat", mu=0.0, sigma=concentration_sd,
                                shape=n_treat - 1)
        eta_kappa = (eta_kappa0 + eta_kappa_tag[tag] * sigma_kappa_tag
                     + pt.concatenate([pt.zeros((1,)), kappa_treat])[treat])
        kappa = pm.Deterministic("kappa", inverse_link(eta_kappa))

        logit_p0 = pm.Normal("logit_p0", mu=logit(0.8), sigma=1.0)
        sigma_p_tag = pm.HalfNormal("sigma_p_tag", sigma=1.0)
        logit_p_tag = pm.Normal("logit_p_tag", mu=0.0, sigma=1.0, shape=n_tag)
        beta_treat = pm.Normal("beta_treat", mu=0.0, sigma=1.0, shape=n_treat - 1)
        logit_p = (logit_p0 + logit_p_tag[tag] * sigma_p_tag
                   + pt.concatenate([pt.zeros((1,)), beta_treat])[treat])
        w = pm.Deterministic("p_goal", pm.math.sigmoid(pt.stack([logit_p, -logit_p], axis=1)))

        pm.Mixture("Heading_obs", w=w,
                   comp_dists=[pm.VonMises.dist(mu=eta_mu, kappa=kappa), uniform_circle()],
                   observed=y_obs)
    return model


def check_same_model(model, reference, *, n_points=3, seed=0):
    """Raise ``ValueError`` unless ``model`` is the same PyMC model as ``reference``.

    The same free, observed and deterministic variables with the same
    shapes, and the same joint log density at the initial point and at
    ``n_points`` random points around it.
    """
    def names(m, kind):
        return sorted(v.name for v in getattr(m, kind))

    for kind in ("free_RVs", "observed_RVs", "deterministics"):
        if names(model, kind) != names(reference, kind):
            raise ValueError(f"{kind} differ: {names(model, kind)} vs {names(reference, kind)}")
    start = model.initial_point(random_seed=seed)
    ref_start = reference.initial_point(random_seed=seed)
    for name in start:
        if np.shape(start[name]) != np.shape(ref_start[name]):
            raise ValueError(f"{name} has shape {np.shape(start[name])}, "
                             f"expected {np.shape(ref_start[name])}")
    logp, ref_logp = model.compile_logp(), reference.compile_logp()
    rng = np.random.default_rng(seed)
    points = [start] + [{k: v + rng.normal(scale=0.3, size=np.shape(v)) for k, v in start.items()}
                        for _ in range(n_points)]
    for point in points:
        a, b = float(logp(point)), float(ref_logp(point))
        if not np.isclose(a, b, rtol=1e-9, atol=1e-6):
            raise ValueError(f"log density differs: {a} vs {b}")
