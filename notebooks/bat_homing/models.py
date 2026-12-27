"""The models of the bat homing study, as the pinned fits were sampled.

* :func:`vm_model`: the von Mises GLMM in Bambi (treatment and a per-bat
  intercept in both the mean direction and the concentration).
* :func:`vmu_model`: the von Mises–uniform mixture in PyMC (treatment and
  per-bat effects on the von Mises component's direction and concentration
  and on the mixture weight). It can also share one effect among the three
  treatments with covered eyes, or leave the treatments out.

The notebook writes the models out in Bambi; :mod:`bat_homing.fit` checks them
against these definitions before it loads a fit
(:func:`unwrap.pinned.check_same_model`: the joint log density for the mixture,
Bambi's printed model for the GLMM), so every loaded fit was sampled from the
model that the notebook shows. The mixture was sampled from :func:`vmu_model`, and
:func:`bat_homing.fit.to_bambi` gives the draws the variables of the notebook's
Bambi model, which :data:`VMU_NAMES` pairs with those of :func:`vmu_model`.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd


#: Median and log-scale SD of the LogNormal prior on the between-individual
#: concentration of directions in the mixture. Until jgraving/unwrap#563 the
#: SD was 0.1 (95% between 25 and 36), which held the concentration at 16
#: when the data support about 6. The beetle models use the same 0.5.
MU_TAG_KAPPA_PRIOR = (30.0, 0.5)
#: The same prior as the vMU snapshots' metadata records it.
MU_TAG_KAPPA_META = {"mu_tag_kappa_prior": "LogNormal(log {:g}, {:g})".format(*MU_TAG_KAPPA_PRIOR)}

#: Variables of the notebook's Bambi mixture and their names in :func:`vmu_model`.
VMU_NAMES = {
    "HeadingRadians": "Heading_obs",
    "Intercept": "mu0", "treatment": "mu_treat",
    "1|tag": "mu_tag", "1|tag_kappa": "mu_tag_kappa",
    "kappa_Intercept": "eta_kappa0", "kappa_treatment": "kappa_treat",
    "kappa_1|tag_offset": "eta_kappa_tag", "kappa_1|tag_sigma": "sigma_kappa_tag",
    "w_Intercept": "logit_p0", "w_treatment": "beta_treat",
    "w_1|tag_offset": "logit_p_tag", "w_1|tag_sigma": "sigma_p_tag",
}
#: The same for the mixture with one effect of covered eyes (``bats_vmu_h2_pooled``).
#: Without the effects, it also pairs those of the mixture without treatments.
COVERED_NAMES = {name.replace("treatment", "eyes"): pymc_name
                 for name, pymc_name in VMU_NAMES.items()}


def add_eyes(df_track):
    """The step table with the column ``eyes``: open for the control, covered
    for the other three treatments."""
    covered = df_track["treatment"].astype(str) != "1"
    return df_track.assign(eyes=pd.Categorical(np.where(covered, "covered", "open"),
                                               categories=["open", "covered"], ordered=True))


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
    """The mixture's uniform component, with density 1 / (2 pi)."""
    import pymc as pm
    import pytensor.tensor as pt

    from unwrap.mixture import LOG_UNIFORM

    # DensityDist still builds correctly (CustomDist is a signature
    # refactor, not a drop-in); keep the notebook free of its deprecation
    # notice for this one call.
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="DensityDist has been deprecated.*",
                                category=FutureWarning)
        return pm.DensityDist.dist(logp=lambda v: pt.full_like(v, LOG_UNIFORM))


def vmu_model(df_track, *, treatments="each", direction_prior=MU_TAG_KAPPA_PRIOR,
              concentration_sd=1.0, concentration_link="softplus"):
    """The von Mises–uniform mixture (``bats_vmu_h2``), unsampled.

    ``treatments`` is ``"each"`` for an effect of every treatment, ``"pooled"``
    for one effect that the three treatments with covered eyes share
    (``bats_vmu_h2_pooled``), and ``"none"`` for no effect
    (``bats_vmu_h2_null``).

    The other keywords are for the checks in ``checks/``: the median and log-scale
    SD of the prior on the between-individual concentration of directions
    (``direction_prior.py``), and the prior SD shared by the concentration's
    intercept, treatment effects and between-individual SD, with its link,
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
    if treatments == "pooled":
        treat_idx, treat_levels = (treat_idx > 0).astype(int), [False, True]
    elif treatments == "none":
        treat_levels = treat_levels[:1]
    n_tag, n_treat = int(tag_idx.max()) + 1, len(treat_levels)

    def effect(name, prior, **parameters):
        """The effect of the treatment of each step, zero for the control."""
        if n_treat == 1:
            return 0.0
        effects = prior(name, mu=0.0, shape=n_treat - 1, **parameters)
        return pt.concatenate([pt.zeros((1,)), effects])[treat]

    with pm.Model() as model:
        y_obs = pm.Data("y_obs", y)
        tag = pm.Data("tag", tag_idx)
        if n_treat > 1:
            treat = pm.Data("treat", treat_idx)

        mu0 = pm.VonMises("mu0", mu=0.0, kappa=1.0)
        mu_tag_kappa = pm.LogNormal("mu_tag_kappa", mu=np.log(direction_prior[0]),
                                    sigma=direction_prior[1])
        mu_tag = pm.VonMises("mu_tag", mu=0.0, kappa=mu_tag_kappa, shape=n_tag)
        eta_mu = mu0 + effect("mu_treat", pm.VonMises, kappa=2.0) + mu_tag[tag]
        pm.Deterministic("mu", circular_modulo(eta_mu))

        eta_kappa0 = pm.Normal("eta_kappa0", mu=link(5.0), sigma=concentration_sd)
        sigma_kappa_tag = pm.HalfNormal("sigma_kappa_tag", sigma=concentration_sd)
        eta_kappa_tag = pm.Normal("eta_kappa_tag", mu=0.0, sigma=1.0, shape=n_tag)
        eta_kappa = (eta_kappa0 + eta_kappa_tag[tag] * sigma_kappa_tag
                     + effect("kappa_treat", pm.Normal, sigma=concentration_sd))
        kappa = pm.Deterministic("kappa", inverse_link(eta_kappa))

        logit_p0 = pm.Normal("logit_p0", mu=logit(0.8), sigma=1.0)
        sigma_p_tag = pm.HalfNormal("sigma_p_tag", sigma=1.0)
        logit_p_tag = pm.Normal("logit_p_tag", mu=0.0, sigma=1.0, shape=n_tag)
        logit_p = (logit_p0 + logit_p_tag[tag] * sigma_p_tag
                   + effect("beta_treat", pm.Normal, sigma=1.0))
        w = pm.Deterministic("p_goal", pm.math.sigmoid(pt.stack([logit_p, -logit_p], axis=1)))

        pm.Mixture("Heading_obs", w=w,
                   comp_dists=[pm.VonMises.dist(mu=eta_mu, kappa=kappa), uniform_circle()],
                   observed=y_obs)
    return model
