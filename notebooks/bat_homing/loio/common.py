"""Shared pieces for the bat treatment LOIO: the step table and the vMU model.

The step table and the model are the notebook's
(notebooks/bat_homing/bat_homing.ipynb, cells "Preparing the trajectories"
to the vMU fit). ``treatment_coding`` picks how treatment enters p, mu and
kappa:

- ``full``:   the notebook's 4-level treatment (control reference), the
              published fit ``bats_vmu_h2``.
- ``pooled``: control vs eye-covered (eye cover, + magnet, + anosmia pooled).
- ``null``:   no treatment terms at all.
- ``agreement``: ``full`` with a between-bat concentration of directions
              (``mu_tag_kappa``) for each treatment instead of one for all bats.
"""
from __future__ import annotations

import os
import sys
import warnings

import numpy as np
import pandas as pd

import unwrap
from unwrap.datasets import (bat_homing_lake_outline_path, load_bat_homing_info,
                             load_bat_homing_tracks)

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(unwrap.__file__)), "notebooks"))
from bat_homing import data, posthoc  # noqa: E402
from bat_homing.models import MU_TAG_KAPPA_META, MU_TAG_KAPPA_PRIOR  # noqa: E402,F401

LOG_UNIF = -np.log(2 * np.pi)
CODINGS = ("full", "pooled", "null", "agreement")


def build_step_table():
    meta_df = load_bat_homing_info()
    meta_df["treatmentName"] = meta_df["treatment"].map(
        {1: "Control", 2: "Eye cover", 3: "+ Magnet", 4: "+ Anosmia"})
    raw = load_bat_homing_tracks()
    rd = data.rediscretize_latlon_parallel(
        raw, spacing_m=20.0, n_workers=16, include_last=False, gap_factor=10.0,
        gap_time_s=120.0, time_unit="days", progress=False)
    rd = data.merge_tag_metadata(rd, meta_df)
    df = data.add_dist_and_angle_to_destination(
        rd, LAKE_GEOJSON=bat_homing_lake_outline_path(), METRIC_EPSG=32636,
        ROOST_LAT=33.112373, ROOST_LON=35.584135, lake_grid_res_m=20.0,
        lake_domain_margin_m=None, lake_jacobi_tol=1e-5, lake_field="harmonic")
    df_track = posthoc.build_modeling_table(df.copy())
    return df_track


def fit_data_frame(df_track):
    """The frame whose fingerprint keys the notebook's fit cache."""
    return df_track[["tag", "treatment"]].astype(str).assign(
        HeadingRadians=df_track["HeadingRadians"].round(10).to_numpy())


def design(df_track, coding):
    """y, tag index, treatment index (0 = control) and number of levels."""
    y = df_track["HeadingRadians"].to_numpy()
    tag_codes, tag_idx = np.unique(df_track["tag"].to_numpy(), return_inverse=True)
    treat_cat = pd.Categorical(df_track["treatment"])
    full_idx = np.asarray(treat_cat.codes)
    if coding in ("full", "agreement"):
        treat_idx, n_treat = full_idx, len(treat_cat.categories)
    elif coding == "pooled":
        treat_idx, n_treat = (full_idx > 0).astype(int), 2
    elif coding == "null":
        treat_idx, n_treat = np.zeros_like(full_idx), 1
    else:
        raise ValueError(coding)
    return dict(y=y, tag_codes=tag_codes, tag_idx=tag_idx, treat_idx=treat_idx,
                n_treat=n_treat, treat_levels=list(treat_cat.categories), full_idx=full_idx)


def build_vmu(y, tag_idx, treat_idx, n_treat, *, by_treatment=False,
              tag_kappa_prior=MU_TAG_KAPPA_PRIOR):
    """The notebook's ``fit_vmum_model_full`` graph (same priors), with
    treatment on p, mu and kappa when n_treat > 1 and none when n_treat == 1.
    ``by_treatment`` gives each treatment its own ``mu_tag_kappa``;
    ``tag_kappa_prior`` is the median and log-scale SD of its prior."""
    import pymc as pm
    import pytensor.tensor as pt
    from scipy.special import logit
    from unwrap.link.pymc import circular_modulo

    def inverse_softplus(x):
        return np.log(np.exp(x) - 1.0)

    n_tag = int(tag_idx.max()) + 1
    with pm.Model() as model:
        y_obs = pm.Data("y_obs", y)
        tag = pm.Data("tag", tag_idx)
        treat = pm.Data("treat", treat_idx)

        mu0 = pm.VonMises("mu0", mu=0.0, kappa=1.0)
        mu_tag_kappa = pm.LogNormal("mu_tag_kappa", mu=np.log(tag_kappa_prior[0]),
                                    sigma=tag_kappa_prior[1],
                                    shape=n_treat if by_treatment else None)
        if by_treatment:
            treat_of_tag = np.zeros(n_tag, int)
            treat_of_tag[tag_idx] = treat_idx
            mu_tag_kappa = mu_tag_kappa[treat_of_tag]
        mu_tag = pm.VonMises("mu_tag", mu=0.0, kappa=mu_tag_kappa, shape=n_tag)
        if n_treat > 1:
            mu_treat = pm.VonMises("mu_treat", mu=0.0, kappa=2.0, shape=n_treat - 1)
            eta_mu = mu0 + pt.concatenate([pt.zeros((1,)), mu_treat])[treat] + mu_tag[tag]
        else:
            eta_mu = mu0 + mu_tag[tag]
        pm.Deterministic("mu", circular_modulo(eta_mu))

        eta_kappa0 = pm.Normal("eta_kappa0", mu=inverse_softplus(5.0), sigma=1.0)
        sigma_kappa_tag = pm.HalfNormal("sigma_kappa_tag", sigma=1.0)
        eta_kappa_tag = pm.Normal("eta_kappa_tag", mu=0.0, sigma=1.0, shape=n_tag)
        eta_kappa = eta_kappa0 + eta_kappa_tag[tag] * sigma_kappa_tag
        if n_treat > 1:
            kappa_treat = pm.Normal("kappa_treat", mu=0.0, sigma=1.0, shape=n_treat - 1)
            eta_kappa = eta_kappa + pt.concatenate([pt.zeros((1,)), kappa_treat])[treat]
        kappa = pm.Deterministic("kappa", pt.softplus(eta_kappa))

        logit_p0 = pm.Normal("logit_p0", mu=logit(0.8), sigma=1.0)
        sigma_p_tag = pm.HalfNormal("sigma_p_tag", sigma=1.0)
        logit_p_tag = pm.Normal("logit_p_tag", mu=0.0, sigma=1.0, shape=n_tag)
        logit_p = logit_p0 + logit_p_tag[tag] * sigma_p_tag
        if n_treat > 1:
            beta_treat = pm.Normal("beta_treat", mu=0.0, sigma=1.0, shape=n_treat - 1)
            logit_p = logit_p + pt.concatenate([pt.zeros((1,)), beta_treat])[treat]
        w = pm.Deterministic("p_goal", pm.math.sigmoid(pt.stack([logit_p, -logit_p], axis=1)))

        comp_goal = pm.VonMises.dist(mu=eta_mu, kappa=kappa)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="DensityDist has been deprecated.*",
                                    category=FutureWarning)
            comp_unif = pm.DensityDist.dist(logp=lambda v: pt.full_like(v, LOG_UNIF))
        pm.Mixture("Heading_obs", w=w, comp_dists=[comp_goal, comp_unif], observed=y_obs)
    return model


LATENTS = ["mu0", "mu_treat", "mu_tag_kappa", "eta_kappa0", "kappa_treat", "sigma_kappa_tag",
           "logit_p0", "beta_treat", "sigma_p_tag"]


def population_predictors(post, treat_of_bat, n_treat, thin=1):
    """(S, G) m, e, l and (S,) kb, sa, sc from a posterior Dataset
    (kb is (S, G) when each treatment has its own ``mu_tag_kappa``).

    treat_of_bat : (G,) treatment index of each bat in this model's coding.
    Draws are stacked chain-major after thinning every ``thin``-th draw.
    """
    def get(name):
        a = np.asarray(post[name].values)[:, ::thin]
        return a.reshape((-1,) + a.shape[2:])

    def contrasts(name):
        if n_treat == 1:
            return 0.0
        c = get(name)                                   # (S, n_treat - 1)
        full = np.concatenate([np.zeros((c.shape[0], 1)), c], axis=1)
        return full[:, treat_of_bat]                    # (S, G)

    m = get("mu0")[:, None] + contrasts("mu_treat")
    e = get("eta_kappa0")[:, None] + contrasts("kappa_treat")
    l = get("logit_p0")[:, None] + contrasts("beta_treat")
    G = len(treat_of_bat)
    S = m.shape[0]
    m, e, l = (np.broadcast_to(a, (S, G)).copy() for a in (m, e, l))
    kb = get("mu_tag_kappa")
    if kb.ndim == 2:
        kb = kb[:, treat_of_bat]
    return m, e, l, kb, get("sigma_kappa_tag"), get("sigma_p_tag")
