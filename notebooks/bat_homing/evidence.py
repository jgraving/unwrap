"""Per-step probability that a bat's heading is directed, the directional
evidence (the same without the mixture weight) and the candidate onset steps.
Re-exported by :mod:`bat_homing.posthoc`. The mixture's formulas are in
:mod:`unwrap.mixture`.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from unwrap.link import circular_modulo, inverse_logit, softplus
from unwrap.mixture import summarize_directed

from .numerics import (
    mixture_draws,
    stack_draws,
    step_parameter,
)

# Two views of each step, both from unwrap.mixture.summarize_directed:
#
# * the probability that the step came from the directed component, with each
#   bat's fitted mixture weight (``p_goal_post_*``);
# * the directional evidence, which leaves the weight out, so 0.5 means that
#   both components explain the step equally well (``evi_*``). It is NOT the
#   fitted probability of a directed flight: orientation, precision and their
#   uncertainty still differ across bats, and only the explicit baseline odds
#   are standardized away.


def per_step_draws(idata, names, *, max_draws=1200, seed=123):
    """The posterior draws ``(draws, steps)`` of each step's ``"mu"``, ``"kappa"`` or ``"w"``.

    More than ``max_draws`` draws are thinned at random. The same ``seed``
    keeps the same draws, so the two views above line up."""
    post = idata.posterior
    S = int(post.sizes["chain"] * post.sizes["draw"])
    idx = None
    if (max_draws is not None) and (S > max_draws):
        idx = np.random.default_rng(seed).choice(S, size=int(max_draws), replace=False)
    return [stack_draws(step_parameter(post, name), idx) for name in names]


def append_pgoal_post_to_df(df_track, idata, *, y_col="HeadingRadians",
                            max_draws=1200, hdi_prob=0.95):
    """``df_track`` with the probability that each step came from the directed
    component (``p_goal_post_mean``, ``_lo`` and ``_hi``), and its draws."""
    y = pd.to_numeric(df_track[y_col], errors="coerce").to_numpy(float)
    mu, kappa, w = per_step_draws(idata, ("mu", "kappa", "w"), max_draws=max_draws)
    table, draws = summarize_directed(y, mu, kappa, w, prob=hdi_prob)
    out = df_track.copy()
    for name in ("mean", "lo", "hi"):
        out[f"p_goal_post_{name}"] = table[name].to_numpy()
    return out, draws


def append_evidence_to_df(df_track, idata, *, y_col="HeadingRadians",
                          max_draws=1200, seed=123, ci_prob=0.90):
    """``df_track`` with each step's directional evidence (``evi_post_mean``,
    ``_lo`` and ``_hi``), the posterior probability that the directed
    component explains the step better than the uniform one
    (``evi_logb_gt0``), and the draws of the evidence."""
    y = pd.to_numeric(df_track[y_col], errors="coerce").to_numpy(float)
    mu, kappa = per_step_draws(idata, ("mu", "kappa"), max_draws=max_draws, seed=seed)
    table, draws = summarize_directed(y, mu, kappa, prob=ci_prob)
    out = df_track.copy()
    for name in ("mean", "lo", "hi"):
        out[f"evi_post_{name}"] = table[name].to_numpy()
    out["evi_logb_gt0"] = table["favoured"].to_numpy()
    return out, draws


def restore_per_obs_deterministics(idata, tag_idx, treat_idx, *,
                                   mu_dim="mu_dim_0",
                                   kappa_dim="kappa_dim_0",
                                   p_goal_dims=("p_goal_dim_0", "p_goal_dim_1")):
    """Rebuild the per-observation deterministics of the full vMU model
    (``mu``, ``kappa``, ``p_goal``) from the latent parameters a slim fit
    snapshot stores (issue #130: the data-repo snapshot drops these (S,
    n_obs[, 2]) arrays plus the log-likelihood group to stay small).

    The per-observation values are deterministic functions of the stored
    draws — for observation ``i`` and draw ``s``:

      mu[s, i]      = wrap(mu0[s] + mu_treat[s, treat(i)] + mu_tag[s, tag(i)])
      kappa[s, i]   = softplus(eta_kappa0[s] + sigma_kappa_tag[s]
                               * eta_kappa_tag[s, tag(i)]
                               + kappa_treat[s, treat(i)])
      p_goal[s, i]  = sigmoid([logit_p[s, i], -logit_p[s, i]])  (2 components)

    where the ``*_treat`` offsets are present only when the model was fit
    with treatment effects in that submodel (ref treatment = 0 offset),
    exactly as the model graph defines them. ``tag_idx`` / ``treat_idx``
    are the 0-based per-observation indices the model was fit with.

    The dimension names default to the ones PyMC assigns to these
    deterministics (``mu_dim_0`` etc.) so the restored object has the same
    layout as one from a fresh fit.

    Mutates and returns ``idata`` (a copy is NOT made; callers pass the
    freshly loaded slim snapshot).
    """
    import xarray as xr

    post = idata.posterior
    tag_idx = np.asarray(tag_idx, int)
    treat_idx = np.asarray(treat_idx, int)
    n_obs = tag_idx.size
    n_chains = int(post.sizes["chain"])
    n_draws = int(post.sizes["draw"])
    has_effects = any(v in post.data_vars for v in ("mu_treat", "kappa_treat", "beta_treat"))
    params = mixture_draws(post, None if has_effects else int(treat_idx.max()) + 1, bats=True)
    mu, eta_kappa, logit_p = params.of_bat(treat_idx, tag_idx)
    kappa = softplus(eta_kappa)

    # --- p_goal (2-component simplex weight) ---
    w0 = inverse_logit(logit_p)
    w1 = 1.0 / (1.0 + np.exp(logit_p))  # sigmoid(-logit_p), stable form
    p_goal = np.stack([w0, w1], axis=-1)  # (S, n_obs, 2): component last

    chain_coord = (post.coords["chain"].values
                   if "chain" in post.coords else np.arange(n_chains))
    draw_coord = (post.coords["draw"].values
                  if "draw" in post.coords else np.arange(n_draws))

    def _da(arr, dims):
        coords = {"chain": chain_coord, "draw": draw_coord}
        for dim in dims:
            coords[dim] = (np.arange(2) if dim == p_goal_dims[-1]
                           else np.arange(n_obs))
        return xr.DataArray(
            arr.reshape((n_chains, n_draws) + arr.shape[1:]),
            dims=("chain", "draw") + tuple(dims),
            coords=coords,
        )

    post["mu"] = _da(mu, (mu_dim,))
    post["kappa"] = _da(kappa, (kappa_dim,))
    post["p_goal"] = _da(p_goal, tuple(p_goal_dims))
    return idata


def candidate_onset_steps(df, *, support_col="evi_logb_gt0",
                          theta_col="HeadingRadians",
                          gap_col="gap_before",
                          tag_col="tag", step_col="_step",
                          ref_rad=0.0,
                          support_threshold=0.5, min_run_steps=5,
                          goal_window_rad=np.pi / 4.0):
    """Candidate sustained-evidence runs per tag (descriptive onset logic).

    Per-step draw-wise evidence support is `support` = Pr(logB > 0) over
    posterior draws; a step is *supported* when the support is >=
    `support_threshold`. A maximal run of consecutive supported steps is
    a candidate run, subject to:

      * tracking gaps reset the current run (a `gap_col == 1` at a step
        marks the gap before that step);
      * steps without finite support also reset the run, so gaps and
        missing values cannot create artificial continuous bouts;
      * only runs of >= `min_run_steps` consecutive supported steps are
        returned (both the threshold and the run length are adjustable);
      * `at_boundary` marks runs that start at the tag's first recorded
        step: support already present at the recording boundary, which
        is distinct from an observed candidate onset.

    `toward_goal_frac` is the share of the run's goal-relative headings
    within `goal_window_rad` of the reference direction (0 = toward the
    destination). Reading a run as the onset of GOAL-DIRECTED flight
    requires that share to be high: membership of a biased component
    alone does not guarantee the heading is toward the local goal.

    This is a threshold rule on already-computed per-draw evidence -- a
    descriptive candidate, NOT a temporal change-point or
    switching-state model -- and must not be read as an inferred
    decision time.
    """
    rows = []
    for tg, g in df.groupby(tag_col, sort=False):
        g = g.sort_values(step_col)
        support = pd.to_numeric(g[support_col], errors="coerce").to_numpy(float)
        steps = g[step_col].to_numpy()
        if gap_col is not None and gap_col in g.columns:
            gaps = pd.to_numeric(g[gap_col], errors="coerce").fillna(0).to_numpy()
        else:
            gaps = np.zeros(len(g))
        if theta_col is not None and theta_col in g.columns:
            theta = pd.to_numeric(g[theta_col], errors="coerce").to_numpy(float)
        else:
            theta = np.full(len(g), np.nan)

        run = []

        def _close():
            nonlocal run
            if len(run) >= int(min_run_steps):
                idx = np.asarray(run)
                theta_run = theta[idx]
                rows.append({
                    "tag": tg,
                    "onset_step": steps[idx[0]],
                    "end_step": steps[idx[-1]],
                    "run_len": len(idx),
                    # a run starting at the tag's first recorded step is
                    # support already present at the recording boundary,
                    # distinct from an observed candidate onset
                    "at_boundary": bool(idx[0] == 0),
                    "mean_support": float(np.nanmean(support[idx])),
                    "toward_goal_frac": float(np.nanmean(
                        np.abs(circular_modulo(theta_run - ref_rad))
                        <= goal_window_rad
                    )) if np.isfinite(theta_run).any() else np.nan,
                })
            run = []

        for pos in range(len(support)):
            if gaps[pos] >= 1:
                _close()
            supported = (np.isfinite(support[pos])
                         and support[pos] >= support_threshold)
            if supported:
                run.append(pos)
            else:
                _close()
        _close()
    return pd.DataFrame(rows, columns=[
        "tag", "onset_step", "end_step", "run_len", "at_boundary",
        "mean_support", "toward_goal_frac"])
