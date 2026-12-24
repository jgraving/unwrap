"""Shared numerics of the bat homing post-hoc statistics: directions near
the goal and treatment labels. Re-exported by
:mod:`bat_homing.posthoc`. Circular statistics and HDIs come from
:mod:`unwrap.circular`, :mod:`unwrap.vonmises` and :mod:`unwrap.intervals`.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import norm

from unwrap.posterior import stack_draws
from unwrap.link import circular_modulo

# ---------------------------------------------------------------------------
# Shared numerics (one copy of the per-cell util families; the cells in the
# annotated notebook redefined them locally before every use).
# ---------------------------------------------------------------------------

#: von Mises concentration proxying a flat uniform circle (1/(2*pi) density).
KAPPA_UNIFORM = 1e-6
#: half-width of the "predictive mass around the destination" statistic, deg.
# Goalward sectors reported in the paper: the directed component's probability
# of a bearing within +/-30 deg and +/-90 deg of the goal.
GOALWARD_HALF_WIDTHS_DEG = (30.0, 90.0)


def _title_first_alpha(name: str) -> str:
    """Upper-case the first letter of a treatment name, leaving a leading
    marker (the "+ " of the composite's "+ Magnet" / "+ Anosmia") alone."""
    for i, ch in enumerate(name):
        if ch.isalpha():
            return name[:i] + ch.upper() + name[i + 1:]
    return name


def _format_treatment_name(name: str) -> str:
    if name is None or (isinstance(name, float) and np.isnan(name)):
        return "Unknown"
    s = str(name).strip().lower()
    parts = [p.strip() for p in s.split(",") if p.strip()]
    if "control" in parts and len(parts) > 1:
        parts = [p for p in parts if p != "control"]
    if not parts:
        parts = ["control"]
    parts = sorted(parts)
    parts = [_title_first_alpha(p) for p in parts]
    return ", ".join(parts)


def _treat_levels_and_labels(df_fit, treat_col="treatment", treat_name_col="treatmentName"):
    if isinstance(df_fit[treat_col].dtype, pd.CategoricalDtype):
        treat_levels = list(df_fit[treat_col].cat.categories)
    else:
        treat_levels = sorted(df_fit[treat_col].dropna().unique().tolist())

    if treat_name_col in df_fit.columns:
        name_map = df_fit.groupby(treat_col, observed=False)[treat_name_col].first().to_dict()
        labels = [_format_treatment_name(name_map.get(t, t)) for t in treat_levels]
    else:
        labels = [_format_treatment_name(t) for t in treat_levels]

    return treat_levels, labels


@dataclass(frozen=True)
class MixtureDraws:
    """Posterior draws of the vMU mixture's parameters before the inverse links.

    ``mu``, ``eta_kappa`` and ``logit_p`` are ``(S, n_treat)``, the control in
    the first column, for a bat with its own offsets at zero. The ``bat_*``
    arrays ``(S, n_tag)`` are each bat's offsets from them, or None when they
    were not asked for. ``index`` holds the draws that were kept (None for
    all of them), for ``stack_draws(post[name], index)``.
    """

    mu: np.ndarray
    eta_kappa: np.ndarray
    logit_p: np.ndarray
    bat_mu: Optional[np.ndarray] = None
    bat_eta_kappa: Optional[np.ndarray] = None
    bat_logit_p: Optional[np.ndarray] = None
    index: Optional[np.ndarray] = None

    def of_bat(self, treatment, bat):
        """``(mu, eta_kappa, logit_p)`` of the bats at positions ``bat`` under
        the treatments at positions ``treatment``: two integers, or two arrays
        with one entry per step."""
        return (circular_modulo(self.mu[:, treatment] + self.bat_mu[:, bat]),
                self.eta_kappa[:, treatment] + self.bat_eta_kappa[:, bat],
                self.logit_p[:, treatment] + self.bat_logit_p[:, bat])


def mixture_draws(post, n_treat=None, *, max_draws=None, seed=123, bats=False):
    """Read :class:`MixtureDraws` from the posterior of a vMU fit.

    A treatment effect that the fit leaves out is zero. ``n_treat`` checks the
    number of treatments, or sets it for a fit with no treatment effects.
    ``max_draws`` keeps that many random draws; ``seed`` is a seed or a
    ``numpy.random.Generator``. ``bats=True`` also reads the bats' offsets.
    """
    terms = {"mu": ("mu0", "mu_treat", "mu_tag", None),
             "eta_kappa": ("eta_kappa0", "kappa_treat", "eta_kappa_tag", "sigma_kappa_tag"),
             "logit_p": ("logit_p0", "beta_treat", "logit_p_tag", "sigma_p_tag")}
    needed = [name for base, _, bat, sd in terms.values()
              for name in ((base, bat, sd) if bats else (base,)) if name is not None]
    missing = [name for name in needed if name not in post.data_vars]
    if missing:
        raise KeyError(f"Missing {missing} in the vMU posterior. "
                       f"Available: {list(post.data_vars)[:80]}")

    S = post.sizes["chain"] * post.sizes["draw"]
    index = None
    if max_draws is not None and S > max_draws:
        index = np.random.default_rng(seed).choice(S, size=max_draws, replace=False)
        S = max_draws

    def read(name):
        return stack_draws(post[name], index).reshape(S, -1)

    if n_treat is None:
        sizes = [read(effect).shape[1] for _, effect, _, _ in terms.values()
                 if effect in post.data_vars]
        n_treat = 1 + max(sizes, default=0)
    out = {}
    for key, (base, effect, bat, sd) in terms.items():
        contrasts = np.zeros((S, n_treat))
        if effect in post.data_vars:
            effects = read(effect)
            if effects.shape[1] != n_treat - 1:
                raise ValueError(f"{effect} has {effects.shape[1]} treatments "
                                 f"besides the control, expected {n_treat - 1}")
            contrasts[:, 1:] = effects
        out[key] = read(base) + contrasts
        if bats:
            out[f"bat_{key}"] = read(bat) * (1.0 if sd is None else read(sd))
    out["mu"] = circular_modulo(out["mu"])
    return MixtureDraws(**out, index=index)


def treatment_draws(post, name, level, nonref):
    """Posterior draws ``(S,)`` of the effect ``name`` for one treatment level.

    ``nonref`` lists the non-reference levels in fit order; it gives the
    position when the stored coordinate is not the level itself.
    """
    da = post[name]
    dims = [d for d in da.dims if d not in ("chain", "draw")]
    if len(dims) != 1:
        raise ValueError(f"Expected 1 non-(chain/draw) dim for '{name}', got {da.dims}")
    coords = list(da.coords[dims[0]].values)
    coord = level if level in coords else coords[nonref.index(level)]
    return stack_draws(da.sel({dims[0]: coord}))


# The percentiles of P = sigmoid(X) for X ~ Normal(mu, sigma): converts
# normal-scale prior quantiles of the mixture-weight logit to probability
# quantiles (used to read off the p_goal posteriors).
def sigmoid_normal_percentiles(mu, sigma, qs=(0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99)):
    """
    Percentiles of P = sigmoid(X), where X ~ Normal(mu, sigma).
    qs are quantiles in [0,1].
    """
    z = norm.ppf(qs)              # standard normal quantiles
    xq = mu + sigma * z           # corresponding X quantiles
    pq = expit(xq)                # transform to P quantiles
    return np.asarray(qs), pq
