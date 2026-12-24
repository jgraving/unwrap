"""Shared numerics of the bat homing post-hoc statistics: directions near
the goal and treatment labels. Re-exported by
:mod:`bat_homing.posthoc`. Circular statistics and HDIs come from
:mod:`unwrap.circular`.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import norm

from unwrap.circular import stack_draws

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
