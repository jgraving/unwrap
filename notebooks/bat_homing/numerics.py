"""Shared numerics of the bat homing post-hoc statistics: von Mises helpers,
posterior-draw stacking, HDIs, treatment labels and per-tag circular
summaries. Re-exported by :mod:`bat_homing.posthoc`.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.special import expit
from typing import Tuple
from scipy.stats import norm

from unwrap.circular import sector_probability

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


def sigmoid(x):
    x = np.asarray(x, float)
    return 1.0 / (1.0 + np.exp(-x))


def _stack_samples_first(da, idx=None):
    da2 = da.stack(sample=("chain", "draw"))
    if idx is not None:
        # take a subset of the stacked draws before the float copy, so a
        # long per-observation posterior is never copied whole
        da2 = da2.isel(sample=idx)
    other = [d for d in da2.dims if d != "sample"]
    da2 = da2.transpose("sample", *other)
    return da2.values.astype(float)


def hdi_along_samples_2col(arr, prob=0.95):
    """HDI across axis=0 for arr shape (S, N) -> (N,2). NaN-safe."""
    arr = np.asarray(arr, float)
    S, N = arr.shape
    out = np.empty((N, 2), float)
    for i in range(N):
        out[i, 0], out[i, 1] = hdi_1d(arr[:, i], prob=prob)
    return out


def circ_mean(x):
    """Circular mean (radians) for samples x."""
    x = np.asarray(x, float)
    return np.arctan2(np.mean(np.sin(x)), np.mean(np.cos(x)))


def hdi_band(arr, prob=0.90):
    """Pointwise median and HDI across axis=0 for arr shape (S, N); all-NaN
    columns give NaN."""
    arr = np.asarray(arr, float)
    med = np.nanmedian(arr, axis=0) if np.isfinite(arr).any() else np.full(arr.shape[1], np.nan)
    if not np.isfinite(arr).any():
        nan = np.full(arr.shape[1], np.nan)
        return med, nan, nan.copy()
    lo, hi = hdi_along_samples(arr, prob=prob)
    return med, lo, hi


def vonmises_interval_mass(theta_lo, theta_hi, mu, kappa):
    """
    P(theta_lo <= Theta <= theta_hi) for Von Mises(mu, kappa), going
    counterclockwise from ``theta_lo`` to ``theta_hi``.

    :func:`unwrap.circular.sector_probability` on the sector's centre and
    half-width; ``mu`` and ``kappa`` are flattened to 1-D draws.
    """
    mu = np.asarray(mu, float).reshape(-1)
    kappa = np.asarray(kappa, float).reshape(-1)
    half = 0.5 * float(np.mod(theta_hi - theta_lo, 2 * np.pi))
    return sector_probability(mu, kappa, half, center=theta_lo + half)


def format_treatment_nicely(name: str) -> str:
    s = str(name).strip()
    if not s:
        return "Control"
    parts = [p.strip() for p in s.split(",") if p.strip()]
    def titleish(x):
        return " ".join([w[:1].upper() + w[1:] if w else "" for w in x.lower().split(" ")])
    parts = [titleish(p) for p in parts]
    return ", ".join(parts)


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


def log_i0_stable(kappa):
    """Stable-ish log(I0(kappa)) with asymptotic fallback."""
    kappa = np.asarray(kappa, float)
    out = np.empty_like(kappa)
    big = kappa > 700
    small = ~big
    out[small] = np.log(np.i0(kappa[small]))
    out[big] = kappa[big] - 0.5 * np.log(2 * np.pi * kappa[big])
    return out


def log_vonmises_pdf(y, mu, kappa):
    """log f(y|mu,kappa) = kappa*cos(y-mu) - log(2π) - log(I0(kappa))"""
    y = np.asarray(y, float)
    mu = np.asarray(mu, float)
    kappa = np.asarray(kappa, float)
    return kappa * np.cos(y - mu) - np.log(2 * np.pi) - log_i0_stable(kappa)


LOG2PI = np.log(2.0 * np.pi)

# ---------------------------------------------------------------------------
# Descriptive circular statistics (per tag, full trajectories)
# ---------------------------------------------------------------------------


def mean_resultant_length(theta_rad: np.ndarray) -> float:
    """Mean resultant length Rbar for angles in radians."""
    theta = np.asarray(theta_rad, float)
    theta = theta[np.isfinite(theta)]
    if theta.size == 0:
        return np.nan
    C = np.mean(np.cos(theta))
    S = np.mean(np.sin(theta))
    return float(np.hypot(C, S))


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


# ---------------------------------------------------------------------------
# Population-level posterior predictive check (hierarchical bootstrap of
# observed vs simulated per-treatment angle densities)
# ---------------------------------------------------------------------------


def hdi_1d(x: np.ndarray, prob: float = 0.95) -> Tuple[float, float]:
    """
    1D HDI for a unimodal-ish sample. If you prefer quantiles, swap out.
    """
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    n = x.size
    if n == 0:
        return np.nan, np.nan
    x = np.sort(x)
    m = int(np.floor(prob * n))
    if m < 1:
        return np.nan, np.nan
    widths = x[m:] - x[: n - m]
    j = int(np.argmin(widths))
    return float(x[j]), float(x[j + m])


def hdi_along_samples(arr: np.ndarray, prob: float = 0.95) -> Tuple[np.ndarray, np.ndarray]:
    """
    HDI along axis=0 where arr shape = (S, T).
    """
    arr = np.asarray(arr, float)
    S, T = arr.shape
    lo = np.empty(T, float)
    hi = np.empty(T, float)
    for t in range(T):
        lo[t], hi[t] = hdi_1d(arr[:, t], prob=prob)
    return lo, hi
