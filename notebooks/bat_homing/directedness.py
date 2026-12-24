"""Recency-weighted trailing directedness smoothing (issue #142) and the
population and per-tag directedness curves over distance to destination.
Re-exported by :mod:`bat_homing.posthoc`.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from unwrap.intervals import linear_hdi

from .numerics import treat_levels_and_labels


# ---------------------------------------------------------------------------
# Recency-weighted trailing directedness smoothing (issue #142)
# ---------------------------------------------------------------------------


def smooth_directedness(scores, valid, gap_before, window=10):
    """Recency-weighted trailing mean of directedness over recorded steps.

    For each joint posterior draw ``s`` and original recorded step ``i``
    (the array is in ORIGINAL chronological/recorded-step order for ONE
    animal), this computes the finite normalized trailing exponential
    average

        alpha = 2 / (1 + sqrt(W));  decay = 1 - alpha
        q_smooth[s, i] = sum(decay**k * q[s, i-k] for k in 0..m-1)
                         / sum(decay**k for k in 0..m-1)

    with ``m = min(W, valid consecutive steps available through i)``: a
    finite trailing window with normalized partial weights at segment
    starts -- NOT an infinite recursive EMA. ``window = 1`` returns the
    input exactly.

    Parameters
    ----------
    scores : (steps, draws) matrix of baseline-adjusted posterior
        directedness in [0, 1], one row per RECORDED step (align missing
        rows first with NaN scores and ``valid=False``).
    valid : (steps,) bool. False = missing/unusable heading: the row keeps
        its missing values and resets the trailing history.
    gap_before : (steps,) bool. True = this heading crosses a tracking
        gap: the row keeps its raw score (for inspection) but never enters
        the history, and history restarts at the following step.
    window : int in 1..30 (W).

    Never call this in order of a plotted coordinate (distance to
    destination is not monotone in time) and never backward. Away-facing
    valid headings contribute to the average like any other valid step.
    The same joint draw stays aligned across the whole trajectory: filter
    the draw matrix first, then summarize means/intervals/probabilities.
    """
    if isinstance(window, (bool, np.bool_)) or not isinstance(
        window, (int, np.integer)
    ) or not 1 <= window <= 30:
        raise ValueError("window must be an integer in 1..30")

    q = np.asarray(scores, dtype=float)
    valid = np.asarray(valid, dtype=bool)
    gap_before = np.asarray(gap_before, dtype=bool)
    if q.ndim != 2 or valid.shape != (len(q),) or gap_before.shape != (len(q),):
        raise ValueError("expected scores[steps, draws] and aligned step masks")
    if np.any(~np.isfinite(q[valid])) or np.any(
        (q[valid] < 0) | (q[valid] > 1)
    ):
        raise ValueError("valid steps must have finite scores in [0, 1]")

    out = q.copy()
    if window == 1:
        return out

    alpha = 2.0 / (1.0 + np.sqrt(window))
    decay = 1.0 - alpha
    history = []

    for i in range(len(q)):
        if not valid[i] or gap_before[i]:
            history.clear()
            # Missing rows retain their missing values; valid gap-crossing
            # rows retain their raw scores, but never enter the history.
            continue

        history.append(i)
        history = history[-window:]
        age = np.arange(len(history) - 1, -1, -1)
        weights = decay ** age
        weights /= weights.sum()
        out[i] = np.sum(q[history] * weights[:, None], axis=0)

    return out


def finite_mean_axis1(arr):
    """Column-wise mean over finite entries; NaN for all-NaN columns.

    (Plain ``np.nanmean`` warns on fully unsupported grid cells, which are
    an expected outcome here -- masked bins.)
    """
    fin = np.isfinite(arr)
    cnt = fin.sum(axis=1)
    tot = np.where(fin, arr, 0.0).sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.where(cnt > 0, tot / np.maximum(cnt, 1), np.nan)
    return out


def directedness_bin_edges(x_eligible, bin_width):
    """Equal-width bin edges (lower edges + outer right edge) covering
    ``x_eligible``. Bins are the plotting grid, labelled by their lower
    edge (bin-start labels stay inside the observed x range)."""
    lo = np.floor(np.nanmin(x_eligible) / bin_width) * bin_width
    hi = np.nanmax(x_eligible)
    n_bins = int(np.ceil((hi - lo) / bin_width)) + 1
    return lo, n_bins


def curve_positions(d, x_kind, *, dist_col, last_n_steps, steps_x_units, step_length_m):
    """Place every step of ``d`` on the x axis chosen by ``x_kind``.

    Returns the x of every step, a boolean array of the steps in the plotted
    range, and the default bin width. The arguments are those of
    :func:`directedness_by_bin`."""
    if x_kind == "distance":
        if dist_col not in d.columns:
            raise KeyError(f"Missing distance column '{dist_col}' in df.")
        x = pd.to_numeric(d[dist_col], errors="coerce").to_numpy(float)
        return x, np.isfinite(x), 250.0
    if x_kind != "steps_from_end":
        raise ValueError("x_kind must be 'distance' or 'steps_from_end'")
    if steps_x_units not in ("m", "steps"):
        raise ValueError("steps_x_units must be 'm' or 'steps'")
    unit = float(step_length_m) if steps_x_units == "m" else 1.0
    steps_left = d.groupby("tag", observed=False).cumcount(ascending=False).to_numpy()
    return -steps_left * unit, steps_left <= int(last_n_steps), unit


def bin_means(scores, bins, n_bins):
    """Average ``scores`` (steps, draws) over the steps in each bin, given the
    bin number of every step. Returns (bins, draws), NaN in a bin without steps."""
    totals = np.zeros((n_bins, scores.shape[1]))
    counts = np.zeros(n_bins)
    np.add.at(totals, bins, scores)
    np.add.at(counts, bins, 1.0)
    means = np.full_like(totals, np.nan)
    means[counts > 0] = totals[counts > 0] / counts[counts > 0, None]
    return means


def mean_and_hdi(curve, hdi_prob):
    """The posterior mean ``mean`` and HDI (``lo``, ``hi``) in each bin of a curve
    given as (bins, draws)."""
    lo, hi = linear_hdi(curve, hdi_prob, axis=1, skipna=True)
    return {"mean": finite_mean_axis1(curve), "lo": lo, "hi": hi}


def directedness_by_bin(
    df,
    resp_draws,
    *,
    x_kind="distance",
    dist_col="dist_to_dest_m",
    last_n_steps=150,
    steps_x_units="m",
    step_length_m=20.0,
    window=10,
    gap_col="gap_before",
    bin_width_m=None,
    hdi_prob=0.95,
):
    """Smoothed directedness of every animal in bins along the x axis (issue #142).

    The trailing exponential filter is the only smoother:

    1. Each animal's scores are smoothed with :func:`smooth_directedness` in
       recorded-step order, over its full recorded sequence, so the plotted
       range does not shorten the history of the steps inside it.
    2. In each joint draw, the smoothed steps that fall in a bin are averaged.
       This only combines repeated or nonmonotone x values: a bin with no
       steps of an animal stays empty, so gaps are not bridged and nothing is
       extrapolated.
    3. Each joint draw is averaged over the animals that cover a bin, every
       animal counting equally.

    Parameters
    ----------
    df : one row per step, in recorded order within each ``tag``, with its
        ``treatment`` (and ``treatmentName``).
    resp_draws : (draws, steps) posterior directedness.
    x_kind : ``"distance"`` for the column ``dist_col``, or
        ``"steps_from_end"`` for the last ``last_n_steps`` steps, in metres
        (``steps_x_units="m"``, ``step_length_m`` each) or steps.
    window : the filter's window W, 1 to 30 steps; 1 keeps the raw scores.
    gap_col : column that flags steps across a tracking gap, which reset the
        filter; None for no resets.
    bin_width_m : default 250 m of distance, or one step.
    hdi_prob : probability of the animals' intervals.

    Returns
    -------
    The treatment levels, and per treatment a dict with its ``label``, the bin
    starts ``x_mid``, the mean over animals ``draws`` (bins, draws), the
    number of animals ``n_tags_by_x``, and each animal's curve in ``tags``.
    """
    d = df.reset_index(drop=True)
    resp = np.asarray(resp_draws, float)
    if resp.ndim != 2 or resp.shape[1] != len(d):
        raise ValueError(f"resp_draws must be (S, n_obs) matching df rows. Got {resp.shape} vs n_obs={len(d)}")
    if gap_col is not None and gap_col not in d.columns:
        raise KeyError(f"Missing gap flag column '{gap_col}' in df (pass gap_col=None to skip gap resets).")
    gaps = (np.zeros(len(d), dtype=bool) if gap_col is None
            else pd.to_numeric(d[gap_col], errors="coerce").fillna(0).to_numpy() != 0)
    x, plotted, default_width = curve_positions(
        d, x_kind, dist_col=dist_col, last_n_steps=last_n_steps,
        steps_x_units=steps_x_units, step_length_m=step_length_m)
    bin_width = default_width if bin_width_m is None else float(bin_width_m)
    if not np.isfinite(bin_width) or bin_width <= 0:
        raise ValueError("bin_width_m must be a positive number")

    levels, labels = treat_levels_and_labels(d)
    curves = {}
    for level, label in zip(levels, labels):
        in_treatment = (d["treatment"] == level).to_numpy()
        if not (in_treatment & plotted).any():
            continue
        first_edge, n_bins = directedness_bin_edges(x[in_treatment & plotted], bin_width)
        total = np.zeros((n_bins, len(resp)))
        n_tags = np.zeros(n_bins)
        tags = {}
        for tag, rows in d[in_treatment].groupby("tag", observed=True, sort=False).indices.items():
            rows = np.flatnonzero(in_treatment)[rows]
            scores = resp[:, rows].T
            valid = np.isfinite(x[rows]) & np.isfinite(scores).all(axis=1)
            smoothed = smooth_directedness(scores, valid, gaps[rows], window)
            use = valid & plotted[rows]
            if not use.any():
                continue
            used_x = x[rows][use]
            bins = np.floor((used_x - first_edge) / bin_width).astype(int)
            curve = bin_means(smoothed[use], bins, n_bins)
            covered = np.isfinite(curve).all(axis=1)
            total[covered] += curve[covered]
            n_tags += covered
            tags[tag] = {**mean_and_hdi(curve, hdi_prob), "n_obs": int(use.sum()),
                         "x_min": float(used_x.min()), "x_max": float(used_x.max()),
                         "n_bins": int(covered.sum())}
        if tags:
            draws = np.full_like(total, np.nan)
            draws[n_tags > 0] = total[n_tags > 0] / n_tags[n_tags > 0, None]
            # Bin-start labels keep the grid inside the observed x range.
            curves[level] = {"label": label, "x_mid": first_edge + bin_width * np.arange(n_bins),
                             "window": int(window), "bin_width_m": float(bin_width),
                             "draws": draws, "n_tags_by_x": n_tags, "tags": tags}
    return levels, curves


def population_curve_kernel_per_tag(df, resp_draws, *, hdi_prob=0.95, min_tags_at_x=1, **options):
    """The mean directedness curve of each treatment, every animal counting
    equally, with HDIs across the joint draws.

    Bins with fewer than ``min_tags_at_x`` animals are left out. ``options``
    are those of :func:`directedness_by_bin`. Returns the treatment levels and,
    per treatment, ``label``, ``x_mid``, ``mean``, ``lo``, ``hi``, ``window``,
    ``bin_width_m``, ``n_tags``, ``n_tags_by_x`` and ``min_tags_at_x``.
    """
    min_tags = max(1, int(min_tags_at_x))
    levels, curves = directedness_by_bin(df, resp_draws, hdi_prob=hdi_prob, **options)
    out = {}
    for level, curve in curves.items():
        draws, tags = curve.pop("draws"), curve.pop("tags")
        draws[curve["n_tags_by_x"] < min_tags] = np.nan
        out[level] = {**curve, **mean_and_hdi(draws, hdi_prob),
                      "n_tags": len(tags), "min_tags_at_x": min_tags}
    return levels, out


def tag_curves_kernel_by_treatment(df, resp_draws, **options):
    """Each animal's directedness curve on its treatment's bins, NaN outside
    the bins that its own steps cover.

    ``options`` are those of :func:`directedness_by_bin`. Returns the treatment
    levels and, per treatment, ``label``, ``x_mid``, ``window``,
    ``bin_width_m`` and ``tags``: per animal ``mean``, ``lo``, ``hi``,
    ``n_obs``, ``x_min``, ``x_max`` and ``n_bins``.
    """
    levels, curves = directedness_by_bin(df, resp_draws, **options)
    names = ("label", "x_mid", "window", "bin_width_m", "tags")
    return levels, {level: {name: curve[name] for name in names} for level, curve in curves.items()}
