"""The directedness of each bat along its flight, and the change point from
undirected to directed flight. Re-exported by :mod:`bat_homing.posthoc`.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.special import softmax

from unwrap.intervals import linear_hdi_mean


def individual_curves(steps, directedness, *, distance="dist_to_dest_grad_m", bin_width=250.0,
                      hdi_prob=0.90):
    """The mean directedness of each bat in bins of the distance to its destination.

    In each posterior draw, the steps of a bat that fall in a bin are averaged. The
    mean and HDI over the draws describe the bin.

    Parameters
    ----------
    steps : DataFrame
        One row per step, with its ``tag``, ``treatment`` and distance.
    directedness : array (draws, steps)
        The directedness of each step in each posterior draw.
    distance : str
        The column with the distance to the destination (m).
    bin_width : float
        The width of the bins (m).
    hdi_prob : float
        The probability of the HDI.

    Returns
    -------
    DataFrame
        ``treatment``, ``tag``, ``distance`` (where the bin starts, m), ``mean``,
        ``low`` and ``high``. A bat has one row for every bin from its nearest to its
        farthest step. A bin without steps is NaN, so a line drawn through the bins
        has a gap there.
    """
    bin_start = np.floor(steps[distance].to_numpy(float) / bin_width) * bin_width
    usable = np.isfinite(bin_start) & np.isfinite(directedness).all(axis=0)
    treatment = steps["treatment"].to_numpy()
    curves = []
    for tag, rows in steps.groupby("tag", observed=True, sort=False).indices.items():
        rows = rows[usable[rows]]
        if not len(rows):
            continue
        starts = np.arange(bin_start[rows].min(), bin_start[rows].max() + bin_width / 2, bin_width)
        curve = np.full((len(starts), 3), np.nan)
        for i, start in enumerate(starts):
            in_bin = rows[bin_start[rows] == start]
            if len(in_bin):
                curve[i] = linear_hdi_mean(directedness[:, in_bin].mean(axis=1), hdi_prob)
        curves.append(pd.DataFrame(curve, columns=["mean", "low", "high"]).assign(
            treatment=treatment[rows[0]], tag=tag, distance=starts))
    return pd.concat(curves, ignore_index=True)


def onset_probability(log_ratio, usable):
    """Posterior probability that directed flight starts at each step of a flight.

    One change point splits the flight into undirected steps and, from the onset
    on, directed steps (Smith 1975). Every step is a possible onset with the same
    prior probability, and "never directed" is one more option. In each posterior
    draw, the log likelihood of an onset, relative to "never directed", is the sum
    of ``log_ratio`` from that step to the end of the flight. Normalizing over all
    options gives the exact probability of each in that draw, without sampling.
    The most likely onset follows the lowest point of the running sum of
    ``log_ratio``, the cumulative directedness.

    This is computed from the posterior of the mixture after the fit. It is not a
    change-point model fitted together with the bat's direction and concentration.
    It also allows one switch only, and treats steps as independent, so the
    probabilities are too concentrated when neighboring steps are similar.

    Parameters
    ----------
    log_ratio : array (steps, draws)
        :func:`unwrap.mixture.directed_log_ratio` of each step in recorded order.
    usable : array of bool (steps,)
        False for a step without a usable heading. It is ignored, and cannot be
        an onset.

    Returns
    -------
    array (steps + 1,)
        The probabilities averaged over the draws. The last one is "never directed".
    """
    evidence = np.where(usable[:, None], log_ratio, 0.0)
    from_step = np.cumsum(evidence[::-1], axis=0)[::-1]
    from_step = np.where(usable[:, None], from_step, -np.inf)
    options = np.vstack([from_step, np.zeros(log_ratio.shape[1])])
    return softmax(options, axis=0).mean(axis=1)


def onset_peaks(probability, prob=0.90, min_gap=5):
    """The peaks of an onset posterior, each with its part of the highest density region.

    The region holds the most probable steps, added in order of their probability
    until they reach ``prob``. A posterior with several peaks gives a region of
    several parts, unlike one interval, which would also cover the improbable steps
    between the peaks. Parts with fewer than ``min_gap`` steps between them count as
    one peak. Probabilities are given that the flight becomes directed at some step.

    Parameters
    ----------
    probability : array (steps + 1,)
        The result of :func:`onset_probability`.
    prob : float
        The probability of the region.
    min_gap : int
        The smallest number of steps between two peaks.

    Returns
    -------
    list of (int, int, int, float)
        The most probable step, the first step, the last step and the probability of
        each peak, in the order of the flight. Empty if "never directed" has a
        probability above 0.5.
    """
    if probability[-1] > 0.5:
        return []
    steps = probability[:-1] / probability[:-1].sum()
    ranked = np.argsort(-steps, kind="stable")
    n_steps = np.searchsorted(np.cumsum(steps[ranked]), prob - 1e-12) + 1
    region = np.sort(ranked[:n_steps])
    peaks = []
    for part in np.split(region, np.flatnonzero(np.diff(region) > min_gap) + 1):
        first, last = int(part[0]), int(part[-1])
        inside = steps[first:last + 1]
        peaks.append((first + int(np.argmax(inside)), first, last, float(inside.sum())))
    return peaks


def main_onset(peaks):
    """The most probable step of the peak with the highest probability
    (:func:`onset_peaks`)."""
    return max(peaks, key=lambda peak: peak[3])[0]
