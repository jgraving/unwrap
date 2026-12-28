"""The directedness of each bat along its flight, and the change point from
undirected to directed flight. Re-exported by :mod:`bat_homing.posthoc`.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.special import softmax

from unwrap.intervals import linear_hdi, linear_hdi_mean
from unwrap.link.numpy import inverse_logit
from unwrap.mixture import directed_log_ratio
from unwrap.posterior import stack_draws
from unwrap.vonmises import log_i0

from .numerics import step_parameter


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


def evidence_by_flight(tracks, observed, tags, mu, kappa):
    """The evidence for directed flight in each step, one flight at a time.

    Parameters
    ----------
    tracks : one row per recorded step, in order within each ``tag``.
    observed : the rows of ``tracks`` with a bearing, with ``HeadingRadians``.
    tags : array (bats,)
    mu, kappa : arrays (draws, bats)
        The direction and concentration of the bats in ``tags``.

    Yields
    ------
    ``tag``, ``flight`` (the bat's steps with a bearing), ``usable`` (False for a
    step across a tracking gap) and ``log_ratio``, the log odds of the directedness
    of each step in every posterior draw (steps, draws).
    """
    for i, tag in enumerate(tags):
        flight = tracks[tracks["tag"] == tag]
        heading = observed["HeadingRadians"].reindex(flight.index).to_numpy()
        found = np.isfinite(heading)
        flight = flight[found]
        yield (tag, flight, flight["gap_before"].to_numpy() != 1,
               directed_log_ratio(heading[found][:, None], mu[:, i], kappa[:, i]))


def flight_evidence(idata, observed, tracks):
    """:func:`evidence_by_flight` for a fitted mixture ``idata``, whose observations
    are the rows of ``observed``."""
    # Direction and concentration are the same for all steps of a bat.
    tags, first = np.unique(observed["tag"].to_numpy(), return_index=True)
    mu, kappa = (stack_draws(step_parameter(idata.posterior, name).isel(step=first))
                 for name in ("mu", "kappa"))
    yield from evidence_by_flight(tracks, observed, tags, mu, kappa)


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


def sample_onsets(log_ratio, usable, rng):
    """One onset per posterior draw, drawn from its probabilities in that draw
    (:func:`onset_probability` before averaging over the draws).

    Parameters
    ----------
    log_ratio : array (steps, draws)
    usable : array of bool (steps,)
    rng : numpy.random.Generator

    Returns
    -------
    array of int (draws,)
        The index of the first directed step, or the number of steps for a draw in
        which the flight is never directed.
    """
    from_step = np.cumsum(np.where(usable[:, None], log_ratio, 0.0)[::-1], axis=0)[::-1]
    options = np.vstack([np.where(usable[:, None], from_step, -np.inf), np.zeros(log_ratio.shape[1])])
    # The largest option after adding Gumbel noise is a draw from the softmax.
    return np.argmax(options + rng.gumbel(size=options.shape), axis=0)


def align_to_onset(values, usable, onsets, before, after):
    """The ``values`` (steps, draws) of a flight around the onset of each draw.

    Returns an array (before + after, draws) with the ``before`` steps that precede the
    onset and the ``after`` steps from the onset on. It is NaN beyond both ends of the
    flight, at steps that are not usable, and in draws without an onset
    (:func:`sample_onsets`).
    """
    n = len(values)
    steps = np.arange(-before, after)[:, None] + onsets
    inside = (steps >= 0) & (steps < n) & (onsets < n)
    steps = np.clip(steps, 0, n - 1)
    return np.where(inside & usable[steps], np.take_along_axis(values, steps, axis=0), np.nan)


def null_directedness(kappa, n_angles=720):
    """The mean directedness that a bat with concentration ``kappa`` would have if all its
    headings were uniform (undirected null) or all came from its von Mises component
    (directed null). Both are expected values, not limits. Returns two arrays with the
    shape of ``kappa``."""
    kappa = np.asarray(kappa, float)
    angles = (np.arange(n_angles) + .5) / n_angles * np.pi  # the density is symmetric
    log_ratio = kappa[..., None] * np.cos(angles) - log_i0(kappa)[..., None]
    directedness = inverse_logit(log_ratio)
    return directedness.mean(axis=-1), (directedness * np.exp(log_ratio)).mean(axis=-1)


def mean_over_bats(sums, counts, *, min_bats=5, hdi_prob=0.90, seed=20261219):
    """The mean of a group of bats in each bin, weighting every step equally.

    Parameters
    ----------
    sums, counts : arrays (bats, bins, draws)
        The sum over the steps of a bat in each bin, and their number.
    min_bats : int
        A bin is NaN if fewer bats have steps in it, on average over the draws.
    hdi_prob : float
        The probability of the HDI.
    seed : int
        The seed of the Bayesian bootstrap. Each posterior draw has its own random
        weights of the bats, so the HDI includes the variation between bats.

    Returns
    -------
    dict
        ``mean``, ``lo`` and ``hi``, arrays (bins,).
    """
    weights = np.random.default_rng(seed).dirichlet(np.ones(len(sums)), size=sums.shape[-1])
    shown = (counts > 0).sum(axis=0).mean(axis=-1) >= min_bats
    total = np.einsum("sb,bks->ks", weights, counts[:, shown])
    draws = np.einsum("sb,bks->ks", weights, sums[:, shown]) / np.where(total > 0, total, np.nan)
    result = {name: np.full(len(shown), np.nan) for name in ("mean", "lo", "hi")}
    result["mean"][shown] = sums[:, shown].sum(axis=(0, 2)) / counts[:, shown].sum(axis=(0, 2))
    result["lo"][shown], result["hi"][shown] = linear_hdi(draws, hdi_prob, axis=1, skipna=True)
    return result


def cumulative_probability(aligned, before):
    """The probability that a whole stretch of flight next to the onset was directed.

    The log odds of the steps between the onset and each distance from it are summed,
    outward on both sides, and transformed with the inverse logit. This compares a
    stretch with directed steps only against one with undirected steps only, with equal
    prior odds. It treats steps as independent. At the onset itself no step has been
    summed, so the probability there is 0.5 for every flight.

    Parameters
    ----------
    aligned : array (before + after, draws)
        The log ratio of each step from :func:`align_to_onset`.
    before : int
        The number of steps before the onset.

    Returns
    -------
    array (before + after, draws)
        The probability with all steps up to and including each one. It is NaN beyond
        the ends of the flight.
    """
    known = np.isfinite(aligned)
    filled = np.where(known, aligned, 0.0)
    # Outward from the onset. The sum continues across an unusable step in the flight.
    total = np.concatenate([np.cumsum(filled[:before][::-1], axis=0)[::-1],
                            np.cumsum(filled[before:], axis=0)])
    in_flight = np.concatenate([np.logical_or.accumulate(known[:before], axis=0),
                                np.logical_or.accumulate(known[before:][::-1], axis=0)[::-1]])
    return np.where(in_flight, inverse_logit(total), np.nan)


def null_log_ratios(kappa, n_steps, rng):
    """The log ratio (:func:`unwrap.mixture.directed_log_ratio`) of ``n_steps`` simulated
    headings in each posterior draw, uniform (undirected null) or from the bat's von
    Mises component (directed null). ``kappa`` has one value per draw. Returns two
    arrays (n_steps, draws)."""
    shape = (n_steps, len(kappa))
    return (directed_log_ratio(rng.uniform(-np.pi, np.pi, shape), 0.0, kappa),
            directed_log_ratio(rng.vonmises(0.0, kappa, shape), 0.0, kappa))


def describe_onset(flight, usable, log_ratio, probability, peaks, *, step_length_m=20.0,
                   hdi_prob=0.90):
    """What :func:`bat_homing.onset_plots.plot_onsets` draws for one flight.

    ``flight``, ``usable`` and ``log_ratio`` come from :func:`flight_evidence`,
    ``probability`` from :func:`onset_probability` and ``peaks`` from
    :func:`onset_peaks`. Returns a dict with the flight's ``steps``, the posterior mean
    ``directedness`` of each step, the ``cumulative`` directedness (its mean and
    pointwise HDI), the path distance ``remaining_km`` after each step, the
    ``probability`` of an onset at each step, and the ``peaks``.
    """
    cumulative = np.cumsum(np.where(usable[:, None], log_ratio, 0.0), axis=0)
    directedness = inverse_logit(log_ratio).mean(axis=1)
    return {"steps": flight,
            "directedness": np.where(usable, directedness, np.nan),
            "cumulative": np.stack([cumulative.mean(axis=1),
                                    *linear_hdi(cumulative, hdi_prob, axis=1)]),
            "remaining_km": np.arange(len(flight))[::-1] * step_length_m / 1000,
            "probability": probability[:-1],
            "first_usable": int(np.argmax(usable)),
            "peaks": peaks}


def onset_table(onsets):
    """One row per peak of each flight's onset, from the results of
    :func:`describe_onset` by tag: its probability, and the path distance (km) that
    remains at its most probable step and at the ends of its HDI."""
    rows = []
    for tag, flight in onsets.items():
        remaining = flight["remaining_km"]
        for step, first, last, probability in flight["peaks"]:
            rows.append({"Bat": tag, "Treatment": flight["steps"]["treatmentName"].iloc[0],
                         "Flight (km)": remaining[0], "Probability": probability,
                         "Onset (km remaining)": remaining[step],
                         "90% HDI (km remaining)": f"{remaining[first]:.2f} to {remaining[last]:.2f}"})
    return pd.DataFrame(rows)


def onset_summary(onsets):
    """The onsets of all flights in each treatment, from the results of
    :func:`describe_onset` by tag. The distance flown before the onset is that of the
    most probable peak."""
    rows = []
    for flight in onsets.values():
        if not flight["peaks"]:
            continue
        step, remaining = main_onset(flight["peaks"]), flight["remaining_km"]
        rows.append({"treatment": flight["steps"]["treatment"].iloc[0],
                     "Treatment": flight["steps"]["treatmentName"].iloc[0],
                     "several": len(flight["peaks"]) > 1,
                     "start": step == flight["first_usable"],
                     "before": remaining[0] - remaining[step]})
    bats = pd.DataFrame(rows).groupby(["treatment", "Treatment"], observed=True)
    before = bats["before"]
    return pd.DataFrame({
        "Bats": bats.size(),
        "Bats with more than one peak": bats["several"].sum(),
        "Directed from the first step": bats["start"].sum(),
        "Flown before the onset (km): median": before.median(),
        "Lowest": before.min(), "Highest": before.max()}).droplevel(0)
