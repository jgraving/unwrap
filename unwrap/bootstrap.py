"""Bootstraps of headings: one sample, or groups and the headings within them.

A group is the sampling unit of a study, such as an individual. The headings
of one group are not independent, so a bootstrap of several groups resamples
the groups first.
"""
import numpy as np
import pandas as pd

from unwrap.circular import circ_mod

__all__ = [
    "bootstrap_statistic",
    "bootstrap_mean_vector",
    "resample_groups",
    "hierarchical_bootstrap",
    "sorted_groups",
]


def bootstrap_statistic(values, statistic, n_boot=1000, seed=0):
    """``n_boot`` bootstrap replicates of ``statistic`` over one sample of ``values``.

    Each replicate resamples the values with replacement and stores what
    ``statistic`` returns, a number or an array.
    """
    rng = np.random.default_rng(seed)
    values = np.asarray(values)
    return np.array([statistic(values[rng.integers(0, len(values), size=len(values))])
                     for _ in range(n_boot)])


def bootstrap_mean_vector(y, n_boot=1000, seed=0):
    """Bootstrap of the mean direction and mean resultant length of one sample.

    Returns two arrays of ``n_boot`` values, or two empty arrays when there
    are no headings.
    """
    y = np.asarray(y, float)
    if y.size == 0:
        return np.array([]), np.array([])
    mean = bootstrap_statistic(np.exp(1j * y), np.mean, n_boot, seed)
    return circ_mod(np.angle(mean)), np.abs(mean)


def resample_groups(groups, rng):
    """One replicate of the two-level bootstrap: groups, then the values in them.

    ``groups`` holds one array per group. Draws as many groups as there are,
    with replacement, and resamples the values within each one. Returns the
    resampled arrays, one per drawn group, so the caller decides whether to
    pool the values or to average over groups.
    """
    picks = rng.integers(0, len(groups), size=len(groups))
    return [g[rng.integers(0, len(g), size=len(g))] if len(g) else g
            for g in (groups[i] for i in picks)]


def hierarchical_bootstrap(y, group, condition=None, *, n_boot=1000, seed=0):
    """Two-level bootstrap of the directions of several groups.

    Each replicate resamples the groups, then the headings within each one.
    It takes the mean direction of every drawn group and summarizes these
    directions, each with the same weight, by their mean direction and by
    their mean resultant length: how closely the groups agree.

    Parameters
    ----------
    y : array
        Headings in radians. NaN are left out.
    group : array
        The group of each heading: the sampling unit, such as an individual.
    condition : array, optional
        The condition of each heading, such as its treatment. The same groups
        are drawn for all conditions, so differences between them are paired.

    Returns
    -------
    dict
        ``{condition: (direction, resultant_length)}``, two arrays of
        ``n_boot`` values for every condition, in sorted order. Without
        ``condition``, just the two arrays.
    """
    y = np.asarray(y, float)
    unit = np.exp(1j * y)
    ids = np.asarray(group).astype(str)
    levels = np.zeros(y.size, int) if condition is None else np.asarray(condition)
    conditions = np.unique(levels[np.isfinite(y)])
    samples = [[unit[(ids == g) & (levels == c) & np.isfinite(y)] for c in conditions]
               for g in sorted_groups(group)]
    rng = np.random.default_rng(seed)
    out = np.full((len(conditions), 2, n_boot), np.nan)
    for b in range(n_boot):
        directions = [[] for _ in conditions]
        for i in rng.integers(0, len(samples), size=len(samples)):
            for z, drawn in zip(samples[i], directions):
                if z.size:
                    mean = z[rng.integers(0, z.size, size=z.size)].mean()
                    if np.abs(mean) > 0:
                        drawn.append(mean / np.abs(mean))
        for c, drawn in enumerate(directions):
            if drawn:
                mean = np.mean(drawn)
                out[c, :, b] = circ_mod(np.angle(mean)), np.abs(mean)
    if condition is None:
        return tuple(out[0])
    return {c: tuple(values) for c, values in zip(conditions.tolist(), out)}


def sorted_groups(group):
    """The labels of the groups as strings, sorted as numbers where possible."""
    labels = pd.Series(np.asarray(group)).dropna().astype(str).unique().tolist()
    try:
        return sorted(labels, key=float)
    except ValueError:
        return sorted(labels)
