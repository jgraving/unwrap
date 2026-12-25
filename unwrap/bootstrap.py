"""Bootstraps of headings: one sample, or groups and the headings within them.

A group is the sampling unit of a study, such as an individual. The headings
of one group are not independent, so a bootstrap of several groups resamples
the groups first.
"""
import numpy as np
import pandas as pd

from unwrap.circular import wrap_pi
from unwrap.vonmises import vonmises_pdf

__all__ = [
    "bootstrap_statistic",
    "bootstrap_mean",
    "bootstrap_mean_vector",
    "bootstrap_histogram",
    "bootstrap_kde",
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


def bootstrap_mean(values, group=None, *, n_boot=1000, seed=0):
    """Bootstrap of the mean of ``values``, one row per observation.

    Without ``group``, each replicate resamples the rows. With it, a replicate
    resamples the groups, then the rows within each one, and averages the
    groups' means, so every drawn group has the same weight whatever its
    number of rows. A group drawn twice counts twice. Rows without a group are
    left out.

    Returns an array with the replicates along the first axis and the columns
    of ``values`` after it.
    """
    values = np.asarray(values)
    n = len(values)
    rng = np.random.default_rng(seed)
    if group is None:
        def drawn_rows():
            return [rng.integers(0, n, size=n)]
    else:
        rows = _group_rows(group)
        # one generator per replicate
        seeds = iter(rng.integers(0, np.iinfo(np.int32).max, size=n_boot))

        def drawn_rows():
            return resample_groups(rows, np.random.default_rng(next(seeds)))
    out = []
    for start in range(0, n_boot, 100):
        # A mean of resampled rows is a weighted mean of the original rows.
        weights = np.zeros((min(100, n_boot - start), n))
        for w in weights:
            samples = drawn_rows()
            for sample in samples:
                w += np.bincount(sample, minlength=n) / (sample.size * len(samples))
        out.append(np.tensordot(weights, values, axes=1))
    return np.concatenate(out)


def bootstrap_histogram(y, bins=16, group=None, *, n_boot=1000, seed=0):
    """Bootstrap of the histogram of headings, as a density per radian.

    ``bins`` equal bins cover ``[-pi, pi]``. With ``group`` (the individual of
    each heading, say), groups are resampled first and the histogram is the
    mean of the groups' histograms (:func:`bootstrap_mean`). NaN are left out.

    Returns ``(centers, replicates)``: the bin centers and an array of shape
    ``[n_boot, bins]``.
    """
    y, group = _finite_headings(y, group)
    edges = np.linspace(-np.pi, np.pi, bins + 1)
    in_bin = np.searchsorted(edges, wrap_pi(y), side="right") - 1
    in_bin = np.minimum(in_bin, bins - 1)
    indicator = (in_bin[:, None] == np.arange(bins)) / np.diff(edges)
    return ((edges[:-1] + edges[1:]) / 2,
            bootstrap_mean(indicator, group, n_boot=n_boot, seed=seed))


def bootstrap_kde(y, points, kappa, group=None, *, n_boot=1000, seed=0):
    """Bootstrap of a kernel density estimate of headings, per radian.

    The kernel is a von Mises density of concentration ``kappa``
    (:func:`unwrap.vonmises.vonmises_kde`). With ``group`` (the individual of
    each heading, say), groups are resampled first and the density is the mean
    of the groups' densities (:func:`bootstrap_mean`). NaN are left out.

    Returns an array of shape ``[n_boot, len(points)]``. Take its median and
    :func:`unwrap.intervals.linear_hdi` along the first axis for a line and a
    band.
    """
    y, group = _finite_headings(y, group)
    kernels = vonmises_pdf(np.asarray(points, float), y[:, None], kappa)
    return bootstrap_mean(kernels, group, n_boot=n_boot, seed=seed)


def _finite_headings(y, group):
    y = np.asarray(y, float)
    keep = np.isfinite(y)
    if not keep.any():
        raise ValueError("There are no headings to resample.")
    return y[keep], None if group is None else np.asarray(group)[keep]


def bootstrap_mean_vector(y, n_boot=1000, seed=0):
    """Bootstrap of the mean direction and mean resultant length of one sample.

    Returns two arrays of ``n_boot`` values, or two empty arrays when there
    are no headings.
    """
    y = np.asarray(y, float)
    if y.size == 0:
        return np.array([]), np.array([])
    mean = bootstrap_statistic(np.exp(1j * y), np.mean, n_boot, seed)
    return wrap_pi(np.angle(mean)), np.abs(mean)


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
        Headings without a group are left out.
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
    levels = np.zeros(y.size, int) if condition is None else np.asarray(condition)
    conditions = np.unique(levels[np.isfinite(y)])
    samples = [[unit[rows[(levels[rows] == c) & np.isfinite(y[rows])]] for c in conditions]
               for rows in _group_rows(group)]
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
                out[c, :, b] = wrap_pi(np.angle(mean)), np.abs(mean)
    if condition is None:
        return tuple(out[0])
    return {c: tuple(values) for c, values in zip(conditions.tolist(), out)}


def _group_rows(group):
    """The rows of each group, in the order of :func:`sorted_groups`."""
    labels = pd.Series(np.asarray(group))
    names = labels.astype(str).where(labels.notna())
    return [np.flatnonzero(names == name) for name in sorted_groups(group)]


def sorted_groups(group):
    """The labels of the groups as strings, sorted as numbers where possible."""
    labels = pd.Series(np.asarray(group)).dropna().astype(str).unique().tolist()
    try:
        return sorted(labels, key=float)
    except ValueError:
        return sorted(labels)
