"""Bootstraps of headings, for one sample or for groups of headings.

A group is the sampling unit of a study, such as an individual. The headings
of one group are not independent, so a bootstrap of several groups resamples
the groups first and then the headings within each one.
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
    """Bootstrap replicates of any statistic of one sample.

    Parameters
    ----------
    values : array_like
        The sample. Its first axis is resampled with replacement.
    statistic : callable
        Function of one resampled array. It returns a number or an array.
    n_boot : int, default 1000
        Number of replicates.
    seed : int, default 0
        Seed of the random numbers.

    Returns
    -------
    numpy.ndarray
        The statistic of every replicate, with the replicates along the first axis.

    See Also
    --------
    bootstrap_mean_vector : The mean direction and mean resultant length.
    resample_groups : For a statistic of groups.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.bootstrap import bootstrap_statistic
    >>> from unwrap.circular import resultant_length
    >>> headings = np.random.default_rng(1).vonmises(0.0, 2.0, size=50)
    >>> replicates = bootstrap_statistic(headings, resultant_length)
    >>> np.quantile(replicates, [0.05, 0.95]).round(2)
    array([0.62, 0.79])
    """
    rng = np.random.default_rng(seed)
    values = np.asarray(values)
    return np.array([statistic(values[rng.integers(0, len(values), size=len(values))])
                     for _ in range(n_boot)])


def bootstrap_mean(values, group=None, *, n_boot=1000, seed=0):
    """Bootstrap replicates of a mean, for one sample or for groups.

    With ``group``, every replicate resamples the groups, then the rows within
    each one, and averages the means of the groups. Every group has the same
    weight, whatever its number of rows.

    Parameters
    ----------
    values : array_like
        One row per observation, with any number of columns.
    group : array_like, optional
        The group of each observation. Observations without a group are left out.
    n_boot : int, default 1000
        Number of replicates.
    seed : int, default 0
        Seed of the random numbers.

    Returns
    -------
    numpy.ndarray
        The means, with the replicates along the first axis and the columns of
        ``values`` after it.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.bootstrap import bootstrap_mean
    >>> speed = [1.0, 1.2, 0.9, 2.1, 2.3, 1.6]
    >>> individual = ["a", "a", "a", "b", "b", "c"]
    >>> replicates = bootstrap_mean(speed, individual, n_boot=2000)
    >>> np.quantile(replicates, [0.05, 0.95]).round(2)
    array([1.18, 2.03])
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
    """Bootstrap replicates of a histogram of headings.

    Parameters
    ----------
    y : array_like
        Headings in radians. NaN are left out.
    bins : int, default 16
        Number of equal bins from -π to π.
    group : array_like, optional
        The group of each heading. With it, every replicate resamples the groups
        first, and the histogram is the mean of the histograms of the groups.
    n_boot : int, default 1000
        Number of replicates.
    seed : int, default 0
        Seed of the random numbers.

    Returns
    -------
    centers : numpy.ndarray
        The centers of the bins, in radians.
    replicates : numpy.ndarray
        The density per radian, with the shape (replicates, bins).

    Raises
    ------
    ValueError
        If there are no headings.

    See Also
    --------
    bootstrap_kde : A smooth density instead of bins.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.bootstrap import bootstrap_histogram
    >>> headings = np.random.default_rng(1).vonmises(0.0, 2.0, size=200)
    >>> centers, replicates = bootstrap_histogram(headings, bins=4)
    >>> np.median(replicates, axis=0).round(2)
    array([0.02, 0.29, 0.31, 0.03])
    """
    y, group = _finite_headings(y, group)
    edges = np.linspace(-np.pi, np.pi, bins + 1)
    in_bin = np.searchsorted(edges, wrap_pi(y), side="right") - 1
    in_bin = np.minimum(in_bin, bins - 1)
    indicator = (in_bin[:, None] == np.arange(bins)) / np.diff(edges)
    return ((edges[:-1] + edges[1:]) / 2,
            bootstrap_mean(indicator, group, n_boot=n_boot, seed=seed))


def bootstrap_kde(y, points, kappa, group=None, *, n_boot=1000, seed=0):
    """Bootstrap replicates of a kernel density estimate of headings.

    Parameters
    ----------
    y : array_like
        Headings in radians. NaN are left out.
    points : array_like
        Angles at which to evaluate the density, in radians.
    kappa : float
        Concentration of the von Mises kernel. A higher value smooths less.
    group : array_like, optional
        The group of each heading. With it, every replicate resamples the groups
        first, and the density is the mean of the densities of the groups.
    n_boot : int, default 1000
        Number of replicates.
    seed : int, default 0
        Seed of the random numbers.

    Returns
    -------
    numpy.ndarray
        The density per radian, with the shape (replicates, points).

    Raises
    ------
    ValueError
        If there are no headings.

    See Also
    --------
    unwrap.vonmises.vonmises_kde : The estimate without its uncertainty.

    Examples
    --------
    The density with a 90% band, to compare with the density of a fitted model:

    >>> import numpy as np
    >>> from unwrap.bootstrap import bootstrap_kde
    >>> from unwrap.intervals import linear_hdi
    >>> headings = np.random.default_rng(1).vonmises(0.0, 2.0, size=200)
    >>> points = np.linspace(-np.pi, np.pi, 5)
    >>> replicates = bootstrap_kde(headings, points, kappa=15)
    >>> line = np.median(replicates, axis=0)
    >>> lo, hi = linear_hdi(replicates, prob=0.9, axis=0)
    >>> line.round(2)
    array([0.01, 0.08, 0.45, 0.08, 0.01])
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
    """Bootstrap replicates of the circular mean and mean resultant length.

    Parameters
    ----------
    y : array_like
        The headings of one sample, in radians.
    n_boot : int, default 1000
        Number of replicates.
    seed : int, default 0
        Seed of the random numbers.

    Returns
    -------
    direction, resultant_length : numpy.ndarray
        ``n_boot`` values of each. Both are empty when there are no headings.

    See Also
    --------
    hierarchical_bootstrap : For headings of several groups.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.bootstrap import bootstrap_mean_vector
    >>> from unwrap.intervals import circ_hdi_centered
    >>> headings = np.random.default_rng(1).vonmises(0.5, 2.0, size=50)
    >>> direction, length = bootstrap_mean_vector(headings)
    >>> [round(value, 2) for value in circ_hdi_centered(direction, prob=0.9)]
    [0.58, 0.37, 0.77]
    """
    y = np.asarray(y, float)
    if y.size == 0:
        return np.array([]), np.array([])
    mean = bootstrap_statistic(np.exp(1j * y), np.mean, n_boot, seed)
    return wrap_pi(np.angle(mean)), np.abs(mean)


def resample_groups(groups, rng):
    """Resample groups, and the values within them, once.

    It is one replicate of the two-level bootstrap. Use it in a loop for a
    statistic that the other functions do not cover.

    Parameters
    ----------
    groups : sequence of numpy.ndarray
        The values of each group.
    rng : numpy.random.Generator
        Source of the random numbers.

    Returns
    -------
    list of numpy.ndarray
        As many arrays as there are groups. A group can appear more than once,
        with different values.

    See Also
    --------
    hierarchical_bootstrap : The mean direction of groups, and how closely
        they agree.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.bootstrap import resample_groups
    >>> groups = [np.array([1, 2, 3]), np.array([10, 20])]
    >>> resample_groups(groups, np.random.default_rng(1))
    [array([3, 3, 1]), array([10, 20])]
    """
    picks = rng.integers(0, len(groups), size=len(groups))
    return [g[rng.integers(0, len(g), size=len(g))] if len(g) else g
            for g in (groups[i] for i in picks)]


def hierarchical_bootstrap(y, group, condition=None, *, n_boot=1000, seed=0):
    """Bootstrap replicates of the mean direction of groups and how closely they agree.

    Every replicate resamples the groups, then the headings within each one. It
    calculates the mean direction of every group, and then the circular mean and
    the mean resultant length of these directions. Every group has the same
    weight.

    Parameters
    ----------
    y : array_like
        Headings in radians. NaN are left out.
    group : array_like
        The group of each heading. Headings without a group are left out.
    condition : array_like, optional
        The condition of each heading, such as its treatment. Every replicate uses
        the same groups for all conditions, so differences between conditions are
        paired.
    n_boot : int, default 1000
        Number of replicates.
    seed : int, default 0
        Seed of the random numbers.

    Returns
    -------
    tuple or dict
        ``(direction, resultant_length)``, two arrays with one value per
        replicate. The mean resultant length measures how closely the mean
        directions of the groups agree. With ``condition``, a dict with one such
        pair per condition.

    Examples
    --------
    Five individuals with ten headings each:

    >>> import numpy as np
    >>> from unwrap.bootstrap import hierarchical_bootstrap
    >>> rng = np.random.default_rng(1)
    >>> individual = np.repeat(np.arange(5), 10)
    >>> direction = rng.vonmises(0.0, 5.0, size=5)
    >>> headings = rng.vonmises(direction[individual], 3.0)
    >>> direction, length = hierarchical_bootstrap(headings, individual)
    >>> np.quantile(length, [0.05, 0.95]).round(2)
    array([0.75, 0.97])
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
    """Labels of the groups, in sorted order.

    Parameters
    ----------
    group : array_like
        The group of each observation. Missing labels are left out.

    Returns
    -------
    list of str
        The distinct labels as strings, sorted as numbers when all of them are
        numbers.

    Examples
    --------
    >>> from unwrap.bootstrap import sorted_groups
    >>> sorted_groups([10, 9, 10, 2])
    ['2', '9', '10']
    """
    labels = pd.Series(np.asarray(group)).dropna().astype(str).unique().tolist()
    try:
        return sorted(labels, key=float)
    except ValueError:
        return sorted(labels)
