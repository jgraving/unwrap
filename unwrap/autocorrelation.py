"""Dependence between the successive steps of a trajectory.

Models of headings usually treat the steps of an individual as independent
given its parameters. These functions measure how far that is from true.
Describe which steps follow each other with :class:`Steps`, then use

* :func:`residual_autocorrelation`: the dependence that a fitted model leaves
  unexplained, against steps in random order;
* :func:`heading_autocorrelation`: the dependence of the headings themselves,
  around each group's mean;
* :func:`turning_angle_correlation`: the correlation between successive turns,
  a criterion for the step length of :mod:`unwrap.trajectory`. Steps that
  oversample a smooth path turn the same way again and again.
  :func:`turning_angle_nulls` gives its values for independent turns and for
  independent headings.

Intervals are central intervals of level ``prob``.
"""
import numpy as np
import pandas as pd

from unwrap.posterior import broadcast_draws
from unwrap.vonmises import resultant_length_from_concentration

__all__ = ["Steps", "design_effect", "expected_vector", "heading_autocorrelation",
           "residual_autocorrelation", "shuffle_headings", "shuffle_turns",
           "turning_angle_correlation", "turning_angle_nulls"]


class Steps:
    """The order of the steps in a table with one row per step.

    Parameters
    ----------
    group : array
        The group of each step: the sampling unit, such as an individual, and
        the unit of every bootstrap and permutation.
    run : array, optional
        The run of each step, such as a recording or a flight. Steps of
        different runs never follow each other. By default each group is
        one run.
    position : array of int, optional
        The position of each step along its run. A position that no step
        has is a gap, and every step needs one.
        By default the rows of a run are in order and have no gaps.
    """

    def __init__(self, group, run=None, position=None):
        self.group = np.asarray(group)
        self.code = pd.factorize(self.group)[0]
        self.n_groups = int(self.code.max()) + 1
        labels = [self.code] if run is None else [self.code, np.asarray(run)]
        self.run = pd.MultiIndex.from_arrays(labels).factorize()[0]
        self.position = (pd.Series(self.run).groupby(self.run).cumcount().to_numpy()
                         if position is None else np.asarray(position))
        if pd.isna(self.position).any():
            raise ValueError("a step has no position; leave out the row and its position "
                             "becomes a gap")
        self.key = pd.MultiIndex.from_arrays([self.run, self.position])
        self.known_pairs = {}
        if not self.key.is_unique:
            raise ValueError("two steps of one run have the same position")

    def __len__(self):
        return self.code.size

    def pairs(self, lag=1):
        """Rows ``(i, j)`` of every pair of steps in which ``j`` comes ``lag``
        steps after ``i`` in the same run."""
        if lag not in self.known_pairs:
            j = self.key.get_indexer(pd.MultiIndex.from_arrays([self.run, self.position + lag]))
            i = np.flatnonzero(j >= 0)
            self.known_pairs[lag] = i, j[i]
        return self.known_pairs[lag]

    def sum(self, values, rows=slice(None)):
        """The sum of ``values`` (one per row in ``rows``) of each group."""
        code = self.code[rows]
        if np.iscomplexobj(values):
            return self.sum(values.real, rows) + 1j * self.sum(values.imag, rows)
        return np.bincount(code, values, self.n_groups)

    def turns(self, y):
        """The turn into each step, in ``[-pi, pi]``: its heading minus the
        heading of the step before. NaN for the first step after a gap."""
        i, j = self.pairs()
        turn = np.full(len(self), np.nan)
        turn[j] = np.angle(np.exp(1j * (y[j] - y[i])))
        return turn

    def bootstrap(self, n_boot, seed):
        """``n_boot`` resamples of the groups, ``(n_boot, n_groups)``."""
        rng = np.random.default_rng(seed)
        return rng.integers(0, self.n_groups, size=(n_boot, self.n_groups))


def central_interval(values, prob, axis=0):
    """The lower and upper bounds of the central ``prob`` interval of ``values``."""
    tail = (1 - prob) / 2
    return np.quantile(values, tail, axis), np.quantile(values, 1 - tail, axis)


def expected_vector(mu, kappa, w=1.0):
    """The mean vector of a heading, as a complex number: ``w`` times the mean
    resultant length of a von Mises distribution, in the direction ``mu``.

    ``w`` is the weight of the directed component of a von Mises-uniform
    mixture. For a mixture of several von Mises components, sum the result
    over them.
    """
    mu, kappa, w = broadcast_draws(mu, kappa, w)
    return w * resultant_length_from_concentration(kappa) * np.exp(1j * mu)


def residual_autocorrelation(y, expected, steps, lags=range(1, 11), *, n_draws=300,
                             n_permutations=200, prob=0.90, seed=0):
    """Autocorrelation that a fitted model leaves in the headings.

    The residual of a step is its unit vector minus the mean vector that the
    model expects, and the autocorrelation at lag ``k`` is the sum of the dot
    products of residuals ``k`` steps apart over the sum of their squared
    lengths. In the null the steps of each group are in random order.

    Parameters
    ----------
    y : array
        Observed headings in radians.
    expected : complex array
        :func:`expected_vector` of each step in each posterior draw,
        ``(draws, len(y))`` or ``(chains, draws, len(y))``.
    steps : Steps
    lags : iterable of int
    n_draws : int
        Posterior draws to use, spread evenly.
    n_permutations : int
        Permutations in the null, each with the residuals of one draw.

    Returns
    -------
    pandas.DataFrame
        One row per ``lag``: posterior ``mean``, ``lo`` and ``hi``, and
        ``null_mean``, ``null_lo`` and ``null_hi``.
    """
    expected = np.asarray(expected)
    expected = expected.reshape(-1, expected.shape[-1])
    keep = np.unique(np.linspace(0, len(expected) - 1, min(n_draws, len(expected))).round().astype(int))
    residual = np.exp(1j * np.asarray(y, float)) - expected[keep]
    lags = list(lags)
    pairs = [steps.pairs(lag) for lag in lags]

    def autocorrelation(e):
        scale = (np.abs(e) ** 2).sum(-1)
        return np.stack([(e[..., i] * np.conj(e[..., j])).real.sum(-1) / scale for i, j in pairs], -1)

    rho = autocorrelation(residual)
    rng = np.random.default_rng(seed)
    members = list(pd.Series(np.arange(len(steps))).groupby(steps.group).indices.values())
    null = np.empty((n_permutations, len(lags)))
    for p in range(n_permutations):
        order = np.arange(len(steps))
        for rows in members:
            order[rows] = rng.permutation(rows)
        null[p] = autocorrelation(residual[p % len(residual)][order])
    lo, hi = central_interval(rho, prob)
    null_lo, null_hi = central_interval(null, prob)
    return pd.DataFrame({"lag": lags, "mean": rho.mean(0), "lo": lo, "hi": hi,
                         "null_mean": null.mean(0), "null_lo": null_lo, "null_hi": null_hi})


def heading_autocorrelation(y, steps, lags=range(1, 11), *, n_boot=1000, prob=0.90, seed=0):
    """Autocorrelation of the headings around each group's mean vector.

    As :func:`residual_autocorrelation`, without a model: the residuals are
    taken from the mean of each group's unit vectors, and the interval
    comes from resampling groups. Returns a DataFrame with ``lag``,
    ``mean``, ``lo`` and ``hi``.
    """
    lags = list(lags)
    u = np.exp(1j * np.asarray(y, float))
    centre = steps.sum(u) / np.bincount(steps.code)
    e = u - centre[steps.code]
    scale = steps.sum(np.abs(e) ** 2)
    products = np.empty((len(lags), steps.n_groups))
    for row, lag in enumerate(lags):
        i, j = steps.pairs(lag)
        products[row] = steps.sum((e[i] * np.conj(e[j])).real, i)
    pick = steps.bootstrap(n_boot, seed)
    lo, hi = central_interval(products[:, pick].sum(-1) / scale[pick].sum(-1), prob, axis=1)
    return pd.DataFrame({"lag": lags, "mean": products.sum(1) / scale.sum(), "lo": lo, "hi": hi})


def design_effect(rho):
    """What autocorrelations at successive lags do to an interval that assumes
    independent steps: ``(1 + 2 sum(rho), its square root)``, the factors by
    which its variance and its width are too small."""
    effect = 1 + 2 * float(np.sum(rho))
    return effect, float(np.sqrt(effect))


def turn_products(y, steps):
    """The six sums over each group from which :func:`pearson` computes the
    correlation of the sines of its successive turns, ``(6, n_groups)``."""
    turn = steps.turns(y)
    i, j = steps.pairs()
    both = np.isfinite(turn[i]) & np.isfinite(turn[j])
    i, j = i[both], j[both]
    a, b = np.sin(turn[i]), np.sin(turn[j])
    return np.stack([steps.sum(v, i) for v in (np.ones_like(a), a, b, a * a, b * b, a * b)])


def pearson(n, a, b, aa, bb, ab):
    """Pearson correlation from the number of pairs and the sums of the two
    variables, their squares and their product."""
    return (ab - a * b / n) / np.sqrt((aa - a ** 2 / n) * (bb - b ** 2 / n))


def turning_angle_correlation(y, steps, *, n_boot=1000, prob=0.90, seed=0):
    """Correlation between the sines of successive turns.

    A turn is the difference between two successive headings, and two turns
    are successive when they share a step. Returns ``(r, lo, hi, n_pairs)``,
    pooled over groups, with an interval from resampling them (NaN for
    ``n_boot=0``).
    """
    sums = turn_products(np.asarray(y, float), steps)
    r, n_pairs = float(pearson(*sums.sum(1))), int(sums[0].sum())
    if not n_boot:
        return r, np.nan, np.nan, n_pairs
    lo, hi = central_interval(pearson(*sums[:, steps.bootstrap(n_boot, seed)].sum(-1)), prob)
    return r, float(lo), float(hi), n_pairs


def shuffle_headings(y, steps, rng):
    """The headings with each group's values in random order: it stays as
    directed as it was, but its steps are independent."""
    y = np.asarray(y, float)
    out = np.empty_like(y)
    out[np.argsort(steps.code, kind="stable")] = y[np.lexsort((rng.random(len(y)), steps.code))]
    return out


def shuffle_turns(y, steps, rng):
    """Headings rebuilt from each group's turns in random order.

    Every unbroken chain of steps keeps its first heading and every
    group keeps its turns, but successive turns are independent: a
    correlated random walk with the group's own turns.
    """
    y = np.asarray(y, float)
    turn = steps.turns(y)
    rows = np.flatnonzero(np.isfinite(turn))
    code = steps.code[rows]
    turn[rows[np.argsort(code, kind="stable")]] = turn[rows[np.lexsort((rng.random(len(rows)), code))]]
    order = np.lexsort((steps.position, steps.run))
    turn, y = turn[order], y[order]
    first = np.isnan(turn)
    chain = np.cumsum(first) - 1
    walked = pd.Series(np.where(first, 0.0, turn)).groupby(chain).cumsum().to_numpy()
    out = np.empty_like(y)
    out[order] = np.angle(np.exp(1j * (y[first][chain] + walked)))
    return out


def turning_angle_nulls(y, steps, *, n_permutations=200, prob=0.90, seed=0):
    """The turning-angle correlation of independent turns and of independent
    headings, ``{"turns": (mean, lo, hi), "headings": (mean, lo, hi)}``.

    With independent ``turns`` (:func:`shuffle_turns`) it is close to zero. An
    observed correlation in that range is the criterion for the step length:
    the steps no longer oversample the path. With independent ``headings``
    (:func:`shuffle_headings`) it is negative, because two successive turns
    share a heading, and it approaches -1/2 for directed groups.
    """
    rng = np.random.default_rng(seed)
    out = {}
    for name, shuffle in (("turns", shuffle_turns), ("headings", shuffle_headings)):
        r = np.array([turning_angle_correlation(shuffle(y, steps, rng), steps, n_boot=0)[0]
                      for _ in range(n_permutations)])
        out[name] = (float(r.mean()), *map(float, central_interval(r, prob)))
    return out
