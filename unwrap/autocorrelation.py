"""Dependence between the successive steps of a trajectory.

Models of headings usually treat the steps of an individual as independent, given
its parameters. These functions measure how far that is from true. Describe which
steps follow each other with :class:`Steps`, then use one of:

- :func:`residual_autocorrelation`: the dependence that a fitted model does not
  explain;
- :func:`heading_autocorrelation`: the dependence of the headings around the mean of
  each group, without a model;
- :func:`step_length_correlation`: the correlation between successive turns at each
  step length, to choose the step length of :mod:`unwrap.trajectory`.

All intervals are central intervals. The guide
`Rediscretizing trajectories <https://circularstats.org/unwrap/rediscretization/>`_
explains how to choose the step length.
"""
import warnings

import numpy as np
import pandas as pd

from unwrap.posterior import broadcast_draws
from unwrap.vonmises import resultant_length_from_concentration

__all__ = ["Steps", "residual_autocorrelation", "expected_vector", "heading_autocorrelation",
           "design_effect", "step_length_correlation", "turning_angle_correlation",
           "turning_angle_nulls", "shuffle_headings", "shuffle_turns"]


class Steps:
    """The order of the steps in a table with one row per step.

    Parameters
    ----------
    group : array_like
        The group of each step: the sampling unit, such as an individual. The bootstraps
        and permutations resample groups.
    sequence : array_like, optional
        The sequence of each step: an uninterrupted stretch of steps, such as a
        recording or a flight. Steps of different sequences never follow each other. By
        default each group is one sequence.
    position : array_like of int, optional
        The position of each step along its sequence. A position without a step is a gap.
        By default the rows of a sequence are in order and have no gaps.
    run : array_like, optional
        The old name of ``sequence``. It still works, with a warning, and will be removed.

    Attributes
    ----------
    group : numpy.ndarray
        The group of each step.
    code : numpy.ndarray of int
        The group of each step as a number from 0.
    n_groups : int
        Number of groups.
    sequence : numpy.ndarray of int
        The sequence of each step as a number from 0.
    position : numpy.ndarray of int
        The position of each step along its sequence.

    Raises
    ------
    ValueError
        If a step has no position, or two steps of a sequence have the same one.

    Examples
    --------
    Two groups. The second one has no step at position 2:

    >>> from unwrap.autocorrelation import Steps
    >>> steps = Steps(["a", "a", "a", "b", "b", "b"], position=[0, 1, 2, 0, 1, 3])
    >>> i, j = steps.pairs(lag=1)
    >>> list(zip(i.tolist(), j.tolist()))
    [(0, 1), (1, 2), (3, 4)]
    """

    def __init__(self, group, sequence=None, position=None, *, run=None):
        if run is not None:
            if sequence is not None:
                raise TypeError("give sequence, not run as well: run is its old name")
            warnings.warn("the argument run of Steps is now called sequence", FutureWarning,
                          stacklevel=2)
            sequence = run
        self.group = np.asarray(group)
        self.code = pd.factorize(self.group)[0]
        self.n_groups = int(self.code.max()) + 1
        labels = [self.code] if sequence is None else [self.code, np.asarray(sequence)]
        self.sequence = pd.MultiIndex.from_arrays(labels).factorize()[0]
        self.position = (pd.Series(self.sequence).groupby(self.sequence).cumcount().to_numpy()
                         if position is None else np.asarray(position))
        if pd.isna(self.position).any():
            raise ValueError("a step has no position; leave out the row and its position "
                             "becomes a gap")
        self.key = pd.MultiIndex.from_arrays([self.sequence, self.position])
        self.known_pairs = {}
        if not self.key.is_unique:
            raise ValueError("two steps of one sequence have the same position")

    def __len__(self):
        return self.code.size

    @property
    def run(self):
        """The old name of ``sequence``."""
        warnings.warn("Steps.run is now called Steps.sequence", FutureWarning, stacklevel=2)
        return self.sequence

    def pairs(self, lag=1):
        """Rows of every pair of steps that are ``lag`` steps apart in the same sequence.

        Parameters
        ----------
        lag : int
            Number of steps between the two.

        Returns
        -------
        i, j : numpy.ndarray of int
            The rows of the earlier and of the later step of each pair.
        """
        if lag not in self.known_pairs:
            j = self.key.get_indexer(pd.MultiIndex.from_arrays([self.sequence, self.position + lag]))
            i = np.flatnonzero(j >= 0)
            self.known_pairs[lag] = i, j[i]
        return self.known_pairs[lag]

    def sum(self, values, rows=slice(None)):
        """Sum values within each group.

        Parameters
        ----------
        values : array_like
            One value per step in ``rows``, real or complex.
        rows : array_like of int or slice
            The steps to use. The default is all.

        Returns
        -------
        numpy.ndarray
            One sum per group.
        """
        code = self.code[rows]
        if np.iscomplexobj(values):
            return self.sum(values.real, rows) + 1j * self.sum(values.imag, rows)
        return np.bincount(code, values, self.n_groups)

    def turns(self, y):
        """The turn into each step: its heading minus the heading of the step before.

        Parameters
        ----------
        y : array_like
            The heading of each step, in radians.

        Returns
        -------
        numpy.ndarray
            The turns in ``[-π, π]``. The first step after a gap has NaN.
        """
        i, j = self.pairs()
        turn = np.full(len(self), np.nan)
        turn[j] = np.angle(np.exp(1j * (y[j] - y[i])))
        return turn

    def bootstrap(self, n_boot, seed):
        """Draw groups with replacement.

        Parameters
        ----------
        n_boot : int
            Number of samples.
        seed : int or numpy.random.Generator
            Seed of the random numbers.

        Returns
        -------
        numpy.ndarray of int
            The numbers of the drawn groups, ``(n_boot, n_groups)``.
        """
        rng = np.random.default_rng(seed)
        return rng.integers(0, self.n_groups, size=(n_boot, self.n_groups))


def central_interval(values, prob, axis=0):
    """The lower and upper bounds of the central ``prob`` interval of ``values``."""
    tail = (1 - prob) / 2
    return np.quantile(values, tail, axis), np.quantile(values, 1 - tail, axis)


def expected_vector(mu, kappa, w=1.0):
    """Mean vector of a heading under a von Mises or von Mises-uniform mixture.

    Its length is ``w`` times the mean resultant length of the von Mises distribution,
    and its direction is ``mu``.

    Parameters
    ----------
    mu : array_like or xarray.DataArray
        Mean direction in radians, for each draw and observation.
    kappa : array_like or xarray.DataArray
        Concentration.
    w : array_like or xarray.DataArray
        Mixture weight of the von Mises component of a von Mises-uniform mixture. For a
        mixture of several von Mises components, add the vectors of the components, each
        with its weight.

    Returns
    -------
    numpy.ndarray
        The vectors as complex numbers.

    See Also
    --------
    residual_autocorrelation : Uses it as ``expected``.
    unwrap.posterior.graph_response_params : The parameters of a Bambi fit.

    Examples
    --------
    >>> from unwrap.autocorrelation import expected_vector
    >>> vector = expected_vector(0.0, 2.0)
    >>> round(float(vector.real), 3)
    0.698
    """
    mu, kappa, w = broadcast_draws(mu, kappa, w)
    return w * resultant_length_from_concentration(kappa) * np.exp(1j * mu)


def residual_autocorrelation(y, expected, steps, lags=range(1, 11), *, n_draws=300,
                             n_permutations=200, prob=0.90, seed=0):
    """Autocorrelation of the headings that a fitted model does not explain.

    The residual of a step is the unit vector of its heading minus the mean vector that
    the model predicts. The autocorrelation at a lag is the sum of the dot products of
    residuals that many steps apart, divided by the sum of their squared lengths. It is
    compared with the same steps in random order within each group.

    Parameters
    ----------
    y : array_like
        Observed headings in radians.
    expected : array_like of complex
        The predicted mean vector of each step in each posterior draw, from
        :func:`expected_vector`: ``(draws, steps)`` or ``(chains, draws, steps)``.
    steps : Steps
        Which steps follow each other.
    lags : iterable of int
        The lags to compute.
    n_draws : int
        Number of posterior draws to use, spread evenly.
    n_permutations : int
        Number of random orders.
    prob : float
        Probability mass of the intervals.
    seed : int
        Seed of the random orders.

    Returns
    -------
    pandas.DataFrame
        One row per ``lag``: the posterior ``mean`` and its interval (``lo``, ``hi``), and
        the mean and interval for steps in random order (``null_mean``, ``null_lo``,
        ``null_hi``).

    See Also
    --------
    heading_autocorrelation : The dependence without a model.
    design_effect : How much too narrow the intervals of the model are.

    Examples
    --------
    Independent headings of 5 groups, with the parameters that generated them:

    >>> import numpy as np
    >>> from unwrap.autocorrelation import Steps, expected_vector, residual_autocorrelation
    >>> rng = np.random.default_rng(5)
    >>> steps = Steps(np.repeat(np.arange(5), 100))
    >>> y = rng.vonmises(0.0, 2.0, 500)
    >>> expected = expected_vector(np.zeros((10, 500)), 2.0)
    >>> table = residual_autocorrelation(y, expected, steps, lags=[1, 2])
    >>> print(table[["lag", "mean", "null_lo", "null_hi"]].round(2).to_string(index=False))
     lag  mean  null_lo  null_hi
       1 -0.02    -0.05     0.06
       2 -0.01    -0.05     0.05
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
    """Autocorrelation of the headings around the mean vector of each group.

    It is computed as in :func:`residual_autocorrelation`, but the residuals are taken
    from the mean of each group's unit vectors instead of the prediction of a model.

    Parameters
    ----------
    y : array_like
        Headings in radians.
    steps : Steps
        Which steps follow each other.
    lags : iterable of int
        The lags to compute.
    n_boot : int
        Number of bootstrap samples of the groups, for the interval.
    prob : float
        Probability mass of the interval.
    seed : int
        Seed of the bootstrap.

    Returns
    -------
    pandas.DataFrame
        One row per ``lag``: the autocorrelation ``mean`` and its interval (``lo``,
        ``hi``).

    See Also
    --------
    residual_autocorrelation : The dependence that a model does not explain.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.autocorrelation import Steps, heading_autocorrelation
    >>> rng = np.random.default_rng(1)
    >>> y = np.cumsum(rng.normal(0, 0.5, (8, 200)), axis=1)     # 8 random walks
    >>> table = heading_autocorrelation(y.ravel(), Steps(np.repeat(np.arange(8), 200)),
    ...                                 lags=[1, 5])
    >>> table[["lag", "mean"]].round(2)
       lag  mean
    0    1  0.87
    1    5  0.51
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
    """How much autocorrelation widens an interval that assumes independent steps.

    Parameters
    ----------
    rho : array_like
        The autocorrelations at the successive lags 1, 2, ..., up to where they reach
        zero.

    Returns
    -------
    variance : float
        The factor by which the variance is too small, ``1 + 2 * sum(rho)``.
    width : float
        The factor by which the interval is too narrow, the square root of it.

    Examples
    --------
    >>> from unwrap.autocorrelation import design_effect
    >>> variance, width = design_effect([0.4, 0.2, 0.1])
    >>> round(variance, 2), round(width, 2)
    (2.4, 1.55)
    """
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

    A turn is the difference between two successive headings. Steps that are shorter
    than the bends of a smooth path turn the same way again and again, which makes this
    correlation positive.

    Parameters
    ----------
    y : array_like
        Headings in radians.
    steps : Steps
        Which steps follow each other.
    n_boot : int
        Number of bootstrap samples of the groups, or 0 for no interval.
    prob : float
        Probability mass of the interval.
    seed : int
        Seed of the bootstrap.

    Returns
    -------
    r : float
        Pearson's correlation, pooled over the groups.
    lo, hi : float
        Its interval, or NaN for ``n_boot=0``.
    n_pairs : int
        Number of pairs of successive turns.

    See Also
    --------
    turning_angle_nulls : The correlation for independent turns or headings.
    step_length_correlation : The correlation at several step lengths.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.autocorrelation import Steps, turning_angle_correlation
    >>> rng = np.random.default_rng(1)
    >>> y = rng.vonmises(0.0, 2.0, 1000)                    # independent headings
    >>> steps = Steps(np.repeat(np.arange(10), 100))
    >>> r, lo, hi, n_pairs = turning_angle_correlation(y, steps)
    >>> round(r, 2), n_pairs
    (-0.33, 980)
    """
    sums = turn_products(np.asarray(y, float), steps)
    r, n_pairs = float(pearson(*sums.sum(1))), int(sums[0].sum())
    if not n_boot:
        return r, np.nan, np.nan, n_pairs
    lo, hi = central_interval(pearson(*sums[:, steps.bootstrap(n_boot, seed)].sum(-1)), prob)
    return r, float(lo), float(hi), n_pairs


def shuffle_headings(y, steps, rng):
    """Put the headings of each group in random order.

    Each group keeps its headings, but its steps become independent.

    Parameters
    ----------
    y : array_like
        Headings in radians.
    steps : Steps
        Which steps follow each other.
    rng : numpy.random.Generator
        Source of the random numbers.

    Returns
    -------
    numpy.ndarray
        The headings in the new order.

    See Also
    --------
    shuffle_turns : Keep the turns instead of the headings.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.autocorrelation import Steps, shuffle_headings
    >>> steps = Steps(["a", "a", "a", "b", "b"])
    >>> shuffle_headings([0.1, 0.2, 0.3, 1.0, 2.0], steps, np.random.default_rng(1))
    array([0.3, 0.1, 0.2, 2. , 1. ])
    """
    y = np.asarray(y, float)
    out = np.empty_like(y)
    out[np.argsort(steps.code, kind="stable")] = y[np.lexsort((rng.random(len(y)), steps.code))]
    return out


def shuffle_turns(y, steps, rng):
    """Rebuild the headings from the turns of each group in random order.

    The result is a correlated random walk with the turns of the group. Every unbroken
    stretch of steps keeps its first heading and every group keeps its turns, but successive
    turns are independent.

    Parameters
    ----------
    y : array_like
        Headings in radians.
    steps : Steps
        Which steps follow each other.
    rng : numpy.random.Generator
        Source of the random numbers.

    Returns
    -------
    numpy.ndarray
        The new headings in ``[-π, π]``.

    See Also
    --------
    shuffle_headings : Make the headings independent.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.autocorrelation import Steps, shuffle_turns
    >>> steps = Steps(["a", "a", "a", "a"])
    >>> shuffle_turns([0.0, 0.1, 0.3, 0.6], steps, np.random.default_rng(1)).round(1)
    array([0. , 0.3, 0.4, 0.6])
    """
    y = np.asarray(y, float)
    turn = steps.turns(y)
    rows = np.flatnonzero(np.isfinite(turn))
    code = steps.code[rows]
    turn[rows[np.argsort(code, kind="stable")]] = turn[rows[np.lexsort((rng.random(len(rows)), code))]]
    order = np.lexsort((steps.position, steps.sequence))
    turn, y = turn[order], y[order]
    first = np.isnan(turn)
    chain = np.cumsum(first) - 1
    walked = pd.Series(np.where(first, 0.0, turn)).groupby(chain).cumsum().to_numpy()
    out = np.empty_like(y)
    out[order] = np.angle(np.exp(1j * (y[first][chain] + walked)))
    return out


def turning_angle_nulls(y, steps, *, n_permutations=200, prob=0.90, seed=0):
    """Turning-angle correlation for independent turns and for independent headings.

    Parameters
    ----------
    y : array_like
        Headings in radians.
    steps : Steps
        Which steps follow each other.
    n_permutations : int
        Number of random orders.
    prob : float
        Probability mass of the intervals.
    seed : int
        Seed of the random orders.

    Returns
    -------
    dict
        ``"turns"`` and ``"headings"``, each with the mean and the interval of the
        correlation, ``(mean, lo, hi)``.

    See Also
    --------
    turning_angle_correlation : The observed correlation.

    Notes
    -----
    With independent turns (:func:`shuffle_turns`), the correlation is close to zero. If
    the observed one lies in that range, the steps no longer oversample the path. With
    independent headings (:func:`shuffle_headings`), it is negative, because two
    successive turns share a heading, and it approaches -1/2 for strongly directed
    groups.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.autocorrelation import Steps, turning_angle_nulls
    >>> y = np.random.default_rng(1).vonmises(0.0, 5.0, 500)
    >>> nulls = turning_angle_nulls(y, Steps(np.repeat(np.arange(5), 100)))
    >>> round(nulls["turns"][0], 2), round(nulls["headings"][0], 2)
    (-0.01, -0.48)
    """
    rng = np.random.default_rng(seed)
    out = {}
    for name, shuffle in (("turns", shuffle_turns), ("headings", shuffle_headings)):
        r = np.array([turning_angle_correlation(shuffle(y, steps, rng), steps, n_boot=0)[0]
                      for _ in range(n_permutations)])
        out[name] = (float(r.mean()), *map(float, central_interval(r, prob)))
    return out


# --------------------------------------------------------------------------
# The turning-angle correlation at each step length
# --------------------------------------------------------------------------
def first_crossings(xy, along, start, step_length):
    """The first-crossing walk on straight lines between the recorded positions
    ``xy``, from ``start`` along the path. ``along`` is the path length at each
    position. Returns the step points and their path lengths."""
    n = len(xy)
    i = min(int(np.searchsorted(along, start, side="right")) - 1, n - 2)
    here, at = xy[i] + (start - along[i]) / (along[i + 1] - along[i]) * (xy[i + 1] - xy[i]), start
    points, lengths = [here], [at]
    while True:
        # the first recorded position a step length away: the line that ends
        # there leaves the circle, because every line before it stays inside
        first, chunk, j = i + 1, 64, None
        while first < n:
            far = ((xy[first:first + chunk] - here) ** 2).sum(1) >= step_length ** 2
            if far.any():
                j = first + int(far.argmax())
                break
            first, chunk = first + chunk, 2 * chunk
        if j is None:
            return np.array(points), np.array(lengths)
        begin, begin_at = (here, at) if j - 1 <= i else (xy[j - 1], along[j - 1])
        line, offset = xy[j] - begin, begin - here
        a, b, c = line @ line, 2 * offset @ line, offset @ offset - step_length ** 2
        t = min((-b + np.sqrt(max(b * b - 4 * a * c, 0.0))) / (2 * a), 1.0)
        here, at, i = begin + t * line, begin_at + t * np.sqrt(a), j - 1
        points.append(here)
        lengths.append(at)


def turns_from_starts(pieces, step_length, n_starts):
    """The turns of one individual, cut into steps from each starting point.

    One ``(sine, position, followed)`` per start: the sine of each turn, where
    along the path it is (the pieces end to end), and whether the next turn
    comes from the same piece. Also returns the length of the path."""
    starts, offset = [[] for _ in range(n_starts)], 0.0
    for piece in pieces:
        xy = np.asarray(piece, float)
        xy = xy[np.r_[True, (np.diff(xy, axis=0) != 0).any(1)]]  # standing still
        if len(xy) < 2:
            continue
        along = np.r_[0.0, np.hypot(*np.diff(xy, axis=0).T).cumsum()]
        first = first_crossings(xy, along, 0.0, step_length)
        for k, turns in enumerate(starts):
            if len(first[1]) < 2:
                break  # the piece never gets one step length away
            points, at = first if k == 0 else first_crossings(
                xy, along, first[1][1] * k / n_starts, step_length)
            step = np.diff(points, axis=0)
            sine = np.sin(np.diff(np.arctan2(step[:, 1], step[:, 0])))
            if len(sine):
                turns.append((sine, at[1:-1] + offset, np.arange(len(sine)) < len(sine) - 1))
        offset += along[-1]
    empty = (np.empty(0), np.empty(0), np.empty(0, bool))
    return [tuple(map(np.concatenate, zip(*turns))) if turns else empty
            for turns in starts], offset


def nearest_turns(position, reference):
    """The turn of ``reference`` nearest to each ``position`` along the path,
    and whether it is the first one matched to that turn."""
    right = np.clip(np.searchsorted(reference, position), 1, max(len(reference) - 1, 1))
    left = right - 1
    right = np.minimum(right, len(reference) - 1)
    near = np.where(position - reference[left] < reference[right] - position, left, right)
    return near, np.r_[True, np.diff(near) != 0]


def pair_sums(a, b):
    """What :func:`pearson` needs of the pairs ``(a, b)`` along the last axis."""
    return (np.full(a.shape[:-1], a.shape[-1]), a.sum(-1), b.sum(-1), (a * a).sum(-1),
            (b * b).sum(-1), (a * b).sum(-1))


def individual_turn_correlation(turns, path_length, *, min_pairs, block_steps, n_draws, rng):
    """The turning-angle correlation of one individual, averaged over its
    starting points, with ``n_draws`` values for shuffled turns and for
    resampled blocks of its path. ``None`` without a usable start."""
    turns = [t for t in turns if t[2].sum() >= min_pairs]
    if not turns:
        return None
    n_starts, longest = len(turns), max(len(t[0]) for t in turns)
    observed = np.empty(n_starts)
    shuffled, resampled = np.empty((n_starts, n_draws)), np.empty((n_starts, n_draws))

    # One shuffle per draw for all starts: the turns of one start, the
    # reference, get random ranks, and a turn of another start takes the rank of
    # the nearest of them along the path.
    reference = rng.integers(n_starts, size=n_draws)
    ranks = rng.random((n_draws, longest))
    # The same blocks of path for all starts, on a circle.
    n_blocks = max(1, int(np.ceil(np.mean([len(t[0]) for t in turns]) / block_steps)))
    begin = rng.random((n_draws, n_blocks)) * path_length
    end = begin + path_length / n_blocks

    for k, (sine, position, followed) in enumerate(turns):
        i = np.flatnonzero(followed)
        a, b = sine[i], sine[i + 1]
        with np.errstate(divide="ignore", invalid="ignore"):
            observed[k] = pearson(*pair_sums(a, b))
            for r in range(n_starts):
                draws = np.flatnonzero(reference == r)
                if not len(draws):
                    continue
                near, first = nearest_turns(position, turns[r][1])
                key = np.where(first, ranks[draws][:, near], rng.random((len(draws), len(sine))))
                order = sine[key.argsort(1)]
                shuffled[k, draws] = pearson(*pair_sums(order[:, i], order[:, i + 1]))
            middle = (position[i] + position[i + 1]) / 2
            a, b = a - sine.mean(), b - sine.mean()  # so that the sums stay exact
            total = np.stack([np.r_[0.0, v.cumsum()]
                              for v in (np.ones_like(a), a, b, a * a, b * b, a * b)])
            upto = total[:, np.searchsorted(middle, end)] - total[:, np.searchsorted(middle, begin)]
            wrapped = total[:, np.searchsorted(middle, end - path_length)]
            sums = (upto + wrapped).sum(-1)
            enough = sums[0] >= 3
            resampled[k] = np.where(enough, pearson(*np.where(enough, sums, np.nan)), np.nan)
    return observed.mean(), finite_mean(shuffled), finite_mean(resampled)


def finite_mean(values):
    """Mean over the first axis of the finite values, NaN where there are none."""
    ok = np.isfinite(values)
    with np.errstate(invalid="ignore"):
        return np.where(ok, values, 0.0).sum(0) / ok.sum(0)


def step_length_correlation(trajectories, step_lengths, *, n_starts=10, min_pairs=10, block_steps=4,
                            n_draws=1000, prob=0.90, seed=0):
    """Correlation between successive turns at each step length, to choose one.

    At a step length that is too short, the steps oversample the path: a bend spans
    several steps, so successive turns are alike. The correlation is compared with that
    of the same turns in random order.

    Parameters
    ----------
    trajectories : list
        The recorded trajectory of each individual: an array of positions, ``(n, 2)``, or a
        list of such arrays for a trajectory with gaps.
    step_lengths : float or sequence of float
        The step lengths to try, in the unit of the positions.
    n_starts : int
        Number of starting points per trajectory.
    min_pairs : int
        Number of pairs of successive turns that a start needs. An individual without such
        a start is left out at that step length.
    block_steps : float
        Length of the blocks of path that the bootstrap resamples, in steps.
    n_draws : int
        Number of random orders and of bootstrap samples.
    prob : float
        Probability mass of the intervals.
    seed : int
        Seed of the random numbers.

    Returns
    -------
    pandas.DataFrame
        One row per ``step_length``:

        - ``r``, ``lo``, ``hi``: the correlation and its interval;
        - ``null_mean``, ``null_lo``, ``null_hi``: mean and interval for turns in random
          order;
        - ``passes``: whether ``r`` is not above ``null_hi``;
        - ``individuals``: number of individuals;
        - ``pairs``: number of pairs of turns, averaged over the starts and summed over
          individuals.

    Raises
    ------
    ValueError
        If a step length is not positive.

    See Also
    --------
    unwrap.trajectory.rediscretize_trajectories : Cut trajectories into steps of the
        chosen length.

    Notes
    -----
    **Starting points.** Where a walk along a trajectory starts is arbitrary, and each
    start gives other steps. Every trajectory is therefore cut into steps from
    ``n_starts`` points, spaced evenly up to the first crossing
    (:func:`unwrap.trajectory.rediscretize_trajectory`). The correlation is Pearson's,
    between the sines of successive turns. It is averaged over the starts of an
    individual and then over individuals, which all count the same.

    **Intervals.** The bootstrap resamples individuals and, within each, blocks of its
    path. The starts of an individual cut the same path, so they share each random order
    and each set of blocks. Otherwise the interval of the null would be too narrow.

    **False alarms.** On simulated trajectories without excess correlation, about 10%
    failed instead of the nominal 5%, so a narrow failure is weak evidence.

    Examples
    --------
    Simulated smooth paths, whose bends are longer than the shortest step:

    >>> import numpy as np
    >>> from unwrap.autocorrelation import step_length_correlation
    >>> rng = np.random.default_rng(1)
    >>> turn = rng.normal(0, 0.03, (3, 10000))
    >>> bend = np.array([np.convolve(t, np.ones(10), mode="same") for t in turn])
    >>> heading = np.cumsum(bend, axis=1)
    >>> paths = np.cumsum(np.stack([np.cos(heading), np.sin(heading)], -1), axis=1)
    >>> table = step_length_correlation(list(paths), [2, 80], n_draws=200)
    >>> print(table[["step_length", "r", "null_hi", "passes"]].round(2).to_string(index=False))
     step_length    r  null_hi  passes
             2.0 0.87     0.01   False
            80.0 0.01     0.14    True
    """
    pieces = [[trajectory] if getattr(trajectory, "ndim", 0) == 2 else list(trajectory)
              for trajectory in trajectories]
    rows = []
    for step_length in np.atleast_1d(np.asarray(step_lengths, float)):
        if not step_length > 0:
            raise ValueError("a step length must be positive")
        rng = np.random.default_rng(seed)
        kept, pairs = [], 0.0
        for trajectory in pieces:
            turns, path_length = turns_from_starts(trajectory, step_length, n_starts)
            result = individual_turn_correlation(
                turns, path_length, min_pairs=min_pairs, block_steps=block_steps,
                n_draws=n_draws, rng=rng)
            if result is not None and np.isfinite(result[0]):
                kept.append(result)
                pairs += np.mean([t[2].sum() for t in turns])
        row = {"step_length": step_length, "individuals": len(kept), "pairs": pairs}
        if kept:
            r, shuffled, resampled = (np.stack(v) for v in zip(*kept))
            # Repeated blocks lower the correlation of a short path, so each
            # individual's draws are centred on its own correlation.
            resampled += (r - np.nanmean(resampled, 1))[:, None]
            individual = rng.integers(len(kept), size=(n_draws, len(kept)))
            draw = rng.integers(n_draws, size=individual.shape)
            lo, hi = central_interval(np.nanmean(resampled[individual, draw], 1), prob)
            null = np.nanmean(shuffled, 0)
            null_lo, null_hi = central_interval(null, prob)
            row |= {"r": r.mean(), "lo": lo, "hi": hi, "null_mean": null.mean(),
                    "null_lo": null_lo, "null_hi": null_hi, "passes": bool(r.mean() <= null_hi)}
        rows.append(row)
    columns = ["step_length", "r", "lo", "hi", "null_mean", "null_lo", "null_hi", "passes",
               "individuals", "pairs"]
    return pd.DataFrame(rows).reindex(columns=columns)
