"""Dependence between the successive steps of a trajectory.

Models of headings usually treat the steps of an individual as independent
given its parameters. These functions measure how far that is from true.
Describe which steps follow each other with :class:`Steps`, then use

* :func:`residual_autocorrelation`: the dependence that a fitted model leaves
  unexplained, against steps in random order;
* :func:`heading_autocorrelation`: the dependence of the headings themselves,
  around each group's mean;
* :func:`step_length_correlation`: the correlation between successive turns of
  recorded trajectories at each step length, a criterion for the step length of
  :mod:`unwrap.trajectory`. Steps that oversample a smooth path turn the same
  way again and again;
* :func:`turning_angle_correlation`: the same correlation for one table of
  steps, pooled over groups. :func:`turning_angle_nulls` gives its values for
  independent turns and for independent headings.

Intervals are central intervals of level ``prob``.
"""
import numpy as np
import pandas as pd

from unwrap.posterior import broadcast_draws
from unwrap.vonmises import resultant_length_from_concentration

__all__ = ["Steps", "design_effect", "expected_vector", "heading_autocorrelation",
           "residual_autocorrelation", "shuffle_headings", "shuffle_turns",
           "step_length_correlation", "turning_angle_correlation", "turning_angle_nulls"]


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

    ``w`` is the mixture weight of the von Mises component of a von Mises-uniform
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
    """Correlation between successive turns at each step length, averaged over
    starting points.

    Where a walk along a trajectory starts is arbitrary, and one start gives one of
    many equally good sets of steps. So every trajectory is cut into steps from
    ``n_starts`` points, spaced evenly along the path up to the first crossing
    (:func:`unwrap.trajectory.rediscretize_trajectory` describes the walk). The
    correlation is Pearson's, between the sines of successive turns, for each
    individual and start. It is averaged over the starts of an individual and
    then over individuals, which all count the same.

    In the null each individual's turns are in random order. The interval comes
    from resampling individuals and, within each, blocks of its path. The starts
    of an individual cut the same path, so they share each shuffle and each set
    of blocks. Shuffling them separately would make the null too narrow.

    A step length passes when the correlation is not above the null: the steps
    no longer oversample the path. On simulated trajectories whose correlation equals
    the null, about 10% failed instead of the nominal 5%, so a narrow failure is
    weak evidence.

    Parameters
    ----------
    trajectories : list
        The recorded trajectory of each individual: an array of positions,
        ``(n, 2)``, or a list of such arrays for a trajectory with gaps. A step or a
        pair of turns never spans two pieces.
    step_lengths : float or sequence of float
        In the unit of the positions.
    n_starts : int
        Starting points per trajectory.
    min_pairs : int
        Pairs of successive turns a start needs. An individual without such a
        start is left out at that step length.
    block_steps : float
        Length of the resampled blocks of path, in steps.
    n_draws : int
        Shuffles and resamples.

    Returns
    -------
    pandas.DataFrame
        One row per step length: the correlation ``r``, its interval ``lo`` and
        ``hi``, the null (``null_mean``, ``null_lo``, ``null_hi``), ``passes``,
        the number of ``individuals`` and ``pairs``, the mean number of pairs
        per start over all individuals.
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
