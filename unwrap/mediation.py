"""How much of a treatment's effect each mediator carries.

A treatment can change a response directly and through other variables that
it also changes, its mediators. :func:`split_effect` splits the total effect
into the direct part and one part per mediator, for any model whose response
can be predicted for a table of predictor values.

It takes three steps: draw pairs of a control and a treated observation
(:class:`CounterfactualPairs`), predict the response with every subset of the
treatment and its mediators moved to their treated values, and divide the
total change among them with causal Shapley values (:func:`shapley_split`).
"""
from dataclasses import dataclass, field
from itertools import combinations
from math import factorial

import numpy as np
import pandas as pd

from unwrap.intervals import linear_hdi

__all__ = ["DIRECT", "CounterfactualPairs", "EffectSplit", "shapley_split", "split_effect"]

#: Name of the treatment itself among the factors of a split.
DIRECT = "Direct"


def subsets(names):
    """Every subset of ``names``, the smallest first."""
    return [frozenset(c) for r in range(len(names) + 1) for c in combinations(names, r)]


class CounterfactualPairs:
    """``n_pairs`` random pairs of a control and a treated row of ``data``.

    :meth:`table` gives the predictors of the pairs with some of the factors
    at their treated values. See :func:`split_effect` for the arguments.
    """

    def __init__(self, data, treatment, mediators, *, levels=(0, 1), n_pairs=800,
                 within="interventional", n_match=10, seed=0):
        if within not in ("interventional", "conditional"):
            raise ValueError(f"within must be 'interventional' or 'conditional', got {within!r}")
        self.mediators = {name: [columns] if isinstance(columns, str) else list(columns)
                          for name, columns in mediators.items()}
        if DIRECT in self.mediators:
            raise ValueError(f"{DIRECT!r} is the treatment's own effect; rename the mediator")
        columns = [c for group in self.mediators.values() for c in group]
        missing = [c for c in [treatment, *columns] if c not in data]
        if missing:
            raise KeyError(f"columns not in the data: {missing}")
        self.data, self.treatment, self.levels = data, treatment, tuple(levels)

        rng = np.random.default_rng(seed)
        control, treated = (np.flatnonzero((data[treatment] == level).to_numpy())
                            for level in self.levels)
        if not control.size or not treated.size:
            raise ValueError(f"{treatment!r} needs rows at both levels {self.levels}")
        self.control = rng.choice(control, n_pairs)
        self.treated = rng.choice(treated, n_pairs)
        # The rows that give the mediators which are not moved, for each
        # subset that is.
        self.unmoved = {moved: self.control for moved in subsets(list(self.mediators))}
        if within == "conditional":
            self._match(control, n_match, rng)

    def _match(self, control, n_match, rng):
        """Take the unmoved mediators from a control row that is similar to
        the treated row in the moved ones."""
        from scipy.spatial import cKDTree

        if not 1 <= n_match <= control.size:
            raise ValueError(f"n_match={n_match} needs between 1 and {control.size} control rows")
        first = {name: self.data[columns[0]].to_numpy(float)
                 for name, columns in self.mediators.items()}
        z = {name: (v - v[control].mean()) / v[control].std() for name, v in first.items()}
        for moved in subsets(list(self.mediators))[1:-1]:
            X = np.column_stack([z[name] for name in self.mediators if name in moved])
            _, nearest = cKDTree(X[control]).query(X[self.treated], k=n_match)
            nearest = nearest.reshape(len(self.treated), -1)
            pick = rng.integers(0, n_match, len(self.treated))
            self.unmoved[moved] = control[nearest[np.arange(len(pick)), pick]]

    def table(self, moved=()):
        """The rows of the pairs with the factors in ``moved`` at their
        treated values. ``"Direct"`` moves the treatment itself. Columns that
        are neither the treatment nor a mediator keep the control row's."""
        moved = frozenset(moved)
        unknown = moved - set(self.mediators) - {DIRECT}
        if unknown:
            raise KeyError(f"unknown factors: {sorted(unknown)}")
        unmoved = self.unmoved[moved - {DIRECT}]
        out = self.data.iloc[self.control].reset_index(drop=True)
        rows = np.zeros(len(out), int)
        level = self.data[self.treatment].iloc[
            [self.treated[0] if DIRECT in moved else self.control[0]]]
        out[self.treatment] = level.iloc[rows].array
        for name, columns in self.mediators.items():
            source = self.treated if name in moved else unmoved
            for column in columns:
                out[column] = self.data[column].iloc[source].array
        return out


def shapley_split(responses, mediators):
    """Each factor's share of the total effect, per posterior draw.

    ``responses[S]`` is the response with the factors ``S`` (a frozenset of
    names) at their treated values, for every subset of ``mediators`` and
    ``"Direct"``. ``"Direct"`` gets the two-player Shapley value of the
    treatment against the mediators as one block, and each mediator its
    Shapley value within the block, averaged over the treatment off and on.
    """
    mediators = list(mediators)
    none, block, direct = frozenset(), frozenset(mediators), frozenset({DIRECT})
    values = {DIRECT: 0.5 * ((responses[direct] - responses[none])
                             + (responses[block | direct] - responses[block]))}
    m = len(mediators)
    for name in mediators:
        others = [other for other in mediators if other != name]
        value = np.zeros_like(responses[none])
        for base in (none, direct):
            for r in range(m):
                weight = factorial(r) * factorial(m - r - 1) / factorial(m)
                for c in combinations(others, r):
                    S = frozenset(c) | base
                    value = value + 0.5 * weight * (responses[S | {name}] - responses[S])
        values[name] = value
    return values


@dataclass
class EffectSplit:
    """The result of :func:`split_effect`.

    ``contributions`` has the posterior draws of each factor's part of the
    effect, ``"Direct"`` first, and ``responses`` those of the response with
    each subset of factors at its treated values. ``pairs`` are the pairs of
    rows (:class:`CounterfactualPairs`) that the responses are averaged over.
    """
    responses: dict
    pairs: CounterfactualPairs
    contributions: dict = field(init=False)

    def __post_init__(self):
        self.contributions = shapley_split(self.responses, self.pairs.mediators)

    @property
    def control(self):
        """The response without the treatment, per draw."""
        return self.responses[frozenset()]

    @property
    def treated(self):
        """The response with the treatment and its effects on the mediators."""
        return self.responses[frozenset(self.contributions)]

    @property
    def total(self):
        """The treatment's total effect, per draw."""
        return self.treated - self.control

    @property
    def direct(self):
        """The part that does not pass through the mediators, per draw."""
        return self.contributions[DIRECT]

    @property
    def indirect(self):
        """The part of all mediators together, per draw."""
        return self.total - self.direct

    def table(self, prob=0.90):
        """Posterior mean, ``prob`` HDI and share of the total effect: one row
        per factor, then the total and the indirect effect."""
        rows = []
        for name, draws in [*self.contributions.items(), ("Total", self.total),
                            ("Indirect", self.indirect)]:
            lo, hi = linear_hdi(draws, prob)
            rows.append({"factor": name, "mean": float(draws.mean()), "lo": lo, "hi": hi,
                         "share": float(draws.mean() / self.total.mean())})
        return pd.DataFrame(rows)


def split_effect(response, data, treatment, mediators, *, levels=(0, 1), n_pairs=800,
                 within="interventional", n_match=10, seed=0):
    """Split a treatment's total effect into a direct part and one per mediator.

    Parameters
    ----------
    response : callable
        Takes a table with the columns of ``data`` and returns the posterior
        draws of the response, ``(draws,)`` averaged over the table's rows or
        ``(draws, rows)``, also with chains and draws in separate dimensions,
        ``(chains, draws, rows)``. Every call must use the same draws in the same
        order. To predict for groups that were not in the data, use a method of
        :class:`unwrap.population.SimulatedGroups`, for example
        ``groups.alignment``.
    data : pandas.DataFrame
        The observations.
    treatment : str
        Column of the treatment.
    mediators : dict
        Name of each mediator and its column, or a list of columns that move
        together (a variable and its square, or two that are hard to
        separate).
    levels : tuple
        The treatment's control and treated values.
    n_pairs : int
        Number of random pairs of a control and a treated observation.
    within : str
        How a mediator that is not moved behaves while others are.
        ``"interventional"`` (the default) keeps the control observation's
        value, so a mediator without its own effect on the response gets zero
        even when it is correlated with others. ``"conditional"`` takes it
        from a control observation that resembles the treated one in the
        moved mediators (one of the ``n_match`` nearest, by the first column
        of each), so correlated mediators share credit. The direct, indirect
        and total effects are the same under both.
    seed : int or numpy.random.Generator
        Fixes the pairs.

    Returns
    -------
    EffectSplit
        Its ``table()`` summarizes the split.

    Notes
    -----
    This is the causal Shapley value (Heskes et al. 2020, arXiv:2011.01625)
    for the order treatment, mediators, response, with no known order among
    the mediators. The mediators move together from the values of a control
    to those of a treated observation, which keeps their joint distribution,
    and share their block's part of the effect. The parts add up to the total
    in every posterior draw. They are causal effects only if nothing
    unmeasured drives the treatment, the mediators and the response together,
    and the split among the mediators is an attribution, because their order
    is unknown. The response is predicted ``2 ** (mediators + 1)`` times.
    """
    pairs = CounterfactualPairs(data, treatment, mediators, levels=levels, n_pairs=n_pairs,
                                within=within, n_match=n_match, seed=seed)
    responses = {}
    for moved in subsets([DIRECT, *pairs.mediators]):
        table = pairs.table(moved)
        draws = np.asarray(response(table), float)
        if draws.ndim > 1:
            if draws.ndim > 3 or draws.shape[-1] != len(table):
                raise ValueError(f"response returned shape {draws.shape} for {len(table)} rows; "
                                 "it needs (draws,), (draws, rows) or (chains, draws, rows)")
            draws = draws.mean(axis=-1).ravel()
        responses[moved] = draws
    return EffectSplit(responses, pairs)
