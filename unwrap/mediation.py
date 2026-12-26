"""How much of a treatment's effect passes through each mediator.

A treatment can change a response directly and through other variables that it
also changes, its mediators. :func:`split_effect` splits the total effect into a
direct part and one part per mediator, for any model whose response can be
predicted for a table of predictors.

It does so in three steps: it draws pairs of a control and a treated observation
(:class:`CounterfactualPairs`), predicts the response with every subset of the
treatment and the mediators at their treated values, and divides the total
change with causal Shapley values (:func:`shapley_split`).
"""
from dataclasses import dataclass, field
from itertools import combinations
from math import factorial

import numpy as np
import pandas as pd

from unwrap.intervals import linear_hdi

__all__ = ["split_effect", "EffectSplit", "CounterfactualPairs", "shapley_split", "DIRECT"]

DIRECT = "Direct"
"""Name of the treatment itself among the factors of a split."""


def subsets(names):
    """Every subset of ``names``, the smallest first."""
    return [frozenset(c) for r in range(len(names) + 1) for c in combinations(names, r)]


class CounterfactualPairs:
    """Random pairs of a control and a treated observation.

    :func:`split_effect` makes the pairs and predicts the response for them.

    Parameters
    ----------
    data : pandas.DataFrame
        The observations.
    treatment : str
        Column of the treatment.
    mediators : dict of str to str or list of str
        The column of each mediator, or several columns that move together.
    levels : tuple
        The control value and the treated value of the treatment.
    n_pairs : int
        Number of pairs.
    within : {'interventional', 'conditional'}
        How a mediator that is not moved behaves while others are. See
        :func:`split_effect`.
    n_match : int
        Number of similar control observations to choose from with
        ``within="conditional"``.
    seed : int or numpy.random.Generator
        Seed of the pairs.

    Attributes
    ----------
    control, treated : numpy.ndarray
        Rows of ``data`` that form the pairs.
    mediators : dict of str to list of str
        The columns of each mediator.
    levels : tuple
        The control value and the treated value.

    Raises
    ------
    KeyError
        If a column is not in the data.
    ValueError
        If a level of the treatment has no rows, or an argument is not valid.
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
        """Predictors of the pairs, with some factors at their treated values.

        Parameters
        ----------
        moved : iterable of str
            The factors to take from the treated observation: names of mediators, and
            ``"Direct"`` for the treatment itself. The others keep their control values.

        Returns
        -------
        pandas.DataFrame
            One row per pair, with the columns of the data. Columns that are neither the
            treatment nor a mediator have the values of the control observation.

        Raises
        ------
        KeyError
            If a factor is unknown.
        """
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
    """Divide a total effect among the treatment and its mediators.

    Parameters
    ----------
    responses : dict of frozenset to numpy.ndarray
        The response for every subset of ``mediators`` and ``"Direct"``: the key is
        the set of factors at their treated values, the value the posterior draws.
    mediators : iterable of str
        Names of the mediators.

    Returns
    -------
    dict of str to numpy.ndarray
        The part of each factor in every draw, ``"Direct"`` first. The parts sum to
        the total effect.

    See Also
    --------
    split_effect : Computes the responses as well.

    Notes
    -----
    ``"Direct"`` gets the Shapley value of the treatment against all mediators as
    one block. Each mediator gets its Shapley value within the block, averaged over
    the treatment at its control and at its treated value.

    Examples
    --------
    A response that rises by 1 with the treatment and by 2 with the mediator, plus 1
    when both change:

    >>> import numpy as np
    >>> from unwrap.mediation import shapley_split
    >>> responses = {frozenset(): np.array([0.0]),
    ...              frozenset({"Direct"}): np.array([1.0]),
    ...              frozenset({"speed"}): np.array([2.0]),
    ...              frozenset({"Direct", "speed"}): np.array([4.0])}
    >>> shapley_split(responses, ["speed"])
    {'Direct': array([1.5]), 'speed': array([2.5])}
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
    """The effect of a treatment, split into its parts.

    :func:`split_effect` returns it. All effects are arrays with one value per
    posterior draw, and :meth:`table` summarizes them.

    Parameters
    ----------
    responses : dict of frozenset to numpy.ndarray
        The response with each subset of the factors at their treated values.
    pairs : CounterfactualPairs
        The pairs of observations that the responses are averaged over.

    Attributes
    ----------
    contributions : dict of str to numpy.ndarray
        The part of each factor, ``"Direct"`` first.
    control : numpy.ndarray
        The response without the treatment.
    treated : numpy.ndarray
        The response with the treatment and its effects on the mediators.
    total : numpy.ndarray
        The total effect, ``treated - control``.
    direct : numpy.ndarray
        The part that does not pass through the mediators.
    indirect : numpy.ndarray
        The part of all mediators together, ``total - direct``.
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
        """The response with the treatment and its effects on the mediators, per draw."""
        return self.responses[frozenset(self.contributions)]

    @property
    def total(self):
        """The total effect of the treatment, per draw."""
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
        """Summarize the parts of the effect.

        Parameters
        ----------
        prob : float
            Probability mass of the highest density interval (HDI).

        Returns
        -------
        pandas.DataFrame
            One row per ``factor``, then the total and the indirect effect, with the
            posterior ``mean``, its HDI (``lo``, ``hi``) and ``share``, the mean divided
            by the mean of the total effect.
        """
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
        A function that takes a table with the columns of ``data`` and returns
        posterior draws of the response: ``(draws,)``, averaged over the rows of the
        table, or ``(draws, rows)`` or ``(chains, draws, rows)``. Every call must
        use the same draws in the same order. For groups that were not in the data,
        use a method of :class:`unwrap.population.SimulatedGroups`, such as
        ``groups.alignment``.
    data : pandas.DataFrame
        The observations.
    treatment : str
        Column of the treatment.
    mediators : dict of str to str or list of str
        The column of each mediator, under the name to report. Give a list of
        columns that move together, such as a variable and its square.
    levels : tuple
        The control value and the treated value of the treatment.
    n_pairs : int
        Number of random pairs of a control and a treated observation.
    within : {'interventional', 'conditional'}
        How a mediator that is not moved behaves while others are.
        ``"interventional"`` keeps the value of the control observation. A mediator
        without an effect on the response then gets zero, even when it is correlated
        with one that has an effect. ``"conditional"`` takes the value from a control
        observation that resembles the treated one in the moved mediators, so
        correlated mediators share the effect.
    n_match : int
        With ``within="conditional"``, the number of most similar control
        observations to choose from. Similarity is measured by the first column of
        each mediator.
    seed : int or numpy.random.Generator
        Seed of the pairs.

    Returns
    -------
    EffectSplit
        The parts of the effect in every posterior draw. Its method ``table``
        summarizes them.

    Raises
    ------
    KeyError
        If a column is not in the data.
    ValueError
        If a level of the treatment has no rows, or ``response`` returns an array of
        the wrong shape.

    See Also
    --------
    unwrap.population.SimulatedGroups : Predictions for new groups.

    Notes
    -----
    The parts are causal Shapley values
    (`Heskes et al. 2020 <https://arxiv.org/abs/2011.01625>`_) for the order
    treatment, mediators, response, with no known order among the mediators. The
    mediators move together from the values of a control observation to those of a
    treated one, which keeps their joint distribution.

    - The parts sum to the total effect in every posterior draw.
    - The direct, indirect and total effects do not depend on ``within``.
    - The parts are causal effects only if nothing unmeasured affects the treatment,
      the mediators and the response together. The split among the mediators is an
      attribution, because their order is not known.
    - The response is predicted ``2 ** (number of mediators + 1)`` times.

    Examples
    --------
    A response that depends on the treatment and on speed, which the treatment also
    raises. Here ``response`` returns one draw:

    >>> import numpy as np, pandas as pd
    >>> from unwrap.mediation import split_effect
    >>> rng = np.random.default_rng(1)
    >>> treated = np.repeat([0, 1], 200)
    >>> data = pd.DataFrame({"treated": treated, "speed": rng.normal(treated, 0.1)})
    >>> def response(table):
    ...     return (0.5 * table["treated"] + 1.5 * table["speed"]).to_numpy()[None, :]
    >>> split = split_effect(response, data, "treated", {"Speed": "speed"})
    >>> split.table()[["factor", "mean", "share"]].round(2)
         factor  mean  share
    0    Direct   0.5   0.25
    1     Speed   1.5   0.75
    2     Total   2.0   1.00
    3  Indirect   1.5   0.75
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
