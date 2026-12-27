"""Posterior predictive checks of headings.

A posterior predictive check compares the observed headings with headings that
the fitted model simulates. :func:`predictive_check` does so for one summary,
such as the mean resultant length, in any cells of the data: per condition, per
individual, or in bins of a predictor. It summarizes the headings, or the mean
directions of groups of them, so it checks a multilevel model at each of its levels.
"""
import numpy as np
import pandas as pd

from unwrap.cells import label_cells
from unwrap.circular import circular_mean, resultant_length, wrap_pi
from unwrap.intervals import linear_hdi
from unwrap.posterior import broadcast_draws

__all__ = ["predictive_check", "simulate_headings", "quantile_bins", "alignment",
           "STATISTICS"]


def alignment(theta, axis=-1):
    """Mean cosine of headings: their alignment with direction 0.

    Parameters
    ----------
    theta : array_like
        Headings in radians, measured from the direction of interest.
    axis : int
        Axis to average along.

    Returns
    -------
    numpy.ndarray
        The mean cosine: 1 when all headings point at 0, 0 when they have no common
        direction along that axis, and -1 when all point the opposite way.

    See Also
    --------
    unwrap.circular.resultant_length : Agreement in any common direction.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.predictive import alignment
    >>> round(float(alignment(np.radians([-30, 0, 30]))), 3)
    0.911
    """
    return np.cos(theta).mean(axis=axis)


STATISTICS = {"resultant_length": resultant_length, "alignment": alignment,
              "mean_direction": circular_mean}
"""The summaries that :func:`predictive_check` accepts by name."""


def simulate_headings(mu, kappa, w=1.0, *, seed=0):
    """Simulate headings from posterior draws of the parameters.

    For models that do not simulate their own headings. A fitted Bambi model does:
    ``model.predict(idata, kind="response")``.

    Parameters
    ----------
    mu : array_like or xarray.DataArray
        Mean direction of each observation in each draw, in radians, with the
        observations along the last axis.
    kappa : array_like or xarray.DataArray
        Concentration, in a shape that can be broadcast to that of ``mu``.
    w : array_like or xarray.DataArray
        Mixture weight of the von Mises component. Below 1, headings are drawn from a
        von Mises-uniform mixture.
    seed : int
        Seed of the random numbers.

    Returns
    -------
    numpy.ndarray
        One heading per element of ``mu``, in ``[-π, π)``.

    See Also
    --------
    predictive_check : Compare the simulated headings with the observed ones.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.predictive import simulate_headings
    >>> mu = np.zeros((1000, 3))                       # 1000 draws, 3 observations
    >>> y_rep = simulate_headings(mu, kappa=2.0, w=0.9)
    >>> y_rep.shape
    (1000, 3)
    """
    rng = np.random.default_rng(seed)
    mu, kappa, w = broadcast_draws(mu, kappa, w)
    headings = wrap_pi(rng.vonmises(mu, kappa))
    undirected = rng.random(mu.shape) >= w
    headings[undirected] = rng.uniform(-np.pi, np.pi, undirected.sum())
    return headings


def quantile_bins(x, n_bins):
    """Put values into bins that hold about the same number of values.

    Parameters
    ----------
    x : array_like
        The values, without missing ones.
    n_bins : int
        Number of bins.

    Returns
    -------
    numpy.ndarray
        The bin of each value, from 0 to ``n_bins - 1``. The edges of the bins are
        quantiles of ``x``.

    Raises
    ------
    ValueError
        If a value is missing.

    Examples
    --------
    >>> from unwrap.predictive import quantile_bins
    >>> quantile_bins([1, 2, 3, 10, 20, 300], n_bins=3)
    array([0, 0, 1, 1, 2, 2])
    """
    x = np.asarray(x, float)
    if np.isnan(x).any():
        raise ValueError(f"{int(np.isnan(x).sum())} of {x.size} values are missing; leave them "
                         "out first")
    edges = np.quantile(x, np.linspace(0, 1, n_bins + 1))
    return np.clip(np.digitize(x, edges[1:-1]), 0, n_bins - 1)


def summarize_replicates(values, prob, circular):
    """Mean and HDI of replicates of a summary, NaN left out. On the circle,
    the interval is unwrapped around the mean and always contains it."""
    values = values[np.isfinite(values)]
    if not values.size:
        return np.nan, np.nan, np.nan
    if not circular:
        return float(values.mean()), *map(float, linear_hdi(values, prob))
    mean = circular_mean(values)
    low, high = linear_hdi(np.angle(np.exp(1j * (values - mean))), prob)
    # Replicates spread around the circle can have a shortest interval that
    # misses their circular mean; widen it to reach the mean.
    return mean, mean + min(float(low), 0.0), mean + max(float(high), 0.0)


def predictive_check(y, y_rep, by=None, *, group=None, statistic="resultant_length",
                     circular=None, prob=0.90):
    """Compare observed headings with headings simulated from the fitted model.

    One summary of the headings, such as the mean resultant length, is computed for
    the observed data and for one simulated data set per posterior draw, in every
    cell of ``by``. The simulated data sets have as many headings as the data, so
    their interval includes the variation expected in a sample of this size.

    Parameters
    ----------
    y : array_like
        The observed headings, in radians.
    y_rep : array_like
        The simulated headings, with one data set per draw: ``(draws, len(y))``, or
        ``(chains, draws, len(y))`` as in the ``posterior_predictive`` group of a
        Bambi or PyMC fit.
    by : array_like, pandas.Series, pandas.DataFrame or dict, optional
        The cell of each heading, such as its condition: one label per heading, or
        several as columns. By default all headings are one cell.
    group : array_like, optional
        The group of each heading: the sampling unit, such as an individual. The
        summary is then computed from the mean direction of each group in a cell,
        instead of from the headings, and describes the variation between groups. To
        check that variation, simulate ``y_rep`` for new groups from the population.
    statistic : str or callable
        The summary: ``"resultant_length"`` for how closely the headings agree,
        ``"mean_direction"``, or ``"alignment"`` for their mean cosine (measure the
        headings from the direction of interest for this one). A function takes
        ``(headings, axis)``.
    circular : bool, optional
        Whether the summary is an angle. Only needed if ``statistic`` is a function
        that returns one.
    prob : float
        Probability mass of the highest density intervals (HDI).

    Returns
    -------
    pandas.DataFrame
        One row per cell, with the labels of ``by`` as columns and

        - ``n``: number of headings, or of groups if ``group`` is given;
        - ``observed``: the summary of the observed headings;
        - ``ppc_mean``, ``ppc_low``, ``ppc_high``: mean and HDI of the summary of
          the simulated headings;
        - ``inside``: whether the observed value lies in that interval.

        The interval of an angle is unwrapped around its mean, so a bound can lie
        outside ``[-π, π)``.

    Raises
    ------
    ValueError
        If ``y`` and ``y_rep`` do not match, or a heading or label is missing.

    See Also
    --------
    simulate_headings : Simulate headings from draws of the parameters.
    quantile_bins : Bins of a predictor, for ``by``.

    Examples
    --------
    Headings from a von Mises, checked against a model with the right concentration:

    >>> import numpy as np
    >>> from unwrap.predictive import predictive_check, simulate_headings
    >>> rng = np.random.default_rng(1)
    >>> condition = np.repeat(["control", "treated"], 50)
    >>> kappa = np.where(condition == "control", 1.0, 4.0)
    >>> y = rng.vonmises(0.0, kappa)
    >>> y_rep = simulate_headings(np.zeros((500, 100)), kappa)
    >>> table = predictive_check(y, y_rep, by={"condition": condition})
    >>> print(table[["condition", "observed", "ppc_low", "ppc_high", "inside"]]
    ...       .round(2).to_string(index=False))
    condition  observed  ppc_low  ppc_high  inside
      control      0.38     0.34      0.60    True
      treated      0.85     0.82      0.91    True

    Ten individuals per condition. The mean resultant length of their mean
    directions shows how closely the individuals agree:

    >>> individual = np.tile(np.arange(10), 10)
    >>> between = predictive_check(y, y_rep, by={"condition": condition}, group=individual)
    >>> between["n"].tolist()
    [10, 10]
    """
    y = np.asarray(y, float)
    y_rep = np.asarray(y_rep, float)
    y_rep = y_rep.reshape(-1, y_rep.shape[-1])
    if y.ndim != 1 or y_rep.shape[1] != y.size:
        raise ValueError(f"y has shape {y.shape} and y_rep {y_rep.shape}: y_rep needs one "
                         "column per observed heading")
    if not np.isfinite(y).all():
        raise ValueError(f"{int((~np.isfinite(y)).sum())} of {y.size} headings are missing; leave "
                         "them out of y, y_rep, by and group first")
    circular = statistic == "mean_direction" if circular is None else circular
    if isinstance(statistic, str):
        if statistic not in STATISTICS:
            raise ValueError(f"unknown statistic {statistic!r}: use one of {sorted(STATISTICS)} "
                             "or a function")
        statistic = STATISTICS[statistic]
    if group is not None:
        group = pd.factorize(np.asarray(group))[0]
        if group.shape != y.shape or (group < 0).any():
            raise ValueError("group needs one label per heading, without missing ones")

    rows = []
    for labels, index in label_cells(by, y.size):
        observed, simulated = y[index], y_rep[:, index]
        if group is not None:
            members = [np.flatnonzero(group[index] == g) for g in np.unique(group[index])]
            observed, simulated = (
                np.stack([circular_mean(headings[..., m], axis=-1) for m in members], axis=-1)
                for headings in (observed, simulated))
        value = float(statistic(observed, axis=0))
        mean, low, high = summarize_replicates(statistic(simulated, axis=1), prob, circular)
        above_low = (value - low) % (2 * np.pi) if circular else value - low
        rows.append({**labels, "n": observed.size, "observed": value, "ppc_mean": mean,
                     "ppc_low": low, "ppc_high": high, "inside": 0 <= above_low <= high - low})
    return pd.DataFrame(rows)
