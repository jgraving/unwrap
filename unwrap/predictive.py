"""Posterior predictive checks of headings.

A posterior predictive check compares the observed headings with headings that
the fitted model simulates. :func:`predictive_check` does so for one summary,
such as the mean resultant length, in any cells of the data: per condition, per
individual, or in bins of a predictor.
"""
import numpy as np
import pandas as pd

from unwrap.bootstrap import resample_groups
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
                     circular=None, n_boot=1000, prob=0.90, seed=0):
    """Compare observed headings with headings simulated from the fitted model.

    One summary of the headings, such as the mean resultant length, is computed for
    the observed data and for one simulated data set per posterior draw, in every
    cell of ``by``.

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
        bootstrap of the observed summary then resamples groups and the headings
        within them. Without it, the headings of each cell are resampled.
    statistic : str or callable
        The summary: ``"resultant_length"`` for how closely the headings agree,
        ``"mean_direction"``, or ``"alignment"`` for their mean cosine (measure the
        headings from the direction of interest for this one). A function takes
        ``(headings, axis)``.
    circular : bool, optional
        Whether the summary is an angle. Only needed if ``statistic`` is a function
        that returns one.
    n_boot : int
        Number of bootstrap samples of the observed headings, or 0 for none.
    prob : float
        Probability mass of the highest density intervals (HDI).
    seed : int
        Seed of the bootstrap.

    Returns
    -------
    pandas.DataFrame
        One row per cell, with the labels of ``by`` as columns and

        - ``n``: number of headings;
        - ``observed``: the summary of the observed headings;
        - ``boot_mean``, ``boot_low``, ``boot_high``: mean and HDI of its bootstrap;
        - ``ppc_mean``, ``ppc_low``, ``ppc_high``: mean and HDI of the summary of
          the simulated headings;
        - ``inside``: whether the observed value lies in the interval of the
          simulated ones.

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
    >>> table = predictive_check(y, y_rep, by={"condition": condition}, n_boot=200)
    >>> print(table[["condition", "observed", "ppc_low", "ppc_high", "inside"]]
    ...       .round(2).to_string(index=False))
    condition  observed  ppc_low  ppc_high  inside
      control      0.38     0.34      0.60    True
      treated      0.85     0.82      0.91    True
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
    rng = np.random.default_rng(seed)

    cells = label_cells(by, y.size)
    rows = [index for _, index in cells]
    cell = np.full(y.size, -1)
    for c, index in enumerate(rows):
        cell[index] = c

    simulated = np.stack([statistic(y_rep[:, r], axis=1) for r in rows], axis=1)
    boot = np.full((n_boot, len(rows)), np.nan)
    if group is not None:
        codes = pd.factorize(np.asarray(group), sort=True)[0]
        members = [np.flatnonzero(codes == i) for i in range(codes.max() + 1)]
    for b in range(n_boot):
        if group is None:
            boot[b] = [statistic(y[rng.choice(r, r.size)], axis=0) for r in rows]
        else:
            pick = np.concatenate(resample_groups(members, rng))
            resampled, in_cell = y[pick], cell[pick]
            for c in range(len(rows)):
                if np.any(in_cell == c):
                    boot[b, c] = statistic(resampled[in_cell == c], axis=0)

    out = pd.DataFrame([labels for labels, _ in cells], index=range(len(cells)))
    out["n"] = [r.size for r in rows]
    out["observed"] = [float(statistic(y[r], axis=0)) for r in rows]
    for name, replicates in (("boot", boot), ("ppc", simulated)):
        if len(replicates):
            out[[f"{name}_mean", f"{name}_low", f"{name}_high"]] = [
                summarize_replicates(replicates[:, c], prob, circular) for c in range(len(rows))]
    above_low = out["observed"] - out["ppc_low"]
    out["inside"] = (above_low % (2 * np.pi) if circular else above_low).between(
        0, out["ppc_high"] - out["ppc_low"])
    return out
