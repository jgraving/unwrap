"""Posterior predictive checks of headings.

:func:`predictive_check` compares a summary of the observed headings with the
same summary of headings that the fitted model simulates, in any cells of the
data: per condition, per individual, or in bins of a predictor.
:func:`simulate_headings` simulates the headings from posterior draws of the
parameters, for models that do not simulate their own.
"""
import numpy as np
import pandas as pd

from unwrap.bootstrap import resample_groups
from unwrap.circular import circular_mean, wrap_pi
from unwrap.intervals import linear_hdi
from unwrap.posterior import broadcast_draws

__all__ = ["STATISTICS", "alignment", "predictive_check", "quantile_bins", "resultant_length",
           "simulate_headings"]


def resultant_length(theta, axis=-1):
    """Mean resultant length of the headings: 1 when all agree."""
    return np.hypot(np.cos(theta).mean(axis=axis), np.sin(theta).mean(axis=axis))


def alignment(theta, axis=-1):
    """Mean cosine of the headings: their alignment with direction 0."""
    return np.cos(theta).mean(axis=axis)


#: The summaries :func:`predictive_check` knows by name.
STATISTICS = {"resultant_length": resultant_length, "alignment": alignment,
              "mean_direction": circular_mean}


def simulate_headings(mu, kappa, w=1.0, *, seed=0):
    """Simulated headings in ``[-pi, pi)``, one per element of ``mu``.

    ``mu`` and ``kappa`` are the parameters of each observation in each
    posterior draw, with the observations in the last dimension. ``w`` below 1 is the weight of
    the directed component of a von Mises-uniform mixture. A fitted Bambi
    model simulates its own: ``model.predict(idata, kind="response")``.
    """
    rng = np.random.default_rng(seed)
    mu, kappa, w = broadcast_draws(mu, kappa, w)
    headings = wrap_pi(rng.vonmises(mu, kappa))
    undirected = rng.random(mu.shape) >= w
    headings[undirected] = rng.uniform(-np.pi, np.pi, undirected.sum())
    return headings


def quantile_bins(x, n_bins):
    """The bin of each value of ``x`` (0 to ``n_bins - 1``) between its
    quantiles, so that the bins hold about the same number of values."""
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
    """Observed headings against headings simulated from the fitted model.

    Parameters
    ----------
    y : array
        The observed headings, in radians.
    y_rep : array
        Simulated headings, ``(draws, len(y))``, one data set per posterior
        draw. A Bambi or PyMC posterior predictive with chains and draws in
        separate dimensions, ``(chains, draws, len(y))``, works too.
    by : array, Series, DataFrame or dict, optional
        The cell of each heading, such as its condition: one label, or one
        column per label. Without it, all headings are one cell.
    group : array, optional
        The group of each heading: the sampling unit, such as an individual.
        The uncertainty of the observed summary then comes from resampling
        groups and the headings within them. Without it, headings are resampled within each cell.
    statistic : str or callable
        ``"resultant_length"`` (how closely the headings agree),
        ``"mean_direction"`` or ``"alignment"`` (their mean cosine, so
        measure the headings from the direction of interest), or a function
        of ``(headings, axis)``.
    circular : bool, optional
        Whether the statistic is an angle. Known for the named ones.
    n_boot : int
        Bootstrap replicates of the observed data (0 for none).

    Returns
    -------
    pandas.DataFrame
        One row per cell: its labels, the number of headings ``n``, the
        ``observed`` summary, the mean and ``prob`` HDI of its bootstrap
        (``boot_mean``, ``boot_low``, ``boot_high``) and of the simulated
        data (``ppc_mean``, ``ppc_low``, ``ppc_high``), and whether the
        observed value is ``inside`` the simulated interval. The interval of
        an angle is unwrapped around its mean, so it can pass ``pi``.
    """
    y = np.asarray(y, float)
    y_rep = np.asarray(y_rep, float)
    y_rep = y_rep.reshape(-1, y_rep.shape[-1])
    if y.ndim != 1 or y_rep.shape[1] != y.size:
        raise ValueError(f"y has shape {y.shape} and y_rep {y_rep.shape}: y_rep needs one "
                         "column per observed heading")
    circular = statistic == "mean_direction" if circular is None else circular
    if isinstance(statistic, str):
        if statistic not in STATISTICS:
            raise ValueError(f"unknown statistic {statistic!r}: use one of {sorted(STATISTICS)} "
                             "or a function")
        statistic = STATISTICS[statistic]
    rng = np.random.default_rng(seed)

    if by is None:
        labels, cell = pd.DataFrame(index=[0]), np.zeros(y.size, int)
    else:
        columns = (by.reset_index(drop=True) if isinstance(by, pd.DataFrame) else
                   pd.DataFrame(by) if isinstance(by, dict) else
                   pd.DataFrame({getattr(by, "name", None) or "cell": np.asarray(by)}))
        if len(columns) != y.size:
            raise ValueError("by needs one label per observed heading")
        grouped = columns.groupby(list(columns), observed=True, sort=True)
        cell = grouped.ngroup().to_numpy()
        labels = grouped.size().index.to_frame(index=False)
    rows = [np.flatnonzero(cell == c) for c in range(len(labels))]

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

    out = labels.copy()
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
