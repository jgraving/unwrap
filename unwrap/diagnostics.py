"""Convergence checks and posterior summaries with angles on the circle.

Run :func:`check_convergence` on every fit. It checks the R-hat, the effective
sample size (ESS) and the divergent transitions of all parameters.
:func:`circular_summary` is ``az.summary`` with circular statistics for the
parameters that are angles. :func:`circular_rhat`, :func:`circular_ess` and
:func:`circular_mcse` compute one diagnostic for one angle.

A parameter is an angle when adding a full turn to it leaves the model
unchanged: mean-direction intercepts, contrasts between categories, direction
offsets of groups, and the component means of a mixture. Slopes of continuous
predictors and concentration coefficients are not angles.
"""

from dataclasses import dataclass

import arviz as az
import numpy as np
import pandas as pd
import xarray as xr
from arviz_base.labels import BaseLabeller
from scipy import stats as scs

from unwrap.circular import wrap_pi
from unwrap.intervals import circ_hdi

__all__ = [
    "check_convergence",
    "ConvergenceCheck",
    "circular_summary",
    "circular_rhat",
    "circular_ess",
    "circular_mcse",
]


@dataclass
class ConvergenceCheck:
    """The result of :func:`check_convergence`.

    Printing it gives a short report: the worst value of each diagnostic, and
    every parameter outside the limits.

    Attributes
    ----------
    passed : bool
        Whether every limit holds, including the one on divergences.
    failed : pandas.DataFrame
        The rows of ``table`` outside a limit of R-hat or ESS. A diagnostic
        that is NaN counts as outside.
    table : pandas.DataFrame
        One row per parameter, with the columns ``r_hat``, ``ess_bulk`` and
        ``ess_tail``.
    divergences : int
        Number of divergent transitions after warmup.
    limits : dict
        The limits that were applied: ``max_rhat``, ``min_ess``,
        ``min_ess_tail`` and ``max_divergences``.
    max_rhat, min_ess_bulk, min_ess_tail : float
        The worst value of each diagnostic over all parameters.
    max_rhat_param, min_ess_bulk_param, min_ess_tail_param : str
        The parameters with those values.
    """
    table: pd.DataFrame
    divergences: int
    limits: dict

    @property
    def failed(self):
        """Rows of ``table`` outside a limit of R-hat or ESS."""
        t, lim = self.table, self.limits
        # Written so that a NaN fails.
        good = ((t["r_hat"] <= lim["max_rhat"]) & (t["ess_bulk"] >= lim["min_ess"])
                & (t["ess_tail"] >= lim["min_ess_tail"]))
        return t[~good]

    @property
    def passed(self):
        """Whether every limit holds, including the one on divergences."""
        return bool(self.failed.empty and self.divergences <= self.limits["max_divergences"])

    def as_dict(self):
        """Summarize the check as plain numbers, for a log or a JSON file.

        Returns
        -------
        dict
            The number of parameters ``n_params``, the worst value of each
            diagnostic with its parameter, ``divergences`` and ``passed``.
        """
        out = {"n_params": len(self.table)}
        for name, column, worst in (("max_rhat", "r_hat", "max"), ("min_ess_bulk", "ess_bulk", "min"),
                                    ("min_ess_tail", "ess_tail", "min")):
            values = self.table[column]
            out[name] = float(getattr(values, worst)(skipna=False))
            out[f"{name}_param"] = (values.isna().idxmax() if values.isna().any()
                                    else getattr(values, f"idx{worst}")())
        return {**out, "divergences": self.divergences, "passed": self.passed}

    def by_variable(self):
        """Summarize the check per variable, over all elements of the variable.

        Returns
        -------
        pandas.DataFrame
            One row per variable, with its number of elements ``n`` and the
            columns ``max_r_hat``, ``min_ess_bulk`` and ``min_ess_tail``.
        """
        variable = self.table.index.str.replace(r"\[.*\]$", "", regex=True)
        # A NaN is a failed check, so it is the worst value of its variable.
        highest, lowest = (lambda v: v.max(skipna=False)), (lambda v: v.min(skipna=False))
        return self.table.groupby(variable, sort=False).agg(
            n=("r_hat", "size"), max_r_hat=("r_hat", highest),
            min_ess_bulk=("ess_bulk", lowest), min_ess_tail=("ess_tail", lowest))

    def __getattr__(self, name):
        if name.startswith(("max_", "min_")):
            values = self.as_dict()
            if name in values:
                return values[name]
        raise AttributeError(name)

    def __str__(self):
        w = self.as_dict()
        lines = [f"{'passed' if self.passed else 'FAILED'}: {w['n_params']} parameters, "
                 f"{self.divergences} divergences",
                 f"  highest R-hat   {w['max_rhat']:.4f}  {w['max_rhat_param']}",
                 f"  lowest bulk ESS {w['min_ess_bulk']:.0f}  {w['min_ess_bulk_param']}",
                 f"  lowest tail ESS {w['min_ess_tail']:.0f}  {w['min_ess_tail_param']}"]
        if len(self.failed):
            lines += ["outside the limits:", self.failed.to_string()]
        return "\n".join(lines)


def check_convergence(idata, angles=(), *, var_names=None, exclude=None, max_rhat=1.01,
                      min_ess=400, min_ess_tail=None, max_divergences=0):
    """Check the R-hat, effective sample size and divergences of a fit.

    Values per observation, such as the fitted mean direction of every
    heading, are left out unless ``var_names`` includes them.

    Parameters
    ----------
    idata : xarray.DataTree
        The fit, with the groups ``posterior`` and ``sample_stats``.
    angles : sequence of str, default ()
        Variables that are angles. Their diagnostics are computed on the
        circle, as in :func:`circular_rhat` and :func:`circular_ess`.
    var_names : sequence of str, optional
        Variables to check. The default is every variable without values per
        observation.
    exclude : str, optional
        Regular expression for parameter labels to leave out, for example a
        level without observations.
    max_rhat : float, default 1.01
        Highest R-hat allowed.
    min_ess : float, default 400
        Lowest ESS allowed, for the bulk and the tail.
    min_ess_tail : float, optional
        Lowest tail ESS allowed, if it differs from ``min_ess``. Zero turns
        the check of the tail off.
    max_divergences : int, default 0
        Highest number of divergent transitions allowed.

    Returns
    -------
    ConvergenceCheck
        ``passed`` is ``True`` when every limit holds, and ``failed`` lists
        the parameters outside them.

    Raises
    ------
    KeyError
        If a name in ``angles`` or ``var_names`` is not in the posterior.
    ValueError
        If the fit has no ``sample_stats``, or no parameter is left to check.

    See Also
    --------
    circular_summary : A table of estimates, with the same diagnostics.

    Examples
    --------
    Two of these four chains are a full turn (2π) away from the others. That
    is the same direction, so the check passes:

    >>> import arviz as az
    >>> import numpy as np
    >>> from unwrap.diagnostics import check_convergence
    >>> rng = np.random.default_rng(1)
    >>> direction = rng.vonmises(3.0, 20.0, size=(4, 1000))
    >>> direction[2:] += 2 * np.pi
    >>> idata = az.from_dict({
    ...     "posterior": {"Intercept": direction},
    ...     "sample_stats": {"diverging": np.zeros((4, 1000), dtype=bool)},
    ... })
    >>> print(check_convergence(idata, angles=["Intercept"]))
    passed: 1 parameters, 0 divergences
      highest R-hat   0.9996  Intercept
      lowest bulk ESS 4255  Intercept
      lowest tail ESS 4060  Intercept

    Without ``angles``, the chains look as if they disagree:

    >>> check_convergence(idata).passed
    False
    """
    posterior = idata.posterior
    if var_names is None:
        var_names = [v for v in posterior.data_vars
                     if not any(str(d).startswith("__obs__") for d in posterior[v].dims)]
    unknown = [v for v in [*var_names, *angles] if v not in posterior]
    if unknown:
        raise KeyError(f"not in the posterior: {unknown}")
    if getattr(idata, "sample_stats", None) is None:
        raise ValueError("the fit has no sample_stats, so its divergences cannot be checked")
    draws = {v: posterior[v].transpose("chain", "draw", ...) for v in var_names}
    for v in set(angles) & set(var_names):
        flat = draws[v].to_numpy().reshape(*draws[v].shape[:2], -1)
        centred = np.stack([_centre(flat[..., j]) for j in range(flat.shape[-1])], axis=-1)
        draws[v] = draws[v].copy(data=centred.reshape(draws[v].shape))
    draws = xr.Dataset(draws)
    statistics = {"r_hat": az.rhat(draws), "ess_bulk": az.ess(draws, method="bulk"),
                  "ess_tail": az.ess(draws, method="tail", prob=(0.05, 0.95))}
    labeller = BaseLabeller()
    table = pd.DataFrame({
        column: {labeller.make_label_flat(name, sel, isel): float(value)
                 for name, sel, isel, value in az.xarray_var_iter(values, skip_dims=set())}
        for column, values in statistics.items()})
    if exclude is not None:
        table = table[~table.index.str.contains(exclude)]
    if table.empty:
        raise ValueError("no parameter is left to check")
    return ConvergenceCheck(
        table, int(idata.sample_stats["diverging"].sum()),
        {"max_rhat": max_rhat, "min_ess": min_ess, "max_divergences": max_divergences,
         "min_ess_tail": min_ess if min_ess_tail is None else min_ess_tail})


def circular_summary(idata, var_names=None, circ_var_names=(), *, hdi_prob=0.94,
                     skipna=False, group="posterior", circ_diag="circular"):
    """Summarize a posterior, with circular statistics for the angles.

    ArviZ 1.x removed the argument ``circ_var_names`` of ``az.summary``. This
    function adds it back. Parameters that are not angles have the same
    values as in ``az.summary``.

    Parameters
    ----------
    idata : xarray.DataTree
        The fit.
    var_names : sequence of str, optional
        Variables to summarize. The default is all of them.
    circ_var_names : sequence of str, default ()
        Variables that are angles, in radians. They get the circular mean,
        SD, HDI and Monte Carlo standard error, and the R-hat and ESS that
        ``circ_diag`` selects.
    hdi_prob : float, default 0.94
        Probability of the highest density interval (HDI).
    skipna : bool, default False
        Whether to ignore NaN draws.
    group : str, default "posterior"
        Group of ``idata`` to summarize.
    circ_diag : {"circular", "linear"}, default "circular"
        How to compute the diagnostics of the angles. ``"circular"`` uses
        :func:`circular_rhat`, :func:`circular_ess` and :func:`circular_mcse`.
        ``"linear"`` computes R-hat and ESS from the raw angles, as ArviZ 0.23
        did, and can report an R-hat well above 1.01 for chains that agree.
        Use it only to compare with ArviZ 0.23.

    Returns
    -------
    pandas.DataFrame
        One row per parameter, with the columns ``mean``, ``sd``, the two
        limits of the HDI (``hdi_3%`` and ``hdi_97%`` by default),
        ``mcse_mean``, ``mcse_sd``, ``ess_bulk``, ``ess_tail`` and ``r_hat``.
        For an angle, ``hdi_3%`` is larger than ``hdi_97%`` when the interval
        crosses ±π. Without ``circ_var_names``, the result is the table of
        ``az.summary`` with its own column names.

    See Also
    --------
    check_convergence : Check all parameters against limits.

    Notes
    -----
    ``mcse_sd`` is the ordinary, linear value in every row.

    The statistics of the angles are rounded to three decimals, except for
    R-hat and ESS, so that an R-hat of 1.0101 still exceeds a limit of 1.01.

    Examples
    --------
    A direction near ±π, where the ordinary mean of the draws would point the
    opposite way:

    >>> import arviz as az
    >>> import numpy as np
    >>> from unwrap.circular import wrap_pi
    >>> from unwrap.diagnostics import circular_summary
    >>> rng = np.random.default_rng(1)
    >>> draws = wrap_pi(rng.vonmises(np.pi, 20.0, size=(4, 1000)))
    >>> idata = az.from_dict({"posterior": {"Intercept": draws}})
    >>> summary = circular_summary(
    ...     idata, circ_var_names=["Intercept"], hdi_prob=0.9)
    >>> summary[["mean", "sd", "hdi_5%", "hdi_95%"]]
               mean     sd  hdi_5%  hdi_95%
    Intercept -3.14  0.224   2.761   -2.789
    """
    if circ_diag not in ("linear", "circular"):
        raise ValueError("circ_diag must be 'linear' or 'circular'")
    base = az.summary(idata, var_names=var_names, ci_prob=hdi_prob,
                      ci_kind="hdi", kind="all", skipna=skipna, group=group)
    if not circ_var_names:
        return pd.DataFrame(base)

    pct_lo = f"{100 * (1 - hdi_prob) / 2:g}"
    pct_hi = f"{100 * (1 + hdi_prob) / 2:g}"
    lb_col = next(c for c in base.columns if c.endswith("_lb"))
    ub_col = next(c for c in base.columns if c.endswith("_ub"))
    out = base.rename(columns={lb_col: f"hdi_{pct_lo}%", ub_col: f"hdi_{pct_hi}%"})
    out = out[["mean", "sd", f"hdi_{pct_lo}%", f"hdi_{pct_hi}%",
               "mcse_mean", "mcse_sd", "ess_bulk", "ess_tail", "r_hat"]]

    # Plain DataFrame: arviz's SummaryDataFrame caches a formatted copy for
    # display, so after the circular values are written its repr would
    # still print the linear ones.
    out = pd.DataFrame(out).copy()
    # Label rows the way az.summary does, by coordinate value, not position
    # (treatment[4] is the level named 4, not the third level).
    labeller = BaseLabeller()
    nan_policy = "omit" if skipna else "propagate"
    ds = getattr(idata, group)
    for var in circ_var_names:
        for name, sel, isel, values in az.xarray_var_iter(ds[var],
                                                          skip_dims=("chain", "draw")):
            label = labeller.make_label_flat(name, sel, isel)
            if label not in out.index:
                if var_names is None or var in var_names:
                    raise KeyError(f"circular row {label!r} not found in the "
                                   "summary index")
                continue
            a = np.asarray(values, float).ravel()
            h_lo, h_hi = circ_hdi(a, hdi_prob)
            out.loc[label, "mean"] = round(float(scs.circmean(a, high=np.pi, low=-np.pi,
                                                              nan_policy=nan_policy)), 3)
            out.loc[label, "sd"] = round(float(scs.circstd(a, high=np.pi, low=-np.pi,
                                                           nan_policy=nan_policy)), 3)
            out.loc[label, f"hdi_{pct_lo}%"] = round(float(h_lo), 3)
            out.loc[label, f"hdi_{pct_hi}%"] = round(float(h_hi), 3)
            if circ_diag == "linear":
                out.loc[label, "mcse_mean"] = round(_circular_mcse(a), 3)
            else:
                # The stored draws keep the chain dimension even for
                # scalar variables, so ``values`` is [chain, draw].
                out.loc[label, "mcse_mean"] = round(circular_mcse(values), 3)
                # Unrounded, like the linear rows: rounding R-hat to 3
                # decimals would turn 1.0101 into 1.01 and hide it from a
                # > 1.01 gate.
                out.loc[label, "r_hat"] = circular_rhat(values)
                out.loc[label, "ess_bulk"] = circular_ess(values, "bulk")
                out.loc[label, "ess_tail"] = circular_ess(values, "tail")
    return out


def circular_rhat(x):
    """R-hat of an angle.

    The draws of all chains are centered on their common circular mean and
    wrapped to ``[-π, π)``. The result is the rank-normalized split R-hat of
    those deviations. Chains that agree on a direction get an R-hat near 1,
    even when their values differ by full turns or lie on both sides of ±π.
    Chains with different directions still get a high R-hat.

    Parameters
    ----------
    x : array_like
        Draws of one angle, in radians, with the shape (chain, draw).

    Returns
    -------
    float
        The R-hat. Values up to 1.01 indicate convergence.

    See Also
    --------
    check_convergence : Check all parameters of a fit.
    circular_ess : Effective sample size of an angle.

    Notes
    -----
    Use the ordinary R-hat for slopes of continuous predictors and for
    concentration coefficients, because they are not angles.

    ``arviz_stats.rhat(..., circular=True)`` computes the same value.
    `Circular diagnostics <https://circularstats.org/unwrap/math/diagnostics/>`_
    derives it and compares it with the ordinary R-hat.

    Examples
    --------
    >>> import arviz as az
    >>> import numpy as np
    >>> from unwrap.diagnostics import circular_rhat
    >>> rng = np.random.default_rng(1)
    >>> draws = rng.vonmises(3.0, 20.0, size=(4, 1000))
    >>> draws[2:] += 2 * np.pi          # the same direction, a full turn away
    >>> print(f"{circular_rhat(draws):.2f}, ordinary {float(az.rhat(draws)):.2f}")
    1.00, ordinary 1.73
    """
    # float() raises rather than silently picking one chain if a
    # diagnostic ever stops returning a single scalar.
    return float(az.rhat(_centre(_chain_draw(x))))


def circular_ess(x, method="bulk"):
    """Effective sample size (ESS) of an angle.

    The ESS of the same centered and wrapped deviations as in
    :func:`circular_rhat`.

    Parameters
    ----------
    x : array_like
        Draws of one angle, in radians, with the shape (chain, draw).
    method : {"bulk", "tail", "mean"}, default "bulk"
        ``"bulk"`` for the center of the posterior, ``"tail"`` for its 5% and
        95% quantiles, or ``"mean"`` for the ESS of the mean.

    Returns
    -------
    float
        The number of independent draws that would be as precise.

    See Also
    --------
    circular_rhat : R-hat of an angle.
    circular_mcse : Monte Carlo standard error of the circular mean.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.diagnostics import circular_ess
    >>> rng = np.random.default_rng(1)
    >>> draws = rng.vonmises(3.0, 20.0, size=(4, 1000))
    >>> print(f"{circular_ess(draws):.0f} of {draws.size} draws")
    4255 of 4000 draws
    """
    if method not in ("bulk", "tail", "mean"):
        raise ValueError("method must be 'bulk', 'tail' or 'mean'")
    dev = _centre(_chain_draw(x))
    if method == "tail":
        return float(az.ess(dev, method="tail", prob=(0.05, 0.95)))
    return float(az.ess(dev, method=method))


def circular_mcse(x):
    """Monte Carlo standard error (MCSE) of the circular mean of an angle.

    The error in the posterior mean direction that comes from the finite
    number of draws. It is the circular SD of the centered deviations in
    :func:`circular_rhat`, divided by the square root of their ESS.

    Parameters
    ----------
    x : array_like
        Draws of one angle, in radians, with the shape (chain, draw).

    Returns
    -------
    float
        The standard error, in radians.

    See Also
    --------
    circular_ess : Effective sample size of an angle.

    Notes
    -----
    ``arviz_stats.mcse(..., circular=True)`` computes the same value.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.diagnostics import circular_mcse
    >>> rng = np.random.default_rng(1)
    >>> draws = rng.vonmises(3.0, 20.0, size=(4, 1000))
    >>> print(f"{circular_mcse(draws):.4f}")
    0.0034
    """
    dev = _centre(_chain_draw(x))
    sd = float(scs.circstd(dev, high=np.pi, low=-np.pi))
    return sd / np.sqrt(circular_ess(dev, "mean"))


def _chain_draw(x):
    """``x`` as a float ``[chain, draw]`` array (a 1-D input is one chain)."""
    arr = np.asarray(x, float)
    if arr.ndim == 1:
        arr = arr[np.newaxis, :]
    if arr.ndim != 2:
        raise ValueError("expected draws shaped [chain, draw] or [draw]")
    return arr


def _centre(arr):
    """Deviations from the circular mean of all chains pooled, in ``[-pi, pi)``.

    One centre for every chain: centring each chain on its own mean would
    line the chains up and hide the disagreement R-hat is meant to catch.
    """
    return wrap_pi(arr - float(scs.circmean(arr, high=np.pi, low=-np.pi)))


def _circular_mcse(samples, batches=5):
    """Batched Monte Carlo SE of a circular mean (arviz 0.23 ``_mc_error``).

    The trace is split into ``batches`` equally-sized blocks; the SE is the
    circular standard deviation of the block means divided by
    ``sqrt(batches)`` (identical to arviz 0.23's non-numba path).
    """
    a = np.asarray(samples, float).ravel()
    if a.size == 0:
        return np.nan
    if batches == 1:
        return float(scs.circstd(a, high=np.pi, low=-np.pi)) / np.sqrt(a.size)
    b = np.resize(a, (batches, int(a.size / batches)))
    means = scs.circmean(b, high=np.pi, low=-np.pi, axis=1)
    return float(scs.circstd(means, high=np.pi, low=-np.pi)) / np.sqrt(batches)
