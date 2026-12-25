"""Convergence checks and posterior summaries with angles on the circle.

:func:`check_convergence` is the check to run on every fit: R-hat, effective
sample size and divergences over all parameters. :func:`circular_summary` is ``az.summary`` with the angles summarised on the
circle. :func:`circular_rhat`, :func:`circular_ess` and
:func:`circular_mcse` measure one angle.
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
    """The result of :func:`check_convergence`. Printing it gives a report.

    ``table`` has the R-hat and the bulk and tail ESS of every parameter, and
    ``failed`` the rows outside the limits. The worst values and the
    parameters that hold them are in ``max_rhat``, ``max_rhat_param``,
    ``min_ess_bulk``, ``min_ess_bulk_param``, ``min_ess_tail`` and
    ``min_ess_tail_param``.
    """
    table: pd.DataFrame
    divergences: int
    limits: dict

    @property
    def failed(self):
        """Rows of ``table`` that miss a limit of R-hat or effective sample size."""
        t, lim = self.table, self.limits
        # Written so that a NaN fails.
        good = ((t["r_hat"] <= lim["max_rhat"]) & (t["ess_bulk"] >= lim["min_ess"])
                & (t["ess_tail"] >= lim["min_ess_tail"]))
        return t[~good]

    @property
    def passed(self):
        """True when no parameter failed and there are few enough divergences."""
        return bool(self.failed.empty and self.divergences <= self.limits["max_divergences"])

    def as_dict(self):
        """The number of parameters, the worst values, the divergences and
        ``passed``, as plain numbers for a log or a JSON file."""
        out = {"n_params": len(self.table)}
        for name, column, worst in (("max_rhat", "r_hat", "max"), ("min_ess_bulk", "ess_bulk", "min"),
                                    ("min_ess_tail", "ess_tail", "min")):
            values = self.table[column]
            out[name] = float(getattr(values, worst)(skipna=False))
            out[f"{name}_param"] = (values.isna().idxmax() if values.isna().any()
                                    else getattr(values, f"idx{worst}")())
        return {**out, "divergences": self.divergences, "passed": self.passed}

    def by_variable(self):
        """The worst values of each variable: one row for all its elements,
        with their number ``n``."""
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
    """R-hat, effective sample size and divergences of a fit.

    Parameters
    ----------
    idata
        The fit, with ``posterior`` and ``sample_stats`` groups.
    angles : sequence of str
        Variables that are directions or turns: mean-direction intercepts,
        categorical contrasts, direction offsets and component means. They are
        measured on the circle (see :func:`circular_rhat`). Continuous slopes
        and concentration coefficients are not angles.
    var_names : sequence of str, optional
        Variables to check. The default is every variable that has no value
        per observation.
    exclude : str, optional
        Regular expression of parameter labels to leave out, for example a
        level that no observation has.
    max_rhat, min_ess, max_divergences
        The limits. ``min_ess`` holds for bulk and tail ESS unless
        ``min_ess_tail`` is given (0 leaves the tail out).

    Returns
    -------
    ConvergenceCheck
        Its ``passed`` says whether every limit holds, and ``failed`` lists
        the parameters outside them.

    Example
    -------
    >>> check = check_convergence(idata, angles=["Intercept"])   # doctest: +SKIP
    >>> print(check)
    >>> assert check.passed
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
    """``az.summary`` with the circular columns arviz 1.x dropped.

    arviz 0.23's ``az.summary(..., circ_var_names=[...])`` replaced the
    first five statistics of the named variables - mean, sd, HDI
    lower/upper, ``mcse_mean`` - with their circular equivalents (scipy
    ``circmean``/``circstd`` on ``(-pi, pi]``, the circular HDI, and the
    batched circular MCSE) while ``mcse_sd``, the effective sample sizes
    and ``r_hat`` stayed linear. arviz 1.x removed both the kwarg and the
    top-level ``circular_hdi``. This reproduces that behaviour exactly,
    including the 0.23 frame: the base comes from
    ``az.summary(kind="all", ci_kind="hdi")`` (``hdi_prob`` was renamed
    ``ci_prob`` and 1.x's default CI is the ETI, not the HDI) with the
    columns renamed to the 0.23 layout
    (``mean, sd, hdi_<p>%/hdi_<100-p>%/mcse_mean, mcse_sd, ess_bulk,
    ess_tail, r_hat``) and the circular columns recomputed for the named
    rows (rounded the way 0.23's auto rounding did).

    ``circ_diag`` selects the ``r_hat``/ESS/``mcse_mean`` treatment for
    the rows named in ``circ_var_names``. The default, ``"circular"``,
    measures them on the circle: the draws are centred on the circular
    mean of all chains pooled and wrapped, and ``r_hat``
    (:func:`circular_rhat`), both ESS columns (:func:`circular_ess`, tail
    ESS at 0.05/0.95) and ``mcse_mean`` (:func:`circular_mcse`) are
    computed on those deviations. This matches the R twins'
    ``diagnose_fit`` and ``circular_rhat`` and
    ``arviz_stats.summary(..., circ_var_names=...)``. Chains that agree on
    a direction while their values differ by a multiple of ``2*pi``, which
    the periodic von Mises likelihood allows, are not misread as
    unconverged, and the results do not depend on the origin.
    ``"linear"`` reproduces arviz 0.23 exactly: ``r_hat`` and ESS on the
    raw angles and the batched circular MCSE, which can report R-hat well
    above 1.01 for a well-mixed angle. Use it only to compare with arviz
    0.23.

    Name every angular quantity in ``circ_var_names``: mean-direction
    intercepts, categorical contrasts, group-level direction offsets and
    mixture component means. Continuous slopes and concentration
    coefficients are not angles and keep the ordinary diagnostics.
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
    """R-hat for an angle that ignores 2*pi shifts between chains.

    ``x`` holds the draws of one angular quantity, shaped ``[chain, draw]``.
    The draws are centred on the circular mean of all chains pooled and
    wrapped, ``wrap_pi(x - circular_mean(x))``, and the rank-normalised split
    R-hat (ArviZ) is computed on those deviations. This is the same as
    ``Rhat_unwrap(x)`` / ``circular_rhat(x)`` in the R helpers and
    ``arviz_stats.rhat(..., circular=True)``.

    Use it for every angle in a model: mean-direction intercepts,
    contrasts on the mean direction (e.g. angular differences between
    treatment groups), group-level direction offsets (e.g. an animal's
    angular deviation from the population mean direction), mixture
    component means, and wrapped predictions. The von Mises likelihood is
    periodic in ``mu``, so chains can agree on a direction while their
    values differ by a multiple of ``2*pi``, and a posterior near ``+-pi``
    is split at the seam. Linear R-hat on the raw draws reads both as
    non-convergence (we have seen 1.5 to 2.4 on well-mixed intercepts and
    contrasts). Centring maps draws that differ by ``2*pi`` to the same
    value and moves the seam opposite the posterior mass. Chains that
    settle on different directions, including opposite ones, are still
    flagged.

    Continuous slopes of the mean direction are not angles (a unit change
    in the predictor can turn by more than a full circle), and
    concentration coefficients are not angles either: use the ordinary
    R-hat for those.
    """
    # float() raises rather than silently picking one chain if a
    # diagnostic ever stops returning a single scalar.
    return float(az.rhat(_centre(_chain_draw(x))))


def circular_ess(x, method="bulk"):
    """Effective sample size for an angle that ignores 2*pi shifts.

    ``x`` holds the draws of one angular quantity, shaped ``[chain, draw]``.
    The ESS is computed on the same centred deviations as
    :func:`circular_rhat`, ``wrap_pi(x - circular_mean(x))``, which keeps the
    draws away from the ``+-pi`` seam and removes ``2*pi`` offsets between
    chains, the same centring the R helpers' ``diagnose_fit`` uses.
    ``method`` is ``"bulk"``, ``"tail"`` (tail ESS at the 5% and 95%
    quantiles) or ``"mean"``. See :func:`circular_rhat` for which
    parameters are angles.
    """
    if method not in ("bulk", "tail", "mean"):
        raise ValueError("method must be 'bulk', 'tail' or 'mean'")
    dev = _centre(_chain_draw(x))
    if method == "tail":
        return float(az.ess(dev, method="tail", prob=(0.05, 0.95)))
    return float(az.ess(dev, method=method))


def circular_mcse(x):
    """Monte Carlo standard error of the circular mean of an angle.

    ``x`` holds the draws of one angular quantity, shaped ``[chain, draw]``.
    The circular SD of the deviations from the circular mean of all chains
    pooled, ``wrap_pi(x - circular_mean(x))``, divided by the square root of
    :func:`circular_ess` with ``method="mean"``, so ``2*pi`` offsets between
    chains and the ``+-pi`` seam do not affect it. This is the same as
    ``arviz_stats.mcse(..., circular=True)`` and ``circular_mcse(x)`` in the
    R helpers.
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
