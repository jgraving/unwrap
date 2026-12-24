"""Convergence checks and posterior summaries with angles on the circle.

:func:`circular_summary` is ``az.summary`` with the angles summarised on the
circle, and :func:`circular_rhat`, :func:`circular_ess` and
:func:`circular_mcse` measure one angle.
"""

import arviz as az
import numpy as np
from scipy import stats as scs

from unwrap.circular import wrap_pi
from unwrap.intervals import circ_hdi

__all__ = [
    "circular_summary",
    "circular_rhat",
    "circular_ess",
    "circular_mcse",
]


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
    import pandas as pd
    from arviz_base.labels import BaseLabeller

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
    wrapped, ``wrap_pi(x - circ_mean(x))``, and the rank-normalised split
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
    :func:`circular_rhat`, ``wrap_pi(x - circ_mean(x))``, which keeps the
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
    pooled, ``wrap_pi(x - circ_mean(x))``, divided by the square root of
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
