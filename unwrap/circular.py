"""
Vectorised circular-statistics utilities shared by the research notebooks.

Every helper here operates on angles in radians unless a name says otherwise
(the ``*_deg`` forms return degrees). Two wrapping conventions appear in the
original analyses and both are kept, so notebooks can move verbatim onto
these definitions without changing behaviour:

* :func:`wrap_pi` / :func:`circ_mod`  -- wrap to ``(-pi, pi]``
* :func:`wrap_0_2pi`                  -- wrap to ``[0, 2pi)``

Headings that the notebooks report as "radians" are already wrapped by
tracking software to ``(-pi, pi)``; the helpers below accept either range.

The Bessel-ratio helpers build on :mod:`unwrap.bessel`, which uses the
exponentially-scaled ``i0e`` / ``i1e`` so that
``A_of_kappa(large kappa)`` does not overflow the way the naive
``scipy.special.i1/kappa`` / ``i0`` implementations do.
"""

from __future__ import annotations

import math

import numpy as np
from scipy import stats as scs
from scipy.special import i0e, i1e

from unwrap.bessel import log_i0

__all__ = [
    "wrap_pi",
    "circ_mod",
    "wrap_0_2pi",
    "circ_mean",
    "circular_mean",
    "resultant_length_angles",
    "circ_dist",
    "vonmises_pdf",
    "vonmises_logpdf",
    "von_mises_kde",
    "target_density",
    "sector_probability",
    "vonmises_interval_mass",
    "A_of_kappa",
    "vonmises_kappa_from_R",
    "linear_hdi",
    "linear_hdi_mean",
    "circ_hdi_centered",
    "circ_hdi",
    "circ_xerr_from_interval",
    "circular_band",
    "circular_rhat",
    "circular_ess",
    "circular_summary",
    "stack_posterior_1d",
    "stack_draws",
    "bootstrap_statistic",
    "resample_groups",
    "bootstrap_track_condition",
    "hierarchical_bootstrap_group",
    "sorted_groups",
]

TWO_PI = 2.0 * np.pi


# ---------------------------------------------------------------------------
# Wrapping
# ---------------------------------------------------------------------------

def wrap_pi(x):
    """Wrap angles to ``[-pi, pi)`` (alias of :func:`circ_mod`)."""
    return (np.asarray(x) + np.pi) % TWO_PI - np.pi


def circ_mod(x):
    """Wrap angles to ``[-pi, pi)``. Vectorised, array-safe."""
    return wrap_pi(x)


def wrap_0_2pi(x):
    """Wrap angles to ``[0, 2pi)``."""
    return np.asarray(x) % TWO_PI


def circ_dist(a, b, axis=None):
    """Circular distance ``|a - b|`` wrapped to ``[0, pi]``."""
    d = np.abs(circ_mod(np.asarray(a, float) - np.asarray(b, float)))
    return d


# ---------------------------------------------------------------------------
# Moments
# ---------------------------------------------------------------------------

def circ_mean(a, axis=None):
    """Circular mean in ``[0, 2pi)`` (vector mean of unit phasors).

    Note the original zebra-analysis convention: result in ``[0, 2pi)``,
    so callers that mix it with ``(-pi, pi]`` angles wrap explicitly.
    """
    a = np.asarray(a, float)
    s = np.sin(a).mean(axis=axis)
    c = np.cos(a).mean(axis=axis)
    return np.arctan2(s, c) % TWO_PI


def circular_mean(theta, axis=None):
    """Circular mean in ``[-pi, pi)``, of all values or along ``axis``.

    Differs from :func:`circ_mean` only in the output range.
    """
    z = np.exp(1j * np.asarray(theta, float))
    mean = circ_mod(np.angle(z.mean(axis=axis)))
    return float(mean) if axis is None else mean


def resultant_length_angles(a, axis=-1):
    """Mean resultant length ``R`` in ``[0, 1]`` (alignment strength)."""
    a = np.asarray(a, float)
    return np.sqrt(np.mean(np.cos(a), axis=axis) ** 2 + np.mean(np.sin(a), axis=axis) ** 2)


# ---------------------------------------------------------------------------
# Densities / kappa<->R
# ---------------------------------------------------------------------------

def vonmises_pdf(theta, mu, kappa):
    """Von Mises pdf ``exp(kappa cos(theta-mu)) / (2pi I0(kappa))``."""
    # The scaled Bessel function keeps this finite for any concentration.
    kappa = np.asarray(kappa, float)
    delta = np.asarray(theta, float) - np.asarray(mu, float)
    return np.exp(kappa * (np.cos(delta) - 1.0)) / (TWO_PI * i0e(kappa))


def vonmises_logpdf(theta, mu, kappa):
    """Log von Mises density, stable for any ``kappa >= 0``.

    ``kappa * cos(theta - mu) - log(2 pi) - log I0(kappa)`` with
    :func:`unwrap.bessel.log_i0`, so this stays finite at any
    concentration. The fitted studies use it for per-observation
    log-likelihoods.
    """
    theta = np.asarray(theta, float)
    kappa = np.asarray(kappa, float)
    return (kappa * np.cos(theta - np.asarray(mu, float))
            - np.log(TWO_PI) - log_i0(kappa))


def target_density(mu, kappa, target=0.0, *, uniform_weight=0.0):
    """Predictive density (per radian) of a heading at ``target``.

    For a von Mises heading with mean direction ``mu`` and concentration
    ``kappa``, mixed with a uniform component of weight ``uniform_weight``:
    ``(1 - w) * f(target | mu, kappa) + w / (2 pi)``. Uniform headings give
    ``1 / (2 pi)``, about 0.159. All arguments broadcast, so pass posterior
    draws as arrays and compute the density within each draw. Stable for
    any ``kappa >= 0``.
    """
    w = np.asarray(uniform_weight, float)
    dens = np.exp(vonmises_logpdf(target, mu, kappa))
    return (1.0 - w) * dens + w / TWO_PI


def sector_probability(mu, kappa, half_width, center=0.0, *, uniform_weight=0.0):
    """Probability that a heading falls within ``half_width`` of ``center``.

    ``P(|wrap(Y - center)| <= half_width)`` for ``Y`` von Mises with mean
    direction ``mu`` and concentration ``kappa``, mixed with a uniform
    component of weight ``uniform_weight``. Angles are in radians and a
    sector that crosses +/-pi needs no special handling. Uniform headings
    give ``half_width / pi``. A ``half_width`` of ``pi`` or more covers the
    whole circle and gives 1.

    All arguments broadcast, so pass posterior draws of ``mu`` and
    ``kappa`` (and of ``uniform_weight`` for a mixture) and compute the
    probability within each draw; take treatment contrasts within draws
    too, before summarizing.
    """
    mu = np.asarray(mu, float)
    kappa = np.asarray(kappa, float)
    half = np.clip(np.asarray(half_width, float), 0.0, np.pi)
    w = np.asarray(uniform_weight, float)
    # Offset of the mean from the sector centre, then the von Mises CDF
    # centred at zero. SciPy's CDF increases continuously over the real
    # line (one per turn), so the difference is the mass in the sector for
    # any offset, including sectors that cross +/-pi.
    d = wrap_pi(mu - np.asarray(center, float))
    vm = scs.vonmises.cdf(half - d, kappa) - scs.vonmises.cdf(-half - d, kappa)
    vm = np.where(half >= np.pi, 1.0, np.clip(vm, 0.0, 1.0))
    return (1.0 - w) * vm + w * half / np.pi


def von_mises_kde(data: np.ndarray, points: np.ndarray, kappa: float) -> np.ndarray:
    """Von Mises kernel density estimate (density per radian).

    Each ``data`` point contributes a von Mises kernel of concentration
    ``kappa``; the returned array has the shape of ``points``.
    """
    data = circ_mod(np.asarray(data, float))
    points = np.asarray(points, float)
    c = 1.0 / (TWO_PI * np.i0(kappa))
    cos_diffs = np.cos(points[:, None] - data[None, :])
    return c * np.exp(kappa * cos_diffs).mean(axis=1)


def vonmises_interval_mass(lo, hi, mu, kappa):
    """Von Mises probability of the arc from ``lo`` counterclockwise to ``hi``.

    :func:`sector_probability` on the arc's centre and half-width, for an arc
    given by its ends. ``mu`` and ``kappa`` broadcast.
    """
    half = np.mod(np.asarray(hi, float) - lo, TWO_PI) / 2
    return sector_probability(mu, kappa, half, center=lo + half)


def A_of_kappa(kappa):
    """Mean resultant length ``A(kappa) = I1(kappa)/I0(kappa)`` (vectorised).

    The array version of :func:`unwrap.bessel.bessel_ratio`, with the same
    values and checks: it uses the scaled ``i0e``/``i1e`` so large ``kappa``
    stays finite (the naive ``scipy.special.i1/i0`` ratios saturate or
    overflow past ~700).
    """
    kappa = np.asarray(kappa, float)
    if not np.all(kappa >= 0):          # NaN fails the comparison too
        raise ValueError("kappa must be nonnegative and not NaN.")
    infinite = np.isposinf(kappa)
    finite = np.where(infinite, 0.0, kappa)
    return np.where(infinite, 1.0, i1e(finite) / i0e(finite))


def vonmises_kappa_from_R(R):
    """Invert :func:`A_of_kappa`: concentration for a given mean resultant length."""
    from unwrap.bessel import inverse_bessel_ratio

    return np.vectorize(inverse_bessel_ratio, otypes=[float])(np.asarray(R, float))


# ---------------------------------------------------------------------------
# Credible intervals
# ---------------------------------------------------------------------------

def linear_hdi(samples, prob=0.95, *, axis=None, skipna=False):
    """Shortest interval holding ``prob`` of linear samples.

    The one HDI of the package and the examples. It gives the same interval
    as ``az.hdi`` and as ``hdi()`` in the R helpers: from one sorted draw to
    the draw ``floor(prob * n)`` places above it.

    Returns floats ``(lo, hi)`` over all samples, or with ``axis`` two arrays
    with that axis removed, one interval at every other index (a pointwise
    band). NaN samples give a NaN interval, unless ``skipna=True`` drops
    them. Empty input gives ``(nan, nan)``.
    """
    s = np.asarray(samples, float)
    s = s.reshape(-1, 1) if axis is None else np.moveaxis(s, axis, 0)
    shape = s.shape[1:]
    s = np.sort(s.reshape(len(s), math.prod(shape)), axis=0)  # NaN sorts last
    lo, hi = np.full((2, s.shape[1]), np.nan)
    count = np.count_nonzero(~np.isnan(s), axis=0)
    if not skipna:
        count[count < len(s)] = 0
    for n in np.unique(count[count > 0]):
        cols = np.flatnonzero(count == n)
        x = s[:n, cols]
        gap = min(int(np.floor(prob * n)), n - 1)
        start = np.argmin(x[gap:] - x[:n - gap], axis=0)
        each = np.arange(cols.size)
        lo[cols], hi[cols] = x[start, each], x[start + gap, each]
    if axis is None:
        return float(lo[0]), float(hi[0])
    return lo.reshape(shape), hi.reshape(shape)


def linear_hdi_mean(x, hdi_prob=0.95):
    """``(mean, hdi_lo, hdi_hi)`` for linear samples (:func:`linear_hdi`)."""
    x = np.asarray(x, float)
    return float(x.mean()), *linear_hdi(x, hdi_prob)


def circ_hdi(samples, prob=0.95):
    """Circular HDI ``(lo, hi)`` in ``[-pi, pi)``, without the mean.

    The interval of :func:`circ_hdi_centered`, the same as arviz's
    ``az.hdi(..., circular=True)``.
    """
    return circ_hdi_centered(samples, prob)[1:]


def circ_hdi_centered(samples, prob=0.95):
    """``(mean, lo, hi)``: the circular mean and the circular HDI around it.

    The interval is the :func:`linear_hdi` of the deviations from the
    circular mean, wrapped to ``[-pi, pi)``, so it is contiguous on the
    circle. All three angles are in ``[-pi, pi)``, and ``lo > hi`` when the
    interval crosses the seam. Empty input gives three NaNs.
    """
    a = np.asarray(samples, float)
    if a.size == 0:
        return np.nan, np.nan, np.nan
    m = circular_mean(a)
    d = circ_mod(a - m)
    lo_d, hi_d = linear_hdi(d, prob)
    lo = float(circ_mod(m + lo_d))
    hi = float(circ_mod(m + hi_d))
    return m, lo, hi


def circ_xerr_from_interval(m, lo, hi):
    """Half-widths ``(w_lo, w_hi)`` in DEGREES of a wrapped (lo, hi) about mean m.

    For ``ax.errorbar`` on an axis in degrees: the lower width extends from the
    point to ``lo`` (clockwise), the upper width to ``hi`` (counter-clockwise),
    each measured as the minimal wrapped angular distance.
    """
    w_lo = abs(float(circ_mod(np.asarray(m) - np.asarray(lo))))
    w_hi = abs(float(circ_mod(np.asarray(hi) - np.asarray(m))))
    return np.degrees(w_lo), np.degrees(w_hi)


def circular_band(draws, prob=0.9):
    """Centre line and pointwise HDI band of angular draws along a grid.

    ``draws`` has shape ``(n_draws, n_points)``: posterior draws of an angle
    (radians) at each point of an ordered grid, such as a predicted mean
    direction at each value of a continuous predictor. Returns
    ``(center, lo, hi)``, each of length ``n_points``:

    * ``center`` is the circular mean at each point, **unwrapped along the
      grid** (``np.unwrap``), so it is a continuous curve that may leave
      ``(-pi, pi]`` instead of jumping by ``2*pi`` at the seam;
    * ``lo`` and ``hi`` are ``center`` plus the shortest ``prob`` interval
      of the draws' wrapped deviations from it, so the band is contiguous
      on the circle and continuous along the grid.

    The grid must be fine enough that the centre moves less than ``pi``
    between neighbouring points. Pass the result to
    :func:`unwrap.plots.plot_wrapped_band`, which draws it on a fixed
    360-degree axis without vertical jumps.
    """
    a = np.asarray(draws, float)
    if a.ndim != 2:
        raise ValueError("draws must have shape (n_draws, n_points)")
    center = np.unwrap(np.angle(np.exp(1j * a).mean(axis=0)))
    dev = circ_mod(a - center)
    lo, hi = linear_hdi(dev, prob, axis=0)
    return center, center + lo, center + hi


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
    import arviz as az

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
    import arviz as az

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
    import arviz as az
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


# ---------------------------------------------------------------------------
# Posterior bookkeeping + bootstrap
# ---------------------------------------------------------------------------

def stack_draws(da, idx=None):
    """Posterior variable ``da`` as a float array with the draws of all chains
    along the first axis and its other dimensions after it.

    ``idx`` selects draws before the array is copied, so a long
    per-observation posterior is never copied whole.
    """
    draws = da.stack(sample=("chain", "draw"))
    if idx is not None:
        draws = draws.isel(sample=idx)
    return draws.transpose("sample", ...).values.astype(float)


def stack_posterior_1d(post, name):
    """Flatten an arviz posterior variable to a 1-D ``(chain*draw)`` array.

    ``post`` is the ``idata.posterior`` xarray; missing variables raise
    ``KeyError`` so a typo cannot silently zero out a panel.
    """
    if name not in post.data_vars:
        raise KeyError(f"Missing posterior variable '{name}'.")
    return post[name].stack(sample=("chain", "draw")).values.astype(float)


def bootstrap_statistic(values, statistic, B, seed=0):
    """``B`` bootstrap replicates of ``statistic`` over one sample of ``values``.

    Each replicate resamples the values with replacement and stores what
    ``statistic`` returns, a number or an array.
    """
    rng = np.random.default_rng(seed)
    values = np.asarray(values)
    return np.array([statistic(values[rng.integers(0, len(values), size=len(values))])
                     for _ in range(B)])


def resample_groups(groups, rng):
    """One replicate of the two-level bootstrap: individuals, then their steps.

    ``groups`` holds one array per individual. Draws as many individuals as
    there are, with replacement, and resamples the values within each one.
    Returns the resampled arrays, one per drawn individual, so the caller
    decides whether to pool the steps or to average over individuals.
    """
    picks = rng.integers(0, len(groups), size=len(groups))
    return [g[rng.integers(0, len(g), size=len(g))] if len(g) else g
            for g in (groups[i] for i in picks)]


def bootstrap_track_condition(y, B=1200, seed=0):
    """Nonparametric bootstrap of ``(mu, R)`` for one track's heading vector.

    Returns two ``(B,)`` arrays of bootstrapped circular means and mean
    resultant lengths; empty ``y`` yields empty arrays.
    """
    y = np.asarray(y, float)
    if y.size == 0:
        return np.array([]), np.array([])
    zbar = bootstrap_statistic(np.exp(1j * y), np.mean, B, seed)
    return circ_mod(np.angle(zbar)), np.abs(zbar)


def hierarchical_bootstrap_group(df, B=1500, seed=123, *, group="Track",
                                 condition="PostStimulus",
                                 heading="HeadingRadians",
                                 names=("pre", "post")):
    """Two-level (individual -> step) bootstrap of group-level summaries.

    Expects a long DataFrame with the individual's id in ``group``, a 0/1
    ``condition`` and the ``heading`` in radians. ``names`` label conditions
    0 and 1 in the result. Each replicate resamples individuals with
    replacement AND resamples the heading steps inside each chosen
    individual, then reports per condition:

    * group mean direction (angle of the mean of individual mean phasors), and
    * group alignment ``R`` (mean resultant length of the individual mean
      directions, i.e. alignment between individuals).

    Individuals whose resampled step vector averages to zero are skipped.
    Returns a dict with ``mu_<name>`` and ``R_<name>`` (each ``B``) and
    the ``tracks`` ordering used.
    """
    rng = np.random.default_rng(seed)
    ids = df[group].astype(str)
    tracks = sorted_groups(ids)
    steps = [[np.exp(1j * df.loc[(ids == t) & (df[condition] == c), heading]
                     .dropna().to_numpy(float)) for c in (0, 1)]
             for t in tracks]

    out = {f"{stat}_{name}": np.full(B, np.nan) for stat in ("mu", "R") for name in names}
    for b in range(B):
        directions = ([], [])
        for i in rng.integers(0, len(tracks), size=len(tracks)):
            for z, units in zip(steps[i], directions):
                if z.size:
                    zbar = z[rng.integers(0, z.size, size=z.size)].mean()
                    if np.abs(zbar) > 0:
                        units.append(zbar / np.abs(zbar))
        for name, units in zip(names, directions):
            if units:
                zG = np.mean(units)
                out[f"mu_{name}"][b] = circ_mod(np.angle(zG))
                out[f"R_{name}"][b] = np.abs(zG)
    return {**out, "tracks": tracks}


def sorted_groups(x):
    """Unique group ids, numerically sorted where possible, else lexicographic."""
    import pandas as pd

    vals = pd.Series(x).dropna().astype(str).unique().tolist()
    try:
        return sorted(vals, key=lambda v: float(v))
    except (TypeError, ValueError):
        return sorted(vals)
