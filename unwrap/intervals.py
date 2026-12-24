"""Highest-density intervals of numbers and of angles, and bands along a grid.

ArviZ computes every interval. Angles are in radians.
"""

import arviz as az
import numpy as np

from unwrap.circular import circ_mod, circular_mean

__all__ = [
    "linear_hdi",
    "linear_hdi_mean",
    "circ_hdi",
    "circ_hdi_centered",
    "circ_xerr_from_interval",
    "circular_band",
]


def linear_hdi(samples, prob=0.95, *, axis=None, skipna=False):
    """Shortest interval holding ``prob`` of linear samples (``az.hdi``).

    Returns floats ``(lo, hi)`` over all samples, or with ``axis`` two arrays
    with that axis removed, one interval at every other index (a pointwise
    band). NaN samples give a NaN interval, unless ``skipna=True`` drops
    them. Empty input gives ``(nan, nan)``.
    """
    x = np.asarray(samples, float)
    x = x.reshape(-1) if axis is None else np.moveaxis(x, axis, -1)
    if x.size == 0:
        bounds = np.full((*x.shape[:-1], 2), np.nan)
    else:
        # ArviZ 1.3 returns a wrong interval when skipna=False meets a NaN.
        bounds = np.asarray(az.hdi(x, prob=prob, axis=-1, skipna=True))
        if not skipna:
            bounds = np.where(np.isnan(x).any(axis=-1)[..., None], np.nan, bounds)
    lo, hi = bounds[..., 0], bounds[..., 1]
    return (float(lo), float(hi)) if axis is None else (lo, hi)


def linear_hdi_mean(x, hdi_prob=0.95):
    """``(mean, hdi_lo, hdi_hi)`` for linear samples (:func:`linear_hdi`)."""
    x = np.asarray(x, float)
    return float(x.mean()), *linear_hdi(x, hdi_prob)


def circ_hdi(samples, prob=0.95):
    """Circular HDI ``(lo, hi)`` in ``[-pi, pi)``, without the mean.

    The interval of :func:`circ_hdi_centered`.
    """
    return circ_hdi_centered(samples, prob)[1:]


def circ_hdi_centered(samples, prob=0.95):
    """``(mean, lo, hi)``: the circular mean and the circular HDI around it.

    The interval is ``az.hdi(..., circular=True)``: the shortest one among
    the deviations from the circular mean, so it is contiguous on the
    circle. All three angles are in ``[-pi, pi)``, and ``lo > hi`` when the
    interval crosses the seam. Empty input gives three NaNs.
    """
    a = np.asarray(samples, float)
    if a.size == 0:
        return np.nan, np.nan, np.nan
    lo, hi = az.hdi(a, prob=prob, axis=None, circular=True)
    return circular_mean(a), float(lo), float(hi)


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
