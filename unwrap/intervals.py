"""Highest density intervals of numbers and angles, and bands along a predictor.

A highest density interval (HDI) is the shortest interval that holds a given
share of the draws. ArviZ computes all of them. Angles are in radians.

The functions differ in their default probability. The examples of this package
report 90% intervals, so pass ``prob=0.9`` to match them.
"""

import arviz as az
import numpy as np

from unwrap.circular import wrap_pi, circular_mean

__all__ = [
    "linear_hdi",
    "linear_hdi_mean",
    "circ_hdi",
    "circ_hdi_centered",
    "circ_xerr_from_interval",
    "circular_band",
]


def linear_hdi(samples, prob=0.95, *, axis=None, skipna=False):
    """Highest density interval of numbers that are not angles.

    Parameters
    ----------
    samples : array_like
        Posterior draws.
    prob : float, default 0.95
        Probability that the interval holds.
    axis : int, optional
        Axis of the draws. The default uses all values as draws of one quantity.
    skipna : bool, default False
        Whether to ignore NaN draws. Without it, a NaN draw gives a NaN interval.

    Returns
    -------
    lo, hi : float or numpy.ndarray
        The limits. With ``axis``, they are arrays without that axis: one interval
        for every other index. An empty input gives NaN.

    See Also
    --------
    circ_hdi : The interval of an angle.
    circular_band : Intervals of an angle along a predictor.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.intervals import linear_hdi
    >>> draws = np.random.default_rng(1).normal(2.0, 0.5, size=(4000, 3))
    >>> lo, hi = linear_hdi(draws, prob=0.9, axis=0)
    >>> lo.round(2), hi.round(2)
    (array([1.2 , 1.17, 1.13]), array([2.81, 2.78, 2.78]))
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
    """Mean and highest density interval of numbers that are not angles.

    Parameters
    ----------
    x : array_like
        Posterior draws.
    hdi_prob : float, default 0.95
        Probability that the interval holds.

    Returns
    -------
    mean, lo, hi : float
        The mean of the draws and the limits of :func:`linear_hdi`.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.intervals import linear_hdi_mean
    >>> draws = np.random.default_rng(1).normal(2.0, 0.5, size=4000)
    >>> [round(value, 2) for value in linear_hdi_mean(draws, 0.9)]
    [1.99, 1.21, 2.85]
    """
    x = np.asarray(x, float)
    return float(x.mean()), *linear_hdi(x, hdi_prob)


def circ_hdi(samples, prob=0.95):
    """Highest density interval of an angle.

    Parameters
    ----------
    samples : array_like
        Posterior draws of one angle, in radians.
    prob : float, default 0.95
        Probability that the interval holds.

    Returns
    -------
    lo, hi : float
        The limits, in ``[-π, π)``. ``lo`` is larger than ``hi`` when the interval
        crosses ±π.

    See Also
    --------
    circ_hdi_centered : The interval together with the circular mean.

    Examples
    --------
    A direction near ±π:

    >>> import numpy as np
    >>> from unwrap.intervals import circ_hdi
    >>> draws = np.random.default_rng(1).vonmises(np.pi, 20.0, size=4000)
    >>> [round(value, 2) for value in circ_hdi(draws, prob=0.9)]
    [2.76, -2.79]
    """
    return circ_hdi_centered(samples, prob)[1:]


def circ_hdi_centered(samples, prob=0.95):
    """Circular mean and highest density interval of an angle.

    The interval is the shortest one for the deviations of the draws from their
    circular mean, so it is one piece even when it crosses ±π.

    Parameters
    ----------
    samples : array_like
        Posterior draws of one angle, in radians.
    prob : float, default 0.95
        Probability that the interval holds.

    Returns
    -------
    mean, lo, hi : float
        The circular mean and the limits of the interval, in ``[-π, π)``. ``lo`` is
        larger than ``hi`` when the interval crosses ±π. An empty input gives NaN.

    See Also
    --------
    circular_band : The same along an ordered grid, without jumps at ±π.
    circ_xerr_from_interval : Error bars for this interval.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.intervals import circ_hdi_centered
    >>> draws = np.random.default_rng(1).vonmises(np.pi, 20.0, size=4000)
    >>> [round(value, 2) for value in circ_hdi_centered(draws, prob=0.9)]
    [-3.14, 2.76, -2.79]
    """
    a = np.asarray(samples, float)
    if a.size == 0:
        return np.nan, np.nan, np.nan
    lo, hi = az.hdi(a, prob=prob, axis=None, circular=True)
    return circular_mean(a), float(lo), float(hi)


def circ_xerr_from_interval(m, lo, hi):
    """Lengths of the error bars of a circular interval, in degrees.

    For ``ax.errorbar`` on an axis in degrees.

    Parameters
    ----------
    m : float
        Mean direction, in radians.
    lo, hi : float
        Limits of the interval, in radians, as :func:`circ_hdi_centered` returns
        them.

    Returns
    -------
    lower, upper : float
        The angles from ``m`` clockwise to ``lo`` and counterclockwise to ``hi``,
        in degrees. Both are positive.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.intervals import circ_xerr_from_interval
    >>> m, lo, hi = np.radians([178, 170, -175])
    >>> [round(float(width), 6) for width in circ_xerr_from_interval(m, lo, hi)]
    [8.0, 7.0]
    """
    w_lo = abs(float(wrap_pi(np.asarray(m) - np.asarray(lo))))
    w_hi = abs(float(wrap_pi(np.asarray(hi) - np.asarray(m))))
    return np.degrees(w_lo), np.degrees(w_hi)


def circular_band(draws, prob=0.9):
    """Mean and highest density interval of an angle along a predictor.

    The line and the band are continuous. Where the direction crosses ±π, they
    continue past it, so a plot on a linear axis has no jump.

    Parameters
    ----------
    draws : array_like
        Posterior draws of an angle in radians, with the shape (draws, points). The
        points are an ordered grid, such as increasing values of a predictor.
    prob : float, default 0.9
        Probability that the interval holds at every point.

    Returns
    -------
    center : numpy.ndarray
        The circular mean at every point, unwrapped along the grid. It can leave
        ``[-π, π)``.
    lo, hi : numpy.ndarray
        ``center`` plus the limits of the shortest interval of the deviations from
        it.

    Raises
    ------
    ValueError
        If ``draws`` does not have two dimensions.

    See Also
    --------
    unwrap.plots.plot_wrapped_band : Draws the result on an axis of 360°.

    Notes
    -----
    The mean direction must change by less than π between neighboring points, so
    use a fine grid.

    Examples
    --------
    A direction that increases with a predictor and crosses π:

    >>> import numpy as np
    >>> from unwrap.intervals import circular_band
    >>> x = np.linspace(0, 1, 5)
    >>> slope = np.random.default_rng(1).normal(2.0, 0.1, size=(4000, 1))
    >>> center, lo, hi = circular_band(2.0 + slope * x)
    >>> center.round(2)
    array([2. , 2.5, 3. , 3.5, 4. ])
    """
    a = np.asarray(draws, float)
    if a.ndim != 2:
        raise ValueError("draws must have shape (n_draws, n_points)")
    center = np.unwrap(np.angle(np.exp(1j * a).mean(axis=0)))
    dev = wrap_pi(a - center)
    lo, hi = linear_hdi(dev, prob, axis=0)
    return center, center + lo, center + hi
