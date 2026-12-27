"""The von Mises distribution: density, probabilities and concentration.

Angles are in radians, and ``kappa`` is the concentration. All functions stay
finite at high concentrations, because they use exponentially scaled Bessel
functions.
"""

from numbers import Integral

import numpy as np
from scipy import stats as scs
from scipy.special import i0e, i1e

from unwrap.circular import TWO_PI, wrap_pi

__all__ = [
    "vonmises_pdf",
    "vonmises_logpdf",
    "sector_probability",
    "vonmises_kde",
    "kde_concentration",
    "resultant_length_from_concentration",
    "concentration_from_resultant_length",
    "log_i0",
]


def vonmises_pdf(theta, mu, kappa):
    """Probability density of the von Mises distribution.

    Parameters
    ----------
    theta : array_like
        Angles at which to evaluate the density, in radians.
    mu : array_like
        Mean direction, in radians.
    kappa : array_like
        Concentration, zero or positive. Zero is the uniform distribution. The
        three shapes are broadcast.

    Returns
    -------
    float or numpy.ndarray
        The density per radian: ``exp(kappa * cos(theta - mu)) / (2π * I0(kappa))``,
        where ``I0`` is the modified Bessel function of order zero.

    See Also
    --------
    vonmises_logpdf : The logarithm of the density.
    sector_probability : The probability of a range of directions.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.vonmises import vonmises_pdf
    >>> vonmises_pdf([0, np.pi / 2, np.pi], mu=0.0, kappa=2.0).round(3)
    array([0.516, 0.07 , 0.009])
    """
    # The scaled Bessel function keeps this finite for any concentration.
    kappa = np.asarray(kappa, float)
    delta = np.asarray(theta, float) - np.asarray(mu, float)
    return np.exp(kappa * (np.cos(delta) - 1.0)) / (TWO_PI * i0e(kappa))


def vonmises_logpdf(theta, mu, kappa):
    """Logarithm of the von Mises density.

    Parameters
    ----------
    theta : array_like
        Angles at which to evaluate the density, in radians.
    mu : array_like
        Mean direction, in radians.
    kappa : array_like
        Concentration, zero or positive. The three shapes are broadcast.

    Returns
    -------
    float or numpy.ndarray
        The log density: ``kappa * cos(theta - mu) - log(2π) - log(I0(kappa))``.

    See Also
    --------
    vonmises_pdf : The density.
    log_i0 : The last term.

    Examples
    --------
    The log-likelihood of two headings under a mean direction of 0:

    >>> from unwrap.vonmises import vonmises_logpdf
    >>> round(float(vonmises_logpdf([0.1, -0.4], mu=0.0, kappa=2.0).sum()), 3)
    -1.492
    """
    theta = np.asarray(theta, float)
    kappa = np.asarray(kappa, float)
    return (kappa * np.cos(theta - np.asarray(mu, float))
            - np.log(TWO_PI) - log_i0(kappa))


def sector_probability(mu, kappa, half_width, center=0.0, *, uniform_weight=0.0):
    """Probability that a heading lies within a sector around a direction.

    The probability depends on both parameters of the distribution: how far the
    mean direction is from the center of the sector, and how concentrated the
    headings are.

    Parameters
    ----------
    mu : array_like
        Mean direction, in radians.
    kappa : array_like
        Concentration, zero or positive.
    half_width : array_like
        Half the width of the sector, in radians. π or more is the whole circle.
    center : array_like, default 0.0
        Direction of the middle of the sector, in radians.
    uniform_weight : array_like, default 0.0
        Mixture weight of the uniform component, for a von Mises–uniform mixture. It is
        ``1 - w``, where ``w`` is the mixture weight of the von Mises component.

    Returns
    -------
    float or numpy.ndarray
        The probability, in the broadcast shape of all arguments. Uniform headings
        give ``half_width / π``.

    Notes
    -----
    Pass the posterior draws of ``mu`` and ``kappa`` to get one probability per
    draw. Calculate differences between treatments within each draw, before
    summarizing the draws.

    `Probability of heading toward a goal
    <https://circularstats.org/unwrap/heading-toward-a-goal/>`_ explains how to choose
    the sector.

    Examples
    --------
    The probability of a heading within 45° of the goal at 0, for a mean direction
    that points at the goal and for one that is 90° off:

    >>> import numpy as np
    >>> from unwrap.vonmises import sector_probability
    >>> sector_probability([0, np.pi / 2], kappa=2.0, half_width=np.pi / 4).round(2)
    array([0.67, 0.15])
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


def vonmises_kde(data, points, kappa):
    """Kernel density estimate of angles, with von Mises kernels.

    Parameters
    ----------
    data : array_like
        Observed angles, in radians. With two dimensions, every row is a sample, such as
        a simulated data set.
    points : array_like
        Angles at which to evaluate the density, in radians. One dimension.
    kappa : float
        Concentration of the kernel. A higher value smooths less.
        :func:`kde_concentration` gives one for the number of angles.

    Returns
    -------
    numpy.ndarray
        The density per radian at every point, with one row per sample for ``data`` with
        two dimensions.

    Notes
    -----
    For many samples, the angles are first counted in bins that are much narrower than the
    kernel (1° or less). The densities of all samples are then one matrix product.

    See Also
    --------
    unwrap.bootstrap.bootstrap_kde : The same estimate with its uncertainty.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.vonmises import vonmises_kde
    >>> headings = [-0.3, 0.1, 0.2, 2.9]
    >>> vonmises_kde(headings, [0, np.pi / 2, np.pi], kappa=10).round(3)
    array([0.75 , 0.   , 0.233])
    """
    data, points = np.asarray(data, float), np.asarray(points, float)
    if data.ndim == 1:
        return vonmises_pdf(points[:, None], data, kappa).mean(axis=1)
    n_samples, n = data.shape
    n_bins = max(360, int(np.ceil(20 * np.pi * np.sqrt(kappa))))
    width = TWO_PI / n_bins
    in_bin = np.minimum(((wrap_pi(data) + np.pi) / width).astype(int), n_bins - 1)
    counts = np.bincount((in_bin + n_bins * np.arange(n_samples)[:, None]).ravel(),
                         minlength=n_samples * n_bins).reshape(n_samples, n_bins)
    centers = (np.arange(n_bins) + 0.5) * width - np.pi
    return counts @ vonmises_pdf(centers[:, None], points, kappa) / n


def kde_concentration(n, scale=1.5):
    """Concentration of the kernel of a density estimate from ``n`` angles.

    The concentration is ``scale * n ** 0.4``, so that fewer angles are smoothed more.

    Parameters
    ----------
    n : array_like
        Number of angles.
    scale : float, optional
        Concentration of the kernel for one angle. A higher value smooths less.

    Returns
    -------
    float or numpy.ndarray
        The concentration of the kernel, for :func:`vonmises_kde`.

    Notes
    -----
    The width of the best kernel decreases with the number of data points as
    ``n ** -0.2`` [1]_, and the concentration of a narrow von Mises distribution is the
    inverse of its squared width. The default ``scale`` had the highest leave-one-out
    log-likelihood of the values we tried for the headings of 51 individuals with one or
    two preferred directions (2 to 144 headings each). To compare data with
    simulations, use the same concentration for both.

    References
    ----------
    .. [1] Silverman, B. W. (1986). Density Estimation for Statistics and Data Analysis.
       Chapman and Hall.

    Examples
    --------
    >>> from unwrap.vonmises import kde_concentration
    >>> kde_concentration([10, 100, 1000]).round(1)
    array([ 3.8,  9.5, 23.8])
    """
    return scale * np.asarray(n, float) ** 0.4


def resultant_length_from_concentration(kappa):
    """Mean resultant length of a von Mises distribution.

    Parameters
    ----------
    kappa : array_like
        Concentration, zero or positive. Infinity is allowed.

    Returns
    -------
    float or numpy.ndarray
        The mean resultant length ``I1(kappa) / I0(kappa)``, where ``I0`` and
        ``I1`` are modified Bessel functions. It is 0 for uniform headings
        (``kappa = 0``) and approaches 1 as ``kappa`` grows.

    Raises
    ------
    ValueError
        If a concentration is negative or NaN.

    See Also
    --------
    concentration_from_resultant_length : The inverse.

    Examples
    --------
    >>> from unwrap.vonmises import resultant_length_from_concentration
    >>> resultant_length_from_concentration([0, 1, 5, 50]).round(3)
    array([0.   , 0.446, 0.893, 0.99 ])
    """
    kappa = np.asarray(kappa, float)
    if not np.all(kappa >= 0):          # NaN fails the comparison too
        raise ValueError("kappa must be nonnegative and not NaN.")
    infinite = np.isposinf(kappa)
    finite = np.where(infinite, 0.0, kappa)
    # Exponential scaling cancels in the ratio and prevents inf / inf.
    return np.where(infinite, 1.0, i1e(finite) / i0e(finite))[()]


def concentration_from_resultant_length(R, tolerance=1e-10, max_iterations=1000):
    """Concentration of the von Mises distribution with a mean resultant length.

    It solves ``I1(kappa) / I0(kappa) = R`` for ``kappa`` by bisection. Common
    closed-form formulas only approximate this value.

    Parameters
    ----------
    R : array_like
        Mean resultant length, in ``[0, 1)``.
    tolerance : float, default 1e-10
        Accuracy of the solution, relative to ``kappa``. Close to ``R = 1``,
        floating-point precision limits the accuracy.
    max_iterations : int, default 1000
        Highest number of bisection steps.

    Returns
    -------
    float or numpy.ndarray
        The concentration, in the shape of ``R``.

    Raises
    ------
    ValueError
        If ``R`` is outside ``[0, 1)``, ``tolerance`` is not positive or
        ``max_iterations`` is not a positive integer.
    RuntimeError
        If the solution is not reached within ``max_iterations``.

    See Also
    --------
    resultant_length_from_concentration : The inverse.

    Examples
    --------
    >>> from unwrap.vonmises import concentration_from_resultant_length
    >>> concentration_from_resultant_length([0, 0.5, 0.9]).round(3)
    array([0.   , 1.159, 5.305])
    """
    if not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("tolerance must be finite and positive.")
    if not isinstance(max_iterations, Integral) or max_iterations < 1:
        raise ValueError("max_iterations must be a positive integer.")
    R = np.asarray(R, float)
    kappa = [_solve_concentration(r, tolerance, max_iterations) for r in R.flat]
    return np.reshape(kappa, R.shape)[()]


def _solve_concentration(R, tolerance, max_iterations):
    """:func:`concentration_from_resultant_length` of one number."""
    if not (0 <= R < 1):
        raise ValueError("R must be in [0, 1).")
    if R == 0.0:
        return 0.0

    def objective(kappa):
        return i1e(kappa) / i0e(kappa) - R

    # A scale-aware initial bracket also resolves very small positive R.
    a, b = 0.0, max(4.0 * R, 1.0 / (1.0 - R))
    while objective(b) < 0:
        b *= 2
        if not np.isfinite(b):
            raise RuntimeError("Could not bracket the root at floating-point precision.")

    for _ in range(max_iterations):
        mid = a + 0.5 * (b - a)
        if mid == a or mid == b or b - a <= tolerance * mid:
            return mid
        if objective(mid) > 0:
            b = mid
        else:
            a = mid
    raise RuntimeError("Concentration inversion did not converge within max_iterations.")


def log_i0(kappa):
    """Logarithm of the modified Bessel function of order zero.

    It is the part of the von Mises log density that depends only on the
    concentration.

    Parameters
    ----------
    kappa : array_like
        Concentration, zero or positive.

    Returns
    -------
    float or numpy.ndarray
        ``log(I0(kappa))``. It stays finite at concentrations where ``I0`` itself
        overflows.

    See Also
    --------
    unwrap.distributions.log_i0 : The same function for PyMC models.

    Examples
    --------
    >>> from unwrap.vonmises import log_i0
    >>> log_i0([10, 1000]).round(3)
    array([  7.943, 995.627])
    """
    kappa = np.asarray(kappa, float)
    return np.log(i0e(kappa)) + np.abs(kappa)
