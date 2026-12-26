"""The von Mises distribution: density, probabilities, and concentration.

Angles are in radians, and ``kappa`` is the concentration. The Bessel
functions are the exponentially scaled ones, so every function stays finite
at any concentration.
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
    "resultant_length_from_concentration",
    "concentration_from_resultant_length",
    "log_i0",
]


def vonmises_pdf(theta, mu, kappa):
    """Von Mises pdf ``exp(kappa cos(theta-mu)) / (2pi I0(kappa))``."""
    # The scaled Bessel function keeps this finite for any concentration.
    kappa = np.asarray(kappa, float)
    delta = np.asarray(theta, float) - np.asarray(mu, float)
    return np.exp(kappa * (np.cos(delta) - 1.0)) / (TWO_PI * i0e(kappa))


def vonmises_logpdf(theta, mu, kappa):
    """Log von Mises density, stable for any ``kappa >= 0``.

    ``kappa * cos(theta - mu) - log(2 pi) - log I0(kappa)`` with
    :func:`log_i0`, so this stays finite at any
    concentration. The fitted studies use it for per-observation
    log-likelihoods.
    """
    theta = np.asarray(theta, float)
    kappa = np.asarray(kappa, float)
    return (kappa * np.cos(theta - np.asarray(mu, float))
            - np.log(TWO_PI) - log_i0(kappa))


def sector_probability(mu, kappa, half_width, center=0.0, *, uniform_weight=0.0):
    """Probability that a heading falls within ``half_width`` of ``center``.

    ``P(|wrap(Y - center)| <= half_width)`` for ``Y`` von Mises with mean
    direction ``mu`` and concentration ``kappa``, mixed with a uniform
    component whose mixture weight is ``uniform_weight``. Angles are in radians and a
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


def vonmises_kde(data, points, kappa):
    """Von Mises kernel density estimate (density per radian).

    Each ``data`` point contributes a von Mises kernel of concentration
    ``kappa``; the returned array has the shape of ``points``.
    """
    return vonmises_pdf(np.asarray(points, float)[:, None], data, kappa).mean(axis=1)


def resultant_length_from_concentration(kappa):
    """Mean resultant length of a von Mises distribution with concentration
    ``kappa``: ``I1(kappa) / I0(kappa)``.

    It is 0 for uniform headings (``kappa = 0``) and approaches 1 as ``kappa``
    grows. ``kappa`` is a number or an array of any shape, and infinity gives
    1. A negative or missing ``kappa`` raises ``ValueError``.
    """
    kappa = np.asarray(kappa, float)
    if not np.all(kappa >= 0):          # NaN fails the comparison too
        raise ValueError("kappa must be nonnegative and not NaN.")
    infinite = np.isposinf(kappa)
    finite = np.where(infinite, 0.0, kappa)
    # Exponential scaling cancels in the ratio and prevents inf / inf.
    return np.where(infinite, 1.0, i1e(finite) / i0e(finite))[()]


def concentration_from_resultant_length(R, tolerance=1e-10, max_iterations=1000):
    """Concentration ``kappa`` of the von Mises distribution with mean
    resultant length ``R``.

    The exact inverse of :func:`resultant_length_from_concentration`, solved
    numerically by bisection to a relative ``tolerance``, not one of the usual
    approximations.

    Parameters
    ----------
    R : float or array
        Mean resultant length, in ``[0, 1)``.
    tolerance : float
        Width of the final bracket relative to ``kappa``. Near ``R = 1``,
        floating-point precision limits the accuracy.
    max_iterations : int
        Limit on the bisection steps.

    Raises
    ------
    ValueError
        If ``R`` is outside ``[0, 1)`` or a solver setting is invalid.
    RuntimeError
        If the solution is not reached within ``max_iterations``.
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
    """Stable ``log(I0(kappa))`` (vectorised).

    Uses the exponentially scaled Bessel function:
    ``i0(k) = i0e(k) * exp(|k|)``, hence ``log i0(k) = log(i0e(k)) + |k|``.
    The plain ``log(i0(k))`` overflows for ``kappa`` of a few hundred,
    which matters for the von Mises log-density at the concentrations the
    fitted studies actually reach.
    """
    kappa = np.asarray(kappa, float)
    return np.log(i0e(kappa)) + np.abs(kappa)
