"""The von Mises distribution: density, probabilities, and concentration.

Angles are in radians, and ``kappa`` is the concentration. The Bessel
functions are the exponentially scaled ones, so every function stays finite
at any concentration.
"""

from numbers import Integral

import numpy as np
from scipy import stats as scs
from scipy.special import i0e, i1e

from unwrap.circular import TWO_PI, circ_mod, wrap_pi

__all__ = [
    "vonmises_pdf",
    "vonmises_logpdf",
    "target_density",
    "sector_probability",
    "vonmises_interval_mass",
    "von_mises_kde",
    "A_of_kappa",
    "vonmises_kappa_from_R",
    "bessel_ratio",
    "inverse_bessel_ratio",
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


def vonmises_interval_mass(lo, hi, mu, kappa):
    """Von Mises probability of the arc from ``lo`` counterclockwise to ``hi``.

    :func:`sector_probability` on the arc's centre and half-width, for an arc
    given by its ends. ``mu`` and ``kappa`` broadcast.
    """
    half = np.mod(np.asarray(hi, float) - lo, TWO_PI) / 2
    return sector_probability(mu, kappa, half, center=lo + half)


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


def A_of_kappa(kappa):
    """Mean resultant length ``A(kappa) = I1(kappa)/I0(kappa)`` (vectorised).

    The array version of :func:`bessel_ratio`, with the same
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
    return np.vectorize(inverse_bessel_ratio, otypes=[float])(np.asarray(R, float))


def bessel_ratio(kappa: float) -> float:
    """
    Computes the ratio of modified Bessel functions of the first kind, I1(kappa) / I0(kappa).

    This ratio is equal to the mean resultant vector length (R) for a von Mises distribution
    with concentration parameter kappa.

    Args:
        kappa: Scalar concentration parameter of the von Mises distribution (kappa >= 0).

    Returns:
        The mean resultant vector length R. Returns 1.0 if kappa is infinite.
    """
    if np.isnan(kappa) or kappa < 0:
        raise ValueError("kappa must be nonnegative and not NaN.")
    if np.isposinf(kappa):
        return 1.0
    # Exponential scaling cancels in the ratio and prevents inf / inf.
    return i1e(kappa) / i0e(kappa)


def inverse_bessel_ratio(R: float, tolerance: float = 1e-10, max_iterations: int = 1000) -> float:
    """
    Numerically solves for the concentration parameter kappa of a von Mises distribution,
    given the mean resultant vector length R.  This is the inverse of the bessel_ratio function.

    Uses a bisection method to find the root of the equation bessel_ratio(kappa) - R = 0.

    Args:
        R: The mean resultant vector length. Must be in the range [0, 1).
        tolerance: Positive relative tolerance for the concentration bracket.
            Accuracy near R=1 is ultimately limited by floating-point precision.
        max_iterations: The maximum number of iterations for the bisection method.

    Returns:
        The estimated value of kappa.

    Raises:
        ValueError: If R is outside [0, 1) or solver controls are invalid.
        RuntimeError: If the root cannot be bracketed or the bisection method does not converge
                     within the maximum number of iterations.
    """
    if not (0 <= R < 1):
        raise ValueError("R must be in [0, 1).")

    if not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("tolerance must be finite and positive.")
    if not isinstance(max_iterations, Integral) or max_iterations < 1:
        raise ValueError("max_iterations must be a positive integer.")
    if R == 0.0:
        return 0.0

    def objective(kappa: float) -> float:
        return bessel_ratio(kappa) - R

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
