"""Links for NumPy arrays, imported by :mod:`unwrap.link`.

Angles are in radians, and the functions work on every element. ``LINKS`` is
the dictionary of the links by name.
"""
import numpy as np
from scipy import special
from unwrap.link.utils import LinksContainer, _build_links

PI = np.pi
EPS = np.finfo(float).eps


def inverse_softplus(mu):
    """Link of a concentration: ``log(exp(mu) - 1)``.

    It maps a positive value to the scale of the predictor. Use it to choose the
    prior of an intercept from a plausible concentration.

    Parameters
    ----------
    mu : array_like
        A positive value, such as a concentration.

    Returns
    -------
    float or numpy.ndarray
        The predictor. It is ``-inf`` at zero and NaN for negative values.

    See Also
    --------
    softplus : The inverse.

    Notes
    -----
    ``inv_softplus`` is another name of this function.

    Examples
    --------
    >>> from unwrap.link import inverse_softplus, softplus
    >>> eta = inverse_softplus(2.0)
    >>> round(float(eta), 3), round(float(softplus(eta)), 3)
    (1.855, 2.0)
    """
    mu = np.asarray(mu)
    return mu + np.log(-np.expm1(-mu))


inv_softplus = inverse_softplus
"""Alias of :func:`inverse_softplus`, the mathematical inverse of softplus
(the name the R helpers use)."""


def identity(eta):
    """Inverse link of a mean direction: the predictor itself.

    The von Mises likelihood is periodic in the mean direction, so the predictor
    needs no transformation. Wrap the values with :func:`circular_modulo` to report
    them.

    Parameters
    ----------
    eta : array_like
        The predictor, in radians.

    Returns
    -------
    array_like
        ``eta``, unchanged.

    Examples
    --------
    >>> from unwrap.link import identity
    >>> identity(4.0)
    4.0
    """
    return eta


def softplus(eta):
    """Inverse link of a concentration: ``log(1 + exp(eta))``.

    It maps any number to a positive value. For large values it is almost the
    identity, so an effect on the predictor is close to the same effect on the
    concentration.

    Parameters
    ----------
    eta : array_like
        The predictor.

    Returns
    -------
    float or numpy.ndarray
        A positive value. Below about -745 it rounds to zero.

    See Also
    --------
    inverse_softplus : The link, from a concentration to the predictor.

    Examples
    --------
    >>> from unwrap.link import softplus
    >>> softplus([-2.0, 0.0, 10.0]).round(3)
    array([ 0.127,  0.693, 10.   ])
    """
    return np.logaddexp(0, eta)


def logit(p):
    """Link of a mixture weight: ``log(p / (1 - p))``.

    It maps a value between 0 and 1 to the scale of the predictor. Use it to
    choose the prior of an intercept from a plausible weight.

    Parameters
    ----------
    p : array_like
        A value between 0 and 1.

    Returns
    -------
    float or numpy.ndarray
        The predictor. It is infinite at 0 and 1.

    See Also
    --------
    inverse_logit : The inverse.

    Examples
    --------
    >>> from unwrap.link import logit
    >>> round(float(logit(0.8)), 3)
    1.386
    """
    return special.logit(p)


def inverse_logit(eta):
    """Inverse link of a mixture weight: ``1 / (1 + exp(-eta))``.

    Parameters
    ----------
    eta : array_like
        The predictor.

    Returns
    -------
    float or numpy.ndarray
        A value between 0 and 1. Above about 37 it rounds to 1.

    See Also
    --------
    logit : The link, from a weight to the predictor.

    Notes
    -----
    ``inv_logit`` is another name of this function. It is also known as the
    logistic or sigmoid function.

    Examples
    --------
    >>> from unwrap.link import inverse_logit
    >>> inverse_logit([-2.0, 0.0, 2.0]).round(3)
    array([0.119, 0.5  , 0.881])
    """
    return special.expit(eta)


inv_logit = inverse_logit
"""Alias of :func:`inverse_logit` (the name Stan uses)."""


def modulo(eta):
    """Wrap angles to ``[0, 2π)``.

    Parameters
    ----------
    eta : float or numpy.ndarray
        Angles in radians.

    Returns
    -------
    float or numpy.ndarray
        The same directions in ``[0, 2π)``.

    See Also
    --------
    circular_modulo : Wrap to ``[-π, π)``.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.link import modulo
    >>> modulo(np.array([-np.pi / 2, 7.0])).round(3)
    array([4.712, 0.717])
    """
    return eta % (2 * PI)


def circular_modulo(eta):
    """Wrap angles to ``[-π, π)``, for reporting a mean direction.

    Parameters
    ----------
    eta : float or numpy.ndarray
        Angles in radians.

    Returns
    -------
    float or numpy.ndarray
        The same directions in ``[-π, π)``. Both -π and π become -π.

    See Also
    --------
    unwrap.circular.wrap_pi : The same for lists and other array-like values.

    Notes
    -----
    ``shifted_modulo`` and ``rotated_modulo`` are other names of this function.

    Examples
    --------
    Posterior draws of a mean direction, some of them a full turn away:

    >>> import numpy as np
    >>> from unwrap.link import circular_modulo
    >>> circular_modulo(np.array([0.5, 0.5 + 2 * np.pi, 4.0])).round(3)
    array([ 0.5  ,  0.5  , -2.283])
    """
    return ((eta + PI) % (2 * PI)) - PI

shifted_modulo = circular_modulo
rotated_modulo = circular_modulo

def rectifier(eta):
    """Floor values at 2.2e-16, the smallest number that is not lost next to 1.

    It keeps a concentration positive, but its gradient is zero below the floor.
    Use :func:`softplus` for models.

    Parameters
    ----------
    eta : array_like
        The predictor.

    Returns
    -------
    float or numpy.ndarray
        ``eta``, or machine epsilon where ``eta`` is lower.

    Examples
    --------
    >>> from unwrap.link import rectifier
    >>> rectifier([-1.0, 2.0])
    array([2.22044605e-16, 2.00000000e+00])
    """
    return np.maximum(EPS, eta)


def atan2(eta):
    """Wrap angles to ``[-π, π]`` with ``arctan2(sin(eta), cos(eta))``.

    Parameters
    ----------
    eta : array_like
        Angles in radians.

    Returns
    -------
    float or numpy.ndarray
        The same directions in ``[-π, π]``. At the boundary, rounding decides the
        sign, unlike in :func:`circular_modulo`.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.link import atan2
    >>> atan2(np.array([0.5, 4.0])).round(3)
    array([ 0.5  , -2.283])
    """
    return np.arctan2(np.sin(eta), np.cos(eta))


LINKS = _build_links(globals())
