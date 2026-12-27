"""Links for PyTensor variables, for models in PyMC.

The functions have the names of the NumPy versions in :mod:`unwrap.link`, which
documents them. Angles are in radians. ``LINKS`` is the dictionary of the links
by name.

Examples
--------
>>> import pymc as pm
>>> from unwrap.link.pymc import softplus
>>> with pm.Model():
...     eta = pm.Normal("eta", 2.0, 1.0)
...     kappa = pm.Deterministic("kappa", softplus(eta))
"""
import pytensor.tensor as pt
import pymc as pm
import numpy as np
from unwrap.link.utils import LinksContainer, _build_links

PI = np.pi
EPS = np.finfo(float).eps


def inverse_softplus(mu):
    """Link of a concentration: ``log(exp(mu) - 1)``.

    The PyTensor version of :func:`unwrap.link.inverse_softplus`.
    """
    mu = pt.as_tensor_variable(mu)
    return mu + pt.log(-pt.expm1(-mu))


inv_softplus = inverse_softplus
"""Alias of :func:`inverse_softplus`, the mathematical inverse of softplus
(the name the R helpers use)."""


def identity(eta):
    """Inverse link of a mean direction: the predictor itself.

    The PyTensor version of :func:`unwrap.link.identity`.
    """
    return eta


def softplus(eta):
    """Inverse link of a concentration: ``log(1 + exp(eta))``.

    The PyTensor version of :func:`unwrap.link.softplus`.
    """
    return pm.math.log1pexp(eta)


def logit(p):
    """Link of a mixture weight: ``log(p / (1 - p))``.

    The PyTensor version of :func:`unwrap.link.logit`.
    """
    p = pt.as_tensor_variable(p)
    return pt.log(p) - pt.log1p(-p)


def inverse_logit(eta):
    """Inverse link of a mixture weight: ``1 / (1 + exp(-eta))``.

    The PyTensor version of :func:`unwrap.link.inverse_logit`.
    """
    return pt.sigmoid(eta)


inv_logit = inverse_logit
"""Alias of :func:`inverse_logit` (the name Stan uses)."""


def modulo(eta):
    """Wrap angles to ``[0, 2π)``.

    The PyTensor version of :func:`unwrap.link.modulo`.
    """
    return eta % (2 * PI)


def circular_modulo(eta):
    """Wrap angles to ``[-π, π)``, for reporting a mean direction.

    The PyTensor version of :func:`unwrap.link.circular_modulo`.
    """
    return ((eta + PI) % (2 * PI)) - PI

shifted_modulo = circular_modulo
rotated_modulo = circular_modulo

def rectifier(eta):
    """Floor values at 2.2e-16, the smallest number that is not lost next to 1.

    The PyTensor version of :func:`unwrap.link.rectifier`.
    """
    return pt.maximum(EPS, eta)


def atan2(eta):
    """Wrap angles to ``[-π, π]`` with ``arctan2(sin(eta), cos(eta))``.

    The PyTensor version of :func:`unwrap.link.atan2`.
    """
    return pt.arctan2(pt.sin(eta), pt.cos(eta))


LINKS = _build_links(globals())
