"""PyTensor/PyMC circular and positive transforms for regression.

Angles are radians. In ``LINKS``, ``link`` maps a response parameter to
predictor scale and ``linkinv`` maps a predictor to response-parameter scale.
Circular wrappers and the rectifier are many-to-one: using them in both
slots is a convention, not a claim that they are invertible.

Inputs are real scalars, arrays, or symbolic PyTensor tensors; operations are elementwise. The corresponding
NumPy and PyTensor implementations share names and aliases. See the package
module docstring for backend selection and Bambi usage.
"""
import pytensor.tensor as pt
import pymc as pm
import numpy as np
from unwrap.link.utils import LinksContainer, _build_links

PI = np.pi
EPS = np.finfo(float).eps


def inverse_softplus(mu):
    """Map a positive value to the predictor scale: ``log(expm1(mu))``.

    ``mu`` must be positive for a finite real result. This is the forward
    ``link`` paired with ``softplus``. Zero maps to negative infinity;
    negative inputs are outside the real-valued domain."""
    mu = pt.as_tensor_variable(mu)
    return mu + pt.log(-pt.expm1(-mu))


inv_softplus = inverse_softplus
"""Alias of :func:`inverse_softplus`, the mathematical inverse of softplus
(the name the R helpers use)."""


def identity(eta):
    """Return the predictor unchanged: the default inverse link for ``mu``.

    The von Mises likelihood depends on ``mu`` only through
    ``cos(theta - mu)``, so ``mu`` needs no constraint. Wrap reported
    values with :func:`circular_modulo` after fitting."""
    return eta


def softplus(eta):
    """Map a real predictor to a positive value: ``log(1 + exp(eta))``.

    This is ``LINKS["softplus"].linkinv``, useful for concentration ``kappa``.
    Floating-point underflow can produce zero at sufficiently negative inputs."""
    return pm.math.log1pexp(eta)


def modulo(eta):
    """Wrap radians to the half-open interval ``[0, 2*pi)``.

    Directions differing by an integer number of turns map to the same value.
    The mapping is discontinuous at multiples of ``2*pi`` and is not invertible."""
    return eta % (2 * PI)


def circular_modulo(eta):
    """Wrap radians to the half-open interval ``[-pi, pi)``.

    In particular, both ``-pi`` and ``pi`` map to ``-pi``. The mapping is
    discontinuous at odd multiples of ``pi`` and is not invertible.
    ``shifted_modulo`` and ``rotated_modulo`` are exact function aliases;
    they do not accept a shift or rotation parameter."""
    return ((eta + PI) % (2 * PI)) - PI

shifted_modulo = circular_modulo
rotated_modulo = circular_modulo

def rectifier(eta):
    """Floor values at double-precision machine epsilon.

    Returns ``max(eps, eta)``, unlike a zero-floor ReLU. This many-to-one
    map is used in both link slots; applying it cannot recover clipped inputs."""
    return pt.maximum(EPS, eta)


def atan2(eta):
    """Represent a direction as ``atan2(sin(eta), cos(eta))`` in radians.

    Results lie in ``[-pi, pi]``. The sign of a boundary value can depend on
    floating-point rounding, unlike the fixed half-open modulo convention.
    This unary angle wrapper is not NumPy's two-argument ``arctan2``."""
    return pt.arctan2(pt.sin(eta), pt.cos(eta))


LINKS = _build_links(globals())
