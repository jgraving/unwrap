"""Angles: wrapping, distance, circular mean and mean resultant length.

Angles are in radians, and every function takes arrays. Two ranges are in
use: :func:`circ_mod` and :func:`circular_mean` return angles in
``[-pi, pi)``, and :func:`wrap_0_2pi` and :func:`circ_mean` in ``[0, 2pi)``.
"""

import numpy as np

__all__ = [
    "wrap_pi",
    "circ_mod",
    "wrap_0_2pi",
    "circ_dist",
    "circ_mean",
    "circular_mean",
    "resultant_length_angles",
]

TWO_PI = 2.0 * np.pi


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
