"""Angles: wrapping, distance, circular mean and mean resultant length.

Angles are in radians, and every function takes arrays. Results are in
``[-pi, pi)``; :func:`wrap_0_2pi` changes them to ``[0, 2pi)``.
"""

import numpy as np

__all__ = [
    "wrap_pi",
    "wrap_0_2pi",
    "circ_dist",
    "circular_mean",
    "resultant_length",
]

TWO_PI = 2.0 * np.pi


def wrap_pi(x):
    """Wrap angles to ``[-pi, pi)``."""
    return (np.asarray(x) + np.pi) % TWO_PI - np.pi


def wrap_0_2pi(x):
    """Wrap angles to ``[0, 2pi)``."""
    return np.asarray(x) % TWO_PI


def circ_dist(a, b, axis=None):
    """Circular distance ``|a - b|`` wrapped to ``[0, pi]``."""
    d = np.abs(wrap_pi(np.asarray(a, float) - np.asarray(b, float)))
    return d


def circular_mean(theta, axis=None):
    """Circular mean in ``[-pi, pi)``, of all values or along ``axis``."""
    z = np.exp(1j * np.asarray(theta, float))
    mean = wrap_pi(np.angle(z.mean(axis=axis)))
    return float(mean) if axis is None else mean


def resultant_length(theta, axis=-1):
    """Mean resultant length, in ``[0, 1]``: 1 when all angles agree."""
    theta = np.asarray(theta, float)
    return np.hypot(np.cos(theta).mean(axis=axis), np.sin(theta).mean(axis=axis))
