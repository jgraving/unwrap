"""Angles: wrapping, distance, circular mean, mean resultant length and
resultant vectors.

Angles are in radians. Every function takes arrays, except
:func:`resultant_vectors`, which takes a table. Results are in
``[-pi, pi)``; :func:`wrap_0_2pi` changes them to ``[0, 2pi)``.
"""

import numpy as np
import pandas as pd

__all__ = [
    "wrap_pi",
    "wrap_0_2pi",
    "circ_dist",
    "circular_mean",
    "resultant_length",
    "resultant_vectors",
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


def resultant_vectors(data, angle, by):
    """Resultant vector of each group of angles in a table.

    ``data`` has one row per angle, ``angle`` names its column of angles in
    radians, and ``by`` names the columns that define a group, as one name
    or a list. A group is all angles that share a mean direction, such as one
    individual in one condition::

        groups = resultant_vectors(data, "heading", by=["animal", "treatment"])

    Returns one row per group, sorted by the columns of ``by``: these columns,
    the number of angles ``n``, and the resultant vector ``(C, S)``, the sums of
    the cosines and sines of the angles. A missing angle or label is an error.

    :func:`unwrap.families.MarginalVonMises` is fitted to this table. Every
    predictor of that model has to be in ``by``, because it needs one value per
    group.
    """
    by = [by] if isinstance(by, str) else list(by)
    reserved = {"n", "C", "S"} & set(by)
    if reserved:
        raise ValueError(f"rename the columns {sorted(reserved)}: the result uses these names")
    angles = data[angle].to_numpy(float)
    if not np.isfinite(angles).all():
        raise ValueError(f"{int((~np.isfinite(angles)).sum())} angles are missing or infinite; "
                         "leave them out first")
    unlabelled = int(data[by].isna().any(axis=1).sum())
    if unlabelled:
        raise ValueError(f"{unlabelled} angles have no label in {by}; leave them out first")
    sums = pd.DataFrame({"n": 1, "C": np.cos(angles), "S": np.sin(angles)}, index=data.index)
    return (pd.concat([data[by], sums], axis=1)
            .groupby(by, observed=True)[["n", "C", "S"]].sum().reset_index())
