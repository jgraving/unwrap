"""Wrapping, distances and summaries of angles.

Angles are in radians. :func:`resultant_vectors` takes a table, and the other
functions take numbers or arrays.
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
    """Wrap angles to ``[-π, π)``.

    Parameters
    ----------
    x : array_like
        Angles in radians.

    Returns
    -------
    numpy.ndarray
        The same directions in ``[-π, π)``. Both -π and π become -π.

    See Also
    --------
    wrap_0_2pi : Wrap to ``[0, 2π)``.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.circular import wrap_pi
    >>> np.degrees(wrap_pi(np.radians([190, 350, -200]))).round()
    array([-170.,  -10.,  160.])
    """
    return (np.asarray(x) + np.pi) % TWO_PI - np.pi


def wrap_0_2pi(x):
    """Wrap angles to ``[0, 2π)``.

    Parameters
    ----------
    x : array_like
        Angles in radians.

    Returns
    -------
    numpy.ndarray
        The same directions in ``[0, 2π)``.

    See Also
    --------
    wrap_pi : Wrap to ``[-π, π)``.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.circular import wrap_0_2pi
    >>> np.degrees(wrap_0_2pi(np.radians([-90, 370]))).round()
    array([270.,  10.])
    """
    return np.asarray(x) % TWO_PI


def circ_dist(a, b, axis=None):
    """Shortest angle between two directions.

    Parameters
    ----------
    a, b : array_like
        Angles in radians. Their shapes are broadcast.
    axis : None
        Not used.

    Returns
    -------
    numpy.ndarray
        The absolute difference around the circle, in ``[0, π]``.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.circular import circ_dist
    >>> round(float(np.degrees(circ_dist(np.radians(170), np.radians(-170)))), 6)
    20.0
    """
    d = np.abs(wrap_pi(np.asarray(a, float) - np.asarray(b, float)))
    return d


def circular_mean(theta, axis=None):
    """Circular mean of angles: the direction of their mean vector.

    Parameters
    ----------
    theta : array_like
        Angles in radians.
    axis : int or tuple of int, optional
        Axis to average along. The default averages all values.

    Returns
    -------
    float or numpy.ndarray
        The mean direction in ``[-π, π)``. It is a float without ``axis``.

    See Also
    --------
    resultant_length : How closely the angles agree.
    unwrap.intervals.circ_hdi_centered : The mean with an interval.

    Notes
    -----
    When the angles cancel out, as 0 and π do, the mean vector has no length and
    the direction is arbitrary.

    Examples
    --------
    The mean of 170° and -160° is -175°, on the same side of the circle. Their
    arithmetic mean is 5°.

    >>> import numpy as np
    >>> from unwrap.circular import circular_mean
    >>> round(float(np.degrees(circular_mean(np.radians([170, -160])))), 6)
    -175.0
    """
    z = np.exp(1j * np.asarray(theta, float))
    mean = wrap_pi(np.angle(z.mean(axis=axis)))
    return float(mean) if axis is None else mean


def resultant_length(theta, axis=-1):
    """Mean resultant length: how closely angles agree.

    It is the length of the mean of the unit vectors that point in the directions
    of the angles.

    Parameters
    ----------
    theta : array_like
        Angles in radians.
    axis : int, tuple of int or None, default -1
        Axis to average along. ``None`` uses all values.

    Returns
    -------
    float or numpy.ndarray
        The mean resultant length, from 0 (the directions cancel out) to 1 (all
        directions are the same).

    See Also
    --------
    circular_mean : The direction of the same mean vector.
    unwrap.vonmises.concentration_from_resultant_length : The von Mises
        concentration with this mean resultant length.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.circular import resultant_length
    >>> close = np.radians([-10, 0, 10])
    >>> spread = np.radians([-120, 0, 120])
    >>> resultant_length([close, spread]).round(2)
    array([0.99, 0.  ])
    """
    theta = np.asarray(theta, float)
    return np.hypot(np.cos(theta).mean(axis=axis), np.sin(theta).mean(axis=axis))


def resultant_vectors(data, angle, by):
    """Resultant vector of every group of angles in a table.

    A group is a set of angles with a common mean direction, such as the headings
    of one individual in one condition. The result is the data for the family
    :func:`unwrap.families.MarginalVonMises`.

    Parameters
    ----------
    data : pandas.DataFrame
        A table with one row per angle.
    angle : str
        The column with the angles, in radians.
    by : str or list of str
        The columns that define a group. All predictors of the model must be among
        them, because the model needs one value of each predictor per group.

    Returns
    -------
    pandas.DataFrame
        One row per group, sorted by the columns ``by``. It has those columns, the
        number of angles ``n``, and the sums ``C`` and ``S`` of the cosines and
        sines of the angles.

    Raises
    ------
    ValueError
        If an angle or a label is missing, or a column in ``by`` is named ``n``,
        ``C`` or ``S``.

    Examples
    --------
    >>> import pandas as pd
    >>> from unwrap.circular import resultant_vectors
    >>> data = pd.DataFrame({
    ...     "individual": ["a", "a", "a", "b", "b"],
    ...     "heading": [0.1, -0.2, 0.3, 1.5, 1.7],
    ... })
    >>> resultant_vectors(data, "heading", by="individual").round(2)
      individual  n     C     S
    0          a  3  2.93  0.20
    1          b  2 -0.06  1.99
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
