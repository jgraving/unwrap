"""Runs of consecutive steps that a model or a rule supports.

A trajectory often mixes stretches of directed movement with exploration. Given
one score per step, such as the probability that its heading is directed
(:func:`unwrap.mixture.summarize_directed`), these functions find the stretches.

They apply rules to scores that a model already gave. They are not a model of
when an individual changes its behavior, and they do not estimate change points.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .intervals import linear_hdi

__all__ = ["find_segments", "first_segment", "smooth_scores", "summarize_first_segment"]


def check_min_length(min_length):
    if isinstance(min_length, (bool, np.bool_)) or int(min_length) != min_length or min_length < 1:
        raise ValueError(f"min_length must be a whole number of at least 1, got {min_length!r}")
    return int(min_length)


def step_flags(values, n, name):
    """``values`` as one True or False per step, by default False."""
    if values is None:
        return np.zeros(n, bool)
    values = np.asarray(values)
    if values.shape != (n,):
        raise ValueError(f"{name} needs one value per step ({n}), got the shape {values.shape}")
    if pd.isna(values).any():
        raise ValueError(f"{name} has missing values")
    return values.astype(bool)


def smooth_scores(scores, valid=None, gap_before=None, window=10):
    """Average the scores of a trajectory over its most recent steps.

    The score of a step becomes the weighted mean of that step and of the steps
    before it, up to ``window`` steps. Later steps have more weight.

    Parameters
    ----------
    scores : array_like
        Scores of the steps of one trajectory, in the order they were recorded:
        ``(steps,)``, or ``(steps, draws)`` to smooth every posterior draw.
    valid : array_like of bool, optional
        One value per step. ``False`` marks a step without a usable score. It keeps
        its score, and the average starts again after it. By default these are the
        steps with a missing score.
    gap_before : array_like of bool, optional
        One value per step. ``True`` marks a step whose heading spans a gap in the
        recording. It keeps its score and is never averaged, and the average starts
        again at the next step.
    window : int
        The largest number of steps to average. ``window=1`` returns the scores.

    Returns
    -------
    numpy.ndarray
        The smoothed scores, in the shape of ``scores``.

    Raises
    ------
    ValueError
        If ``window`` is below 1 or an argument has the wrong shape.

    See Also
    --------
    find_segments : Runs of steps with enough support.

    Notes
    -----
    A step that lies ``age`` steps back has the weight ``decay ** age``, with
    ``decay = 1 - 2 / (1 + sqrt(window))``. To summarize posterior draws, smooth
    them first and summarize them afterwards, so that every draw stays one
    trajectory.

    Examples
    --------
    >>> from unwrap.segmentation import smooth_scores
    >>> smooth_scores([0, 0, 1, 1, 1], window=3).round(2)
    array([0.  , 0.  , 0.75, 0.95, 1.  ])
    """
    if isinstance(window, (bool, np.bool_)) or not isinstance(window, (int, np.integer)) \
            or window < 1:
        raise ValueError(f"window must be a whole number of at least 1, got {window!r}")
    scores = np.asarray(scores, dtype=float)
    if scores.ndim not in (1, 2):
        raise ValueError("scores must have the shape (steps,) or (steps, draws), "
                         f"got {scores.shape}")
    table = scores.reshape(len(scores), -1)
    finite = np.isfinite(table).all(axis=1)
    valid = finite if valid is None else step_flags(valid, len(table), "valid")
    gap_before = step_flags(gap_before, len(table), "gap_before")
    if np.any(valid & ~finite):
        raise ValueError("valid steps must have finite scores")

    out = table.copy()
    decay = 1.0 - 2.0 / (1.0 + np.sqrt(window))
    recent = []
    for i in range(len(table) if window > 1 else 0):
        if not valid[i] or gap_before[i]:
            recent = []
            continue
        recent = [*recent, i][-window:]
        weights = decay ** np.arange(len(recent) - 1, -1, -1)
        weights /= weights.sum()
        out[i] = np.sum(table[recent] * weights[:, None], axis=0)
    return out.reshape(scores.shape)


def find_segments(support, *, group=None, gap_before=None, threshold=0.5, min_length=5,
                  average=None):
    """Find the runs of consecutive steps whose support reaches a threshold.

    Parameters
    ----------
    support : array_like
        Support for each step, in the order the steps of a group were recorded, such
        as the column ``favoured`` of :func:`unwrap.mixture.summarize_directed`.
        ``True`` and ``False`` also work. A step with missing support ends a
        segment.
    group : array_like, optional
        The trajectory of each step. A segment never spans two trajectories.
    gap_before : array_like of bool, optional
        ``True`` marks a step after a gap in the recording. A segment ends before
        it, and a new one can start at it.
    threshold : float
        A step is supported if its support is at least this.
    min_length : int
        The smallest number of steps in a segment.
    average : dict of str to array_like, optional
        Other values to average over each segment, with missing values left out. For
        example, ``{"toward": np.abs(y) < np.pi / 4}`` gives the share of the
        headings of a segment that lie within 45° of the direction 0.

    Returns
    -------
    pandas.DataFrame
        One row per segment:

        - ``group``: its trajectory, if ``group`` is given;
        - ``start``, ``end``: positions of its first and last step in ``support``,
          from 0;
        - ``length``: number of steps;
        - ``at_start``: whether it starts at the first step of the trajectory, so
          that its true start may lie before the recording;
        - ``mean_support``: mean support of its steps;
        - one column per entry of ``average``.

    Raises
    ------
    ValueError
        If an argument has the wrong length or ``group`` has missing values.

    See Also
    --------
    first_segment : The start of the first segment in every posterior draw.
    smooth_scores : Average the support over several steps first.

    Examples
    --------
    >>> from unwrap.segmentation import find_segments
    >>> support = [0.2, 0.9, 0.8, 0.9, 0.7, 0.1, 0.9, 0.3, 0.8, 0.9, 0.9]
    >>> find_segments(support, min_length=3)
       start  end  length  at_start  mean_support
    0      1    4       4     False      0.825000
    1      8   10       3     False      0.866667
    """
    min_length = check_min_length(min_length)
    support = np.asarray(support, dtype=float)
    if support.ndim != 1:
        raise ValueError(f"support must have one value per step, got the shape {support.shape}")
    n = len(support)
    gaps = step_flags(gap_before, n, "gap_before")
    groups = np.zeros(n, int) if group is None else np.asarray(group)
    average = {name: np.asarray(values, dtype=float) for name, values in (average or {}).items()}
    for name, values in {"group": groups, **average}.items():
        if values.shape != (n,):
            raise ValueError(f"{name} needs one value per step ({n}), got the shape {values.shape}")
    if pd.isna(groups).any():
        raise ValueError("group has missing values")
    columns = ["start", "end", "length", "at_start", "mean_support"]
    taken = sorted({*columns, "group"}.intersection(average))
    if taken:
        raise ValueError(f"average has {taken}, which the result already has a column for")

    segments = []
    codes, names = pd.factorize(groups)
    for code, name in enumerate(names):
        rows = np.flatnonzero(codes == code)
        supported = support[rows] >= threshold
        # a run starts where the support starts, or at a gap
        starts = supported & np.concatenate([[True], ~supported[:-1] | gaps[rows][1:]])
        run = np.cumsum(starts)
        for number in range(1, run[-1] + 1):
            members = rows[supported & (run == number)]
            if len(members) < min_length:
                continue
            segment = {} if group is None else {"group": name}
            segment.update(start=members[0], end=members[-1], length=len(members),
                        at_start=bool(members[0] == rows[0]),
                        mean_support=support[members].mean())
            for column, values in average.items():
                known = values[members][~np.isnan(values[members])]
                segment[column] = known.mean() if len(known) else np.nan
            segments.append(segment)
    return pd.DataFrame(segments, columns=[*(["group"] if group is not None else []),
                                        *columns, *average])


def first_segment(supported, min_length=5):
    """Find where the first segment starts in every posterior draw.

    Parameters
    ----------
    supported : array_like of bool
        Whether each step is supported in each draw, ``(steps, draws)``, for one
        trajectory with its steps in the order they were recorded. Set a step that
        cannot be used, such as one that spans a gap, to ``False``. It ends a
        segment.
    min_length : int
        The smallest number of consecutive supported steps in a segment.

    Returns
    -------
    numpy.ndarray of int
        Position of the first step of the first segment in each draw, from 0, or -1
        in a draw without a segment.

    Raises
    ------
    ValueError
        If ``supported`` is not a boolean array with two dimensions.

    See Also
    --------
    summarize_first_segment : Summarize the starts.
    find_segments : All segments, from one value per step.

    Examples
    --------
    Three draws of the same trajectory:

    >>> import numpy as np
    >>> from unwrap.segmentation import first_segment
    >>> supported = np.array([[0, 1, 0], [1, 1, 0], [1, 1, 1], [1, 0, 0]], dtype=bool)
    >>> first_segment(supported, min_length=3)
    array([ 1,  0, -1])
    """
    min_length = check_min_length(min_length)
    supported = np.asarray(supported)
    if supported.ndim != 2 or supported.dtype != bool:
        raise ValueError("supported must be True or False with the shape (steps, draws), "
                         f"got {supported.dtype} with the shape {supported.shape}")
    starts = np.full(supported.shape[1], -1, dtype=int)
    length = np.zeros_like(starts)
    for i, step in enumerate(supported):
        length = np.where(step, length + 1, 0)
        starts[(starts < 0) & (length == min_length)] = i - min_length + 1
    return starts


def summarize_first_segment(starts, *, prob=0.90):
    """Summarize when the first segment starts over posterior draws.

    Parameters
    ----------
    starts : array_like of int
        Start of the first segment in each draw, from :func:`first_segment`.
    prob : float
        Probability mass of the highest density interval (HDI).

    Returns
    -------
    dict
        ``probability``, the share of draws with a segment, and over these draws the
        ``median`` start and its HDI, ``lo`` and ``hi``. The last three are steps of
        the trajectory, and ``None`` if no draw has a segment.

    See Also
    --------
    first_segment : The start in every draw.

    Examples
    --------
    >>> from unwrap.segmentation import summarize_first_segment
    >>> summarize_first_segment([1, 2, 2, 2, 3, -1, -1, 2, 1, 2])
    {'probability': 0.8, 'median': 2, 'lo': 1, 'hi': 3}
    """
    starts = np.asarray(starts)
    found = starts[starts >= 0]
    if not len(found):
        return {"probability": 0.0, "median": None, "lo": None, "hi": None}
    low, high = linear_hdi(found, prob)
    return {"probability": len(found) / len(starts),
            "median": int(np.quantile(found, 0.5, method="inverted_cdf")),
            "lo": int(low), "hi": int(high)}
