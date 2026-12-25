"""Segmentation: runs of consecutive steps that a model or a rule supports.

A trajectory often mixes stretches of directed travel with exploration. A score
per step, such as the probability that its heading is directed
(:func:`unwrap.mixture.summarize_directed`), says which steps belong to which.
:func:`find_segments` finds the runs of steps with enough support,
:func:`first_segment` finds the first one in every posterior draw,
:func:`summarize_first_segment` reports when it starts, and :func:`smooth_scores`
averages the scores over the last few steps first.

These are rules applied to scores that a model already gave. They describe a
trajectory. They are not a model of when an individual changes its behavior, and
they do not look for change points. A segment here is also not the ``segment_id``
of :func:`unwrap.trajectory.rediscretize_latlon`, which numbers the stretches
between gaps in a recording.

The R version is ``R/segmentation.R``.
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
    """Average the scores over the most recent steps, with more weight on the
    latest ones.

    The score of step ``i`` becomes the weighted mean of steps ``i``,
    ``i - 1``, ... up to ``window`` steps back, with weights ``decay ** age``
    and ``decay = 1 - 2 / (1 + sqrt(window))``. Fewer steps are averaged at the
    start of a trajectory and after a break. ``window=1`` returns the scores.

    Give the steps in the order they were recorded. Smooth the posterior draws
    first and summarize them afterwards, so every draw stays one trajectory.

    Parameters
    ----------
    scores : array (steps,) or (steps, draws)
        Scores of the steps of one trajectory.
    valid : array of bool (steps,), optional
        ``False`` marks a step without a usable score. It keeps its score and
        ends the average. By default, the steps with a missing score.
    gap_before : array of bool (steps,), optional
        ``True`` marks a step whose heading spans a gap in the recording. It
        keeps its score, but is never averaged, and the average starts again at
        the next step.
    window : int
        The largest number of steps to average.

    Returns
    -------
    array
        The smoothed scores, in the shape of ``scores``.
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
    """The runs of consecutive steps whose support reaches a threshold.

    Parameters
    ----------
    support : array (steps,)
        Support for each step, such as the column ``favoured`` of
        :func:`unwrap.mixture.summarize_directed`. ``True`` and ``False`` also
        work. The steps of a group must be in the order they were recorded. A
        step with missing support ends a segment.
    group : array (steps,), optional
        The trajectory of each step. A segment never spans two of them.
    gap_before : array of bool (steps,), optional
        ``True`` marks a step after a gap in the recording. A segment ends before
        it, and a new one can start at it.
    threshold : float
        A step is supported if its support is at least this.
    min_length : int
        The smallest number of steps in a segment.
    average : dict of str to array (steps,), optional
        Other values to average over each segment, ignoring missing ones. For
        example, ``{"toward": np.abs(y) < np.pi / 4}`` gives the share of a
        segment's headings within 45° of the reference direction.

    Returns
    -------
    DataFrame
        One row per segment: ``group`` (if given), ``start`` and ``end`` (the
        positions of its first and last step in ``support``, from 0),
        ``length`` (steps), ``at_start`` (whether it starts at the group's
        first step, so its true start may lie before the recording),
        ``mean_support`` and the columns of ``average``.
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
    """Where the first segment starts in every posterior draw.

    Parameters
    ----------
    supported : array of bool (steps, draws)
        Whether each step is supported in each draw, for one trajectory with
        its steps in the order they were recorded. Set a step that cannot be
        used, such as one that spans a gap, to ``False``: it ends a segment.
    min_length : int
        The smallest number of consecutive supported steps in a segment.

    Returns
    -------
    array of int (draws,)
        Position of the first step of the first segment, from 0, and -1 in draws
        without a segment.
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
    """When the first segment starts, over the draws of :func:`first_segment`.

    Returns a dictionary with ``probability`` (the share of draws with a segment)
    and, over those draws, the ``median`` start and its HDI (``lo``, ``hi``).
    All three are steps of the trajectory, and ``None`` if no draw has a segment.
    """
    starts = np.asarray(starts)
    found = starts[starts >= 0]
    if not len(found):
        return {"probability": 0.0, "median": None, "lo": None, "hi": None}
    low, high = linear_hdi(found, prob)
    return {"probability": len(found) / len(starts),
            "median": int(np.quantile(found, 0.5, method="inverted_cdf")),
            "lo": int(low), "hi": int(high)}
