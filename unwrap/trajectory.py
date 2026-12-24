"""Resample recorded trajectories into steps of equal length.

A heading measured between two recorded positions depends on how often the
position was recorded. Resampling every trajectory to the same straight-line
step length makes headings comparable.

:func:`rediscretize_trajectory` resamples one trajectory, and
:func:`rediscretize_trajectories` a table of them, giving one row per step
with its heading. The step length has the unit of the coordinates.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from numba import njit


@njit
def densely_interpolate(x, y, tolerance):
    """Linearly interpolate points between given trajectory points.

    Each raw segment of length ``L`` gets ``ceil(L / tolerance) + 1``
    evenly spaced points, endpoints included, so consecutive dense points
    are never more than ``tolerance`` apart.
    """
    n = len(x)
    counts = np.zeros(n - 1, dtype=np.int64)

    total_points = 0
    for i in range(n - 1):
        segment_length = np.sqrt((x[i + 1] - x[i]) ** 2 + (y[i + 1] - y[i]) ** 2)
        num_points = int(np.ceil(segment_length / tolerance)) + 1
        counts[i] = num_points
        if i == 0:
            total_points += num_points
        else:
            total_points += num_points - 1

    new_x = np.empty(total_points, dtype=np.float64)
    new_y = np.empty(total_points, dtype=np.float64)

    idx = 0
    for i in range(n - 1):
        num_points = counts[i]
        seg_x = np.linspace(x[i], x[i + 1], num_points)
        seg_y = np.linspace(y[i], y[i + 1], num_points)
        if i == 0:
            for j in range(num_points):
                new_x[idx] = seg_x[j]
                new_y[idx] = seg_y[j]
                idx += 1
        else:
            for j in range(1, num_points):
                new_x[idx] = seg_x[j]
                new_y[idx] = seg_y[j]
                idx += 1

    return new_x, new_y


@njit
def find_next_point(x, y, start_x, start_y, step_length):
    """Find the next point approximately ``step_length`` away from the start."""
    distances = np.sqrt((x - start_x) ** 2 + (y - start_y) ** 2)
    diff = np.abs(distances - step_length)
    index = np.argmin(diff)
    return x[index], y[index], index


def _dense_source_index(x, y, tolerance):
    """Position of each :func:`densely_interpolate` point along the input.

    Returns a float array, one entry per dense point, giving its location
    in units of input samples (``2.25`` is a quarter of the way from input
    point 2 to input point 3). Rounding it gives the nearest input sample,
    which is how :func:`rediscretize_trajectory` maps a step back to the
    frames (times) of the original trajectory.
    """
    seg = np.hypot(np.diff(x), np.diff(y))
    counts = (np.ceil(seg / tolerance) + 1).astype(np.int64)
    # Segment 0 keeps its start point; later segments drop theirs (it is
    # the previous segment's end point), exactly as densely_interpolate.
    kept = counts.copy()
    kept[1:] -= 1
    seg_id = np.repeat(np.arange(len(counts)), kept)
    first = np.repeat(np.cumsum(kept) - kept, kept)
    k = np.arange(seg_id.size) - first
    k[seg_id > 0] += 1
    denom = np.maximum(counts[seg_id] - 1, 1)
    return seg_id + k / denom


def rediscretize_trajectory(x, y, step_length, tolerance=None, *,
                            method="nearest", return_index=False):
    """Rediscretize a trajectory into points at approximately equal intervals.

    The trajectory is densely interpolated (spacing at most ``tolerance``,
    by default a thousandth of ``step_length``) and walked from its first point. How each next point is chosen depends
    on ``method``:

    ``"nearest"`` (default)
        the remaining dense point whose distance from the previous one is
        closest to ``step_length``. The walk stops when no remaining point
        is at least ``step_length - tolerance`` away. On a long path that
        comes back near itself this can jump ahead to a later pass, skipping
        the stretch in between.
    ``"first_crossing"``
        the first remaining dense point at least ``step_length`` from the
        previous one, i.e. where the path first leaves the circle of radius
        ``step_length``. Steps then follow the path in time order, which is
        what analyses aligned in time need. The walk
        stops when the path never leaves that circle again.

    A :class:`RuntimeWarning` is raised if the walk stops while the end of
    the trajectory is still more than ``step_length`` away from the last
    accepted point, since the result would then be truncated.

    With ``return_index=True`` a third array is returned: for every output
    point, the index of the nearest input sample, so steps can be mapped
    back to the frames (times) of the input.
    """
    if method not in ("nearest", "first_crossing"):
        raise ValueError(f"method must be 'nearest' or 'first_crossing', got {method!r}")
    if tolerance is None:
        tolerance = step_length / 1000
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)

    dense_x, dense_y = densely_interpolate(x, y, tolerance)
    new_x = [x[0]]
    new_y = [y[0]]
    dense_pos = [0]
    offset = 0

    while True:
        if len(dense_x) == 0:
            break
        if method == "first_crossing":
            dist = np.hypot(dense_x - new_x[-1], dense_y - new_y[-1])
            beyond = np.flatnonzero(dist >= step_length)
            if beyond.size == 0:
                break
            index = int(beyond[0])
            next_x, next_y = dense_x[index], dense_y[index]
        else:
            next_x, next_y, index = find_next_point(
                dense_x, dense_y, new_x[-1], new_y[-1], step_length
            )
            last_distance = np.sqrt((new_x[-1] - next_x) ** 2 + (new_y[-1] - next_y) ** 2)
            if last_distance < step_length - tolerance:
                break

        new_x.append(next_x)
        new_y.append(next_y)
        offset += int(index)
        dense_pos.append(offset)

        dense_x = dense_x[index:]
        dense_y = dense_y[index:]

        if index == 0:  # No progress; prevent infinite loop
            break

    remaining = np.sqrt((x[-1] - new_x[-1]) ** 2 + (y[-1] - new_y[-1]) ** 2)
    if remaining > step_length:
        warnings.warn(
            "rediscretize_trajectory stopped early: the end of the trajectory "
            f"is still {remaining:.6g} from the last point after "
            f"{len(new_x) - 1} step(s) of length {step_length:g} "
            f"(tolerance={tolerance:g})",
            RuntimeWarning,
            stacklevel=2,
        )

    if return_index:
        if len(x) > 1:
            src = _dense_source_index(x, y, tolerance)
            idx = np.rint(src[np.asarray(dense_pos)]).astype(np.int64)
        else:
            idx = np.zeros(1, dtype=np.int64)
        return np.array(new_x), np.array(new_y), idx
    return np.array(new_x), np.array(new_y)


def trajectory_steps(x, y, step_length, tolerance=None, *, method="nearest"):
    """The steps of one trajectory, resampled by
    :func:`rediscretize_trajectory`.

    Returns a DataFrame with one row per step: the position where the step
    ends (``x``, ``y``), the displacement (``dx``, ``dy``) and the heading
    (``direction = atan2(dy, dx)``, in radians). It has no rows when the
    trajectory is shorter than one step. Positions with a missing
    coordinate are dropped first.
    """
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    recorded = np.isfinite(x) & np.isfinite(y)
    x, y = x[recorded], y[recorded]
    if len(x) > 1:
        x, y = rediscretize_trajectory(x, y, step_length, tolerance, method=method)
    dx, dy = np.diff(x), np.diff(y)
    return pd.DataFrame({"x": x[1:], "y": y[1:], "dx": dx, "dy": dy,
                         "direction": np.arctan2(dy, dx)})


def rediscretize_trajectories(df, step_length, *, trajectory, x="x", y="y",
                              keep=(), tolerance=None, method="nearest",
                              n_jobs=-1):
    """Resample every trajectory of a table into steps of equal length.

    Parameters
    ----------
    df : DataFrame
        One row per recorded position, in time order within a trajectory.
    step_length : float
        Straight-line length of a step, in the unit of the coordinates.
    trajectory : str
        Column that names the trajectory of each row. Give every unbroken
        stretch its own name if a recording has gaps, so no step spans one.
    x, y : str
        Columns with the coordinates.
    keep : sequence of str
        Columns to carry over, such as the individual or its treatment. Each
        must be constant within a trajectory.
    tolerance, method
        See :func:`rediscretize_trajectory`.
    n_jobs : int
        Parallel workers (``-1`` uses all cores).

    Returns
    -------
    DataFrame
        One row per step: ``trajectory``, the ``keep`` columns and the
        columns of :func:`trajectory_steps`, with the coordinates and
        displacements named after ``x`` and ``y`` (``X`` gives ``X`` and
        ``dX``). Trajectories shorter than one step have no rows.
    """
    keep = list(keep)
    missing = {trajectory, x, y, *keep}.difference(df.columns)
    if missing:
        raise ValueError(f"df has no column {sorted(missing)}; got {list(df.columns)}")
    groups = df.groupby(trajectory, sort=False)
    varying = [c for c in keep if (groups[c].nunique(dropna=False) > 1).any()]
    if varying:
        raise ValueError(f"{varying} must be constant within each {trajectory!r}")

    names, tables = [], []
    for name, rows in groups:
        names.append((name, [rows[c].iloc[0] for c in keep]))
        tables.append(delayed(trajectory_steps)(
            rows[x].to_numpy(dtype=np.float64), rows[y].to_numpy(dtype=np.float64),
            step_length, tolerance, method=method))
    steps = []
    for (name, values), table in zip(names, Parallel(n_jobs=n_jobs)(tables)):
        if len(table):
            table = table.rename(columns={"x": x, "y": y, "dx": f"d{x}", "dy": f"d{y}"})
            steps.append(table.assign(**{trajectory: name, **dict(zip(keep, values))}))
    if not steps:
        raise ValueError(f"no trajectory is as long as one step ({step_length:g})")
    columns = [trajectory, *keep, x, y, f"d{x}", f"d{y}", "direction"]
    return pd.concat(steps, ignore_index=True)[columns]
