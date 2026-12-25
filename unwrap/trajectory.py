"""Resample recorded trajectories into steps of equal length.

A heading measured between two recorded positions depends on how often the
position was recorded. Resampling every trajectory to the same straight-line
step length makes headings comparable.

:func:`rediscretize_trajectory` resamples one trajectory, and
:func:`rediscretize_trajectories` a table of them, giving one row per step
with its heading. The step length has the unit of the coordinates.
:func:`rediscretize_latlon` does the same for a table of positions in latitude
and longitude, with steps in metres, and splits recordings at gaps.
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
                            method="first_crossing", return_index=False):
    """Rediscretize a trajectory into points at approximately equal intervals.

    The trajectory is densely interpolated (spacing at most ``tolerance``,
    by default a thousandth of ``step_length``) and walked from its first
    point. How each next point is chosen depends on ``method``:

    ``"first_crossing"`` (default)
        the first remaining dense point at least ``step_length`` from the
        previous one, i.e. where the path first leaves the circle of radius
        ``step_length``. Steps then follow the path in time order. The walk
        stops when the path never leaves that circle again.
    ``"nearest"``
        the remaining dense point whose distance from the previous one is
        closest to ``step_length``. The walk stops when no remaining point
        is at least ``step_length - tolerance`` away. On a path that
        comes back near itself this can jump ahead to a later pass, skipping
        the stretch in between.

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


def trajectory_steps(x, y, step_length, tolerance=None, *, method="first_crossing"):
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
                              keep=(), tolerance=None, method="first_crossing",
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
    _check_keep(keep, {trajectory, x, y, f"d{x}", f"d{y}", "direction"})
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


def _check_keep(keep, computed):
    taken = sorted(computed.intersection(keep))
    if taken:
        raise ValueError(f"keep has {taken}, which the result already has a column for; "
                         "leave out or rename them")


def _geodesic():
    """The WGS84 ellipsoid of pyproj, which measures distances and bearings."""
    try:
        from pyproj import Geod
    except ImportError as error:
        raise ImportError("steps in latitude and longitude need pyproj: "
                          "pip install pyproj") from error
    return Geod(ellps="WGS84")


def _fill_in_latlon(lat, lon, spacing, geod):
    """Points every ``spacing`` metres along a path, and where each one lies
    along the input in units of recorded positions (``2.25`` is a quarter of
    the way from position 2 to position 3)."""
    bearing, _, length = geod.inv(lon[:-1], lat[:-1], lon[1:], lat[1:])
    along = np.concatenate([[0.0], np.cumsum(length)])
    target = np.arange(0.0, along[-1] + 1e-9, spacing)
    leg = np.clip(np.searchsorted(along, target, side="right") - 1, 0, len(length) - 1)
    fraction = np.zeros_like(target)
    moved = length[leg] > 0
    fraction[moved] = (target[moved] - along[leg][moved]) / length[leg][moved]
    fraction = np.clip(fraction, 0.0, 1.0)
    dense_lon, dense_lat, _ = geod.fwd(lon[leg], lat[leg], bearing[leg],
                                       fraction * length[leg])
    return dense_lat, dense_lon, leg + fraction


def _walk_latlon(lat, lon, step_length, geod, window=4000):
    """Indices of the points kept by a walk that goes on to the first point at
    least ``step_length`` metres from the last kept one."""
    kept, start = [0], 1
    while start < len(lat):
        stop = min(len(lat), start + window)
        here = np.full(stop - start, kept[-1])
        _, _, distance = geod.inv(lon[here], lat[here], lon[start:stop], lat[start:stop])
        beyond = np.flatnonzero(distance >= step_length)
        if beyond.size:
            kept.append(start + int(beyond[0]))
            start = kept[-1] + 1
        else:
            start = stop
    return np.asarray(kept)


def _latlon_points(lat, lon, time, step_length, tolerance, max_distance, max_time):
    """:func:`rediscretize_latlon` for one trajectory, plus the position of
    the nearest recorded sample (``nearest``)."""
    geod = _geodesic()
    _, _, distance = geod.inv(lon[:-1], lat[:-1], lon[1:], lat[1:])
    gap = np.zeros(len(distance), bool)
    if max_distance is not None:
        gap |= distance > max_distance
    if max_time is not None:
        gap |= np.diff(time) > max_time
    segments = []
    for number, rows in enumerate(np.split(np.arange(len(lat)), np.flatnonzero(gap) + 1)):
        s_lat, s_lon, where = lat[rows], lon[rows], np.zeros(1)
        if len(rows) > 1:
            s_lat, s_lon, where = _fill_in_latlon(s_lat, s_lon, tolerance, geod)
            kept = _walk_latlon(s_lat, s_lon, step_length, geod)
            s_lat, s_lon, where = s_lat[kept], s_lon[kept], where[kept]
        before = np.minimum(where.astype(int), max(len(rows) - 2, 0))
        after = np.minimum(before + 1, len(rows) - 1)
        part = where - before
        bearing, _, length = geod.inv(s_lon[:-1], s_lat[:-1], s_lon[1:], s_lat[1:])
        table = {"lat": s_lat, "lon": s_lon}
        if time is not None:
            table["time"] = (1.0 - part) * time[rows[before]] + part * time[rows[after]]
        table.update(segment_id=number,
                     gap_before=(np.arange(len(s_lat)) == 0) & (number > 0),
                     step_length=np.concatenate([[np.nan], length]),
                     bearing=np.concatenate([[np.nan], np.deg2rad(bearing)]),
                     nearest=np.where(part >= 0.5, rows[after], rows[before]))
        segments.append(pd.DataFrame(table))
    return pd.concat(segments, ignore_index=True)


def rediscretize_latlon(df, step_length, *, trajectory, time=None, lat="lat", lon="lon",
                        keep=(), max_distance=None, max_time=None, tolerance=None,
                        n_jobs=-1):
    """Resample every trajectory of a table of GPS positions into steps of
    equal length.

    Each leg between two recorded positions is a geodesic of the WGS84
    ellipsoid, filled with points every ``tolerance`` metres. The walk starts
    at the first position and goes on to the first point at least
    ``step_length`` from the last kept one, as ``method="first_crossing"`` of
    :func:`rediscretize_trajectory`.

    Parameters
    ----------
    df : DataFrame
        One row per recorded position. Rows with a missing coordinate or time
        are dropped.
    step_length : float
        Length of a step in metres.
    trajectory : str
        Column that names the trajectory of each row.
    time : str, optional
        Column with the time as a number, in any unit. The rows of a
        trajectory are sorted by it, and the time of each new point is
        interpolated. Without it, the rows must be in order.
    lat, lon : str
        Columns with latitude and longitude in degrees.
    keep : sequence of str
        Columns to carry over, each with the value of the nearest recorded
        position.
    max_distance, max_time : float, optional
        A recording is split where two successive positions are further apart
        than this, in metres and in the unit of ``time``. The walk starts
        again after the gap, so no step spans it.
    tolerance : float, optional
        Spacing of the filled-in points in metres, a thousandth of
        ``step_length`` by default.
    n_jobs : int
        Parallel workers (``-1`` uses all cores).

    Returns
    -------
    DataFrame
        One row per point: ``trajectory``, ``time``, ``lat``, ``lon``, the
        ``keep`` columns, and

        * ``segment_id``: number of the unbroken stretch within the trajectory;
        * ``gap_before``: whether a gap comes before this point;
        * ``step_length``, ``bearing``: length (m) and compass bearing
          (radians, clockwise from north) of the step that ends at this point.
          They are missing at the first point of a stretch.
    """
    keep = list(keep)
    coordinates = [c for c in (time, lat, lon) if c is not None]
    missing = {trajectory, *coordinates, *keep}.difference(df.columns)
    if missing:
        raise ValueError(f"df has no column {sorted(missing)}; got {list(df.columns)}")
    if not step_length > 0:
        raise ValueError("step_length must be positive")
    if max_time is not None and time is None:
        raise ValueError("max_time needs the time column")
    if time is not None and not pd.api.types.is_numeric_dtype(df[time]):
        raise ValueError(f"{time!r} must be numbers: convert dates first, for example to seconds "
                         f"with (df[{time!r}] - df[{time!r}].min()).dt.total_seconds()")
    _check_keep(keep, {trajectory, *coordinates, "segment_id", "gap_before", "step_length",
                       "bearing"})
    if tolerance is None:
        tolerance = step_length / 1000

    groups = []
    recorded = np.isfinite(df[coordinates].to_numpy(dtype=np.float64)).all(axis=1)
    for name, rows in df[recorded].groupby(trajectory, sort=False):
        groups.append((name, rows if time is None else rows.sort_values(time, kind="stable")))
    if not groups:
        raise ValueError("df has no complete position")
    tables = Parallel(n_jobs=n_jobs)(
        delayed(_latlon_points)(
            rows[lat].to_numpy(dtype=np.float64), rows[lon].to_numpy(dtype=np.float64),
            None if time is None else rows[time].to_numpy(dtype=np.float64),
            step_length, tolerance, max_distance, max_time)
        for _, rows in groups)
    points = []
    for (name, rows), table in zip(groups, tables):
        nearest = table.pop("nearest").to_numpy()
        table = table.rename(columns={"lat": lat, "lon": lon, "time": time})
        table.insert(0, trajectory, name)
        for column in keep:
            table[column] = rows[column].to_numpy()[nearest]
        points.append(table)
    columns = [trajectory, *coordinates, *keep,
               "segment_id", "gap_before", "step_length", "bearing"]
    return pd.concat(points, ignore_index=True)[columns]
