"""What the neighbors of an individual do while it moves: their mean
direction, how well they agree, how far away they are and how fast they go.

:func:`neighbor_measures` computes these from the tracked positions and
directions of a group, for any list of time windows, such as the steps from
:mod:`unwrap.trajectory`. They are candidate predictors of the individual's
own direction and concentration.
"""
import numpy as np
import pandas as pd

__all__ = ["neighbor_measures", "geometric_speed"]


def geometric_speed(distances, seconds, offset=0.0):
    """Geometric mean of ``(distances + offset) / seconds``.

    A geometric mean keeps one fast individual from dominating. ``offset``,
    such as the tracking error, keeps an individual that stands still from
    making it zero.
    """
    distances = np.asarray(distances, float)
    return float(np.exp(np.log((distances + offset) / seconds).mean()))


def neighbor_measures(positions, individual, start, stop, *, directions=None, k=None,
                      frame_rate=1.0, min_distance=0.0, speed_offset=0.0):
    """Direction, alignment, distance and speed of an individual's neighbors.

    Each row of the result is one time window of one individual, such as a
    step of its path. Its neighbors are the ``k`` other individuals with the
    smallest geometric mean distance to it during the window, among those
    tracked at the same time, or all of them without ``k``.

    Parameters
    ----------
    positions : array, shape ``(individuals, frames, 2)``
        Tracked positions, NaN where an individual is not tracked.
    individual : int array
        Row of ``positions`` of the individual that each window belongs to.
    start, stop : int array
        First and last frame of each window; both are included.
    directions : array, shape ``(individuals, frames)``, optional
        Direction of every individual, such as its body orientation, in
        radians and NaN where unknown. An individual without a direction in
        the window is then not a neighbor. Without ``directions``, the columns
        ``direction`` and ``alignment`` are left out.
    k : int, optional
        Number of nearest neighbors. A window with fewer uses all of them.
    frame_rate : float
        Frames per second, for the speed.
    min_distance : float
        Shorter distances count as this one, because two tracked positions
        can coincide.
    speed_offset : float
        Added to every displacement (:func:`geometric_speed`).

    Returns
    -------
    DataFrame with one row per window:

    ``direction``
        Circular mean of the neighbors' mean directions in the window.
    ``alignment``
        Mean resultant length of the same directions, from 0 to 1.
    ``distance``
        Geometric mean distance to the neighbors, averaged over the frames.
    ``speed``
        Geometric mean speed of the neighbors tracked at both ends of the
        window, from their straight-line displacement.
    ``available``
        Number of individuals that the neighbors were chosen from.

    A value is NaN where there is no neighbor to compute it from.
    """
    positions = np.asarray(positions, float)
    n_individuals = len(positions)
    if directions is not None:
        directions = np.asarray(directions, float)
        known = np.isfinite(directions)
        # Running sums give the mean direction over any window in one step.
        sin, cos, count = (np.pad(np.cumsum(values, axis=1), ((0, 0), (1, 0)))
                           for values in (np.where(known, np.sin(directions), 0.0),
                                          np.where(known, np.cos(directions), 0.0),
                                          known.astype(float)))
    start, stop = np.asarray(start, int), np.asarray(stop, int)
    if np.any((start < 0) | (stop < start) | (stop >= positions.shape[1])):
        raise ValueError(f"every window needs 0 <= start <= stop < {positions.shape[1]} frames")
    seconds = np.maximum(stop - start, 1) / frame_rate
    rows = []
    for i, a, b, dt in zip(np.asarray(individual, int), start, stop, seconds, strict=True):
        others = np.delete(np.arange(n_individuals), i)
        window = positions[others, a:b + 1]
        distance = np.sqrt(((window - positions[i, a:b + 1]) ** 2).sum(-1))
        tracked = np.isfinite(distance)
        n_tracked = tracked.sum(axis=1)
        log_distance = np.where(tracked, np.log(np.maximum(
            np.where(tracked, distance, 1.0), max(min_distance, np.finfo(float).tiny))), 0.0)
        candidate = n_tracked > 0
        if directions is not None:
            s, c, n = (total[others, b + 1] - total[others, a] for total in (sin, cos, count))
            length = np.hypot(c, s)
            candidate &= (n > 0) & (length > 0)
        candidate = np.flatnonzero(candidate)
        row = dict.fromkeys(["direction", "alignment", "distance", "speed"], np.nan)
        row["available"] = candidate.size
        rows.append(row)
        if not candidate.size:
            continue
        nearest = candidate
        if k is not None:
            mean = log_distance[candidate].sum(axis=1) / n_tracked[candidate]
            nearest = candidate[np.argsort(mean, kind="stable")][:k]
        if directions is not None:
            east = (s[nearest] / length[nearest]).mean()
            north = (c[nearest] / length[nearest]).mean()
            row["direction"], row["alignment"] = np.arctan2(east, north), np.hypot(east, north)
        with_neighbor = tracked[nearest].any(axis=0)
        row["distance"] = np.exp((log_distance[nearest][:, with_neighbor].sum(axis=0)
                                  / tracked[nearest][:, with_neighbor].sum(axis=0)).mean())
        moved = np.sqrt(((positions[others[nearest], b]
                          - positions[others[nearest], a]) ** 2).sum(-1))
        moved = moved[np.isfinite(moved)]
        if moved.size:
            row["speed"] = geometric_speed(moved, dt, speed_offset)
    table = pd.DataFrame(rows, columns=["direction", "alignment", "distance", "speed",
                                        "available"])
    return table if directions is not None else table.drop(columns=["direction", "alignment"])
