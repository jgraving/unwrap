"""What the neighbors of an individual do while it moves.

:func:`neighbor_measures` takes the positions and directions of a group and gives
the mean direction of an individual's neighbors, how well they agree, how far away
they are and how fast they move, for any list of time windows. The results are
candidate predictors of the individual's own direction and concentration.
"""
import numpy as np
import pandas as pd

__all__ = ["neighbor_measures", "geometric_speed"]


def geometric_speed(distances, seconds, offset=0.0):
    """Geometric mean speed of several displacements.

    A geometric mean keeps one fast individual from dominating the result.

    Parameters
    ----------
    distances : array_like
        The distances moved.
    seconds : float
        The duration of the movement.
    offset : float
        Added to every distance, such as the tracking error. Otherwise one individual
        that stands still makes the mean zero.

    Returns
    -------
    float
        The geometric mean of ``(distances + offset) / seconds``.

    Examples
    --------
    >>> from unwrap.neighbors import geometric_speed
    >>> round(geometric_speed([1.0, 100.0], seconds=10.0), 6)
    1.0
    """
    distances = np.asarray(distances, float)
    return float(np.exp(np.log((distances + offset) / seconds).mean()))


def neighbor_measures(positions, individual, start, stop, *, directions=None, k=None,
                      frame_rate=1.0, min_distance=0.0, speed_offset=0.0):
    """Direction, alignment, distance and speed of an individual's neighbors.

    The neighbors of an individual in a time window are the ``k`` other individuals
    with the smallest geometric mean distance to it, among those tracked at the same
    time.

    Parameters
    ----------
    positions : array_like
        Tracked positions, ``(individuals, frames, 2)``, with NaN where an individual is
        not tracked.
    individual : array_like of int
        The individual of each time window, as its row in ``positions``.
    start, stop : array_like of int
        First and last frame of each window. Both are included.
    directions : array_like, optional
        Direction of every individual, such as its body orientation, in radians, with
        NaN where it is not known: ``(individuals, frames)``. An individual without a
        direction in the window is then not a neighbor.
    k : int, optional
        Number of nearest neighbors. A window with fewer uses all of them, as does
        ``None``.
    frame_rate : float
        Frames per second, for the speed.
    min_distance : float
        Shorter distances count as this one, because two tracked positions can
        coincide.
    speed_offset : float
        Added to every displacement, as ``offset`` in :func:`geometric_speed`.

    Returns
    -------
    pandas.DataFrame
        One row per window:

        - ``direction``: circular mean of the neighbors' mean directions, in radians;
        - ``alignment``: mean resultant length of these directions, from 0 to 1;
        - ``distance``: geometric mean distance to the neighbors, averaged over the
          frames;
        - ``speed``: geometric mean speed of the neighbors that are tracked at both ends
          of the window;
        - ``available``: number of individuals that the neighbors were chosen from.

        A value is NaN if there is no neighbor to compute it from. Without
        ``directions``, there are no columns ``direction`` and ``alignment``.

    Raises
    ------
    ValueError
        If a window lies outside the frames.

    See Also
    --------
    unwrap.trajectory.rediscretize_trajectory : Steps of equal length, with the frames
        where they start and end.

    Examples
    --------
    Three individuals that move to the right, side by side, over 11 frames:

    >>> import numpy as np
    >>> from unwrap.neighbors import neighbor_measures
    >>> x = np.tile(np.arange(11.0), (3, 1))
    >>> positions = np.stack([x, np.array([[0.0], [1.0], [5.0]]) + 0 * x], axis=-1)
    >>> table = neighbor_measures(positions, individual=[0], start=[0], stop=[10],
    ...                           directions=np.zeros((3, 11)), k=1)
    >>> print(table.to_string(index=False))
     direction  alignment  distance  speed  available
           0.0        1.0       1.0    1.0          2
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
