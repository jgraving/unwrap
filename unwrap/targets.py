"""Direction from a position to a target: a point, or an area such as a lake.

Headings are often measured from the direction to something, such as a nest, a
roost or a shoreline. :func:`direction_to_point` gives that direction for a point. An
area has no single direction, so :func:`direction_field` offers four definitions of
it, and :func:`direction_to_area` evaluates one at any position.

Coordinates are planar and share one unit. Project latitude and longitude first, for
example to UTM with ``geopandas``. The results have two angles in radians.
``direction`` is counterclockwise from the x axis, as in
:func:`unwrap.trajectory.trajectory_steps`. ``bearing`` is clockwise from the y axis
(north), as in :func:`unwrap.trajectory.rediscretize_latlon`. Subtract the one that
matches your headings, and wrap the difference with :func:`unwrap.circular.wrap_pi`.

The functions for areas need shapely: ``pip install "unwrap-circular[trajectory]"``.
The guide `Heading toward a goal <https://circularstats.org/unwrap/heading-toward-a-goal/>`_
explains the analysis.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

__all__ = ["direction_to_point", "direction_field", "direction_to_area", "DirectionField"]

METHODS = ("harmonic", "smoothed_distance", "average", "nearest")


def import_shapely():
    try:
        import shapely
    except ImportError as error:
        raise ImportError("directions to an area need shapely: pip install shapely") from error
    return shapely


def check_positions(x, y):
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if x.ndim != 1 or x.shape != y.shape:
        raise ValueError(f"x and y must be equally long, got the shapes {x.shape} and {y.shape}")
    return x, y


def unit_vectors(dx, dy):
    """Vectors of length one, missing where the length is zero or missing."""
    length = np.hypot(dx, dy)
    with np.errstate(divide="ignore", invalid="ignore"):
        return (np.where(length > 0, dx / length, np.nan),
                np.where(length > 0, dy / length, np.nan))


def direction_to_point(x, y, target):
    """Direction and distance from each position to a point.

    Parameters
    ----------
    x, y : array_like
        Positions.
    target : tuple
        The x and y coordinate of the point: two numbers, or two arrays with one point
        per position.

    Returns
    -------
    pandas.DataFrame
        One row per position:

        - ``dx``, ``dy``: the unit vector to the point;
        - ``direction``: its angle, counterclockwise from the x axis;
        - ``bearing``: its angle, clockwise from the y axis;
        - ``distance``: the distance to the point.

        The direction is missing at the point itself.

    See Also
    --------
    direction_to_area : The direction to an area.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.targets import direction_to_point
    >>> table = direction_to_point([0.0, 0.0], [0.0, 5.0], target=(3.0, 4.0))
    >>> table["distance"].round(3).tolist()
    [5.0, 3.162]
    >>> np.degrees(table["bearing"]).round(1).tolist()
    [36.9, 108.4]
    """
    x, y = check_positions(x, y)
    to_x = np.asarray(target[0], dtype=float) - x
    to_y = np.asarray(target[1], dtype=float) - y
    dx, dy = unit_vectors(to_x, to_y)
    known = np.isfinite(dx)
    return pd.DataFrame({
        "dx": dx, "dy": dy,
        "direction": np.where(known, np.arctan2(to_y, to_x), np.nan),
        "bearing": np.where(known, np.arctan2(to_x, to_y), np.nan),
        "distance": np.hypot(to_x, to_y)})


@dataclass(frozen=True)
class DirectionField:
    """The direction to an area at every position.

    :func:`direction_field` makes it, and :func:`direction_to_area` evaluates it.

    Attributes
    ----------
    method : str
        The definition of the direction.
    area : shapely.Polygon or shapely.MultiPolygon
        The area.
    resolution : float or None
        Spacing of the grid.
    x, y : numpy.ndarray or None
        Coordinates of the columns and rows of the grid, or for the method ``"average"``
        the points that cover the area.
    values : numpy.ndarray or None
        The potential or the smoothed distance on the grid, rows by columns.
    dx, dy : numpy.ndarray or None
        The unit vectors to the area on the grid, rows by columns.
    """

    method: str
    area: object = field(repr=False)
    resolution: float | None = None
    x: np.ndarray | None = field(default=None, repr=False)
    y: np.ndarray | None = field(default=None, repr=False)
    values: np.ndarray | None = field(default=None, repr=False)
    dx: np.ndarray | None = field(default=None, repr=False)
    dy: np.ndarray | None = field(default=None, repr=False)


def direction_field(area, x, y, *, method="harmonic", resolution=None, margin=None,
                    smoothing=None, round_to=None):
    """Define the direction to an area, for positions around it.

    Parameters
    ----------
    area : shapely.Polygon or shapely.MultiPolygon
        The area, in the coordinates of the positions.
    x, y : array_like
        Positions that the grid has to cover. Compute the field once from all positions,
        and use it for every table and map.
    method : {'harmonic', 'smoothed_distance', 'average', 'nearest'}
        What the direction to the area is. See Notes.
    resolution : float, optional
        Spacing of the grid, in the unit of the coordinates. Every method but
        ``"nearest"`` needs it. Choose it well below the size of the details of the edge
        that matter. Half the spacing takes four times the memory.
    margin : float, optional
        Distance between the outermost position and the edge of the grid. The default is
        a tenth of the longer side. The harmonic direction depends on it near the edge of
        the grid.
    smoothing : float, optional
        Standard deviation of the Gaussian of ``"smoothed_distance"``, in the unit of the
        coordinates. The default is three grid cells.
    round_to : float, optional
        Move the edges of the grid outward to whole multiples of this. The grid then stays
        the same if the outermost positions change a little.

    Returns
    -------
    DirectionField
        The field, for :func:`direction_to_area`.

    Raises
    ------
    ValueError
        If ``area`` is empty, ``resolution`` is missing, or no grid point lies in the
        area.
    ImportError
        If shapely is not installed.

    See Also
    --------
    direction_to_area : Evaluate the field at positions.
    direction_to_point : The direction to a point.

    Notes
    -----
    - ``"harmonic"``: downhill in a potential that is 0 in the area and 1 at the edge of
      the grid, the solution of Laplace's equation between them. The direction changes
      smoothly, depends on the whole edge of the area and meets it at a right angle.
    - ``"smoothed_distance"``: downhill in the distance to the area, smoothed with a
      Gaussian. It is close to the direction to the nearest point, without the jumps
      where the nearest point switches from one part of the edge to another.
    - ``"average"``: the circular mean of the directions to all of the area. Far away it
      is the direction to the middle.
    - ``"nearest"``: the direction to the nearest point of the area.

    Examples
    --------
    A square lake with sides of 2 km, seen from the west and the southwest:

    >>> import numpy as np
    >>> from shapely.geometry import box
    >>> from unwrap.targets import direction_field, direction_to_area
    >>> x, y = np.array([-4.0, -4.0]), np.array([0.0, -4.0])
    >>> field = direction_field(box(-1, -1, 1, 1), x, y, method="nearest")
    >>> table = direction_to_area(x, y, field)
    >>> np.degrees(table["direction"]).round(1).tolist()
    [0.0, 45.0]
    """
    if method not in METHODS:
        raise ValueError(f"method must be one of {METHODS}, got {method!r}")
    if area.is_empty or area.area == 0:
        raise ValueError("area must be a polygon with an area")
    if method == "nearest":
        return DirectionField(method, area)
    if resolution is None or not resolution > 0:
        raise ValueError(f"method={method!r} needs a positive resolution, got {resolution!r}")
    resolution = float(resolution)
    if method == "average":
        return area_points(area, resolution)

    x, y = check_positions(x, y)
    if not (np.isfinite(x) & np.isfinite(y)).any():
        raise ValueError("x and y have no position")
    left, low, right, high = area.bounds
    left, right = min(np.nanmin(x), left), max(np.nanmax(x), right)
    low, high = min(np.nanmin(y), low), max(np.nanmax(y), high)
    if margin is None:
        margin = 0.10 * max(right - left, high - low)
    left, right, low, high = left - margin, right + margin, low - margin, high + margin
    if round_to is not None:
        left, low = (np.floor(edge / round_to) * round_to for edge in (left, low))
        right, high = (np.ceil(edge / round_to) * round_to for edge in (right, high))
    grid_x = left + np.arange(int(np.ceil((right - left) / resolution)) + 1) * resolution
    grid_y = low + np.arange(int(np.ceil((high - low) / resolution)) + 1) * resolution

    inside = points_inside(area, grid_x, grid_y)
    if not inside.any():
        raise ValueError(f"no grid point lies in the area: lower the resolution ({resolution:g})")
    if method == "harmonic":
        values = harmonic_values(inside)
    else:
        from scipy.ndimage import distance_transform_edt, gaussian_filter
        distance = distance_transform_edt(~inside, sampling=(resolution, resolution))
        cells = 3.0 if smoothing is None else smoothing / resolution
        values = gaussian_filter(distance, sigma=cells, mode="nearest")
    up_y, up_x = np.gradient(values, resolution, resolution)
    dx, dy = unit_vectors(-up_x, -up_y)
    return DirectionField(method, area, resolution, grid_x, grid_y, values, dx, dy)


def points_inside(area, grid_x, grid_y):
    """Which points of a grid lie in the area (rows by columns)."""
    shapely = import_shapely()
    shapely.prepare(area)
    columns, rows = np.meshgrid(grid_x, grid_y)
    return shapely.contains_xy(area, columns, rows)


def area_points(area, resolution):
    """Points of an even grid that cover the area. The grid has whole
    multiples of the spacing, so it does not depend on the positions."""
    left, low, right, high = area.bounds
    grid_x = np.arange(np.floor(left / resolution), np.ceil(right / resolution) + 1) * resolution
    grid_y = np.arange(np.floor(low / resolution), np.ceil(high / resolution) + 1) * resolution
    rows, columns = np.nonzero(points_inside(area, grid_x, grid_y))
    if not len(rows):
        raise ValueError(f"no grid point lies in the area: lower the resolution ({resolution:g})")
    return DirectionField("average", area, resolution, grid_x[columns], grid_y[rows])


def harmonic_values(inside):
    """The solution of Laplace's equation on a grid, 0 in the area and 1 on the
    outer edge, by conjugate gradients."""
    import scipy.sparse as sparse
    from scipy.sparse.linalg import cg

    values = np.ones(inside.shape)
    values[inside] = 0.0
    values[[0, -1], :] = 1.0
    values[:, [0, -1]] = 1.0
    free = ~inside
    free[[0, -1], :] = free[:, [0, -1]] = False
    cells = np.flatnonzero(free)
    if not len(cells):
        return values
    equation = np.full(inside.size, -1)
    equation[cells] = np.arange(len(cells))
    flat = values.ravel()
    known = np.zeros(len(cells))
    rows, columns = [np.arange(len(cells))], [np.arange(len(cells))]
    for step in (-inside.shape[1], inside.shape[1], -1, 1):
        neighbor = equation[cells + step]
        unknown = neighbor >= 0
        rows.append(np.flatnonzero(unknown))
        columns.append(neighbor[unknown])
        known += np.where(unknown, 0.0, flat[cells + step])
    weights = np.full(sum(map(len, rows)), -1.0)
    weights[:len(cells)] = 4.0
    matrix = sparse.csr_matrix((weights, (np.concatenate(rows), np.concatenate(columns))),
                               shape=(len(cells), len(cells)))
    matrix.sort_indices()
    solution, failed = cg(matrix, known, rtol=1e-8, atol=0.0, maxiter=max(3000, len(cells) // 10))
    if failed:
        raise RuntimeError("the harmonic field did not converge: use a coarser resolution")
    flat[cells] = solution
    return flat.reshape(inside.shape)


def grid_vectors(target, x, y):
    """The vectors of the grid at each position, interpolated between the four
    grid points around it."""
    column = (x - target.x[0]) / target.resolution
    row = (y - target.y[0]) / target.resolution
    known = ((column >= 0) & (column <= len(target.x) - 1)
             & (row >= 0) & (row <= len(target.y) - 1))
    column, row = column[known], row[known]
    left, low = np.floor(column).astype(int), np.floor(row).astype(int)
    right = np.minimum(left + 1, len(target.x) - 1)
    high = np.minimum(low + 1, len(target.y) - 1)
    wx, wy = column - left, row - low
    vectors = np.full((2, len(x)), np.nan)
    for out, grid in zip(vectors, (target.dx, target.dy)):
        out[known] = ((1 - wx) * (1 - wy) * grid[low, left] + wx * (1 - wy) * grid[low, right]
                      + (1 - wx) * wy * grid[high, left] + wx * wy * grid[high, right])
    return vectors


def average_vectors(target, x, y):
    """The sum of the unit vectors from each position to all of the area."""
    vectors = np.full((2, len(x)), np.nan)
    for i in np.flatnonzero(np.isfinite(x) & np.isfinite(y)):
        to_x, to_y = target.x - x[i], target.y - y[i]
        distance = np.hypot(to_x, to_y)
        away = distance > 0
        vectors[:, i] = (np.sum(to_x[away] / distance[away]), np.sum(to_y[away] / distance[away]))
    return vectors


def nearest_vectors(target, x, y):
    shapely = import_shapely()
    vectors = np.full((2, len(x)), np.nan)
    known = np.flatnonzero(np.isfinite(x) & np.isfinite(y))
    lines = shapely.shortest_line(shapely.points(x[known], y[known]), target.area)
    ends = shapely.get_coordinates(lines).reshape(-1, 2, 2)
    vectors[:, known] = (ends[:, 1] - ends[:, 0]).T
    return vectors


def direction_to_area(x, y, target, *, distance=True):
    """Direction and distance from each position to an area.

    Parameters
    ----------
    x, y : array_like
        Positions.
    target : DirectionField
        The definition of the direction, from :func:`direction_field`.
    distance : bool
        Also measure the distances.

    Returns
    -------
    pandas.DataFrame
        One row per position:

        - ``dx``, ``dy``: the unit vector to the area;
        - ``direction``: its angle, counterclockwise from the x axis;
        - ``bearing``: its angle, clockwise from the y axis;
        - ``distance``: the shortest distance to the edge of the area;
        - ``distance_along``: the distance to the area along the direction. It is 0 in
          the area and missing if the straight line misses it.

        The direction is missing outside the grid of the field. Inside the area, only
        ``"average"`` has a direction everywhere, and the methods with a grid only next to
        the edge.

    See Also
    --------
    direction_field : Define the direction.

    Examples
    --------
    >>> from shapely.geometry import box
    >>> from unwrap.targets import direction_field, direction_to_area
    >>> field = direction_field(box(-1, -1, 1, 1), [-4], [0], method="nearest")
    >>> direction_to_area([-4], [0], field)[["direction", "distance", "distance_along"]]
       direction  distance  distance_along
    0        0.0       3.0             3.0
    """
    x, y = check_positions(x, y)
    vectors = {"average": average_vectors, "nearest": nearest_vectors}.get(
        target.method, grid_vectors)
    dx, dy = unit_vectors(*vectors(target, x, y))
    out = pd.DataFrame({"dx": dx, "dy": dy, "direction": np.arctan2(dy, dx),
                        "bearing": np.arctan2(dx, dy)})
    if not distance:
        return out

    shapely = import_shapely()
    known = np.isfinite(x) & np.isfinite(y)
    points = np.full(len(x), None, dtype=object)
    points[known] = shapely.points(x[known], y[known])
    out["distance"] = shapely.distance(points, target.area.boundary)
    along = np.full(len(x), np.nan)
    shapely.prepare(target.area)
    within = shapely.intersects(target.area, points)
    along[within] = 0.0
    aimed = np.flatnonzero(known & ~within & np.isfinite(dx))
    if len(aimed):
        left, low, right, high = target.area.bounds
        reach = np.hypot(max(right, x[aimed].max()) - min(left, x[aimed].min()),
                         max(high, y[aimed].max()) - min(low, y[aimed].min()))
        starts = np.column_stack([x[aimed], y[aimed]])
        ends = starts + reach * np.column_stack([dx[aimed], dy[aimed]])
        hits = shapely.intersection(shapely.linestrings(np.stack([starts, ends], axis=1)),
                                    target.area)
        along[aimed] = shapely.distance(points[aimed], hits)
    out["distance_along"] = along
    return out
