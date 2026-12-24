"""Direction to a point or an area (unwrap.targets)."""
import numpy as np
import pytest

from unwrap.targets import direction_field, direction_to_area, direction_to_point

METHODS = ["harmonic", "smoothed_distance", "average", "nearest"]


@pytest.fixture
def shapely():
    return pytest.importorskip("shapely")


def degrees(angles):
    return (np.rad2deg(np.asarray(angles)) + 179.999) % 360 - 179.999


def test_direction_to_a_point():
    out = direction_to_point([0, 0, 3, np.nan], [0, 5, 4, 0], (3, 4))
    np.testing.assert_allclose(out.distance, [5, np.hypot(3, 1), 0, np.nan])
    np.testing.assert_allclose(out.dx[:2], [0.6, 3 / np.hypot(3, 1)])
    np.testing.assert_allclose(out.direction[:2], np.arctan2([4, -1], [3, 3]))
    np.testing.assert_allclose(out.bearing[:2], np.arctan2([3, 3], [4, -1]))
    assert out.loc[2:, ["dx", "dy", "direction", "bearing"]].isna().all(axis=None)


def test_a_point_per_position():
    out = direction_to_point([0, 0], [0, 0], ([1, 0], [0, 2]))
    np.testing.assert_allclose(degrees(out.direction), [0, 90])
    np.testing.assert_allclose(degrees(out.bearing), [90, 0])


@pytest.mark.parametrize("method", METHODS)
def test_from_the_middle_of_each_side_of_a_square(shapely, method):
    lake = shapely.box(-205, -205, 205, 205)
    # south, west, north and east of the lake
    x, y = np.array([0.0, -900, 0, 900]), np.array([-900.0, 0, 900, 0])
    out = direction_to_area(x, y, direction_field(lake, x, y, method=method, resolution=10))
    np.testing.assert_allclose(degrees(out.bearing), [0, 90, 180, -90], atol=1e-3)
    np.testing.assert_allclose(degrees(out.direction), [90, 0, -90, 180], atol=1e-3)
    np.testing.assert_allclose(np.hypot(out.dx, out.dy), 1)
    np.testing.assert_allclose(out.distance, 695)
    np.testing.assert_allclose(out.distance_along, 695)


def test_average_counts_near_and_far_parts_the_same(shapely):
    # two one-point parts, 40 east and 200 north of the position
    lake = shapely.MultiPolygon([shapely.box(35, -5, 45, 5), shapely.box(-5, 195, 5, 205)])
    target = direction_field(lake, [0], [0], method="average", resolution=20)
    np.testing.assert_allclose(degrees(direction_to_area([0], [0], target).bearing), 45)


def test_nearest_and_smoothed_distance_point_at_the_nearest_part(shapely):
    lake = shapely.MultiPolygon([shapely.box(300, -50, 400, 50), shapely.box(-50, 600, 50, 700)])
    for method in ("nearest", "smoothed_distance"):
        target = direction_field(lake, [0], [0], method=method, resolution=5)
        np.testing.assert_allclose(degrees(direction_to_area([0], [0], target).direction), 0,
                                   atol=0.5)


@pytest.mark.parametrize("method", METHODS)
def test_in_the_area(shapely, method):
    target = direction_field(shapely.box(0, 0, 100, 100), [-200], [50], method=method,
                             resolution=2)
    out = direction_to_area([30.0], [40.0], target)
    assert out.distance_along[0] == 0
    np.testing.assert_allclose(out.distance[0], 30)
    assert np.isnan(out.dx[0]) == (method != "average")


def test_missing_positions_and_positions_outside_the_grid(shapely):
    target = direction_field(shapely.box(0, 0, 100, 100), [-200], [50], resolution=5)
    out = direction_to_area([np.nan, 5000, -200], [0, 0, 50], target)
    assert out.dx.isna().tolist() == [True, True, False]
    assert out.distance.isna().tolist() == [True, False, False]
    assert "distance" not in direction_to_area([-200], [50], target, distance=False)


def test_round_to_keeps_the_grid(shapely):
    lake = shapely.box(0, 0, 100, 100)
    grids = [direction_field(lake, [x], [50], resolution=10, round_to=100).x
             for x in (-215.0, -215.4)]
    np.testing.assert_array_equal(*grids)
    np.testing.assert_array_equal(grids[0] % 10, 0)


def test_wrong_input(shapely):
    lake = shapely.box(0, 0, 100, 100)
    with pytest.raises(ValueError, match="method"):
        direction_field(lake, [0], [0], method="closest", resolution=5)
    with pytest.raises(ValueError, match="resolution"):
        direction_field(lake, [0], [0])
    with pytest.raises(ValueError, match="lower the resolution"):
        direction_field(shapely.box(1, 1, 2, 2), [-200], [50], resolution=100, round_to=100)
    with pytest.raises(ValueError, match="with an area"):
        direction_field(shapely.Polygon(), [0], [0], resolution=5)
