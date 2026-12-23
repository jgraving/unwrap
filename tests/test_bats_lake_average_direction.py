"""The average direction to the whole lake (bat_homing.data)."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))


@pytest.fixture
def average_direction():
    pytest.importorskip("geopandas")
    from bat_homing import data
    return data.average_direction_target_vector_to_polygon


def test_points_at_the_middle_of_a_symmetric_lake(average_direction):
    from shapely.geometry import box

    # due south, west, north and east of a square lake
    x, y = np.array([0.0, -900, 0, 900]), np.array([-900.0, 0, 900, 0])
    bearing, tx, ty, _ = average_direction(x, y, box(-205, -205, 205, 205))
    np.testing.assert_allclose((bearing + 180) % 360 - 180, [0, 90, -180, -90], atol=1e-6)
    np.testing.assert_allclose(np.hypot(tx, ty), 1)


def test_is_the_circular_mean_of_the_directions(average_direction):
    from shapely.geometry import MultiPolygon, box

    # two one-point patches of lake, 40 m east and 200 m north of the bat:
    # the near and the far patch count the same
    lake = MultiPolygon([box(35, -5, 45, 5), box(-5, 195, 5, 205)])
    bearing, *_ = average_direction(np.array([0.0]), np.array([0.0]), lake)
    np.testing.assert_allclose(bearing, 45)
