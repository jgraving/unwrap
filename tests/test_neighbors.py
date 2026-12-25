"""Direction, alignment, distance and speed of an individual's neighbors."""
import numpy as np
from numpy.testing import assert_allclose
import pytest

from unwrap.circular import circ_dist
from unwrap.neighbors import geometric_speed, neighbor_measures


@pytest.fixture
def group():
    """Four individuals on a line for five frames; the last two move."""
    x = np.array([0.0, 1.0, -4.0, 16.0])
    speed = np.array([0.0, 0.0, 1.0, 2.0])
    positions = np.zeros((4, 5, 2))
    positions[..., 0] = x[:, None]
    positions[..., 1] = speed[:, None] * np.arange(5)
    directions = np.tile(np.array([0.5, 3.0, -3.0, 0.0])[:, None], (1, 5))
    return positions, directions


def test_nearest_neighbors(group):
    positions, directions = group
    table = neighbor_measures(positions, [0, 0], [0, 0], [0, 4], directions=directions, k=2,
                              frame_rate=2.0, speed_offset=0.1)
    first = table.iloc[0]
    assert first["available"] == 3
    # the individuals at 1 and -4, whose directions lie on both sides of pi
    assert circ_dist(first["direction"], np.pi) < 1e-12
    assert first["alignment"] == pytest.approx(np.cos(np.pi - 3.0))
    assert first["distance"] == pytest.approx(2.0)
    # displacements 0 and 4 over 2 seconds
    assert table["speed"][1] == pytest.approx(np.sqrt(0.1 * 4.1) / 2)
    everyone = neighbor_measures(positions, [0], [0], [0], directions=directions)
    assert everyone["distance"][0] == pytest.approx(4.0)            # 1, 4 and 16


def test_missing_frames_and_directions(group):
    positions, directions = group
    positions[1, 2:] = np.nan
    directions[2] = np.nan
    window = dict(individual=[0], start=[0], stop=[4])
    table = neighbor_measures(positions, **window, directions=directions, k=1)
    assert table["available"][0] == 2 and np.isnan(table["speed"][0])
    assert table["direction"][0] == pytest.approx(3.0)
    # without directions, every tracked individual can be a neighbor
    table = neighbor_measures(positions, **window)
    assert list(table) == ["distance", "speed", "available"] and table["available"][0] == 3
    alone = neighbor_measures(positions[:1], **window, directions=directions[:1])
    assert alone["available"][0] == 0 and alone.drop(columns="available").isna().all(axis=None)


def test_coincident_positions_use_the_shortest_distance():
    table = neighbor_measures(np.zeros((2, 1, 2)), [0], [0], [0], min_distance=0.1)
    assert table["distance"][0] == pytest.approx(0.1)
    assert_allclose(geometric_speed([1.0, 4.0], 2.0), 1.0)


@pytest.mark.parametrize("start, stop", [(-1, 2), (3, 2), (0, 5)])
def test_windows_outside_the_recording_are_refused(group, start, stop):
    with pytest.raises(ValueError, match="window"):
        neighbor_measures(group[0], [0], [start], [stop])
