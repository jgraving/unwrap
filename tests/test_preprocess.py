"""Equal straight-line step rediscretization (``unwrap.trajectory``)."""
import warnings

import numpy as np
import pandas as pd
import pytest

# unwrap.trajectory needs the "notebook" extra (joblib, numba).
pytest.importorskip("joblib")
pytest.importorskip("numba")

import unwrap.trajectory as pre  # noqa: E402
from unwrap.trajectory import (  # noqa: E402
    densely_interpolate, rediscretize_latlon, rediscretize_trajectories,
    rediscretize_trajectory)

TOLERANCE = 1e-4


def _straight_track(spacing, length=1.0):
    x = np.arange(0, length, spacing)
    return x, np.zeros_like(x)


@pytest.mark.parametrize("spacing", [2.1e-4, 2.5e-4, 2.9e-4, 3.7e-4, 1e-3])
def test_dense_spacing_bounded_by_tolerance(spacing):
    x, y = _straight_track(spacing)
    dx, dy = densely_interpolate(x, y, TOLERANCE)
    gaps = np.hypot(np.diff(dx), np.diff(dy))
    assert gaps.max() <= TOLERANCE * (1 + 1e-9)
    # Endpoints are kept and no point is duplicated or dropped.
    assert dx[0] == x[0] and dx[-1] == x[-1]
    assert np.all(gaps > 0)


def test_dense_interpolation_handles_repeated_points():
    x = np.array([0.0, 0.0, 1e-3, 1e-3, 2e-3])
    y = np.zeros_like(x)
    dx, _ = densely_interpolate(x, y, TOLERANCE)
    assert dx[0] == 0.0 and dx[-1] == 2e-3
    assert np.diff(dx).max() <= TOLERANCE * (1 + 1e-9)


@pytest.mark.parametrize("tolerance", [TOLERANCE, 2e-5])
def test_issue_169_track_is_not_cut_short(tolerance):
    # Raw segments 2.9e-4 long (between 2x and 3x the default tolerance)
    # used to get no interior dense points, so the walk stopped after the
    # first point at the default tolerance (jgraving/unwrap#169).
    x, y = _straight_track(2.9e-4)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        xr, yr = rediscretize_trajectory(x, y, 0.05, tolerance=tolerance, method="nearest")
    assert len(xr) == 21
    steps = np.hypot(np.diff(xr), np.diff(yr))
    np.testing.assert_allclose(steps, 0.05, atol=tolerance)
    assert x[-1] - xr[-1] < 0.05


def test_steps_within_tolerance_on_curved_track():
    # A gentle sine path that never comes back near itself (find_next_point
    # takes the global argmin, so a self-approaching path can jump ahead).
    x = np.linspace(0, 4.0, 9000)
    y = 0.3 * np.sin(2 * np.pi * x / 2.0)
    for tolerance in (TOLERANCE, 5e-4):
        xr, yr = rediscretize_trajectory(x, y, 0.24, tolerance=tolerance)
        steps = np.hypot(np.diff(xr), np.diff(yr))
        assert len(steps) > 10
        assert np.all(np.abs(steps - 0.24) <= tolerance)


def test_truncation_warns(monkeypatch):
    # Reinstate the old, too-sparse interpolation to force an early stop.
    def sparse(x, y, tolerance):
        return x.copy(), y.copy()

    monkeypatch.setattr(pre, "densely_interpolate", sparse)
    x, y = _straight_track(2.9e-4)
    with pytest.warns(RuntimeWarning, match="stopped early"):
        xr, _ = pre.rediscretize_trajectory(x, y, 0.05, method="nearest")
    assert len(xr) == 1


def test_short_track_does_not_warn():
    x, y = _straight_track(1e-3, length=0.03)
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        xr, _ = rediscretize_trajectory(x, y, 0.05)
    assert len(xr) == 1


# ---------------------------------------------------------------------------
# method="first_crossing" and return_index (used by the zebra notebook)
# ---------------------------------------------------------------------------
def test_return_index_maps_steps_to_input_samples():
    # Constant speed along x: sample k sits at x = 0.01 k.
    x = np.arange(0, 1.0001, 0.01)
    y = np.zeros_like(x)
    for method in ("nearest", "first_crossing"):
        xr, yr, idx = rediscretize_trajectory(x, y, 0.1, tolerance=1e-3,
                                              method=method, return_index=True)
        assert idx.shape == xr.shape
        assert idx[0] == 0
        assert np.all(np.diff(idx) > 0)
        np.testing.assert_allclose(x[idx], xr, atol=0.006)


def test_return_index_skips_stationary_samples():
    # The animal stands still for 50 samples in the middle of the path.
    x = np.concatenate([np.linspace(0, 1, 11), np.full(50, 1.0), np.linspace(1, 2, 11)[1:]])
    y = np.zeros_like(x)
    xr, _, idx = rediscretize_trajectory(x, y, 0.5, tolerance=1e-3,
                                         method="first_crossing", return_index=True)
    np.testing.assert_allclose(xr, [0, 0.5, 1.0, 1.5, 2.0], atol=2e-3)
    # The step from x=1.0 to 1.5 starts at the first sample at x = 1.0 ...
    assert idx[2] in (10, 11)
    # ... and ends after the 50 stationary samples.
    assert idx[3] >= 60


def test_first_crossing_follows_a_path_that_returns():
    # Out 2 units along x, step 0.2 north, and back: "nearest" may jump
    # across to the return leg, "first_crossing" walks the path in order.
    out = np.linspace(0, 2, 201)
    x = np.concatenate([out, out[::-1]])
    y = np.concatenate([np.zeros_like(out), np.full_like(out, 0.2)])
    xr, yr, idx = rediscretize_trajectory(x, y, 0.5, tolerance=1e-3,
                                          method="first_crossing", return_index=True)
    steps = np.hypot(np.diff(xr), np.diff(yr))
    assert np.all(steps >= 0.5 - 1e-9) and np.all(steps <= 0.5 + 2e-3)
    assert np.all(np.diff(idx) > 0)
    # It reaches the far end before coming back.
    assert xr.max() >= 2.0 - 0.5


def test_unknown_method_rejected():
    with pytest.raises(ValueError, match="method"):
        rediscretize_trajectory(np.arange(3.0), np.zeros(3), 1.0, method="bogus")


def test_default_tolerance_follows_the_step_length():
    x, y = _straight_track(0.3, 100.0)
    xr, _ = rediscretize_trajectory(x, y, 20.0)
    assert len(xr) == 5
    np.testing.assert_allclose(np.diff(xr), 20.0, atol=0.02)


def _table():
    pd = pytest.importorskip("pandas")
    t = np.linspace(0, 1, 50)
    paths = {"b": (t, 0 * t), "a": (0 * t, 2 * t), "short": (0.01 * t, 0 * t)}
    return pd.concat([pd.DataFrame({"path": name, "lon": x, "lat": y, "dose": len(name)})
                      for name, (x, y) in paths.items()], ignore_index=True)


def test_table_of_trajectories():
    df = _table()
    df.loc[3, "lon"] = np.nan  # a missing position is skipped
    steps = rediscretize_trajectories(df, 0.25, trajectory="path", x="lon", y="lat",
                                      keep=["dose"], n_jobs=1)
    assert list(steps) == ["path", "dose", "lon", "lat", "dlon", "dlat", "direction"]
    assert steps["path"].unique().tolist() == ["b", "a"]  # input order, no short path
    assert steps["dose"].eq(1).all()
    np.testing.assert_allclose(np.hypot(steps["dlon"], steps["dlat"]), 0.25, atol=1e-3)
    np.testing.assert_allclose(steps.loc[steps["path"] == "a", "direction"], np.pi / 2)


def test_table_errors():
    df = _table()
    with pytest.raises(ValueError, match="no column"):
        rediscretize_trajectories(df, 0.25, trajectory="path", n_jobs=1)
    kw = dict(trajectory="path", x="lon", y="lat", n_jobs=1)
    with pytest.raises(ValueError, match="as long as one step"):
        rediscretize_trajectories(df, 10.0, **kw)
    df.loc[0, "dose"] = 9
    with pytest.raises(ValueError, match="constant within"):
        rediscretize_trajectories(df, 0.25, keep=["dose"], **kw)


def _fixes():
    """A path due north in 100 m legs, with a jump of 5 km in the middle."""
    pytest.importorskip("pyproj")
    pd = pytest.importorskip("pandas")
    from pyproj import Geod
    along = np.r_[np.arange(11) * 100.0, 6000 + np.arange(11) * 100.0]
    lon, lat, _ = Geod(ellps="WGS84").fwd(np.full(22, 8.5), np.full(22, 47.4),
                                          np.zeros(22), along)
    return pd.DataFrame({"bird": "a", "t": np.arange(22.0), "lat": lat, "lon": lon,
                         "state": np.arange(22)})


def test_latlon_steps():
    fixes = _fixes()
    kw = dict(trajectory="bird", time="t", keep=["state"], n_jobs=1)
    points = rediscretize_latlon(fixes.sample(frac=1, random_state=0), 30.0,
                                 max_distance=1000.0, **kw)
    assert points["segment_id"].unique().tolist() == [0, 1]
    first = ~points["segment_id"].duplicated()
    assert points.loc[points["gap_before"]].index.tolist() == [first[first].index[1]]
    assert points.loc[first, ["step_length", "bearing"]].isna().all(axis=None)
    steps = points[~first]
    np.testing.assert_allclose(steps["step_length"], 30.0, atol=0.031)
    np.testing.assert_allclose(steps["bearing"], 0.0, atol=1e-6)
    # time and the nearest fix follow the position between fixes
    start = points[points["segment_id"] == 0]
    metres = np.r_[0.0, np.cumsum(start["step_length"].to_numpy()[1:])]
    np.testing.assert_allclose(start["t"], metres / 100, atol=1e-3)
    np.testing.assert_array_equal(start["state"], np.floor(metres / 100 + 0.5))

    # a time gap splits too, and without a limit the walk goes across
    fixes.loc[11:, "t"] += 50
    assert rediscretize_latlon(fixes, 30.0, max_time=10.0, **kw)["segment_id"].max() == 1
    assert rediscretize_latlon(fixes, 30.0, **kw)["segment_id"].max() == 0


def test_latlon_short_tracks_and_errors():
    fixes = _fixes()
    one = rediscretize_latlon(fixes.head(1), 30.0, trajectory="bird", n_jobs=1)
    assert len(one) == 1 and np.isnan(one["bearing"][0])
    still = fixes.head(3).assign(lat=47.4, lon=8.5)
    assert len(rediscretize_latlon(still, 30.0, trajectory="bird", n_jobs=1)) == 1
    with pytest.raises(ValueError, match="time column"):
        rediscretize_latlon(fixes, 30.0, trajectory="bird", max_time=1.0)
    with pytest.raises(ValueError, match="no column"):
        rediscretize_latlon(fixes, 30.0, trajectory="bat")


def test_the_default_follows_a_path_that_returns():
    angle = np.linspace(0, 6 * np.pi, 3000)
    x, y = np.cos(angle), np.sin(angle)               # three laps of a circle
    xr, _ = rediscretize_trajectory(x, y, 0.5)
    assert len(xr) == pytest.approx(6 * np.pi / (2 * np.arcsin(0.25)), abs=2)


def test_columns_that_the_result_computes_cannot_be_kept():
    df = pd.DataFrame({"t": 0, "x": np.arange(5.0), "y": 0.0, "direction": 1.0})
    with pytest.raises(ValueError, match="direction"):
        pre.rediscretize_trajectories(df, 1.0, trajectory="t", keep=["direction"])


def test_dates_are_refused_as_the_time_of_a_gps_track():
    df = pd.DataFrame({"t": 0, "lat": [0.0, 0.1], "lon": 0.0,
                       "time": pd.to_datetime(["2020-01-01", "2020-01-02"])})
    with pytest.raises(ValueError, match="total_seconds"):
        pre.rediscretize_latlon(df, 100.0, trajectory="t", time="time")


def test_steps_keep_the_sign_of_both_directions():
    x, y = np.array([0.0, 3.0]), np.array([0.0, -4.0])
    steps = pre.trajectory_steps(x, y, 1.0)
    assert np.allclose(steps["dx"], 0.6, atol=2e-3) and np.allclose(steps["dy"], -0.8, atol=2e-3)
    assert np.allclose(steps["direction"], np.arctan2(-4, 3), atol=1e-6)


def test_bearings_are_clockwise_from_north():
    df = pd.DataFrame({"t": 0, "lat": [0.0, 0.0], "lon": [0.0, 0.01]})
    east = pre.rediscretize_latlon(df, 200.0, trajectory="t")
    assert np.allclose(east["bearing"].dropna(), np.pi / 2, atol=1e-6)
