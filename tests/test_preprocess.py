"""Equal straight-line step rediscretization (``unwrap.preprocess``)."""
import warnings

import numpy as np
import pytest

# unwrap.preprocess needs the "notebook" extra (joblib, numba).
pytest.importorskip("joblib")
pytest.importorskip("numba")

import unwrap.preprocess as pre  # noqa: E402
from unwrap.preprocess import (  # noqa: E402
    TOLERANCE,
    densely_interpolate,
    rediscretize_trajectory,
)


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
        xr, yr = rediscretize_trajectory(x, y, 0.05, tolerance=tolerance)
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
        xr, _ = pre.rediscretize_trajectory(x, y, 0.05)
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


def test_rediscretize_directional_is_a_deprecated_alias():
    pd = pytest.importorskip("pandas")
    t = np.linspace(0, 3, 400)
    df = pd.DataFrame({"X": t, "Y": np.sin(t), "fname": "a"})
    expected = pre.rediscretize_parallel(df, step_length=0.24, n_jobs=1)
    with pytest.warns(DeprecationWarning, match="rediscretize_parallel"):
        old = pre.rediscretize_directional(df, step_length=0.24, n_jobs=1)
    pd.testing.assert_frame_equal(old, expected)
