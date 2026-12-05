"""The zebra notebook's step table (``zebra_preprocess``) on synthetic tracks.

No ``unwrap-data`` checkout is needed: positions, bearings and the approach
flag are built by hand so every group predictor has a known value.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("joblib")
pytest.importorskip("numba")

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "notebooks"))

import zebra_preprocess as zp  # noqa: E402

N_FRAMES = 301


def _three_zebras(onset=None):
    """Focal walks north at 0.1 m/frame; two neighbors stand still.

    Neighbor A faces east (90 deg) 3 m east of the focal start line,
    neighbor B faces north (0 deg) 10 m west. ``onset``: first post frame.
    """
    f = np.arange(N_FRAMES)
    pos = np.zeros((3, N_FRAMES, 2))
    pos[0, :, 1] = 0.1 * f
    pos[1, :, 0], pos[1, :, 1] = 3.0, 0.1 * f       # A keeps pace, 3 m east
    pos[2, :, 0], pos[2, :, 1] = -10.0, 0.1 * f     # B keeps pace, 10 m west
    bearings = np.zeros((3, N_FRAMES))
    bearings[1] = np.pi / 2
    post = np.zeros(N_FRAMES, bool)
    if onset is not None:
        post[onset:] = True
    return ["z-0", "z-1", "z-2"], pos, bearings, post


def _table(**kw):
    tracks, pos, bearings, post = _three_zebras(kw.pop("onset", None))
    return zp.build_step_table_from_arrays(tracks, pos, bearings, post,
                                           step_length=2.0, tolerance=0.01, **kw)


def test_steps_tile_each_track_in_time():
    df = _table()
    focal = df[df["Track"] == "z-0"]
    # 30 m of travel in 2 m steps.
    assert len(focal) == 15
    np.testing.assert_array_equal(focal["FrameStart"].to_numpy()[1:],
                                  focal["FrameEnd"].to_numpy()[:-1])
    np.testing.assert_allclose(focal["FrameEnd"] - focal["FrameStart"], 20, atol=1)
    np.testing.assert_allclose(focal["StepSeconds"], 20 / zp.FPS, atol=1 / zp.FPS)


def test_group_predictors_are_leave_one_out():
    df = _table()
    focal = df[df["Track"] == "z-0"].iloc[0]
    # Focal heads north; neighbors face east and north -> group 45 deg,
    # alignment cos(45 deg).
    assert focal["Heading"] == pytest.approx(0.0, abs=1e-9)
    assert focal["GroupHeading"] == pytest.approx(np.pi / 4)
    assert focal["GroupAlignment"] == pytest.approx(np.cos(np.pi / 4))
    assert focal["RelHeading"] == pytest.approx(-np.pi / 4)
    # Nearest neighbor is A (3 m east), facing east.
    assert focal["NNDistance"] == pytest.approx(3.0)
    assert focal["NNHeading"] == pytest.approx(np.pi / 2)
    assert focal["RelHeadingNN"] == pytest.approx(-np.pi / 2)
    assert focal["NNeighbors"] == 2

    # For neighbor A the others are the focal (north) and B (north).
    a = df[df["Track"] == "z-1"].iloc[0]
    assert a["GroupHeading"] == pytest.approx(0.0, abs=1e-9)
    assert a["GroupAlignment"] == pytest.approx(1.0)


def test_onset_flag_and_straddling_steps():
    df = _table(onset=150)
    focal = df[df["Track"] == "z-0"]
    # The step spanning frame 150 is dropped (frames 140-160).
    assert len(focal) == 14
    assert not ((focal["FrameStart"] < 150) & (focal["FrameEnd"] >= 150)).any()
    assert (focal.loc[focal["FrameEnd"] < 150, "PostStimulus"] == 0).all()
    assert (focal.loc[focal["FrameStart"] >= 150, "PostStimulus"] == 1).all()
    assert list(df["Condition"].cat.categories) == ["pre-approach", "post-approach"]


def test_wraps_and_standardizes():
    df = _table(onset=150)
    for col in ("Heading", "GroupHeading", "RelHeading", "RelHeadingNN"):
        assert df[col].between(-np.pi, np.pi).all()
    assert df["AlignmentZ"].mean() == pytest.approx(0.0, abs=1e-12)
    assert df["LogNNDistanceZ"].std() == pytest.approx(1.0)


def test_missing_bearings_drop_a_neighbor():
    tracks, pos, bearings, post = _three_zebras()
    bearings[1, :] = np.nan  # neighbor A has no bearings at all
    df = zp.build_step_table_from_arrays(tracks, pos, bearings, post,
                                         step_length=2.0, tolerance=0.01)
    focal = df[df["Track"] == "z-0"].iloc[0]
    assert focal["NNeighbors"] == 1
    assert focal["GroupHeading"] == pytest.approx(0.0, abs=1e-9)
    # The nearest neighbor with a bearing is now B, 10 m away; the distance
    # predictor still uses positions, so A (3 m) remains the closest.
    assert focal["NNHeading"] == pytest.approx(0.0, abs=1e-9)
    assert focal["NNDistance"] == pytest.approx(3.0)


def test_smooth_positions_removes_short_glitches():
    f = np.arange(100)
    pos = pd.DataFrame({"frame": f, "track_number": "z-0",
                        "kp0_x": 0.05 * f, "kp0_y": np.zeros(100)})
    pos.loc[[40, 41], "kp0_x"] += 20.0
    out = zp.smooth_positions(pos, window=15)
    step = np.hypot(np.diff(out["kp0_x"]), np.diff(out["kp0_y"]))
    assert step.max() < 0.2
