"""The step table of the zebra study (``zebra_group_escape.data``) on made-up positions.

No ``unwrap-data`` checkout is needed: positions, bearings and the approach
flag are built by hand so every neighbor predictor has a known value.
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

from zebra_group_escape import data  # noqa: E402

N_FRAMES = 301


def _three_individuals(onset=None):
    """Focal walks north at 0.1 m/frame; two neighbors walk beside it.

    Neighbor A faces east (90 deg) 3 m east of the focal, neighbor B faces
    north (0 deg) 10 m west. ``onset``: first frame after the approach.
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
    tracks, pos, bearings, post = _three_individuals(kw.pop("onset", None))
    return data.build_step_table_from_arrays(tracks, pos, bearings, post,
                                           step_length=2.0, tolerance=0.01, **kw)


def test_steps_cover_the_path_of_each_individual():
    df = _table()
    focal = df[df["Individual"] == "z-0"]
    # 30 m of travel in 2 m steps.
    assert len(focal) == 15
    np.testing.assert_array_equal(focal["FrameStart"].to_numpy()[1:],
                                  focal["FrameEnd"].to_numpy()[:-1])
    np.testing.assert_allclose(focal["FrameEnd"] - focal["FrameStart"], 20, atol=1)
    np.testing.assert_allclose(focal["StepSeconds"], 20 / data.FPS, atol=1 / data.FPS)


def test_neighbor_predictors_leave_out_the_focal_individual():
    df = _table()
    focal = df[df["Individual"] == "z-0"].iloc[0]
    # Focal heads north; neighbors face east and north -> mean 45 deg,
    # alignment cos(45 deg).
    assert focal["Heading"] == pytest.approx(0.0, abs=1e-9)
    assert focal["NeighborDirection"] == pytest.approx(np.pi / 4)
    assert focal["NeighborAlignment_R"] == pytest.approx(np.cos(np.pi / 4))
    assert focal["RelativeHeading"] == pytest.approx(-np.pi / 4)
    assert focal["NNeighbors"] == 2

    # For neighbor A the others are the focal (north) and B (north).
    a = df[df["Individual"] == "z-1"].iloc[0]
    assert a["NeighborDirection"] == pytest.approx(0.0, abs=1e-9)
    assert a["NeighborAlignment_R"] == pytest.approx(1.0)


def test_onset_flag_and_straddling_steps():
    df = _table(onset=150)
    focal = df[df["Individual"] == "z-0"]
    # The step spanning frame 150 is dropped (frames 140-160).
    assert len(focal) == 14
    assert not ((focal["FrameStart"] < 150) & (focal["FrameEnd"] >= 150)).any()
    assert (focal.loc[focal["FrameEnd"] < 150, "Approach"] == 0).all()
    assert (focal.loc[focal["FrameStart"] >= 150, "Approach"] == 1).all()


def test_angles_are_wrapped():
    df = _table(onset=150)
    for col in ("Heading", "NeighborDirection", "RelativeHeading"):
        assert df[col].between(-np.pi, np.pi).all()
    predictor = data.standardize(pd.Series(data.alignment_predictor(df["NeighborAlignment_R"])))
    assert predictor.mean() == pytest.approx(0.0, abs=1e-12)
    assert predictor.std() == pytest.approx(1.0)



def test_missing_bearings_drop_a_neighbor():
    tracks, pos, bearings, post = _three_individuals()
    bearings[1, :] = np.nan  # neighbor A has no bearings at all
    df = data.build_step_table_from_arrays(tracks, pos, bearings, post,
                                         step_length=2.0, tolerance=0.01)
    focal = df[df["Individual"] == "z-0"].iloc[0]
    assert focal["NNeighbors"] == 1
    assert focal["NeighborDirection"] == pytest.approx(0.0, abs=1e-9)
    assert focal["NeighborAlignment_R"] == pytest.approx(1.0)


def test_smooth_positions_removes_short_glitches():
    f = np.arange(100)
    pos = pd.DataFrame({"frame": f, "track_number": "z-0",
                        "kp0_x": 0.05 * f, "kp0_y": np.zeros(100)})
    pos.loc[[40, 41], "kp0_x"] += 20.0
    out = data.smooth_positions(pos, window=15)
    step = np.hypot(np.diff(out["kp0_x"]), np.diff(out["kp0_y"]))
    assert step.max() < 0.2


def test_alignment_predictor_is_the_reversed_angular_spread():
    np.testing.assert_allclose(data.alignment_predictor([0.0, 0.5, 1.0]),
                               [-np.sqrt(2.0), -1.0, 0.0], atol=1e-12)
    assert np.isfinite(data.alignment_predictor(1.0 + 1e-15))


def test_bin_labels_are_distinct_and_below_one():
    from zebra_group_escape.ppc_plots import distinct_labels

    assert distinct_labels([0.481, 0.978, 0.989, 0.9962, 0.9991]) == [
        "0.48", "0.98", "0.99", "0.996", "0.999"]
    assert distinct_labels([0.5, 1.0]) == ["0.50", "1.00"]
