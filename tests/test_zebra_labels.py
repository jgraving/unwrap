"""The before/after labels of the zebra bearings: the loaders and
tools/label_zebra_approach.py."""

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from unwrap import datasets

APPROACH = {"observation066": 700, "observation088": 1000}
WRONG_FRAME = 400
N_FRAMES = 1700


@pytest.fixture
def label_tool():
    path = Path(__file__).resolve().parents[1] / "tools" / "label_zebra_approach.py"
    spec = importlib.util.spec_from_file_location("label_zebra_approach", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def zebra_folder(tmp_path):
    """Two flights labelled at the wrong frame, and their block table."""
    folder = tmp_path / "zebra_bearings"
    (folder / "raw").mkdir(parents=True)
    pd.DataFrame({"observation": list(APPROACH), "scare_frame": list(APPROACH.values())}
                 ).to_csv(folder / "scare_frames.csv", index=False, encoding="utf-8-sig")
    frame = np.arange(N_FRAMES)
    for i, observation in enumerate(APPROACH):
        pd.DataFrame({
            "observation": observation, "track_number": f"{observation}-0", "frame": frame,
            "compass_bearing": np.where(frame < APPROACH[observation], 179.0, -90.0),
            "pre_scare": frame < WRONG_FRAME, "row_index": frame + i * N_FRAMES,
        }).to_parquet(folder / "raw" / f"{observation}-0.parquet", index=False)
    pd.DataFrame({"Track": ["observation088-0"], "Observation": ["observation088"],
                  "Condition": ["pre-approach"], "HeadingRadians": [0.0],
                  "PostStimulus": [0]}).to_parquet(
        folder / "zebra_bearings_blocks.parquet", index=False)
    return folder


def test_raw_loader_labels_each_flight_at_its_own_approach(zebra_folder):
    df = datasets.load_zebra_group_escape_raw(zebra_folder)
    assert df["pre_scare"].dtype == bool
    for observation, approach in APPROACH.items():
        flight = df[df["observation"] == observation]
        np.testing.assert_array_equal(flight["pre_scare"], flight["frame"] < approach)


def test_tool_corrects_only_the_labels(label_tool, zebra_folder, capsys):
    path = zebra_folder / "raw" / "observation066-0.parquet"
    before = pd.read_parquet(path)
    label_tool.main([str(zebra_folder)])
    after = pd.read_parquet(path)
    np.testing.assert_array_equal(after["pre_scare"], after["frame"] < 700)
    pd.testing.assert_frame_equal(after.drop(columns="pre_scare"),
                                  before.drop(columns="pre_scare"))
    assert "900 labels changed in 2 of 2" in capsys.readouterr().out

    blocks = datasets.load_zebra_group_escape(zebra_folder)
    # 1000 frames before and 700 after: 3 and 2 complete windows of 300
    assert blocks["PostStimulus"].tolist() == [0, 0, 0, 1, 1]
    assert blocks["Condition"].tolist() == ["pre-approach"] * 3 + ["post-approach"] * 2
    np.testing.assert_allclose(blocks["HeadingRadians"],
                               np.deg2rad([179.0] * 3 + [-90.0] * 2))

    files = {p: p.read_bytes() for p in zebra_folder.rglob("*.parquet")}
    label_tool.main([str(zebra_folder)])
    assert files == {p: p.read_bytes() for p in files}


def test_block_loader_warns_about_the_old_table(zebra_folder):
    n = datasets._MISLABELLED_ZEBRA_BLOCKS
    pd.DataFrame({"Condition": ["pre-approach"] * n, "PostStimulus": 0}).to_parquet(
        zebra_folder / "zebra_bearings_blocks.parquet", index=False)
    with pytest.warns(UserWarning, match=r"ensure_clone\(update=True\)"):
        datasets.load_zebra_group_escape(zebra_folder)
