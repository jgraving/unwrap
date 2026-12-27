"""Tests for the zebra maps.

Everything runs on synthetic fixtures: a fake ``zebra_bearings`` data
directory (tiny mosaic tiles + posture parquets) and hand-built
step tables, so no ``unwrap-data`` checkout is needed. Covers the two
map loaders in ``unwrap.datasets`` (tile stitching, window slicing,
downsampling; posture split loading) and the maps of the steps in
``zebra_group_escape.plots``.
"""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
from PIL import Image

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "notebooks"))

from unwrap.datasets import (  # noqa: E402
    load_zebra_group_escape_mosaic, load_zebra_group_escape_postures)
from zebra_group_escape import data, plots  # noqa: E402


# ---------------------------------------------------------------------------
# synthetic zebra_bearings tree
# ---------------------------------------------------------------------------

# mosaic: 10 cols x 4 rows px, pixel size 1 m, extent (0,10) x (0,4);
# pixel value encodes its (row, col) so slicing can be verified exactly.
N_ROWS, N_COLS, PIXEL_SIZE = 4, 10, 1.0
EXTENT = {"left": 0.0, "right": 10.0, "bottom": 0.0, "top": 4.0}
IMG = np.zeros((N_ROWS, N_COLS, 4), dtype=np.uint8)


def _fill():
    for r in range(N_ROWS):
        for c in range(N_COLS):
            IMG[r, c] = (r, c, (r * 10 + c) % 256, 255)


_fill()


@pytest.fixture()
def data_tree(tmp_path):
    zebra = tmp_path / "zebra_bearings"
    mos = zebra / "mosaic"
    mos.mkdir(parents=True)
    tiles = []
    for i, (r0, nrows) in enumerate([(0, 2), (2, 2)]):
        name = f"tile_{i:03d}.png"
        Image.fromarray(IMG[r0:r0 + nrows], mode="RGBA").save(mos / name)
        tiles.append({"file": name, "row0": r0, "nrows": nrows, "bytes": 0})
    (mos / "manifest.json").write_text(json.dumps({
        "format": "zebra-mosaic-tiles-v1",
        "crs": {"epsg": 32637, "wkt": ""},
        "pixel_size_m": PIXEL_SIZE,
        "extent": EXTENT,
        "n_rows": N_ROWS,
        "n_cols": N_COLS,
        "dtype": "uint8",
        "bands": ["R", "G", "B", "A"],
        "tiles": tiles,
    }))

    pos_dir = zebra / "postures"
    pos_dir.mkdir()
    frames = np.arange(10)
    for t in range(3):
        df = pd.DataFrame({
            "frame": frames,
            "track_number": f"observationT-{t}",
            "kp0_x": 1.0 * t + frames,
            "kp0_y": np.full(10, 2.0),
            "kp1_x": np.full(10, np.nan),
            "kp1_y": np.full(10, np.nan),
        })
        df.to_parquet(pos_dir / f"observationT-{t}.parquet", index=False)
    return zebra


# ---------------------------------------------------------------------------
# load_zebra_group_escape_mosaic
# ---------------------------------------------------------------------------

def test_mosaic_full_stitch(data_tree):
    img, extent = load_zebra_group_escape_mosaic(data_tree)
    assert img.shape == (N_ROWS, N_COLS, 4)
    assert img.dtype == np.uint8
    assert extent == (EXTENT["left"], EXTENT["right"], EXTENT["bottom"], EXTENT["top"])
    assert np.array_equal(img, IMG)


def test_mosaic_window_slices_exact_rows_and_cols(data_tree):
    # columns 2..5, rows 1..2 (y 1..3 with top=4, pixel size 1)
    img, extent = load_zebra_group_escape_mosaic(data_tree, xlim=(2.0, 6.0), ylim=(1.0, 3.0))
    assert img.shape == (2, 4, 4)
    assert np.array_equal(img, IMG[1:3, 2:6])
    assert extent == (2.0, 6.0, 1.0, 3.0)


def test_mosaic_window_never_reads_outside_tiles(data_tree):
    # y 0..1.5 is pixel-aligned to rows 2..3 (row 2 covers y 1..2); extent
    # reports the pixel-aligned window, which may slightly exceed the request
    img, extent = load_zebra_group_escape_mosaic(data_tree, ylim=(0.0, 1.5))
    assert np.array_equal(img, IMG[2:4])
    assert extent == (0.0, 10.0, 0.0, 2.0)


def test_mosaic_downsample_keeps_extent(data_tree):
    img, extent = load_zebra_group_escape_mosaic(data_tree, max_side_px=5)
    assert max(img.shape[:2]) <= 5
    assert extent == (EXTENT["left"], EXTENT["right"], EXTENT["bottom"], EXTENT["top"])


def test_mosaic_window_outside_crop_errors(data_tree):
    with pytest.raises(ValueError, match="outside"):
        load_zebra_group_escape_mosaic(data_tree, xlim=(200.0, 300.0))


# ---------------------------------------------------------------------------
# load_zebra_group_escape_postures
# ---------------------------------------------------------------------------

def test_postures_tracks_filter_and_nan_preserved(data_tree):
    df = load_zebra_group_escape_postures(data_tree, observation="observationT", tracks=[0, 2])
    assert set(df["track_number"].unique()) == {"observationT-0", "observationT-2"}
    assert len(df) == 20
    assert df["kp1_x"].isna().all()
    got = df[df["track_number"] == "observationT-2"]
    assert np.allclose(got["kp0_x"], 2.0 + np.arange(10))


def test_postures_all_tracks(data_tree):
    df = load_zebra_group_escape_postures(data_tree, observation="observationT")
    assert df["track_number"].nunique() == 3


def test_postures_missing_observation_errors(data_tree):
    with pytest.raises(FileNotFoundError):
        load_zebra_group_escape_postures(data_tree, observation="observationZZZ")


# ---------------------------------------------------------------------------
# maps of the steps
# ---------------------------------------------------------------------------

def _steps(observation="observation066"):
    """Two zebras with 5 m steps: the focal one east then north, with the
    approach before its last step; the other one two steps south."""
    focal = data.FOCAL_INDIVIDUALS[observation]
    return pd.DataFrame({
        "Observation": observation,
        "Track": [focal] * 3 + [f"{observation}-99"] * 2,
        "X": [5.0, 10.0, 10.0, 20.0, 20.0],
        "Y": [0.0, 0.0, 5.0, 15.0, 10.0],
        "Heading": [np.pi / 2, np.pi / 2, 0.0, np.pi, np.pi],
        "Approach": [0, 0, 1, 0, 1],
    })


def test_step_ends_go_one_step_back_along_the_heading():
    start, end = plots.step_ends(_steps())
    assert np.allclose(start, [[0, 0], [5, 0], [10, 0], [20, 20], [20, 15]])
    assert np.allclose(end[:3], [[5, 0], [10, 0], [10, 5]])


def test_draw_step_map_arrows_for_the_focal_zebra_and_lines_for_the_others():
    from matplotlib.collections import LineCollection
    from matplotlib.colors import to_rgba
    from matplotlib.patches import FancyArrowPatch
    steps = _steps()
    fig, ax = plt.subplots()
    try:
        plots.draw_step_map(ax, steps, steps["Track"][0])
        arrows = [p for p in ax.patches if isinstance(p, FancyArrowPatch)]
        assert [a.get_facecolor() for a in arrows] == [
            to_rgba(c) for c in (plots.PRE_COLOR, plots.PRE_COLOR, plots.POST_COLOR)]
        lines, = [c for c in ax.collections if isinstance(c, LineCollection)]
        assert np.allclose(lines.get_segments(), [[[20, 20], [20, 15]], [[20, 15], [20, 10]]])
    finally:
        plt.close(fig)


@pytest.mark.parametrize("observation", data.OBSERVATIONS)
def test_plot_step_map_draws_every_flight(observation):
    image = dict(img=IMG, extent=(0, 10, 0, 4)) if observation == "observation088" else {}
    fig = plots.plot_step_map(_steps(observation), observation, save=False, **image)
    try:
        ax, = fig.axes
        assert ax.get_title() == f"Flight {observation[-3:]}"
        assert len(ax.images) == len(image) // 2
        assert ax.get_legend() is not None
    finally:
        plt.close(fig)
