"""The directedness of each bat over the distance to its destination
(``bat_homing.directedness.individual_curves``), and that the R version of the
notebook gives the same curves.

The module skips when the imports of ``bat_homing.posthoc`` are absent.
"""
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("arviz")
pytest.importorskip("joblib")
pytest.importorskip("tqdm")
pytest.importorskip("matplotlib")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "notebooks"))
from bat_homing import posthoc  # noqa: E402


def steps_table(distances, treatment=1):
    """One row per step of each bat, given its distances (m)."""
    return pd.concat([
        pd.DataFrame({"tag": tag, "treatment": treatment, "dist_to_dest_grad_m": np.asarray(d, float)})
        for tag, d in distances.items()], ignore_index=True)


def test_steps_in_a_bin_are_averaged_in_each_draw():
    """Steps that fly past the same distance twice count together."""
    steps = steps_table({"a": [30, 20, 10, 20, 30]})
    directedness = np.array([[.2, .2, .2, .8, .8], [.4, .4, .4, .6, .8]])
    curves = posthoc.individual_curves(steps, directedness, bin_width=10)
    assert curves["distance"].tolist() == [10, 20, 30]
    np.testing.assert_allclose(curves["mean"], [.3, .5, .55])
    np.testing.assert_allclose(curves["low"], [.2, .5, .5])
    np.testing.assert_allclose(curves["high"], [.4, .5, .6])


def test_a_bin_without_steps_is_a_gap():
    """Neighboring bins are not joined over a stretch without steps, and a curve
    ends with the steps of the bat."""
    steps = steps_table({"a": [3000, 2600, 700, 100], "b": [1200, 900]})
    curves = posthoc.individual_curves(steps, np.full((8, len(steps)), .6), bin_width=500)
    a, b = (curves[curves["tag"] == tag].set_index("distance")["mean"] for tag in "ab")
    assert a.index.tolist() == [0, 500, 1000, 1500, 2000, 2500, 3000]
    assert a[a.isna()].index.tolist() == [1000, 1500, 2000]
    assert b.index.tolist() == [500, 1000] and b.notna().all()


def test_steps_without_a_distance_or_heading_are_left_out():
    steps = steps_table({"a": [10, np.nan, 20], "b": [10, 20, 30]})
    directedness = np.tile([.1, .9, .3, .5, np.nan, .7], (4, 1))
    curves = posthoc.individual_curves(steps, directedness, bin_width=10)
    np.testing.assert_allclose(curves["mean"], [.1, .3, .5, np.nan, .7])


def r_function(source, name):
    """The text of a function that starts at the beginning of a line."""
    start = source.index(f"\n{name} <- function") + 1
    return source[start:source.index("\n}\n", start) + 3]


def test_the_r_notebook_gives_the_same_curves(tmp_path):
    rscript = shutil.which("Rscript")
    if rscript is None:
        pytest.skip("Rscript not available")
    rng = np.random.default_rng(9)
    steps = pd.concat([
        steps_table({"1": 60 * np.arange(60, 0, -1) + rng.normal(0, 15, 60),
                     "2": np.r_[np.linspace(4000, 3000, 20), np.linspace(900, 0, 25)]}, treatment=1),
        steps_table({"3": 60 * np.arange(50, 0, -1) + rng.normal(0, 15, 50)}, treatment=2),
    ], ignore_index=True)
    directedness = rng.uniform(size=(200, len(steps)))
    steps.to_csv(tmp_path / "steps.csv", index=False)
    np.savetxt(tmp_path / "directedness.txt", directedness.T)
    source = (ROOT / "notebooks_r" / "bat_homing" / "posthoc.R").read_text()
    (tmp_path / "run.R").write_text(
        (ROOT / "R" / "intervals.R").read_text() + r_function(source, "individual_curves") + """
steps <- read.csv("steps.csv")
directedness <- unname(as.matrix(read.table("directedness.txt")))
write.csv(individual_curves(steps, directedness), "curves.csv", row.names = FALSE)
""")
    result = subprocess.run([rscript, "run.R"], cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    in_r = pd.read_csv(tmp_path / "curves.csv")
    in_python = posthoc.individual_curves(steps, directedness)
    assert in_python["mean"].isna().any()
    assert in_r["tag"].astype(str).tolist() == in_python["tag"].tolist()
    for column in ("treatment", "distance", "mean", "low", "high"):
        np.testing.assert_allclose(in_r[column], in_python[column], atol=1e-8, err_msg=column)
