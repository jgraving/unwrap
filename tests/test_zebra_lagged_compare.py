"""The paired lagged against same-step comparison of the zebra models."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))
lagged = pytest.importorskip("zebra_group_escape.lagged_mediators")

FULL = "+ neighbor alignment"


def _write(folder, window, name, elpd, k):
    tracks = [f"z{i}" for i in range(len(elpd))]
    code = lagged._code(name)
    for key, values in (("elpd_i", elpd), ("pareto_k", k)):
        pd.Series(values, index=tracks, name=name).to_csv(
            folder / f"loio_{key}_{window}_{code}.csv", index_label="Track")


def test_compare_is_paired_and_reports_high_k(tmp_path):
    _write(tmp_path, "5s", FULL, [-3.0, -5.0, -9.0], [0.1, 0.1, 0.9])
    _write(tmp_path, "5s_same_step", FULL, [-2.0, -3.0, -10.0], [0.1, 0.1, 0.2])
    row = lagged.compare(tmp_path, tmp_path, "5s").iloc[0]
    d = np.array([-1.0, -2.0, 1.0])
    assert row["delta_elpd"] == pytest.approx(d.sum())
    assert row["se"] == pytest.approx(np.sqrt(3) * d.std(ddof=1))
    assert row["zebras_better"] == 1
    assert row["pareto_k_above_0.7"] == "z2"
    assert row["delta_elpd_without"] == pytest.approx(-3.0)


def test_approach_only_uses_the_scores_of_the_window(tmp_path):
    _write(tmp_path, "5s", "Approach only", [-2.0, -2.0], [0.1, 0.1])
    _write(tmp_path, "5s_h", "Approach only", [-3.0, -4.0], [0.1, 0.1])
    assert lagged.compare(tmp_path, tmp_path, "5s_h").iloc[0]["delta_elpd"] == pytest.approx(-3.0)


def test_compare_refuses_different_zebras(tmp_path):
    _write(tmp_path, "5s", FULL, [-3.0, -5.0], [0.1, 0.1])
    _write(tmp_path, "5s_same_step", FULL, [-2.0, -3.0, -1.0], [0.1, 0.1, 0.1])
    with pytest.raises(ValueError):
        lagged.compare(tmp_path, tmp_path, "5s")
