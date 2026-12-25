"""The paired lagged against same-step comparison of the zebra models, and its merged tables."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))
lagged = pytest.importorskip("zebra_group_escape.checks.lagged_predictors")

FULL = "+ neighbor alignment"


def _write(folder, window, name, elpd, k):
    tracks = [f"z{i}" for i in range(len(elpd))]
    code = lagged.cache_code(name)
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


def test_collect_keeps_every_value(tmp_path):
    scores, out = tmp_path / "scores", tmp_path / "out"
    scores.mkdir()
    elpd = {"5s": [-3.123456789012345, -5.0], "5s_h": [-4.0, -6.0], "5s_same_step": [-2.0, -3.0]}
    for window, values in elpd.items():
        _write(scores, window, FULL, values, [0.1, 0.9])
        (scores / f"gate_{window}_{lagged.cache_code(FULL)}.json").write_text(
            json.dumps({"divergences": 0, "max_r_hat": 1.0012345678901234,
                        "model": FULL, "window": window}))
    for window in ("5s", "5s_h"):
        lagged.compare(scores, scores, window)
    lagged.collect(scores, out)

    table = pd.read_csv(out / "loio_by_zebra.csv", converters={"elpd_i": float})
    keys = list(lagged.WINDOW_KEYS)
    for window, values in elpd.items():
        rows = table[(table[keys] == list(lagged.window_key(window))).all(axis=1)]
        assert list(rows["elpd_i"]) == values
    gates = pd.read_csv(out / "gates.csv", converters={"max_r_hat": float})
    assert len(gates) == 3 and set(gates["max_r_hat"]) == {1.0012345678901234}
    versus = json.loads((out / "lagged_vs_same_step.json").read_text())
    assert [(r["window"], r["neighbor_direction"]) for r in versus] == [
        ("5s", "same_step"), ("5s", "lagged")]
    assert versus[0]["pareto_k_above_0.7"] == ["z1"]
    # the comparison is the same from the merged scores
    again = lagged.compare(out, out, "5s").iloc[0]
    assert again["delta_elpd"] == versus[0]["delta_elpd"]
