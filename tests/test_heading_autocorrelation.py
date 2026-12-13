"""Unit tests of the serial-dependence helpers (no data, no fits)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

from heading_autocorrelation import data, posthoc  # noqa: E402


def _table(pos_by_run, heading="y"):
    rows = []
    for run, positions in enumerate(pos_by_run):
        for p in positions:
            rows.append({"animal": f"a{run // 2}", "run": run, "pos": p})
    df = pd.DataFrame(rows)
    df[heading] = 0.0
    return df


def test_lag_pairs_stay_within_runs_and_skip_gaps():
    df = _table([[0, 1, 2, 4], [0, 1]])
    i, j = data.lag_pairs(df, 1)
    pairs = set(zip(i.tolist(), j.tolist()))
    # run 0: 0-1, 1-2 (2-4 is a gap); run 1: 0-1; never across runs
    assert pairs == {(0, 1), (1, 2), (4, 5)}
    i2, j2 = data.lag_pairs(df, 2)
    assert set(zip(i2.tolist(), j2.tolist())) == {(0, 2), (2, 3)}


def test_thin_keeps_every_kth_position_of_each_run():
    df = _table([[0, 1, 2, 3, 4], [0, 1, 2]])
    assert data.thin(df, 2)["pos"].tolist() == [0, 2, 4, 0, 2]
    assert data.thin(df, 2, 1)["pos"].tolist() == [1, 3, 1]
    assert data.thin(df, 3)["pos"].tolist() == [0, 3, 0]


def test_mean_resultant_matches_bessel_ratio():
    from scipy.special import i0, i1

    k = np.array([0.0, 0.5, 2.0, 30.0])
    assert np.allclose(posthoc.mean_resultant(k), i1(k) / i0(k))
    assert np.isfinite(posthoc.mean_resultant(1e4))


def test_heading_acf_near_zero_for_independent_headings(monkeypatch):
    rng = np.random.default_rng(0)
    n_animals, n_steps = 40, 200
    df = pd.DataFrame({
        "animal": np.repeat(np.arange(n_animals), n_steps),
        "run": np.repeat(np.arange(n_animals), n_steps),
        "pos": np.tile(np.arange(n_steps), n_animals),
        "y": rng.vonmises(0.5, 2.0, n_animals * n_steps),
    })
    res = posthoc.heading_acf("locust_alignment", df, lags=[1, 2], n_boot=50)
    assert np.all(np.abs(res["mean"]) < 0.05)
    assert np.all(res["lo"] <= res["mean"]) and np.all(res["mean"] <= res["hi"])


def test_heading_acf_detects_an_ar1_heading():
    rng = np.random.default_rng(1)
    n_animals, n_steps, phi = 30, 300, 0.7
    ys = []
    for _ in range(n_animals):
        x = np.zeros(n_steps)
        for t in range(1, n_steps):
            x[t] = phi * x[t - 1] + rng.normal(0, 0.3)
        ys.append(x)
    df = pd.DataFrame({
        "animal": np.repeat(np.arange(n_animals), n_steps),
        "run": np.repeat(np.arange(n_animals), n_steps),
        "pos": np.tile(np.arange(n_steps), n_animals),
        "y": np.concatenate(ys),
    })
    res = posthoc.heading_acf("locust_alignment", df, lags=[1, 2], n_boot=50)
    assert res["mean"].iloc[0] == pytest.approx(phi, abs=0.08)
    assert res["mean"].iloc[1] == pytest.approx(phi ** 2, abs=0.08)


def test_se_by_animal_is_the_step_se_for_one_step_per_animal():
    rng = np.random.default_rng(2)
    a, b = rng.normal(size=500), rng.normal(size=500)
    out = posthoc.se_by_animal(a, b, np.arange(500))
    assert out["se_animal"] == pytest.approx(out["se_step"])
    assert out["delta_elpd"] == pytest.approx(float((a - b).sum()))


def test_design_effect():
    assert posthoc.design_effect([0.0, 0.0]) == (1.0, 1.0)
    d, f = posthoc.design_effect([0.43, 0.22, 0.11, 0.05])
    assert d == pytest.approx(2.62) and f == pytest.approx(np.sqrt(2.62))
