"""The classical tests used for the beetle comparison table."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "notebooks"))
import beetles_classical_tests as classical


@pytest.fixture
def samples():
    rng = np.random.default_rng(0)
    return rng.vonmises(0.5, 3.0, 40), rng.vonmises(1.4, 3.0, 35)


def test_rayleigh_matches_closed_form_statistic(samples):
    a, _ = samples
    result = classical.rayleigh_test(a)
    R = np.hypot(np.cos(a).sum(), np.sin(a).sum())
    assert result["z"] == pytest.approx(R**2 / a.size)
    assert result["p"] < 1e-6
    uniform = np.linspace(0, 2 * np.pi, 24, endpoint=False)
    assert classical.rayleigh_test(uniform)["p"] == pytest.approx(1.0)


def test_v_test_depends_on_the_target_direction(samples):
    a, _ = samples
    toward = classical.v_test(a, 0.5)
    away = classical.v_test(a, 0.5 + np.pi)
    assert toward["p"] < 1e-6
    assert away["u"] == pytest.approx(-toward["u"])
    assert away["p"] > 0.99


def test_watson_williams_detects_a_shift_and_not_a_rotation_of_both(samples):
    a, b = samples
    shifted = classical.watson_williams_test(a, b)
    same = classical.watson_williams_test(a, a + 0.0)
    assert shifted["p"] < 1e-4
    assert same["F"] == pytest.approx(0.0, abs=1e-9)
    rotated = classical.watson_williams_test(a + 2.0, b + 2.0)
    assert rotated["F"] == pytest.approx(shifted["F"])


def test_wallraff_compares_dispersion_and_ignores_mean_direction():
    rng = np.random.default_rng(1)
    tight, loose = rng.vonmises(0.0, 8.0, 40), rng.vonmises(2.0, 0.8, 40)
    assert classical.wallraff_test(tight, loose)["p"] < 1e-4
    assert classical.wallraff_test(tight, tight + 2.0)["p"] == pytest.approx(1.0)


def test_classical_tests_report_both_levels():
    rng = np.random.default_rng(2)
    rows = [
        {"Light": light, "Individual": str(i), "HeadingRadians": h}
        for light, spread in ((0, 0.3), (1, 6.0))
        for i, centre in enumerate(rng.vonmises(1.0, spread, 8))
        for h in rng.vonmises(centre, 6.0, 10)
    ]
    df = pd.DataFrame(rows)
    df["Individual"] = df["Individual"].astype("category")
    out = classical.classical_tests(df, direction=1.0)
    assert out["on"]["pooled"]["rayleigh"]["n"] == 80
    assert out["on"]["beetle_means"]["rayleigh"]["n"] == 8
    assert set(out["on_vs_off"]) == {"pooled", "beetle_means"}
