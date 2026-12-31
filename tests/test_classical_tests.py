"""The simulated headings and the classical tests of the classical_tests example."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))
from classical_tests import classical, data  # noqa: E402


def heading(example):
    return data.load(example)["heading"].to_numpy()


def test_the_file_holds_the_simulated_headings():
    saved = pd.read_csv(data.PATH)
    simulated = data.simulate()
    assert list(saved["example"]) == list(simulated["example"])
    assert set(saved["example"]) == set(data.TRUTH)
    for column in ("individual", "group", "x", "heading"):
        np.testing.assert_allclose(saved[column].astype(float), simulated[column].astype(float),
                                   atol=1e-9)


def test_rotations_pair_the_headings_of_each_individual():
    rows = data.load("before_after").sample(frac=1, random_state=1)
    rotations = data.rotations(rows).set_index("individual")["rotation"]
    wide = rows.pivot(index="individual", columns="group", values="heading")
    np.testing.assert_allclose(np.exp(1j * (wide[0] + rotations)), np.exp(1j * wide[1]))


def test_results_equal_other_implementations():
    """Reference values from pingouin 0.7.0 (circ_rayleigh, circ_vtest, circ_corrcl,
    circ_corrcc), which follows CircStat."""
    z, p = classical.rayleigh_test(heading("one_group"))
    np.testing.assert_allclose([z, p], [10.225720606619484, 1.5714891086889303e-05])
    y = heading("expected_direction")
    v, p = classical.v_test(y)
    np.testing.assert_allclose([v * len(y), p], [17.490486113236482, 3.150574884980273e-06])
    rows = data.load("continuous_predictor")
    np.testing.assert_allclose(
        classical.circular_linear_correlation(rows["heading"], rows["x"]),
        [0.7338233170569619, 2.102216473814968e-05])
    rows = data.load("second_direction")
    np.testing.assert_allclose(
        classical.circular_circular_correlation(rows["heading"], rows["x"]),
        [0.700315511646237, 3.371268922891673e-06])


@pytest.mark.parametrize("test", [classical.watson_williams_test, classical.wallraff_test,
                                  classical.watson_u2_test])
def test_p_values_are_uniform_when_the_groups_are_equal(test):
    rng = np.random.default_rng(1)
    p = [test(*rng.vonmises(3.0, 3.0, (2, 30)))[1] for _ in range(400)]
    assert stats.kstest(p, "uniform").pvalue > 0.001


def test_the_tests_do_not_depend_on_the_zero_direction():
    a, b = (heading("two_directions")[data.load("two_directions")["group"] == g] for g in (0, 1))
    for test in (classical.watson_williams_test, classical.wallraff_test, classical.watson_u2_test):
        np.testing.assert_allclose(test(a, b), test(a + 2.0, b + 2.0), rtol=1e-6)


def test_hotelling_test_of_centered_vectors():
    rng = np.random.default_rng(2)
    vectors = rng.normal(size=20) + 1j * rng.normal(size=20)
    assert classical.hotelling_test(vectors - vectors.mean())[1] == pytest.approx(1)
    assert classical.hotelling_test(vectors + 3)[1] < 0.001


def test_mean_direction_interval_covers_the_mean():
    rng = np.random.default_rng(3)
    inside = 0
    for _ in range(500):
        _, low, high = classical.mean_direction_interval(rng.vonmises(0, 2.0, 40))
        inside += low < 0 < high
    assert 0.85 < inside / 500 < 0.95


def test_rao_spacing_statistic():
    even = np.linspace(0, 2 * np.pi, 12, endpoint=False)
    assert classical.rao_spacing_test(even, simulations=50)[0] == pytest.approx(0, abs=1e-9)
    assert classical.rao_spacing_test(np.zeros(12), simulations=50)[0] == pytest.approx(330)
