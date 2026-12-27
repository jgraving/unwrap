"""Checks of the simulations in the normative and mechanistic example."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "notebooks"))

import normative_mechanistic_models as models  # noqa: E402
from unwrap.circular import wrap_pi  # noqa: E402
from unwrap.vonmises import (  # noqa: E402
    concentration_from_resultant_length,
    resultant_length_from_concentration,
)


def test_progress_per_step_is_the_mean_resultant_length():
    # A goal far away, so that its direction stays the same.
    target = np.array([0.0, 1e4], np.float32)
    path = models.simulate_paths(2.0, 0, np.zeros(2, np.float32), target, n_paths=400)
    progress = path[-1, :, 1].mean() / (300 * 0.15)
    assert progress == pytest.approx(resultant_length_from_concentration(2.0), abs=0.01)


def test_concentration_lookup_matches_the_package():
    kappa = np.array([1e-3, 0.5, 2.0, 8.0, 100.0])
    length = resultant_length_from_concentration(kappa)
    np.testing.assert_allclose(models.concentration_lookup(length),
                               concentration_from_resultant_length(length), rtol=1e-4)


def test_certainty_of_the_belief_matches_its_errors():
    visible = models.landmark_visible()
    cues = models.simulate_cues(3, n_runs=2000)
    table = models.certainty_table(cues, *models.circular_kalman(cues, visible), visible)
    certainty = table["Certainty of the belief, κ"]
    np.testing.assert_allclose(table["Concentration of the errors, κ"], certainty, rtol=0.2)
    assert certainty[35] < certainty[25] < certainty[15]


def test_ring_attractor_follows_the_filter():
    visible = models.landmark_visible()
    cues = models.simulate_cues(2026)
    mu, _ = models.circular_kalman(cues, visible)
    rates, vectors = models.ring_attractor(cues["self_motion"][0], cues["landmark"][0], visible)
    gap = np.abs(wrap_pi(np.arctan2(vectors[:, 1], vectors[:, 0]) - mu[0]))
    assert np.degrees(np.median(gap)) < 3
    assert rates.min() > 0


def test_spin_model_reaches_a_target_after_the_units_begin_to_inhibit_each_other():
    result = models.simulate_spin(1.0, seed=5, n_paths=3)
    assert (result["splits"] > result["kernel_zero"]).all()
    for path in result["paths"]:
        assert np.hypot(*(models.TARGETS - path[-1]).T).min() < 0.1


@pytest.mark.parametrize("kappa", [2.0, 8.0])
def test_mixture_has_two_peaks_above_the_threshold(kappa):
    def peaks(separation):
        d = models.goal_mixture(separation, kappa)
        return int(((d > np.roll(d, 1)) & (d >= np.roll(d, -1))).sum())

    threshold = models.two_peak_separation(kappa)
    assert peaks(threshold * 0.9) == 1
    assert peaks(threshold * 1.1) == 2


def test_fit_recovers_a_single_von_mises():
    mu, kappa = models.fit_von_mises(models.goal_mixture(0.0, 8.0))
    assert mu == pytest.approx(0, abs=1e-9)
    assert kappa == pytest.approx(8.0, rel=1e-6)
