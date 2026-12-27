"""The simulated headings and the design of ``simulation_recovery/scenarios.py``."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

from simulation_recovery import scenarios  # noqa: E402
from unwrap.vonmises import resultant_length_from_concentration  # noqa: E402


def test_the_design_has_the_reported_number_of_conditions():
    sizes = {name: len(design) for name, (_, design) in scenarios.STUDIES.items()}
    assert sizes == {"individual_directions": 8, "few_individuals": 16, "two_directions": 15,
                     "part_directed": 16, "correlated_steps": 10}


@pytest.mark.parametrize("rho", [0.0, 0.8])
def test_correlated_headings_keep_their_von_mises_distribution(rho):
    rng = np.random.default_rng(1)
    y = scenarios.correlated_headings(1.0, np.full((400, 200), 2.0), rho, rng)
    mean = np.mean(np.exp(1j * y))
    assert abs(mean) == pytest.approx(resultant_length_from_concentration(2.0), abs=0.01)
    assert np.angle(mean) == pytest.approx(1.0, abs=0.02)
    residual = np.exp(1j * y) - mean
    correlation = (np.mean((residual[:, 1:] * residual[:, :-1].conj()).real)
                   / np.mean(np.abs(residual) ** 2))
    expected = {0.0: 0.0, 0.8: 0.73}[rho]
    assert correlation == pytest.approx(expected, abs=0.04)
