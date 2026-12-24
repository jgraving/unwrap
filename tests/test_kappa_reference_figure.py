"""Numbers behind the paper figure drawn by notebooks/kappa_reference_figure.py."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

from unwrap.vonmises import vonmises_pdf

SCRIPT = Path(__file__).resolve().parents[1] / "notebooks" / "kappa_reference_figure.py"


@pytest.fixture(scope="module")
def figure():
    pytest.importorskip("matplotlib")
    spec = importlib.util.spec_from_file_location("kappa_reference_figure", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.N_DATASETS = 50_000
    return module


@pytest.mark.parametrize("kappa", [0.1, 0.64, 3, 100])
def test_normal_sd_matches_numerical_integration(figure, kappa):
    theta = np.linspace(-np.pi, np.pi, 200_001)
    p = vonmises_pdf(theta, 0.0, kappa)
    assert np.trapezoid(p, theta) == pytest.approx(1, abs=1e-8)
    sd = np.rad2deg(np.sqrt(np.trapezoid(theta**2 * p, theta)))
    assert figure.normal_sd(np.float64(kappa)) == pytest.approx(sd, abs=1e-3)


def test_caption_numbers(figure):
    numbers = figure.compute()
    gap = numbers["sd_gap"]
    assert (round(gap["kappa"], 2), round(gap["circular_sd"]), round(gap["normal_sd"])) == (
        0.64, 88, 83)
    assert round(numbers["kappa_at_circular_sd_90"], 2) == 0.61
    for row in numbers["reference"]:
        assert len(row["sample_degrees"]) == 20
        if row["kappa"]:
            # 10,000 draws put the simulated SD within about 1 degree
            assert row["normal_sd_simulated"] == pytest.approx(row["normal_sd_exact"], abs=1.5)
    # uniform headings: mean angles are uniform too, so 95% of them span 171 degrees
    assert numbers["reference"][0]["mean_angle_95_half_width"] == pytest.approx(171, abs=0.6)
