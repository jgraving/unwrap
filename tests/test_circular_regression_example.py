"""Offline checks of the calculations of the regression tutorial."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parents[1] / "notebooks"))
import circular_regression_posthoc as posthoc  # noqa: E402

from unwrap.vonmises import vonmises_kde, vonmises_pdf  # noqa: E402


def test_estimates_table_uses_the_unit_of_each_kind():
    rng = np.random.default_rng(0)
    # Directions on both sides of the seam have a mean near 180 degrees.
    direction = np.pi + 0.01 * rng.standard_normal(4000)
    direction = np.angle(np.exp(1j * direction))
    out = posthoc.estimates_table([
        ("direction", direction, np.pi, "direction", "a"),
        ("turn", 2 * np.pi + 0.01 * rng.standard_normal(4000), 2 * np.pi, "turn", "b"),
        ("number", 1 + 0.01 * rng.standard_normal(4000), None, "number", "c"),
    ])
    estimate = out["Estimate [90% HDI]"]
    assert estimate["direction"].lstrip("\u2212").startswith("180°")
    assert estimate["turn"].startswith("360°")
    assert estimate["number"].startswith("1.00 [0.98, 1.0")
    assert out.loc["number", "True value"] == "changes with the cue"


def test_predictive_density_averages_over_draws():
    theta = np.linspace(-np.pi, np.pi, 181)
    mu, kappa = np.array([0.0, 1.0]), np.array([1.0, 3.0])
    mean, low, high = posthoc.predictive_density(theta, mu, kappa)
    expected = (vonmises_pdf(theta, 0.0, 1.0) + vonmises_pdf(theta, 1.0, 3.0)) / 2
    np.testing.assert_allclose(mean, expected)
    assert np.all(low <= high)
    assert np.isclose(np.trapezoid(mean, theta), 1, atol=1e-6)


def test_smoothed_predictive_density_matches_the_kernel_density_of_headings():
    theta = np.linspace(-np.pi, np.pi, 181)
    headings = np.random.default_rng(1).vonmises(1.0, 6.0, 40_000)
    mean, _, _ = posthoc.predictive_density(theta, np.full(3, 1.0), np.full(3, 6.0), kernel=15.0)
    np.testing.assert_allclose(mean, vonmises_kde(headings, theta, 15.0), atol=0.01)
    assert np.isclose(np.trapezoid(mean, theta), 1, atol=1e-6)


def test_replicated_vectors_keep_the_direction_and_spread_of_each_cue():
    mu = np.tile([0.0, 2.0], (500, 1))
    kappa = np.tile([0.1, 20.0], (500, 1))
    vectors = posthoc.replicated_vectors(mu, kappa, 200, n_replicates=50)
    assert vectors.shape == (50, 2)
    assert np.abs(np.angle(vectors[:, 1]) - 2).max() < 0.1
    assert np.abs(vectors[:, 0]).mean() < 0.2 < 0.9 < np.abs(vectors[:, 1]).mean()


def test_observed_table_has_one_row_per_cue_strength():
    data = pd.DataFrame({"x": [0, 0, 1, 1], "y": [0.0, 0.0, 0.0, np.pi]})
    out = posthoc.observed_table(data)
    assert list(out["Animals"]) == [2, 2]
    assert list(out["Mean resultant length"]) == [1.0, 0.0]
