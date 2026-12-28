"""The simulated headings and the design of ``simulation_recovery/scenarios.py``."""
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "paper_figures"), str(ROOT / "tools")]

from refit_locusts import EXPECTED_STEPS  # noqa: E402
from simulation_recovery import scenarios  # noqa: E402
from unwrap.vonmises import resultant_length_from_concentration  # noqa: E402


def test_the_design_has_the_reported_number_of_conditions():
    sizes = {name: len(design) for name, (_, design) in scenarios.STUDIES.items()}
    assert sizes == {"individual_directions": 8, "few_individuals": 16, "two_directions": 15,
                     "part_directed": 16, "correlated_steps": 10, "locust_directions": 8}


@pytest.mark.parametrize("truth, within, between",
                         [("neither", 0, 0), ("concentration", 0.64, 0), ("agreement", 0, 0.77)])
def test_simulated_locusts_have_the_design_of_the_study(truth, within, between):
    df, parameters = scenarios.simulate_locust_directions({"truth": truth, "steps": "independent"},
                                                          np.random.default_rng(1))
    assert (len(df), df["animal_id"].nunique()) == EXPECTED_STEPS["order-density"]
    quantities = scenarios.locust_quantities(parameters, df)
    assert quantities["within_change"] == pytest.approx(within, abs=0.005)
    assert quantities["between_change"] == pytest.approx(between, abs=0.005)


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


def test_wandering_headings_keep_their_von_mises_distribution_and_curve():
    rng = np.random.default_rng(1)
    for kappa in (0.5, 8.0):
        # the same drift (speed squared over damping), forgotten slowly or at once
        curved, rough = (scenarios.wandering_headings(
            np.full(1000, 1.0), np.full(1000, kappa), np.full(1000, 1.1 * np.sqrt(damping)),
            np.full(1000, damping), 60, rng) for damping in (2.0, 20.0))
        mean = np.mean(np.exp(1j * curved))
        assert abs(mean) == pytest.approx(resultant_length_from_concentration(kappa), abs=0.02)
        assert np.angle(mean) == pytest.approx(1.0, abs=0.04)
        turns = [np.sin(np.diff(np.unwrap(y, axis=1), axis=1)) for y in (curved, rough)]
        correlation = [np.corrcoef(t[:, 1:].ravel(), t[:, :-1].ravel())[0, 1] for t in turns]
        assert correlation[0] > correlation[1] + 0.1


@pytest.mark.parametrize("truth", ["neither", "both"])
def test_the_steps_of_the_simulated_locusts_are_correlated_like_the_data(truth):
    from unwrap.autocorrelation import Steps, heading_autocorrelation

    df, _ = scenarios.simulate_locust_directions({"truth": truth, "steps": "like the locusts"},
                                                 np.random.default_rng(1))
    steps = Steps(df["animal_id"].cat.codes.to_numpy())
    found = heading_autocorrelation(df["y"].to_numpy(), steps, lags=[1, 2, 3], n_boot=20)
    # the data: 0.51, 0.24 and 0.13 (``heading_autocorrelation.json`` and the same function)
    assert found["mean"].to_numpy() == pytest.approx([0.51, 0.24, 0.13], abs=0.05)


def test_the_simulated_locusts_look_as_concentrated_as_the_real_ones():
    df, _ = scenarios.simulate_locust_directions({"truth": "both", "steps": "like the locusts"},
                                                 np.random.default_rng(1))
    locusts = df.assign(x=np.cos(df["y"]), y=np.sin(df["y"])).groupby("animal_id", observed=True)
    means = locusts[["x", "y", "t_order"]].mean()
    observed = np.hypot(means["x"], means["y"]).groupby(means["t_order"].round(3)).mean()
    # the data, from the lowest to the highest order
    assert observed.to_numpy() == pytest.approx([0.43, 0.48, 0.56, 0.62, 0.73, 0.84], abs=0.06)
