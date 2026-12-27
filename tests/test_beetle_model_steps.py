"""The tables and predictions of the four models on the beetle page."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

from beetle_light_pollution import data, posthoc  # noqa: E402

THETA = np.linspace(-np.pi, np.pi, 180, endpoint=False)
KAPPA = {"kappa_Intercept": 5.0, "kappa_1|Individual_sigma": 0.5}
KAPPA_LIGHT = {**KAPPA, "kappa_Light": 1.0, "kappa_Light|Individual_sigma": 0.5}
MODELS = {
    "none": {"Intercept": 3.0, "1|Individual_kappa": 10.0, **KAPPA},
    "turn": {"Intercept": 1.0, "Light": 2.0, "1|Individual_kappa": 5.0,
             "Light|Individual_kappa": 5.0, **KAPPA_LIGHT},
    "per_treatment": {"Intercept": 1.0, "Light": 2.0, "off|Individual_kappa": 2.0,
                      "on|Individual_kappa": 15.0, "off|Individual": None, **KAPPA_LIGHT},
    "light_on": {"on": 3.0, "on|Individual_kappa": 15.0, "off:Individual": None, **KAPPA_LIGHT},
}


def posterior(name):
    """Ten draws around the values of a model; ``None`` is a value per beetle."""
    rng = np.random.default_rng(1)
    return xr.Dataset({key: (("chain", "draw", "Individual"), np.zeros((2, 5, 10)))
                       if value is None else
                       (("chain", "draw"), value + 0.01 * rng.standard_normal((2, 5)))
                       for key, value in MODELS[name].items()})


@pytest.mark.parametrize("name", MODELS)
def test_new_individual_density_is_a_density_around_the_mean_direction(name):
    density = posthoc.new_individual_density(posterior(name), THETA, n_individuals=400)
    assert density.shape == (2, 10, THETA.size)
    np.testing.assert_allclose(density.mean(axis=2) * 2 * np.pi, 1, atol=1e-6)
    centre = np.angle((density.mean(axis=1) * np.exp(1j * THETA)).sum(axis=1))
    np.testing.assert_allclose(centre[1], 3.0, atol=0.15)
    if name == "none":
        np.testing.assert_array_equal(density[0], density[1])
    elif name == "light_on":
        np.testing.assert_allclose(density[0], 1 / (2 * np.pi))
    else:
        np.testing.assert_allclose(centre[0], 1.0, atol=0.2)


def test_turns_make_the_light_on_directions_more_variable():
    turn = posthoc.new_individual_density(posterior("turn"), THETA).mean(axis=1)
    assert turn[1].max() < turn[0].max()


@pytest.mark.parametrize("name,rows", [("none", 4), ("turn", 8), ("per_treatment", 8),
                                       ("light_on", 6)])
def test_population_table_has_a_row_per_parameter(name, rows):
    class Fit:
        pass

    fit = Fit()
    fit.posterior = posterior(name)
    table = posthoc.population_table(fit)
    assert len(table) == rows and table.index.is_unique
    label = "both conditions" if name == "none" else "light on"
    assert table.loc[f"Mean direction of the population, {label}", "Mean"] == "172°"


def test_observed_table_measures_both_levels():
    df = pd.DataFrame({
        "Light": np.repeat([0, 1], 8),
        "Individual": pd.Categorical(np.tile(np.repeat(["1", "2"], 4), 2)),
        "HeadingRadians": np.r_[np.zeros(4), np.full(4, np.pi), np.full(8, 0.5)]})
    table = data.observed_table(df)
    np.testing.assert_allclose(table["within individuals: median"], 1)
    np.testing.assert_allclose(table["between individuals"], [0, 1], atol=1e-12)
    assert table["bearings"].tolist() == [8, 8]
