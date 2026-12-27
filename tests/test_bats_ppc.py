"""Posterior predictive checks of the bat mixture: the bats that are simulated and the
densities that are compared."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from numpy.testing import assert_allclose

pytest.importorskip("arviz")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

import xarray as xr

from bat_homing import ppc
from unwrap.vonmises import vonmises_kde

N_BATS, N_STEPS = 8, 60


class Fit:
    """A posterior in the variables of the Bambi mixture: directed control bats
    (kappa about 4) and treated bats turned by 90 degrees."""

    def __init__(self, n=200):
        rng = np.random.default_rng(1)
        one = lambda x: (("chain", "draw"), np.full((1, n), x))
        bats = lambda sd: (("chain", "draw", "tag"), rng.normal(0, sd, (1, n, N_BATS)))
        self.posterior = xr.Dataset({
            "Intercept": one(0.0), "kappa_Intercept": one(4.0), "w_Intercept": one(4.0),
            "treatment": (("chain", "draw", "level"), np.full((1, n, 1), np.pi / 2)),
            "1|tag": bats(0.01), "kappa_1|tag": bats(0.01), "w_1|tag": bats(0.01),
            "1|tag_kappa": one(400.0), "kappa_1|tag_sigma": one(0.1), "w_1|tag_sigma": one(0.1)})


@pytest.fixture
def table():
    rng = np.random.default_rng(2)
    tag = np.repeat(np.arange(N_BATS), N_STEPS)
    treatment = np.where(tag < N_BATS // 2, 1, 2)
    return pd.DataFrame({
        "tag": tag, "treatment": pd.Categorical(treatment),
        "treatmentName": np.where(treatment == 1, "control", "eye cover"),
        "HeadingRadians": rng.vonmises(np.where(treatment == 1, 0, np.pi / 2), 4)})


def test_binned_density_matches_the_kernel_density():
    y = np.random.default_rng(0).vonmises(3.0, 2, 200)
    angles = np.linspace(-np.pi, np.pi, 91)
    assert_allclose(ppc.binned_kde(y, angles, 30)[0], vonmises_kde(y, angles, 30), atol=2e-3)


def test_new_bats_have_the_direction_of_their_treatment():
    mu, kappa, weight = ppc.new_individuals(Fit(), np.array([0, 0, 1]), n_draws=100)
    assert mu.shape == kappa.shape == weight.shape == (100, 3)
    assert_allclose(mu.mean(axis=0), [0, 0, np.pi / 2], atol=0.05)
    assert np.ptp(mu[:, 0] - mu[:, 1]) > 0          # every bat has its own direction


def test_checks_contain_data_from_the_model_and_not_other_data(table):
    for result in (ppc.population_ppc(Fit(), table)["treatments"],
                   ppc.individual_ppc(Fit(), table)["individuals"]):
        assert np.mean([check["inside"] for check in result]) > 0.75
    reverse = table.assign(HeadingRadians=table["HeadingRadians"] + np.pi)
    wrong = ppc.population_ppc(Fit(), reverse)["treatments"]
    assert np.mean([check["inside"] for check in wrong]) < 0.5
