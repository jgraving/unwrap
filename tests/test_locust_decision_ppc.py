"""The posterior predictive checks of the locust direction choice, on known parameters."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

az = pytest.importorskip("arviz")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

from unwrap.vonmises import resultant_length_from_concentration  # noqa: E402

ppc = pytest.importorskip("locust_decision.ppc")
from locust_decision import plots  # noqa: E402

N_INDIVIDUALS, N_STEPS = 20, 40


def constant(value, *shape):
    value = np.asarray(value, float)
    return np.broadcast_to(value, (1, 300, *shape, *value.shape)).copy()


@pytest.fixture(scope="module")
def two_directions():
    """Two opposite directions with equal weights, the same for every locust."""
    mu, kappa, weight = [-np.pi / 2, np.pi / 2], [6.0, 6.0], [0.5, 0.5]
    trace = az.from_dict({"posterior": {
        "mu_pop_sorted": constant(mu), "mu_kappa_sorted": constant([200.0, 200.0]),
        "kappa_pop_sorted": constant(kappa), "kappa_sigma_sorted": constant([0.01, 0.01]),
        "weights_pop_sorted": constant(weight), "logit_sigma": constant(0.01),
        "mu_sorted": constant(mu, N_INDIVIDUALS), "kappa_sorted": constant(kappa, N_INDIVIDUALS),
        "weights_sorted": constant(weight, N_INDIVIDUALS)}})
    rng = np.random.default_rng(1)
    side = rng.integers(0, 2, N_INDIVIDUALS * N_STEPS)
    df = pd.DataFrame({"animal_id": np.repeat(np.arange(N_INDIVIDUALS), N_STEPS),
                       "direction": rng.vonmises(np.array(mu)[side], 6.0)})
    return trace, df


def one_direction(kappa_mu):
    return az.from_dict({"posterior": {
        "mu_pop": constant(0.0), "mu_kappa": constant(kappa_mu),
        "kappa_log_pop": constant(np.log(np.expm1(2.0))), "kappa_sigma": constant(0.01),
        "mu": constant(0.0, N_INDIVIDUALS), "kappa": constant(2.0, N_INDIVIDUALS)}})


def test_new_individuals_follow_the_population():
    mu, kappa, weights = ppc.new_individuals(one_direction(3.0), 500)
    assert mu.shape == kappa.shape == weights.shape == (300, 500, 1)
    length = np.abs(np.exp(1j * mu).mean())
    assert abs(length - resultant_length_from_concentration(3.0)) < 0.01
    np.testing.assert_allclose(kappa, 2.0, atol=0.06)


@pytest.mark.parametrize("check", [ppc.population_ppc, ppc.individual_ppc])
def test_the_model_of_the_data_passes_and_a_wrong_one_does_not(two_directions, check):
    trace, df = two_directions

    def inside(result):
        return ((result["observed"] >= result["lower"])
                & (result["observed"] <= result["upper"])).mean()

    assert inside(check(trace, df, n_draws=200)) > 0.75
    assert inside(check(one_direction(200.0), df, n_draws=200)) < 0.4


def test_the_figure_has_one_panel_per_individual(two_directions):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    trace, df = two_directions
    plots.plot_individual_ppc(trace, df, save=False)
    fig = plt.gcf()
    assert sum(ax.get_visible() for ax in fig.axes) == N_INDIVIDUALS
    plt.close(fig)
