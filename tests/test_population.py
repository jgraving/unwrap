"""Predictions for simulated groups against direct simulation from known parameters."""
import bambi as bmb
import numpy as np
import pandas as pd
import pytest
import xarray as xr
from numpy.testing import assert_allclose
from scipy.stats import vonmises

from unwrap.families import VonMisesUniform
from unwrap.link.bambi import LINKS
from unwrap.population import SimulatedGroups

INTERCEPT, SLOPE, K0, K_TREATED, K_X = 0.4, 0.8, 1.5, -0.7, 0.3
DIRECTION_KAPPA, SD0, SD_X = 8.0, 0.6, 0.4


def data(n=60):
    rng = np.random.default_rng(0)
    return pd.DataFrame({"y": rng.uniform(-np.pi, np.pi, n), "x": rng.normal(size=n),
                         "treatment": np.tile(["control", "treated"], n // 2),
                         "animal": np.repeat(list("abcdef"), n // 6)})


def fit(values, draws=40):
    """A posterior in which every draw is the same."""
    return xr.DataTree.from_dict({"posterior": xr.Dataset({
        name: (("chain", "draw", *dims), np.broadcast_to(np.asarray(v, float), (2, draws, *np.shape(v))))
        for name, (v, dims) in values.items()})})


@pytest.fixture(scope="module")
def model():
    direction = bmb.Prior("VonMises", mu=0, kappa=bmb.Prior("HalfNormal", sigma=10))
    model = bmb.Model(
        bmb.Formula("y ~ treatment + (1 | animal)", "kappa ~ treatment + x + (1 + x | animal)"),
        data(), family="vonmises", link={"mu": "identity", "kappa": LINKS["softplus"]},
        priors={"1|animal": direction}, noncentered=False)
    model.build()
    return model


@pytest.fixture(scope="module")
def idata():
    return fit({"Intercept": (INTERCEPT, ()), "treatment": ([SLOPE], ("treatment_dim",)),
                "1|animal_kappa": (DIRECTION_KAPPA, ()),
                "kappa_Intercept": (K0, ()), "kappa_treatment": ([K_TREATED], ("kappa_treatment_dim",)),
                "kappa_x": (K_X, ()), "kappa_1|animal_sigma": (SD0, ()),
                "kappa_x|animal_sigma": (SD_X, ())})


ROWS = pd.DataFrame({"treatment": ["control", "treated", "treated"], "x": [0.0, 0.0, 2.0]})


def test_density_and_resultant_match_direct_simulation(model, idata):
    groups = SimulatedGroups(model, idata, 2000, seed=1)
    theta = np.linspace(-np.pi, np.pi, 90, endpoint=False)
    density = groups.density(ROWS, theta)
    assert density.shape == (80, 3, 90)
    assert_allclose(density.sum(-1) * (2 * np.pi / 90), 1.0, rtol=1e-6)

    rng = np.random.default_rng(2)
    m = 400_000
    offset, u0, ux = (rng.vonmises(0, DIRECTION_KAPPA, m), SD0 * rng.normal(size=m),
                      SD_X * rng.normal(size=m))
    for row, (treatment, x) in enumerate(ROWS.to_numpy()):
        treated = treatment == "treated"
        eta = K0 + K_TREATED * treated + K_X * x + u0 + ux * x
        y = rng.vonmises(INTERCEPT + SLOPE * treated + offset, np.logaddexp(0, eta))
        assert abs(groups.resultant(ROWS)[:, row].mean() - np.exp(1j * y).mean()) < 0.01
        counts = np.histogram((y - theta[0] + np.pi / 90) % (2 * np.pi), 90, (0, 2 * np.pi))[0]
        assert_allclose(density[:, row].mean(0), counts / m * 90 / (2 * np.pi), atol=0.012)


def test_alignment_is_the_resultant_along_a_direction(model, idata):
    groups = SimulatedGroups(model, idata, 30)
    resultant = groups.resultant(ROWS)
    assert_allclose(groups.alignment(ROWS, 0.7), np.abs(resultant) * np.cos(np.angle(resultant) - 0.7))
    assert_allclose(groups.resultant_length(ROWS), np.abs(resultant))


def test_groups_are_shared_between_predictions(model, idata):
    groups = SimulatedGroups(model, idata, 5, n_draws=10, seed=3)
    both = groups.parameters(ROWS)
    assert both["mu"].shape == (10, 5, 3)
    alone = groups.parameters(ROWS.iloc[[1]])
    for name in ("mu", "kappa"):
        assert_allclose(alone[name][..., 0], both[name][..., 1])
    again = SimulatedGroups(model, idata, 5, n_draws=10, seed=3).parameters(ROWS)
    assert_allclose(again["kappa"], both["kappa"])


def test_mixture_weight_and_constant_parameters():
    """The vMU family: ``w`` varies among animals and ``kappa`` is one number."""
    model = bmb.Model(bmb.Formula("y ~ 1", "w ~ x + (1 | animal)"), data(), family=VonMisesUniform())
    model.build()
    idata = fit({"Intercept": (0.0, ()), "kappa": (5.0, ()), "w_Intercept": (0.5, ()),
                 "w_x": (0.0, ()), "w_1|animal_sigma": (1e-9, ())})
    groups = SimulatedGroups(model, idata, 4)
    w = 1 / (1 + np.exp(-0.5))
    assert_allclose(groups.parameters(ROWS)["w"], w, rtol=1e-6)
    theta = np.array([0.0, 1.0])
    assert_allclose(groups.density(ROWS, theta)[0, 0],
                    w * vonmises.pdf(theta, 5.0) + (1 - w) / (2 * np.pi), rtol=1e-6)


def test_matches_bambi_for_the_animals_in_the_data():
    """With offsets fixed at a fitted animal's, the parameters are Bambi's."""
    table = data()
    model = bmb.Model(bmb.Formula("y ~ treatment", "kappa ~ x + (1 + x | animal)"), table,
                      family="vonmises", link={"mu": "identity", "kappa": "log"})
    idata = model.fit(draws=20, tune=50, chains=1, random_seed=1, progressbar=False)
    groups = SimulatedGroups(model, idata, 6)
    for i, (term, _) in enumerate(groups.offsets["kappa"]):
        values = idata.posterior[term.name].to_numpy()[0]
        groups.offsets["kappa"][i] = (term, values[..., None])
    got = groups.parameters(table)["kappa"]
    model.predict(idata, kind="response_params")
    expected = idata.posterior["kappa"].to_numpy()[0]
    animal = np.repeat(np.arange(6), 10)
    assert_allclose(got[:, animal, np.arange(60)], expected, rtol=1e-8)
