"""The von Mises-uniform mixture: densities, membership, and the Bambi family."""
import sys
from pathlib import Path

import bambi as bmb
import numpy as np
import pandas as pd
import pymc as pm
import pytest
from numpy.testing import assert_allclose
from scipy.stats import vonmises

from unwrap.distributions import VonMisesMixture, VonMisesUniformMixture
from unwrap.families import VonMisesUniform
from unwrap.mixture import (directed_log_ratio, directed_probability, summarize_directed,
                            vonmises_mixture_logpdf, vonmises_uniform_logpdf)

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

GRID = np.linspace(-np.pi, np.pi, 721)


def vmu_pdf(y, mu, kappa, w):
    return w * vonmises.pdf(y, kappa, loc=mu) + (1 - w) / (2 * np.pi)


@pytest.mark.parametrize("mu, kappa, w", [(0.3, 4.0, 0.7), (-3.0, 0.01, 0.2), (3.1, 300.0, 0.95)])
def test_uniform_mixture_density(mu, kappa, w):
    expected = np.log(vmu_pdf(GRID, mu, kappa, w))
    assert_allclose(vonmises_uniform_logpdf(GRID, mu, kappa, w), expected, atol=1e-10)
    # PyMC before 6.5 stores a plain 300.0 in single precision, which overflows.
    dist = VonMisesUniformMixture.dist(mu=mu, kappa=np.float64(kappa), w=w)
    assert_allclose(pm.logp(dist, GRID).eval(), expected, atol=1e-10)


def test_uniform_mixture_edge_weights():
    assert_allclose(vonmises_uniform_logpdf(GRID, 0.3, 4.0, 0.0), -np.log(2 * np.pi))
    assert_allclose(vonmises_uniform_logpdf(GRID, 0.3, 4.0, 1.0), vonmises.logpdf(GRID, 4.0, loc=0.3))


def test_uniform_mixture_draws_have_the_right_mean_resultant():
    dist = VonMisesUniformMixture.dist(mu=2.0, kappa=5.0, w=0.6, shape=20000)
    y = pm.draw(dist, random_seed=1)
    resultant = np.exp(1j * y).mean()
    density = vmu_pdf(GRID[:-1], 2.0, 5.0, 0.6)
    expected = (np.exp(1j * GRID[:-1]) * density).sum() / density.sum()
    assert abs(resultant - expected) < 0.02


def test_component_mixture_matches_the_pymc_distribution():
    mu, kappa, w = np.array([-1.0, 1.2]), np.array([2.0, 5.0]), np.array([0.25, 0.75])
    expected = pm.logp(VonMisesMixture.dist(w=w, mu=mu, kappa=kappa), GRID).eval()
    assert_allclose(vonmises_mixture_logpdf(GRID, mu, kappa, w), expected, atol=1e-10)
    # draws x animals x components, at one direction
    stacked = vonmises_mixture_logpdf(0.4, np.tile(mu, (3, 4, 1)), kappa, w)
    assert stacked.shape == (3, 4)
    assert_allclose(stacked, vonmises_mixture_logpdf(0.4, mu, kappa, w))


def test_directed_probability_is_bayes_rule():
    mu, kappa, w = 0.3, 4.0, 0.7
    expected = w * vonmises.pdf(GRID, kappa, loc=mu) / vmu_pdf(GRID, mu, kappa, w)
    assert_allclose(directed_probability(GRID, mu, kappa, w), expected)
    odds = directed_probability(GRID, mu, kappa)
    assert_allclose(np.log(odds / (1 - odds)), directed_log_ratio(GRID, mu, kappa), atol=1e-10)


def test_summary_is_taken_over_the_draws():
    rng = np.random.default_rng(0)
    y = np.array([0.0, np.pi])
    mu, kappa = rng.normal(0, 0.1, (500, 1)), rng.gamma(20, 0.2, (500, 1))
    table, draws = summarize_directed(y, mu, kappa, 0.5)
    assert draws.shape == (500, 2) and len(table) == 2
    assert_allclose(table["mean"], draws.mean(axis=0))
    assert ((table["lo"] < table["mean"]) & (table["mean"] < table["hi"])).all()
    assert list(table["favoured"]) == [1.0, 0.0]


@pytest.fixture(scope="module")
def headings():
    rng = np.random.default_rng(0)
    n = 300
    x = np.tile([0.0, 1.0], n // 2)
    directed = rng.random(n) < 0.7
    y = np.where(directed, rng.vonmises(0.5 * x, 6.0), rng.uniform(-np.pi, np.pi, n))
    return pd.DataFrame({"y": y, "x": x, "animal": np.repeat(list("abcdefghij"), n // 10)})


def test_family_fits_and_predicts(headings):
    """A short fit: it runs and predicts, and lands near the truth."""
    model = bmb.Model("y ~ x", headings, family=VonMisesUniform(), priors={
        "Intercept": bmb.Prior("VonMises", mu=0, kappa=1),
        "x": bmb.Prior("VonMises", mu=0, kappa=2)})
    idata = model.fit(draws=150, tune=250, chains=2, cores=1, random_seed=1, progressbar=False)
    post = idata.posterior
    assert abs(float(post["w"].mean()) - 0.7) < 0.15
    assert abs(float(post["x"].mean()) - 0.5) < 0.25
    model.predict(idata, kind="response")
    y_rep = idata.posterior_predictive["y"].values
    assert y_rep.shape == (2, 150, 300) and np.isfinite(y_rep).all()
    model.predict(idata, kind="response_params")
    model.compute_log_likelihood(idata)
    expected = vonmises_uniform_logpdf(
        headings["y"].values, idata.posterior["mu"].values,
        idata.posterior["kappa"].values[..., None], idata.posterior["w"].values[..., None])
    assert_allclose(idata.log_likelihood["y"].values, expected, atol=1e-8)


@pytest.mark.parametrize("formula", [("y ~ 1",), ("y ~ 1", "w ~ x"), ("y ~ 1", "kappa ~ x"),
                                     ("y ~ x", "w ~ 1")])
def test_family_builds_when_some_parameters_are_constant(headings, formula):
    model = bmb.Model(bmb.Formula(*formula), headings, family=VonMisesUniform())
    model.build()
    assert np.isfinite(sum(model.backend.model.point_logps().values()))


def test_published_bat_likelihood_is_the_same_mixture():
    """The bat model writes its mixture out with an exact uniform component."""
    from bat_homing.models import uniform_circle

    mu, kappa, w = np.array([0.3, -2.0]), np.array([4.0, 0.5]), np.array([0.7, 0.2])
    y = np.array([0.1, 3.0])
    bats = pm.Mixture.dist(w=np.stack([w, 1 - w], axis=1),
                           comp_dists=[pm.VonMises.dist(mu=mu, kappa=kappa), uniform_circle()])
    assert_allclose(pm.logp(VonMisesUniformMixture.dist(w=w, mu=mu, kappa=kappa), y).eval(),
                    pm.logp(bats, y).eval(), atol=1e-12)


def test_family_takes_a_formula_and_link_for_every_parameter(headings):
    model = bmb.Model(
        bmb.Formula("y ~ x + (1 | animal)", "kappa ~ x + (1 | animal)", "w ~ x + (1 | animal)"),
        headings, family=VonMisesUniform(link={"kappa": "log"}))
    model.build()
    names = {v.name for v in model.backend.model.free_RVs}
    assert {"kappa_x", "w_x", "kappa_1|animal_sigma", "w_1|animal_sigma"} <= names
    assert np.isfinite(sum(model.backend.model.point_logps().values()))
    with pytest.raises(ValueError, match="unknown parameters"):
        VonMisesUniform(link={"p": "logit"})
