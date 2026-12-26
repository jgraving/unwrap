"""The von Mises-uniform mixture: densities, component probabilities, and the Bambi family."""
import sys
from pathlib import Path

import bambi as bmb
import numpy as np
import pandas as pd
import pymc as pm
import pytest
from numpy.testing import assert_allclose
from scipy.stats import vonmises
import xarray as xr

from unwrap.diagnostics import check_convergence
from unwrap.distributions import VonMisesMixture, VonMisesUniformMixture
from unwrap import families
from unwrap.mixture import (compare_directions, directed_log_ratio, directed_probability,
                            mixture_alignment, mixture_log_density, sort_components,
                            sort_vonmises_mixture,
                            summarize_directed, vonmises_mixture_logpdf,
                            vonmises_uniform_logpdf)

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
    model = bmb.Model("y ~ x", headings, family=families.VonMisesUniform(), priors={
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
    model = bmb.Model(bmb.Formula(*formula), headings, family=families.VonMisesUniform())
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
        headings, family=families.VonMisesUniform(link={"kappa": "log"}))
    model.build()
    names = {v.name for v in model.backend.model.free_RVs}
    assert {"kappa_x", "w_x", "kappa_1|animal_sigma", "w_1|animal_sigma"} <= names
    assert np.isfinite(sum(model.backend.model.point_logps().values()))
    with pytest.raises(ValueError, match="unknown parameters"):
        families.VonMisesUniform(link={"p": "logit"})


def _swapped_components():
    """Two components near -1 and 2 whose labels differ between two chains."""
    rng = np.random.default_rng(0)
    mu = np.array([-1.0, 2.0]) + 0.1 * rng.standard_normal((2, 200, 2))
    w = np.array([0.3, 0.7]) + 0.01 * rng.standard_normal((2, 200, 2))
    offset = np.array([5.0, 6.0]) + rng.standard_normal((2, 200, 4, 2)) / 10
    mu[1], w[1], offset[1] = mu[1, :, ::-1], w[1, :, ::-1], offset[1][..., ::-1]
    return xr.Dataset({
        "mu": (("chain", "draw", "component"), mu + 2 * np.pi * (mu > 0)),  # unwrapped
        "w": (("component", "chain", "draw"), np.moveaxis(w, -1, 0)),
        "offset": (("chain", "draw", "group", "component"), offset),
        "sigma": (("chain", "draw"), np.ones((2, 200)))})


def test_sort_components_gives_each_draw_the_same_order():
    posterior = _swapped_components()
    stats = xr.Dataset({"diverging": (("chain", "draw"), np.zeros((2, 200), bool))})
    fit = xr.DataTree.from_dict({"posterior": posterior, "sample_stats": stats})
    checked = {"var_names": ["mu", "w", "offset"], "min_ess": 200, "max_rhat": 1.05}
    assert not check_convergence(fit, ["mu"], **checked).passed
    fit = sort_components(fit, "mu")
    assert check_convergence(fit, ["mu"], **checked).passed
    for out in (fit.posterior.to_dataset(), sort_components(posterior, "mu")):
        assert_allclose(out["w"].mean(["chain", "draw"]), [0.3, 0.7], atol=0.01)
        assert_allclose(out["offset"].mean(["chain", "draw"])[0], [5, 6], atol=0.05)
        assert out["w"].dims == posterior["w"].dims
        assert out["sigma"].identical(posterior["sigma"])
    # pairs stay together
    first = np.sort(posterior["w"].values, axis=0)[0]
    assert_allclose(out["w"].values[0], first)
    # another starting direction reverses the order, and a plain sort works too
    assert_allclose(sort_components(posterior, "mu", start=0.0)["w"][:, 0, 0], out["w"][::-1, 0, 0])
    assert (sort_components(posterior, "w", start=None)["w"].diff("component") > 0).all()
    with pytest.raises(ValueError, match="dimensions"):
        sort_components(posterior, "offset")


def test_direction_measures_match_quadrature():
    mu, kappa, w = np.array([[0.4, -2.0]]), np.array([[3.0, 0.8]]), np.array([[0.6, 0.4]])
    theta = np.linspace(-np.pi, np.pi, 20001)[:-1]
    density = np.exp(vonmises_mixture_logpdf(theta, mu, kappa, w))
    for axial in (False, True):
        expected = np.mean(density * np.cos((1 + axial) * (theta - 0.5))) * 2 * np.pi
        assert_allclose(mixture_alignment(0.5, mu, w, kappa, axial=axial), expected, rtol=1e-9)
    # without kappa, the limit of large concentrations
    assert_allclose(mixture_alignment(0.5, mu, w), mixture_alignment(0.5, mu, w, 1e8), rtol=1e-6)
    pair = np.exp([vonmises_mixture_logpdf(t, mu, kappa, w) for t in (-1.0, 1.0)])
    assert_allclose(np.exp(mixture_log_density([-1.0, 1.0], mu, kappa, w)), pair.mean(axis=0))


def test_compare_directions():
    draws = np.log(np.array([[0.1, 0.3], [0.2, 0.3], [0.3, 0.3]]))
    table = compare_directions({"a": draws, "b": np.log(np.full((3, 2), 0.25))})
    assert table[["group", "hypothesis"]].values.tolist() == [[0, "a"], [1, "a"], [0, "b"], [1, "b"]]
    assert_allclose(table["density"], [0.2, 0.3, 0.25, 0.25])
    assert_allclose(table["highest"], [1 / 3, 1, 2 / 3, 0])
    assert_allclose(table["above_uniform"], [2 / 3, 1, 1, 1])
    assert "group" not in compare_directions({"a": draws[:, 0]})


def test_two_component_distribution():
    args = dict(w=np.array([0.3, 0.8])[:, None], mu1=-1.0, mu2=np.float64(2.0),
                kappa1=np.float64(4.0), kappa2=1.5)
    got = pm.logp(families.VonMisesMixture().likelihood.dist.dist(**args), np.tile(GRID, (2, 1))).eval()
    expected = [vonmises_mixture_logpdf(GRID, np.array([-1.0, 2.0]), np.array([4.0, 1.5]),
                                        np.array([w, 1 - w])) for w in (0.3, 0.8)]
    assert_allclose(got, expected, atol=1e-10)


@pytest.fixture(scope="module")
def two_directions():
    rng = np.random.default_rng(0)
    group = np.repeat(np.arange(10), 40)
    x = np.tile([0.0, 1.0], 200)
    first = rng.random(400) < 0.65
    y = np.where(first, rng.vonmises(-1.5 + 0.3 * x, 6.0), rng.vonmises(1.5, 3.0, 400))
    return pd.DataFrame({"y": y, "x": x, "group": group.astype(str)})


def test_two_component_family_fits_and_sorts(two_directions):
    """A short fit of two chains that start with opposite labels."""
    direction = bmb.Prior("VonMises", mu=0, kappa=0.01)
    offset = bmb.Prior("Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=0.2))
    concentration = {"Intercept": bmb.Prior("Normal", mu=3, sigma=1.5)}
    terms = {"Intercept": direction, "x": bmb.Prior("Normal", mu=0, sigma=0.5), "1|group": offset}
    model = bmb.Model(
        bmb.Formula("y ~ x + (1 | group)", "mu2 ~ x + (1 | group)", "kappa1 ~ 1", "kappa2 ~ 1",
                    "w ~ 1 + (1 | group)"),
        two_directions, family=families.VonMisesMixture(),
        priors={**terms, "mu2": terms, "kappa1": concentration, "kappa2": concentration,
                "w": {"Intercept": bmb.Prior("Normal", mu=0, sigma=1), "1|group": offset}})
    starts = [{"Intercept": -a, "mu2_Intercept": a} for a in (1.5, -1.5)]
    idata = model.fit(draws=100, tune=200, chains=2, cores=1, random_seed=1, progressbar=False,
                      initvals=starts)
    raw = idata.posterior["Intercept"].mean("draw").values
    assert np.sign(raw[0]) != np.sign(raw[1])          # the labels differ

    fit = sort_vonmises_mixture(idata)
    post = fit.posterior
    assert_allclose(post["Intercept"].mean("draw"), -1.5, atol=0.3)
    assert_allclose(post["mu2_Intercept"].mean("draw"), 1.5, atol=0.3)
    assert (post["kappa1_Intercept"].mean("draw") > post["kappa2_Intercept"].mean("draw")).all()
    assert (post["w_Intercept"].mean("draw") > 0).all()
    assert_allclose(idata.posterior["Intercept"].mean("draw"), raw)     # not changed in place

    # the sorted fit is one of the same model: same likelihood and mean density
    for each in (idata, fit):
        model.compute_log_likelihood(each)
        model.predict(each, kind="response_params")
    assert_allclose(fit.log_likelihood["y"], idata.log_likelihood["y"], atol=1e-8)
    w = fit.posterior["w"].values
    expected = vonmises_mixture_logpdf(
        two_directions["y"].values,
        *(np.stack([fit.posterior[f"{p}{k}"].values for k in (1, 2)], axis=-1)
          for p in ("mu", "kappa")), np.stack([w, 1 - w], axis=-1))
    assert_allclose(fit.log_likelihood["y"].values, expected, atol=1e-8)
    # sorting after the prediction gives the prediction of the sorted fit
    again = sort_vonmises_mixture(idata).posterior
    for name in ("mu1", "mu2", "kappa1", "kappa2", "w"):
        assert_allclose(again[name], fit.posterior[name], atol=1e-10)
    model.predict(fit, kind="response")
    assert np.isfinite(fit.posterior_predictive["y"].values).all()


def test_two_component_family_with_constant_parameters(two_directions):
    model = bmb.Model("y ~ 1", two_directions, family=families.VonMisesMixture())
    model.build()
    assert np.isfinite(sum(model.backend.model.point_logps().values()))
    names = ["Intercept", "mu2", "kappa1", "kappa2", "w"]
    assert set(names) == {v.name for v in model.backend.model.free_RVs}
    values = np.array([[1.0, -1.0, 2.0, 3.0, 0.2], [-1.0, 1.0, 3.0, 2.0, 0.8]])
    fit = xr.DataTree.from_dict({"posterior": xr.Dataset(
        {n: (("chain", "draw"), v[None]) for n, v in zip(names, values.T)})})
    post = sort_vonmises_mixture(fit).posterior
    for name, value in zip(names, values[1]):
        assert_allclose(post[name], value)


def test_sort_vonmises_mixture_needs_the_same_terms():
    draws = ("chain", "draw"), np.zeros((1, 3))
    terms = ["Intercept", "mu2_Intercept", "x", "kappa1", "kappa2", "w"]
    fit = xr.DataTree.from_dict({"posterior": xr.Dataset({name: draws for name in terms})})
    with pytest.raises(ValueError, match="x"):
        sort_vonmises_mixture(fit)


def test_sort_vonmises_mixture_takes_predictors_named_like_the_weight():
    """A predictor ``w_x`` of a direction is not a term of the weight ``w``."""
    values = {"Intercept": [1.0, -1.0], "mu2_Intercept": [-1.0, 1.0],
              "w_x": [5.0, 6.0], "mu2_w_x": [6.0, 5.0],
              "kappa1": [2.0, 3.0], "kappa2": [3.0, 2.0],
              "w_Intercept": [0.4, -0.4], "w_a_sigma": [0.3, -0.3], "w_1|a_sigma": [0.2, 0.2]}
    fit = xr.DataTree.from_dict({"posterior": xr.Dataset(
        {name: (("chain", "draw"), np.array([v])) for name, v in values.items()})})
    post = sort_vonmises_mixture(fit).posterior
    for name, (_, second) in values.items():
        assert_allclose(post[name], second)
