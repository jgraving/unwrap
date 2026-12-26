"""The von Mises family of whole groups of headings, with their mean directions integrated out."""
import numpy as np
import pandas as pd
import pymc as pm
import pytest
import xarray as xr
from scipy.integrate import quad

bmb = pytest.importorskip("bambi")

from unwrap import distributions  # noqa: E402
from unwrap.circular import resultant_vectors  # noqa: E402
from unwrap.families import MarginalVonMises, draw_group_directions  # noqa: E402
from unwrap.vonmises import resultant_length_from_concentration, vonmises_logpdf  # noqa: E402


def sums(headings):
    return np.array([len(headings), np.cos(headings).sum(), np.sin(headings).sum()])


@pytest.fixture(scope="module")
def groups():
    rng = np.random.default_rng(0)
    rows = [{"animal": f"a{i}", "treatment": t,
             **dict(zip("nCS", sums(rng.vonmises(t, 3.0, 5 + i))))}
            for i in range(8) for t in (0.0, 1.0)]
    return pd.DataFrame(rows)


@pytest.fixture(scope="module")
def model(groups):
    built = bmb.Model(
        bmb.Formula("c(n, C, S) ~ treatment", "kappa ~ treatment + (1 | animal)",
                    "kappa_mu ~ treatment"),
        groups, family=MarginalVonMises({"kappa": "log"}), center_predictors=False,
        priors={"Intercept": bmb.Prior("VonMises", mu=0, kappa=1e-6),
                "treatment": bmb.Prior("VonMises", mu=0, kappa=2.0)})
    built.build()
    return built


def draws_of(model, chains=2, draws=30):
    """Prior-like draws of every parameter that ``predict`` needs."""
    rng, graph = np.random.default_rng(1), model.backend.model
    out = {}
    for name in ("Intercept", "treatment", "kappa_Intercept", "kappa_treatment",
                 "kappa_1|animal", "kappa_mu_Intercept", "kappa_mu_treatment"):
        dims = tuple(graph.named_vars_to_dims.get(name) or ())
        coords = {d: list(graph.coords[d]) for d in dims}
        shape = (chains, draws, *(len(c) for c in coords.values()))
        out[name] = xr.DataArray(rng.normal(0.5, 0.3, shape), dims=("chain", "draw", *dims),
                                 coords={"chain": range(chains), "draw": range(draws), **coords})
    return xr.DataTree.from_dict({"posterior": xr.Dataset(out)})


@pytest.mark.parametrize("mu, kappa, kappa_mu", [(0.4, 2.0, 5.0), (-3.0, 0.3, 0.1), (2.0, 8.0, 40.0)])
def test_density_is_the_integral_over_the_mean_direction(mu, kappa, kappa_mu):
    headings = np.random.default_rng(3).vonmises(1.0, 2.0, 6)

    def joint(direction):
        return np.exp(vonmises_logpdf(headings, direction, kappa).sum()
                      + vonmises_logpdf(direction, mu, kappa_mu))

    expected = np.log(quad(joint, -np.pi, np.pi, points=[mu, 1.0], epsabs=0, epsrel=1e-10)[0])
    dist = distributions.MarginalVonMises.dist(mu, kappa, kappa_mu)
    assert pm.logp(dist, sums(headings)).eval() == pytest.approx(expected, abs=1e-7)


def test_density_is_finite_at_large_concentrations():
    dist = distributions.MarginalVonMises.dist(0.0, 500.0, 1e6)
    assert np.isfinite(pm.logp(dist, sums(np.full(200, 0.01))).eval())


def test_every_parameter_takes_a_formula(model, groups):
    graph = model.backend.model
    assert {"kappa_mu_treatment", "kappa_treatment", "treatment"} <= {v.name for v in graph.free_RVs}
    assert np.isfinite(graph.compile_logp()(graph.initial_point()))
    assert np.isfinite(graph.compile_dlogp()(graph.initial_point())).all()


def test_concentrations_without_a_formula_are_single_parameters(groups):
    built = bmb.Model("c(n, C, S) ~ 1", groups, family=MarginalVonMises())
    built.build()
    assert {"kappa", "kappa_mu"} <= {v.name for v in built.backend.model.free_RVs}


def test_unknown_link_is_an_error():
    with pytest.raises(ValueError, match="unknown parameters in link"):
        MarginalVonMises({"w": "logit"})


def test_log_likelihood_of_a_fit(model, groups):
    idata = draws_of(model)
    model.predict(idata, kind="response_params")
    model.compute_log_likelihood(idata)
    post = idata["posterior"]
    log_lik = next(iter(idata["log_likelihood"].data_vars.values()))
    assert log_lik.shape == (2, 30, len(groups))
    row = 3
    expected = pm.logp(distributions.MarginalVonMises.dist(
        *(post[k].values[1, 7, row] for k in ("mu", "kappa", "kappa_mu"))),
        groups[["n", "C", "S"]].to_numpy()[row]).eval()
    assert log_lik.values[1, 7, row] == pytest.approx(expected)


def test_predicted_groups_have_new_directions(model, groups):
    idata = draws_of(model, chains=4, draws=1000)
    # The same parameters in every draw.
    fixed = idata["posterior"].to_dataset().map(lambda v: 0 * v + v.isel(chain=0, draw=0))
    idata = xr.DataTree.from_dict({"posterior": fixed})
    model.predict(idata, kind="response", random_seed=5)
    post = idata["posterior"]
    y = next(iter(idata["posterior_predictive"].data_vars.values())).values
    assert y.shape == (4, 1000, len(groups), 3)
    assert (y[..., 0] == groups["n"].to_numpy()).all()
    mean = (y[..., 1] + 1j * y[..., 2]).mean(axis=(0, 1)) / groups["n"].to_numpy()
    mu, kappa, kappa_mu = (post[k].values[0, 0] for k in ("mu", "kappa", "kappa_mu"))
    expected = (np.exp(1j * mu) * resultant_length_from_concentration(kappa)
                * resultant_length_from_concentration(kappa_mu))
    np.testing.assert_allclose(mean, expected, atol=0.05)


def test_group_directions_follow_their_distribution_given_the_headings():
    n, C, S = sums(np.random.default_rng(3).vonmises(1.0, 2.0, 6))
    mu, kappa, kappa_mu = -3.0, 1.5, 2.0
    draws = draw_group_directions(np.full((200_000, 1), mu), kappa, kappa_mu, [C], [S], seed=1)
    assert draws.shape == (200_000, 1) and (draws >= -np.pi).all() and (draws < np.pi).all()
    grid = np.linspace(-np.pi, np.pi, 2000, endpoint=False)
    weight = np.exp(kappa * (C * np.cos(grid) + S * np.sin(grid)) + kappa_mu * np.cos(grid - mu))
    expected = (np.exp(1j * grid) * weight).sum() / weight.sum()
    assert abs(np.exp(1j * draws).mean() - expected) < 0.01


def test_resultant_vectors_has_one_row_per_group():
    data = pd.DataFrame({"animal": pd.Categorical(["b", "a", "b", "a", "b"], categories=["a", "b", "c"]),
                         "treatment": [1, 0, 1, 0, 0], "heading": [0.1, 3.0, 0.5, -3.0, 2.0],
                         "speed": 1.0}, index=[0, 0, 1, 1, 2])
    table = resultant_vectors(data, "heading", by=["animal", "treatment"])
    assert list(table.columns) == ["animal", "treatment", "n", "C", "S"]
    assert table[["animal", "treatment"]].to_numpy().tolist() == [["a", 0], ["b", 0], ["b", 1]]
    expected = [sums(np.array(h)) for h in ([3.0, -3.0], [2.0], [0.1, 0.5])]
    np.testing.assert_allclose(table[["n", "C", "S"]].to_numpy(float), expected)
    assert table["n"].dtype.kind == "i"
    assert resultant_vectors(data, "heading", by="treatment")["n"].tolist() == [3, 2]


@pytest.mark.parametrize("column, value, message", [
    ("heading", np.nan, "1 angles are missing"), ("animal", None, "1 angles have no label")])
def test_resultant_vectors_refuses_missing_values(column, value, message):
    data = pd.DataFrame({"animal": ["a", "a", "b"], "heading": [0.1, 0.2, 0.3]})
    data.loc[1, column] = value
    with pytest.raises(ValueError, match=message):
        resultant_vectors(data, "heading", by="animal")


def test_resultant_vectors_refuses_a_group_column_named_like_a_sum():
    with pytest.raises(ValueError, match="rename"):
        resultant_vectors(pd.DataFrame({"C": [1], "heading": [0.1]}), "heading", by="C")
