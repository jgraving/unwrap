"""The models that the locust decision notebook writes in Bambi are the PyMC
models of the saved fits, and the saved draws are fits of both."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import arviz as az
import numpy as np
import pytest
import xarray as xr

bmb = pytest.importorskip("bambi")
pd = pytest.importorskip("pandas")
pm = pytest.importorskip("pymc")

NOTEBOOKS = Path(__file__).resolve().parents[1] / "notebooks"
if str(NOTEBOOKS) not in sys.path:
    sys.path.insert(0, str(NOTEBOOKS))

from locust_decision import bambi_fit, models  # noqa: E402
from unwrap.families import VonMisesMixture  # noqa: E402
from unwrap.link.bambi import LINKS  # noqa: E402
from unwrap.link.numpy import inverse_softplus  # noqa: E402

N_LOCUSTS, N_STEPS = 5, 6
BUILD = {"bimodal": models.build_bimodal, "unimodal": models.build_unimodal}


@pytest.fixture(scope="module")
def df():
    rng = np.random.default_rng(0)
    return pd.DataFrame({"animal_id": np.repeat(np.arange(N_LOCUSTS), N_STEPS),
                         "direction": rng.uniform(-np.pi, np.pi, N_LOCUSTS * N_STEPS)})


@pytest.fixture(scope="module")
def notebook_models(df):
    """The models of the notebook's own cells, on the small table."""
    cells = json.loads((NOTEBOOKS / "locust_decision/locust_decision.ipynb").read_text("utf-8"))["cells"]
    names = {"bmb": bmb, "np": np, "df": df, "VonMisesMixture": VonMisesMixture, "LINKS": LINKS,
             "inverse_softplus": inverse_softplus}
    for start in ("one_direction_model = bmb.Model(", "two_direction_model = bmb.Model("):
        source, = ["".join(c["source"]) for c in cells
                   if c["cell_type"] == "code" and start in "".join(c["source"])]
        exec(source, names)
    return {"bimodal": names["two_direction_model"], "unimodal": names["one_direction_model"]}


def _pymc_fit(kind, df, chains=2, draws=10):
    """Draws from the PyMC model's prior in the form of a fit."""
    model = BUILD[kind](df)
    with model:
        prior = pm.sample_prior_predictive(chains * draws, random_seed=1).prior.to_dataset()
    posterior = xr.Dataset({name: (("chain", "draw", *v.dims[2:]),
                                   v.values.reshape(chains, draws, *v.shape[2:]))
                            for name, v in prior.data_vars.items()},
                           coords={"chain": range(chains), "draw": range(draws)})
    stats = xr.Dataset({"diverging": (("chain", "draw"), np.zeros((chains, draws), bool))})
    return model, xr.DataTree.from_dict({"posterior": posterior, "sample_stats": stats})


@pytest.mark.parametrize("kind", ["bimodal", "unimodal"])
def test_notebook_model_is_the_model_of_the_saved_fit(kind, notebook_models, df):
    bambi_fit.check_same_model(kind, notebook_models[kind], df)


def test_another_prior_is_an_error(notebook_models, df, monkeypatch):
    build = models.build_unimodal

    def wider(table):
        model = build(table)
        with model:
            pm.Potential("other_prior", -model["kappa_sigma"])
        return model

    monkeypatch.setattr(models, "build_unimodal", wider)
    with pytest.raises(ValueError, match="log density differs"):
        bambi_fit.check_same_model("unimodal", notebook_models["unimodal"], df)


@pytest.mark.parametrize("kind", ["bimodal", "unimodal"])
def test_saved_draws_are_a_fit_of_the_bambi_model(kind, notebook_models, df, monkeypatch):
    """Same parameters of every locust, same component order and same
    log-likelihood of every heading as the PyMC model gives."""
    reference, saved = _pymc_fit(kind, df)
    monkeypatch.delenv("UNWRAP_PY_FIT_CACHE", raising=False)
    monkeypatch.setattr(bambi_fit.fit, "load_pinned", lambda kind, df=None: saved)
    loaded = bambi_fit.load_fit(kind, notebook_models[kind], df)
    parameters = bambi_fit.component_parameters(loaded)
    for name, values in parameters.posterior.data_vars.items():
        expected = saved.posterior[name].values
        if name in ("mu", "mu_pop", "mu_sorted", "mu_pop_sorted"):
            values, expected = np.exp(1j * values), np.exp(1j * expected)
        np.testing.assert_allclose(values, expected, atol=1e-9, err_msg=name)
    if kind == "bimodal":
        assert set(models.gated_parameters(parameters.posterior)) == set(parameters.posterior.data_vars)
    expected = pm.compute_log_likelihood(saved.copy(), model=reference, progressbar=False)
    np.testing.assert_allclose(parameters.log_likelihood["direction"].values,
                               expected.log_likelihood["directions_obs"].values, atol=1e-9)


@pytest.fixture(scope="module")
def parameters(df, notebook_models):
    """Population and locust parameters of both models, from draws of the prior."""
    return {kind: bambi_fit.component_parameters(
                bambi_fit.to_bambi(kind, _pymc_fit(kind, df)[1], notebook_models[kind]))
            for kind in BUILD}


@pytest.mark.parametrize("kind, n_rows", [("unimodal", 4), ("bimodal", 10)])
def test_population_table(parameters, kind, n_rows):
    """One row per population parameter, on the scale that its label gives."""
    from locust_decision import posthoc

    trace = parameters[kind]
    table = posthoc.population_table(trace)
    assert table.shape == (n_rows, 3)
    linear = table[~table.index.str.contains("mean direction", case=False)]
    assert ((linear["low"] <= linear["mean"]) & (linear["mean"] <= linear["high"])).all()
    assert table.filter(like="ean direction", axis=0).abs().max(axis=None) <= 180
    if kind == "bimodal":
        kappa = np.mean(trace["posterior"]["kappa_pop_sorted"].values[..., 0])
        assert table.loc["Component 1: within-individual concentration, κ", "mean"] == pytest.approx(kappa)
    else:
        kappa = np.mean(np.logaddexp(0, trace["posterior"]["kappa_log_pop"].values))
        assert table.loc["Within-individual concentration, κ₀", "mean"] == pytest.approx(kappa)


def test_hypothesis_table(parameters):
    """The table's densities are those of the population mixture at 0 and ±90°."""
    from locust_decision import posthoc
    from scipy.stats import vonmises

    trace = parameters["bimodal"]
    mu, kappa, w = posthoc.mixture_parameters(trace, "_pop")

    def density(angle):
        return (w * vonmises.pdf(angle, kappa, loc=mu)).sum(-1)

    forward, lateral = density(0.0), (density(-np.pi / 2) + density(np.pi / 2)) / 2
    table = posthoc.hypothesis_table(trace)
    np.testing.assert_allclose(
        table["median"], [np.median(forward), np.median(lateral), np.median(lateral / forward)])
    assert table.attrs["p_lateral_higher"] == pytest.approx(np.mean(lateral > forward))
