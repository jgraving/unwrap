"""The mixture the bat notebook writes in Bambi is the PyMC model of the pinned fit."""
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest
import xarray as xr
from scipy.special import expit

bmb = pytest.importorskip("bambi")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "notebooks"))

from bat_homing import models  # noqa: E402
from bat_homing.summaries import VMU_BAMBI_CHECK_VARS  # noqa: E402
from unwrap import pinned  # noqa: E402
from unwrap.link.numpy import inverse_softplus, softplus  # noqa: E402

N_BATS, N_STEPS = 12, 8


@pytest.fixture(scope="module")
def df_track():
    """Twelve bats, three per treatment, whose order differs from the tags'."""
    rng = np.random.default_rng(0)
    bat = np.repeat(np.arange(N_BATS), N_STEPS)
    return pd.DataFrame({
        "tag": pd.Categorical([f"bat{b:02d}" for b in bat]),
        "treatment": pd.Categorical(bat % 4 + 1),
        "HeadingRadians": rng.vonmises(0.0, 2.0, bat.size)})


@pytest.fixture(scope="module")
def notebook_model(df_track):
    """The model of the notebook's own cell, on the small table."""
    notebook = json.loads((ROOT / "notebooks/bat_homing/bat_homing.ipynb").read_text(
        encoding="utf-8"))
    cell, = ["".join(c["source"]) for c in notebook["cells"]
             if c["cell_type"] == "code" and "VonMisesUniform()" in "".join(c["source"])]
    source, _ = cell.split("def sample():")
    names = {"bmb": bmb, "np": np, "inverse_softplus": inverse_softplus, "df_track": df_track}
    exec(source, names)
    return names["vmu_model"]


def test_notebook_mixture_is_the_pinned_model(notebook_model, df_track):
    pinned.check_same_model(notebook_model, models.vmu_model(df_track), "bats_vmu_h2",
                            same_as=models.VMU_NAMES)


def test_another_prior_is_not_the_pinned_model(notebook_model, df_track):
    with pytest.raises(ValueError, match="log density differs"):
        pinned.check_same_model(notebook_model,
                                models.vmu_model(df_track, direction_prior=(30.0, 0.1)),
                                same_as=models.VMU_NAMES)
    with pytest.raises(ValueError, match="free_RVs differ"):
        pinned.check_same_model(notebook_model, models.vmu_model(df_track),
                                same_as={**models.VMU_NAMES, "Intercept": "mu_other"})


def test_helpers_read_the_bambi_fit(notebook_model, df_track):
    """The helpers' parameters of each step are the ones Bambi predicts."""
    from bat_homing import posthoc
    from bat_homing.numerics import mixture_draws, stack_draws, step_parameter

    idata = notebook_model.fit(draws=20, tune=20, chains=2, cores=1, random_seed=1,
                               progressbar=False)
    notebook_model.predict(idata, kind="response_params")
    post = idata.posterior
    tag_idx, treat_idx, levels = models.indices(df_track)
    mu, eta_kappa, logit_w = mixture_draws(post, len(levels), individuals=True).of_individual(treat_idx, tag_idx)
    steps = {name: stack_draws(step_parameter(post, name)) for name in ("mu", "kappa", "w")}
    np.testing.assert_allclose(np.exp(1j * mu), np.exp(1j * steps["mu"]), atol=1e-9)
    np.testing.assert_allclose(softplus(eta_kappa), steps["kappa"])
    np.testing.assert_allclose(expit(logit_w), steps["w"])

    table = posthoc.vmu_convergence(idata)
    assert set(table.index) == set(VMU_BAMBI_CHECK_VARS)
    assert table["n"].sum() == 3 * (1 + 3 + N_BATS + 1)
    new_bats = posthoc.treatment_new_individual_average(idata, df_track, n_new_individuals=5)
    assert np.isfinite(new_bats.filter(like="_mean").to_numpy()).all()


def test_loader_adds_the_parameters_of_each_step(notebook_model, df_track, monkeypatch, recwarn):
    """The loaded fit gains mu, kappa, w and the log-likelihood, whatever the
    size of the blocks of draws they are computed in."""
    from bat_homing import fit
    from unwrap.posterior import graph_response_params

    idata = notebook_model.fit(draws=300, tune=20, chains=2, cores=1, random_seed=1,
                               progressbar=False)
    whole = graph_response_params(idata, notebook_model, ("mu", "kappa", "w"))
    monkeypatch.setenv("UNWRAP_PY_FIT_CACHE", "1")
    monkeypatch.setattr(fit.cache, "load_or_fit", lambda *args, **kwargs: idata)
    recwarn.clear()
    loaded = fit.load_vmu_bambi_fit(notebook_model, df_track, fit_fn=None)
    assert not [w for w in recwarn if "DataTree.ds" in str(w.message)]
    for name, values in whole.items():
        xr.testing.assert_identical(loaded.posterior[name].drop_attrs(), values.drop_attrs())
    assert loaded.log_likelihood["HeadingRadians"].shape == (2, 300, len(df_track))
    assert "1|tag" in loaded.posterior
    with pytest.raises(ValueError, match="chunk"):
        graph_response_params(idata, notebook_model, ("mu",), chunk=0)


def test_pymc_draws_are_a_fit_of_the_bambi_model(notebook_model, df_track):
    """The same draws give both models the same parameters and likelihood of
    each step, and Bambi predicts from them, for new bats too."""
    import pymc as pm
    from bat_homing import fit, posthoc
    from unwrap.posterior import graph_log_likelihood

    reference = models.vmu_model(df_track)
    names = sorted(set(models.VMU_NAMES.values()) - {"Heading_obs"})
    with reference:
        prior = pm.sample_prior_predictive(30, var_names=names, random_seed=1).prior
    pymc_fit = xr.DataTree.from_dict({"posterior": prior.to_dataset()})
    converted = fit.to_bambi(pymc_fit, notebook_model)
    assert set(converted.posterior.data_vars) == set(VMU_BAMBI_CHECK_VARS)
    assert list(converted.posterior["treatment_dim"].values) == ["2", "3", "4"]

    expected = pm.compute_log_likelihood(pymc_fit.copy(), model=reference, progressbar=False)
    np.testing.assert_allclose(
        graph_log_likelihood(converted, notebook_model).log_likelihood["HeadingRadians"].values,
        expected.log_likelihood["Heading_obs"].values, atol=1e-9)
    tag_idx, treat_idx, _ = models.indices(df_track)
    steps = posthoc.restore_per_obs_deterministics(pymc_fit, tag_idx, treat_idx).posterior
    new_bat = notebook_model.predict(converted, kind="response", inplace=False, random_seed=1,
                                     data=df_track.iloc[:4].assign(tag="new"),
                                     sample_new_groups=True)
    assert np.isfinite(new_bat.posterior_predictive["HeadingRadians"].values).all()
    notebook_model.predict(converted, kind="response_params")
    np.testing.assert_allclose(steps["kappa"].values, converted.posterior["kappa"].values)
    np.testing.assert_allclose(steps["p_goal"].values[..., 0], converted.posterior["w"].values)
    np.testing.assert_allclose(np.exp(1j * steps["mu"].values),
                               np.exp(1j * converted.posterior["mu"].values), atol=1e-9)


def test_directed_share_of_either_fit():
    """PyMC stores the shares of both components, Bambi that of the directed one."""
    from bat_homing.numerics import step_parameter

    w = np.random.default_rng(0).random((2, 3, 5))
    dims = ("chain", "draw", "obs")
    bambi_post = xr.Dataset({"w": (dims, w)})
    pymc_post = xr.Dataset({"p_goal": (dims + ("component",), np.stack([w, 1 - w], axis=-1))})
    for post in (bambi_post, pymc_post):
        xr.testing.assert_equal(step_parameter(post, "w").drop_vars("w", errors="ignore"),
                                xr.DataArray(w, dims=("chain", "draw", "step"), name=None))
