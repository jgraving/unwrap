"""The mixture the bat notebook writes in Bambi is the PyMC model of the pinned fit."""
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest
import xarray as xr

bmb = pytest.importorskip("bambi")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "notebooks"))

from bat_homing import fit, models  # noqa: E402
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


def test_bambi_draws_read_like_the_pinned_ones(notebook_model, df_track):
    """Renamed Bambi draws give the per-step parameters Bambi itself predicts."""
    from bat_homing import posthoc

    idata = notebook_model.fit(draws=20, tune=20, chains=2, cores=1, random_seed=1,
                               progressbar=False)
    renamed = fit.with_pinned_names(idata)
    assert set(renamed.posterior.data_vars) == set(models.VMU_NAMES.values()) - {"Heading_obs"}
    xr.testing.assert_equal(renamed.sample_stats["diverging"], idata.sample_stats["diverging"])

    tag_idx, treat_idx, _ = models.indices(df_track)
    steps = posthoc.restore_per_obs_deterministics(renamed, tag_idx, treat_idx).posterior
    notebook_model.predict(idata, kind="response_params")
    np.testing.assert_allclose(np.exp(1j * steps["mu"].values),
                               np.exp(1j * idata.posterior["mu"].values), atol=1e-9)
    np.testing.assert_allclose(steps["kappa"].values, idata.posterior["kappa"].values)
    np.testing.assert_allclose(steps["p_goal"].values[..., 0], idata.posterior["w"].values)
    np.testing.assert_allclose(
        softplus(renamed.posterior["eta_kappa0"].values + renamed.posterior["sigma_kappa_tag"].values
                 * renamed.posterior["eta_kappa_tag"].values[..., 0]),
        idata.posterior["kappa"].values[..., 0])
