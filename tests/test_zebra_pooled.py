"""Flight-level terms of the pooled zebra models (``zebra_group_escape.posthoc``).

Synthetic posteriors only: no ``unwrap-data`` checkout and no sampling.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "notebooks"))

# unwrap.trajectory, which data.py imports, needs these; not in the minimum install.
pytest.importorskip("joblib")
pytest.importorskip("numba")

from zebra_group_escape import data  # noqa: E402

zp = pytest.importorskip("zebra_group_escape.posthoc")
step_terms = pytest.importorskip("zebra_group_escape.step_terms")

OBS = ["observation066", "observation074", "observation088"]


def posterior_dataset():
    rng = np.random.default_rng(0)
    c, d = 2, 3

    def da(name, levels):
        return xr.DataArray(rng.normal(size=(c, d, len(levels))),
                            dims=("chain", "draw", f"{name}_dim"),
                            coords={f"{name}_dim": levels})

    return xr.Dataset({
        # Fixed effects carry every level but the reference.
        "Observation": da("Observation", OBS[1:]),
        "Observation:Approach": da("Observation:Approach", OBS[1:]),
        "kappa_1|Observation": da("Observation__factor", OBS),
    })


def _steps():
    return pd.DataFrame({
        "Observation": pd.Categorical(OBS * 2, categories=OBS),
        "Approach": [0, 0, 0, 1, 1, 1],
    })


def test_level_draws_zero_for_reference_level():
    post = posterior_dataset()
    df = _steps()
    a = step_terms.level_draws(post, "Observation", df["Observation"].astype(str))
    assert a.shape == (2, 3, 6)
    np.testing.assert_array_equal(a[..., 0], 0.0)
    np.testing.assert_array_equal(a[..., 1], post["Observation"].to_numpy()[..., 0])
    np.testing.assert_array_equal(a[..., 5], post["Observation"].to_numpy()[..., 1])
    assert step_terms.level_draws(post, "1|Observation", OBS) is None


def test_observation_terms_add_fixed_and_interaction():
    post = posterior_dataset()
    df = _steps()
    x = df["Approach"].to_numpy(float)
    mu, eta = step_terms.observation_terms(post, df, x)
    fe = post["Observation"].to_numpy()
    fx = post["Observation:Approach"].to_numpy()
    # Step 4 is observation074 after the approach: its direction plus the
    # flight's approach shift.
    np.testing.assert_allclose(mu[..., 4], fe[..., 0] + fx[..., 0])
    # Step 1 is observation074 before: no approach shift.
    np.testing.assert_allclose(mu[..., 1], fe[..., 0])
    np.testing.assert_allclose(eta[..., 2], post["kappa_1|Observation"].to_numpy()[..., 2])

    stacked = post.stack(sample=("chain", "draw"))
    mu_s, _ = step_terms.observation_terms(post, df, x, draws=[4, 1])
    np.testing.assert_allclose(
        mu_s[0, 4], stacked["Observation"].to_numpy()[0, 4]
        + stacked["Observation:Approach"].to_numpy()[0, 4])
    assert mu_s.shape == (2, 6)


def test_observation_terms_absent_for_single_flight_tables():
    post = posterior_dataset()
    df = _steps().drop(columns="Observation")
    assert step_terms.observation_terms(post, df, df["Approach"].to_numpy(float)) == (0.0, 0.0)


def test_alignment_to_z_survives_subsetting():
    """The alignment predictor is read back from the columns, so a subset keeps the scale."""
    rng = np.random.default_rng(1)
    a = rng.uniform(0.2, 1.0, 500)
    df = pd.DataFrame({"GroupAlignment": a,
                       "AlignmentZ": data.standardized_alignment(a)})
    np.testing.assert_allclose(step_terms.alignment_to_z(df.iloc[:40], a[:5]),
                               df["AlignmentZ"].to_numpy()[:5], atol=1e-10)


def test_alignment_predictor_is_the_reversed_angular_spread():
    np.testing.assert_allclose(data.alignment_predictor([0.0, 0.5, 1.0]),
                               [-np.sqrt(2.0), -1.0, 0.0], atol=1e-12)
    assert np.isfinite(data.alignment_predictor(1.0 + 1e-15))
