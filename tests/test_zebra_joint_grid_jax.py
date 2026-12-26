"""The JAX kernel of ``zebra_group_escape.posthoc.joint_density_grid`` against NumPy.

Random predictors only: no ``unwrap-data`` checkout and no sampling.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "notebooks"))

pytest.importorskip("jax")
models = pytest.importorskip("zebra_group_escape.models")
step_terms = pytest.importorskip("zebra_group_escape.step_terms")
from zebra_group_escape.decomposition import jax as decomposition_jax  # noqa: E402


def test_window_density_grid_matches_numpy():
    rng = np.random.default_rng(0)
    G, H, D, N = 5, 4, 7, 9
    eta_x = rng.normal(0.5, 1.0, (G, D, N))
    d_y = rng.normal(0.0, 0.5, (H, D))
    mu = rng.normal(0.0, 0.3, D)
    got = decomposition_jax.window_density_grid(eta_x, d_y, mu)
    want = np.array([step_terms.window_density(mu[None, :, None],
                                        models.kappa_from_eta(eta_x + dy[None, :, None]))
                     .mean(axis=(1, 2)) for dy in d_y])
    assert got.shape == (H, G)
    np.testing.assert_allclose(got, want, rtol=1e-12, atol=1e-14)
