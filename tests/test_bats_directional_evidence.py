"""Directional evidence and goalward summaries of the bats.

The evidence math is pure numpy, but the functions live in
``notebooks/bat_homing/evidence.py`` (re-exported by ``posthoc``), whose
module-level imports (arviz/joblib/tqdm) are not guaranteed in every CI
dependency set, so the whole module skips when those are absent.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("arviz")
pytest.importorskip("joblib")
pytest.importorskip("tqdm")
pytest.importorskip("matplotlib")

_NOTEBOOKS = Path(__file__).resolve().parents[1] / "notebooks"
# posthoc re-exports its topic modules (relative imports), so it is imported
# as part of the bat_homing package.
sys.path.insert(0, str(_NOTEBOOKS))
from bat_homing import posthoc as ph  # noqa: E402

from unwrap.link import inverse_logit  # noqa: E402
from unwrap.mixture import directed_log_ratio  # noqa: E402


def _synthetic_draws(n_obs=30, n_draws=50, seed=0):
    rng = np.random.default_rng(seed)
    mu = rng.uniform(-np.pi, np.pi, size=(n_draws, n_obs))
    kappa = 10.0 ** rng.uniform(-2, 2.5, size=(n_draws, n_obs))
    w = rng.uniform(1e-6, 1 - 1e-6, size=(n_draws, n_obs))
    y = rng.uniform(-np.pi, np.pi, size=n_obs)
    return y, mu, kappa, w


def test_evidence_log_ratio_identity():
    """r/(1-r) divided by the weight odds equals exp(logB) per draw."""
    y, mu, kappa, w = _synthetic_draws()
    logB = directed_log_ratio(y[None, :], mu, kappa)
    logit_w = np.log(w) - np.log1p(-w)
    r = inverse_logit(logit_w + logB)
    lhs = (r / (1 - r)) / (w / (1 - w))
    assert np.max(np.abs(np.log(lhs) - logB)) < 1e-10


def test_evidence_independent_of_weight():
    """E does not use the mixture weight; the raw probability r does."""
    y, mu, kappa, _ = _synthetic_draws()
    e = inverse_logit(directed_log_ratio(y[None, :], mu, kappa))
    logB = directed_log_ratio(y[None, :], mu, kappa)
    r_a = inverse_logit(np.log(0.2) - np.log1p(-0.2) + logB)
    r_b = inverse_logit(np.log(0.8) - np.log1p(-0.8) + logB)
    assert np.array_equal(e, inverse_logit(logB))
    assert np.max(np.abs(r_a - r_b)) > 1e-3


def test_evidence_half_at_zero_concentration():
    y, mu = _synthetic_draws()[:2]
    kappa0 = np.zeros_like(mu)
    assert np.max(np.abs(directed_log_ratio(y, mu, kappa0))) < 1e-12


def test_evidence_finite_at_extreme_kappa():
    kx = np.array([1e-8, 1e-3, 1.0, 50.0, 700.0, 701.0, 1e4])
    out = directed_log_ratio(np.array([0.0]), np.array([0.0]), kx)
    assert np.isfinite(out).all()


def test_goalward_summary_is_directed_component_sector_probability():
    """goal30/goal90 are the von Mises component's mass within ±30°/±90°,
    with no mixture weight; a concentrated component on the goal is near 1
    and a near-uniform one is near d/180."""
    import xarray as xr
    from scipy.stats import vonmises

    n_chain, n_draw = 2, 100
    rng = np.random.default_rng(1)

    def var(values, extra=None):
        values = np.asarray(values, float)
        dims = ("chain", "draw") + (() if extra is None else (extra,))
        shape = (n_chain, n_draw) + (() if extra is None else (values.shape[-1],))
        return (dims, np.broadcast_to(values, shape).copy())

    eta_k0 = np.log(np.expm1(20.0))       # control: kappa 20
    eta_k_flat = np.log(np.expm1(1e-3))   # treatment: kappa ~ 0
    posterior = xr.Dataset({
        "mu0": var(rng.normal(0.0, 0.01, (n_chain, n_draw))),
        "logit_p0": var(np.full((n_chain, n_draw), -2.0)),  # p ~ 0.12
        "eta_kappa0": var(np.full((n_chain, n_draw), eta_k0)),
        "beta_treat": var(np.zeros(1), "treat"),
        "kappa_treat": var(np.full(1, eta_k_flat - eta_k0), "treat"),
        "mu_treat": var(np.zeros(1), "treat"),
    })
    idata = type("I", (), {"posterior": posterior})()
    df_fit = pd.DataFrame({"treatment": [1, 2], "treatmentName": ["control", "flat"]})

    out = ph.summarize_pop_p_kappa_mu_density0_goalward_alignment0_by_treatment(
        idata, df_fit, max_draws=None)

    assert {"goal30_mean", "goal90_lo", "goal90_hi"} <= set(out.columns)
    assert not any(c.startswith("mass45") for c in out.columns)
    ctrl, flat = out.iloc[0], out.iloc[1]
    expected = vonmises.cdf(np.pi / 6, 20.0) - vonmises.cdf(-np.pi / 6, 20.0)
    assert abs(ctrl["goal30_mean"] - expected) < 1e-3   # p does not enter
    assert abs(flat["goal30_mean"] - 30 / 180) < 1e-3
    assert abs(flat["goal90_mean"] - 90 / 180) < 1e-3
    assert out.attrs["uniform_goalward"] == {"goal30": 30 / 180, "goal90": 0.5}
