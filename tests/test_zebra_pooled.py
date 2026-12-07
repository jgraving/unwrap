"""Flight-level terms of the pooled zebra models (``zebra_posthoc``).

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

zp = pytest.importorskip("zebra_posthoc")

OBS = ["observation066", "observation074", "observation088"]


def _posterior():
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
    post = _posterior()
    df = _steps()
    a = zp._level_draws(post, "Observation", df["Observation"].astype(str))
    assert a.shape == (2, 3, 6)
    np.testing.assert_array_equal(a[..., 0], 0.0)
    np.testing.assert_array_equal(a[..., 1], post["Observation"].to_numpy()[..., 0])
    np.testing.assert_array_equal(a[..., 5], post["Observation"].to_numpy()[..., 1])
    assert zp._level_draws(post, "1|Observation", OBS) is None


def test_observation_terms_add_fixed_and_interaction():
    post = _posterior()
    df = _steps()
    x = df["Approach"].to_numpy(float)
    mu, eta = zp._observation_terms(post, df, x)
    fe = post["Observation"].to_numpy()
    fx = post["Observation:Approach"].to_numpy()
    # Step 4 is observation074 after the approach: its direction plus the
    # flight's approach shift.
    np.testing.assert_allclose(mu[..., 4], fe[..., 0] + fx[..., 0])
    # Step 1 is observation074 before: no approach shift.
    np.testing.assert_allclose(mu[..., 1], fe[..., 0])
    np.testing.assert_allclose(eta[..., 2], post["kappa_1|Observation"].to_numpy()[..., 2])

    stacked = post.stack(sample=("chain", "draw"))
    mu_s, _ = zp._observation_terms(post, df, x, draws=[4, 1])
    np.testing.assert_allclose(
        mu_s[0, 4], stacked["Observation"].to_numpy()[0, 4]
        + stacked["Observation:Approach"].to_numpy()[0, 4])
    assert mu_s.shape == (2, 6)


def test_observation_terms_absent_for_single_flight_tables():
    post = _posterior()
    df = _steps().drop(columns="Observation")
    assert zp._observation_terms(post, df, df["Approach"].to_numpy(float)) == (0.0, 0.0)


def test_alignment_scale_survives_subsetting():
    rng = np.random.default_rng(1)
    a = rng.uniform(0.2, 1.0, 500)
    df = pd.DataFrame({"GroupAlignment": a,
                       "AlignmentZ": (a - a.mean()) / a.std(ddof=1)})
    m, s = zp._alignment_scale(df.iloc[:40])
    assert m == pytest.approx(a.mean())
    assert s == pytest.approx(a.std(ddof=1))


def test_loio_integrates_offsets_out():
    """The closed-form direction integral and Gauss-Hermite match a dense grid."""
    from scipy.special import i0e, logsumexp

    from unwrap.link import softplus

    def var(v, extra=()):
        return xr.DataArray(np.asarray(v, float).reshape((1, 2) + extra),
                            dims=("chain", "draw") + tuple(f"d{i}" for i in range(len(extra))))

    post = xr.Dataset({
        "Intercept": var([0.1, -0.2]), "Approach": var([0.3, 0.0]),
        "kappa_Intercept": var([1.0, 0.5]), "kappa_Approach": var([0.2, -0.1]),
        "1|Track_kappa": var([8.0, 3.0]), "kappa_1|Track_sigma": var([0.7, 1.2]),
    })
    idata = type("I", (), {"posterior": post})()
    df = pd.DataFrame({"Track": ["z"] * 4, "Approach": [0, 0, 1, 1],
                       "AlignmentZ": 0.0, "Heading": [0.2, -0.4, 1.1, 0.6]})
    ll, tracks = zp.loio_log_likelihood(idata, df, n_nodes=60)
    assert tracks == ["z"] and ll.shape == (1, 2, 1)

    y, x = df["Heading"].to_numpy(), df["Approach"].to_numpy(float)
    b = np.linspace(-np.pi, np.pi, 2001)[:-1]
    for s in range(2):
        p = {k: float(post[k].to_numpy().ravel()[s]) for k in post}
        a = np.linspace(-8, 8, 1601) * p["kappa_1|Track_sigma"]
        kap = softplus(p["kappa_Intercept"] + p["kappa_Approach"] * x
                       + a[:, None, None])                          # (A, 1, n)
        mu = p["Intercept"] + p["Approach"] * x + b[None, :, None]   # (1, B, n)
        l = np.sum(kap * np.cos(y - mu) - np.log(2 * np.pi * i0e(kap)) - kap, axis=-1)
        kb = p["1|Track_kappa"]
        lb = kb * np.cos(b) - np.log(2 * np.pi * i0e(kb)) - kb       # VonMises(0, kb)
        la = -0.5 * (a / p["kappa_1|Track_sigma"]) ** 2 \
            - np.log(np.sqrt(2 * np.pi) * p["kappa_1|Track_sigma"])
        ref = logsumexp(l + lb[None, :] + la[:, None]) \
            + np.log(b[1] - b[0]) + np.log(a[1] - a[0])
        assert ll[0, s, 0] == pytest.approx(ref, abs=1e-6)
