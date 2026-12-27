"""The JAX backend of ``zebra_group_escape.posthoc.approach_decomposition`` against NumPy.

A small synthetic posterior and step table: no ``unwrap-data`` checkout and no
sampling.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "notebooks"))

zp = pytest.importorskip("zebra_group_escape.posthoc")

TERMS = ("SpeedZ", "SpeedSq", "NeighborSpeedZ", "DistanceZ", "AlignmentZ")


class _Fit:
    def __init__(self, posterior):
        self.posterior = posterior


def _fit(seed=0, chains=2, draws=15, scale=0.2):
    rng = np.random.default_rng(seed)

    def da(loc, sd, positive=False):
        v = rng.normal(loc, sd, (chains, draws))
        return (("chain", "draw"), np.abs(v) if positive else v)

    post = {"Intercept": da(0.1, 0.05), "Approach": da(-0.2, 0.05),
            "1|Track_kappa": da(20.0, 4.0, True),
            "kappa_Intercept": da(1.0, scale), "kappa_Approach": da(-0.3, scale),
            "kappa_1|Track_sigma": da(0.4, 0.1, True),
            "kappa_Approach|Track_sigma": da(0.3, 0.1, True)}
    for t in TERMS:
        post[f"kappa_{t}"] = da(0.3, scale)
        post[f"kappa_Approach:{t}"] = da(0.1, scale)
    post["kappa_AlignmentZ|Track_sigma"] = da(0.2, 0.05, True)
    return _Fit(xr.Dataset(post))


def _steps(n=120, seed=1):
    rng = np.random.default_rng(seed)
    df = pd.DataFrame(rng.normal(size=(n, len(TERMS))), columns=list(TERMS))
    df["SpeedSq"] = df["SpeedZ"] ** 2 - 1.0
    df["Approach"] = np.arange(n) % 2
    return df


@pytest.mark.parametrize("stat", ["density", "mrl"])
@pytest.mark.parametrize("within", ["interventional", "conditional"])
def test_jax_matches_numpy(stat, within):
    pytest.importorskip("jax")
    kw = dict(stat=stat, within=within, n_draws=12, n_pairs=30, n_individuals=3, n_theta=21)
    a = zp.approach_decomposition(_fit(), _steps(), backend="numpy", **kw)
    b = zp.approach_decomposition(_fit(), _steps(), backend="jax", **kw)
    assert list(a["contrib"]["factor"]) == list(b["contrib"]["factor"])
    assert a["contrib"]["mean"].abs().max() > 1e-3          # not a trivial case
    for col in ("mean", "lo", "hi", "share"):
        np.testing.assert_allclose(b["contrib"][col], a["contrib"][col],
                                   rtol=1e-9, atol=1e-12)
    for k in ("pre", "direct", "post"):
        np.testing.assert_allclose(b["R"][k], a["R"][k], rtol=1e-11)
        np.testing.assert_allclose(b["density"][k], a["density"][k], rtol=1e-11)


def test_jax_matches_numpy_at_high_concentration():
    """Large ``kappa`` (up to the cap at ``exp(50)``) stays finite and equal."""
    pytest.importorskip("jax")
    fit = _fit()
    fit.posterior["kappa_Intercept"] = fit.posterior["kappa_Intercept"] + 12.0
    kw = dict(n_draws=12, n_pairs=30, n_individuals=3, n_theta=21)
    a = zp.approach_decomposition(fit, _steps(), backend="numpy", **kw)
    b = zp.approach_decomposition(fit, _steps(), backend="jax", **kw)
    for k in ("pre", "direct", "post"):
        assert np.isfinite(b["density"][k]).all()
        np.testing.assert_allclose(b["R"][k], a["R"][k], rtol=1e-7)


def test_contributions_of_a_fixed_seed():
    """The table for one seed, recorded before the function was split into steps."""
    out = zp.approach_decomposition(_fit(), _steps(), backend="numpy", n_draws=12, n_pairs=30,
                                    n_individuals=3, n_theta=21)["contrib"].set_index("factor")
    expected = pd.DataFrame(
        [("Direct", -0.04432314147565, -0.12098257134336, 0.10283270077621),
         ("Speed", 0.04413213520990, 0.02300991656291, 0.05837759023916),
         ("Neighbor distance", -0.03518034434589, -0.05400554800340, 0.00186504730330),
         ("Neighbor alignment", -0.00880224196485, -0.02099924054559, 0.00024037602500),
         ("Total", -0.04417359257648, -0.14191740403182, 0.10963991066972),
         ("Indirect", 0.00014954889917, -0.02247030845949, 0.04581415956053)],
        columns=["factor", "mean", "lo", "hi"]).set_index("factor")
    assert list(out.index) == list(expected.index)
    np.testing.assert_allclose(out[["mean", "lo", "hi"]], expected, rtol=0, atol=1e-9)


def test_unknown_backend_is_refused():
    with pytest.raises(ValueError, match="backend"):
        zp.approach_decomposition(_fit(), _steps(), backend="torch")
