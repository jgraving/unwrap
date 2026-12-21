"""Leave-one-beetle-out integral of the beetle light model
(``notebooks/beetle_light_pollution/posthoc.light_group_log_likelihood``)."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest
import xarray as xr
from scipy.special import i0e, logsumexp

sys.path.insert(0, str(Path(__file__).parents[1] / "notebooks"))
from beetle_light_pollution import posthoc  # noqa: E402

from unwrap.inference import group_marginal_log_likelihood  # noqa: E402

PARAMS = {  # two draws (one chain)
    "Intercept": [0.3, -0.2], "Light": [1.1, 0.8],
    "kappa_Intercept": [2.0, 3.0], "kappa_Light": [0.5, -0.3],
    "1|Individual_kappa": [4.0, 2.5], "Light|Individual_kappa": [3.0, 6.0],
    "kappa_1|Individual_sigma": [0.8, 1.3], "kappa_Light|Individual_sigma": [0.6, 0.9],
}


class _Idata:
    def __init__(self, params):
        self.posterior = xr.Dataset({k: (("chain", "draw"), np.asarray(v, float)[None, :])
                                     for k, v in params.items()})


def _table(seed=3, n_off=6, n_on=5, beetles=("1", "2")):
    rng = np.random.default_rng(seed)
    rows = []
    for j, g in enumerate(beetles):
        for light, n in ((0, n_off), (1, n_on)):
            for v in rng.vonmises(0.5 * j + 1.2 * light, 4.0, n):
                rows.append({"Individual": g, "Light": light, "HeadingRadians": v})
    return pd.DataFrame(rows)


def _log_vm_norm(k):
    return np.log(2 * np.pi * i0e(k)) + k


def _brute_force(y, x, p, s):
    """Dense four-dimensional grid over (b0, b1, a0, a1) for draw s."""
    b = np.linspace(-np.pi, np.pi, 128, endpoint=False)
    db = 2 * np.pi / b.size
    z = np.linspace(-8, 8, 81)
    dz = z[1] - z[0]
    lz = -0.5 * z ** 2 - 0.5 * np.log(2 * np.pi)
    sa0, sa1 = p["kappa_1|Individual_sigma"][s], p["kappa_Light|Individual_sigma"][s]
    k0, k1 = p["1|Individual_kappa"][s], p["Light|Individual_kappa"][s]
    B1, Z0, Z1 = np.meshgrid(b, z, z, indexing="ij", sparse=True)
    prior_rest = (k1 * np.cos(B1) - _log_vm_norm(k1) + lz[None, :, None] + lz[None, None, :])
    per_b0 = []
    for b0 in b:  # loop over b0 to bound memory
        total = 0.0
        for yj, xj in zip(y, x):
            mu = p["Intercept"][s] + p["Light"][s] * xj + b0 + B1 * xj
            kap = np.logaddexp(0.0, p["kappa_Intercept"][s] + p["kappa_Light"][s] * xj
                               + sa0 * Z0 + sa1 * Z1 * xj)
            total = total + kap * np.cos(yj - mu) - _log_vm_norm(kap)
        per_b0.append(logsumexp(total + prior_rest) + k0 * np.cos(b0) - _log_vm_norm(k0))
    return float(logsumexp(per_b0) + 2 * np.log(db) + 2 * np.log(dz))


def test_matches_brute_force_integral():
    df = _table(n_off=4, n_on=3, beetles=("1",))
    p = {k: np.asarray(v, float) for k, v in PARAMS.items()}
    ll, labels = posthoc.light_group_log_likelihood(_Idata(PARAMS), df, n_grid=64,
                                                    n_nodes=12, backend="numpy")
    y, x = df["HeadingRadians"].to_numpy(), df["Light"].to_numpy()
    ref = [_brute_force(y, x, p, s) for s in range(2)]
    np.testing.assert_allclose(ll[:, 0], ref, atol=2e-3)


def test_grid_converges():
    df = _table()
    coarse, _ = posthoc.light_group_log_likelihood(_Idata(PARAMS), df, n_grid=32, backend="numpy")
    fine, _ = posthoc.light_group_log_likelihood(_Idata(PARAMS), df, n_grid=96, backend="numpy")
    np.testing.assert_allclose(coarse, fine, atol=1e-6)


def test_light_off_only_reduces_to_library():
    """Without light-on exits the light offsets integrate to one."""
    df = _table(n_on=0)
    ll, labels = posthoc.light_group_log_likelihood(_Idata(PARAMS), df, n_grid=16, backend="numpy")
    p = {k: np.asarray(v, float) for k, v in PARAMS.items()}
    ref, ref_labels = group_marginal_log_likelihood(
        df["HeadingRadians"].to_numpy(), df["Individual"].to_numpy(),
        p["Intercept"][:, None], p["kappa_Intercept"][:, None],
        direction_kappa=p["1|Individual_kappa"],
        concentration_sigma=p["kappa_1|Individual_sigma"])
    assert list(labels) == list(ref_labels)
    # The reference uses the one-dimensional sinh rule, the light model
    # adaptive Gauss-Hermite over two concentration effects.
    np.testing.assert_allclose(ll, ref, atol=1e-4)


# --- The treatment model: a free light-off direction per beetle, light-on
# offsets pooled around the population direction ``on`` -------------------

CONDITION = {**{k: v for k, v in PARAMS.items()
                if k.startswith("kappa_")},
             "on": [1.4, 0.6], "on|Individual_kappa": [12.0, 6.0]}


def _brute_force_condition(y, x, p, s):
    """Dense grid over (u_off, u_on, a0, a1) for draw s. The light-off
    direction u_off has a circular-uniform prior; the light-on direction is
    ``on + u_on`` with u_on von Mises. They act on disjoint exits, so each is
    integrated on its own grid."""
    u = np.linspace(-np.pi, np.pi, 256, endpoint=False)
    du = 2 * np.pi / u.size
    z = np.linspace(-8, 8, 161)
    dz = z[1] - z[0]
    lz = -0.5 * z ** 2 - 0.5 * np.log(2 * np.pi)
    Z0, Z1 = np.meshgrid(z, z, indexing="ij")
    total = lz[:, None] + lz[None, :]
    for light in (0, 1):
        acc = np.zeros(Z0.shape + u.shape)
        for yj, xj in zip(y, x):
            if xj != light:
                continue
            mu = p["on"][s] * xj + u
            kap = np.logaddexp(0.0, p["kappa_Intercept"][s] + p["kappa_Light"][s] * xj
                               + p["kappa_1|Individual_sigma"][s] * Z0
                               + p["kappa_Light|Individual_sigma"][s] * Z1 * xj)[..., None]
            acc = acc + kap * np.cos(yj - mu) - _log_vm_norm(kap)
        k_u = p["on|Individual_kappa"][s] if light else 0.0
        acc = acc + k_u * np.cos(u) - _log_vm_norm(k_u)
        total = total + logsumexp(acc, axis=-1) + np.log(du)
    return float(logsumexp(total) + 2 * np.log(dz))


def test_treatment_matches_brute_force_integral():
    df = _table(n_off=4, n_on=3, beetles=("1",))
    p = {k: np.asarray(v, float) for k, v in CONDITION.items()}
    ll, labels = posthoc.condition_group_log_likelihood(_Idata(CONDITION), df, n_nodes=48,
                                                        backend="numpy")
    y, x = df["HeadingRadians"].to_numpy(), df["Light"].to_numpy()
    ref = [_brute_force_condition(y, x, p, s) for s in range(2)]
    np.testing.assert_allclose(ll[:, 0], ref, atol=2e-3)


def test_treatment_light_off_only_reduces_to_library():
    """Without light-on exits only the free light-off direction and the
    baseline concentration offset remain: the library's baseline integral
    with a direction population of (near) zero concentration."""
    df = _table(n_on=0)
    ll, labels = posthoc.condition_group_log_likelihood(_Idata(CONDITION), df, n_nodes=96,
                                                        backend="numpy")
    p = {k: np.asarray(v, float) for k, v in CONDITION.items()}
    ref, ref_labels = group_marginal_log_likelihood(
        df["HeadingRadians"].to_numpy(), df["Individual"].to_numpy(),
        np.zeros((2, 1)), p["kappa_Intercept"][:, None],
        direction_kappa=np.full(2, 1e-9),
        concentration_sigma=p["kappa_1|Individual_sigma"])
    assert list(labels) == list(ref_labels)
    np.testing.assert_allclose(ll, ref, atol=1e-4)
