"""The JAX backend of the adaptive leave-one-group-out rule against NumPy."""
import sys

import numpy as np
import pytest

from unwrap.inference import group_marginal_log_likelihood


def _data(seed=1, n=240, S=24):
    rng = np.random.default_rng(seed)
    g = rng.integers(0, 6, n)
    y = rng.vonmises(0.5, 2.0, n)
    # one group heading against the prediction: two modes with a direction offset
    y[g == 3] = rng.vonmises(np.pi, 3.0, int((g == 3).sum()))
    mu = 0.05 * rng.normal(size=(S, n))
    eta = 0.8 + 0.05 * rng.normal(size=(S, n))
    x = rng.normal(size=n)
    kb = 20 + rng.normal(size=S)
    sa = 1 + 0.05 * rng.normal(size=S)
    sc = 0.4 + 0.02 * rng.normal(size=S)
    return y, g, mu, eta, x, kb, sa, sc


def _cases(x, kb, sa, sc):
    return {
        "conc": dict(concentration_sigma=sa),
        "vm_conc": dict(concentration_sigma=sa, direction_kappa=kb),
        "vm_conc_exp": dict(concentration_sigma=sa, direction_kappa=kb, kappa_link="exp"),
        "identity": dict(concentration_sigma=0.1 * sa, kappa_link="identity"),
        "vm_slope_exp": dict(concentration_sigma=sa, direction_kappa=kb, kappa_link="exp",
                             concentration_slopes=[(sc, x)], n_nodes=7),
        "two_slopes": dict(concentration_sigma=sa, concentration_slopes=[(sc, x), (sc, x ** 2)],
                           n_nodes=5),
        "slope_only": dict(direction_kappa=kb, concentration_slopes=[(sc, x)]),
    }


CASES = ["conc", "vm_conc", "vm_conc_exp", "identity", "vm_slope_exp", "two_slopes",
         "slope_only"]


@pytest.mark.parametrize("name", CASES)
def test_jax_matches_numpy(name):
    pytest.importorskip("jax")
    y, g, mu, eta, x, kb, sa, sc = _data()
    kw = _cases(x, kb, sa, sc)[name]
    ref, labels = group_marginal_log_likelihood(y, g, mu, eta, **kw)
    out, labels_j = group_marginal_log_likelihood(y, g, mu, eta, backend="jax", chunk=16, **kw)
    assert np.array_equal(labels, labels_j)
    np.testing.assert_allclose(out, ref, rtol=0, atol=1e-10)
    out32, _ = group_marginal_log_likelihood(y, g, mu, eta, backend="jax", float32=True, **kw)
    np.testing.assert_allclose(out32, ref, rtol=0, atol=5e-3)


def test_jax_constant_within_group():
    pytest.importorskip("jax")
    y, g, mu, eta, x, kb, sa, sc = _data(seed=2)
    kw = dict(concentration_sigma=sa, direction_kappa=kb)
    ref, _ = group_marginal_log_likelihood(y, g, mu[:, :1], eta[:, :1], **kw)
    out, _ = group_marginal_log_likelihood(y, g, mu[:, :1], eta[:, :1], backend="jax", **kw)
    np.testing.assert_allclose(out, ref, rtol=0, atol=1e-10)


def test_jax_callable_link_falls_back():
    pytest.importorskip("jax")
    y, g, mu, eta, x, kb, sa, sc = _data(S=4)
    link = lambda v: np.logaddexp(0.0, v)  # noqa: E731
    ref, _ = group_marginal_log_likelihood(y, g, mu, eta, concentration_sigma=sa[:4],
                                           kappa_link=link)
    with pytest.warns(UserWarning, match="kappa_link by name"):
        out, _ = group_marginal_log_likelihood(y, g, mu, eta, concentration_sigma=sa[:4],
                                               kappa_link=link, backend="jax")
    np.testing.assert_array_equal(out, ref)


def test_falls_back_without_jax(monkeypatch):
    import unwrap

    monkeypatch.setitem(sys.modules, "unwrap._loio_jax", None)   # import fails
    monkeypatch.delattr(unwrap, "_loio_jax", raising=False)
    y, g, mu, eta, x, kb, sa, sc = _data(S=4)
    ref, _ = group_marginal_log_likelihood(y, g, mu, eta, concentration_sigma=sa[:4])
    with pytest.warns(UserWarning, match="needs JAX"):
        out, _ = group_marginal_log_likelihood(y, g, mu, eta, concentration_sigma=sa[:4],
                                               backend="jax")
    np.testing.assert_array_equal(out, ref)


def test_rejects_unknown_backend():
    y, g, mu, eta, x, kb, sa, sc = _data(S=2)
    with pytest.raises(ValueError, match="backend"):
        group_marginal_log_likelihood(y, g, mu, eta, concentration_sigma=sa[:2], backend="cuda")
