"""The JAX backend of the adaptive leave-one-group-out rule against NumPy."""
import sys

import numpy as np
import pytest

from unwrap.loo import group_marginal_log_likelihood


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
    from unwrap.integrals import adaptive

    # The import fails.
    monkeypatch.setitem(sys.modules, "unwrap.integrals.adaptive.jax", None)
    monkeypatch.delattr(adaptive, "jax", raising=False)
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


def test_jax_halves_batches_on_out_of_memory(monkeypatch):
    pytest.importorskip("jax")
    from unwrap.integrals.adaptive import jax as adaptive_jax

    y, g, mu, eta, x, kb, sa, sc = _data(seed=3, S=20)
    kw = dict(concentration_sigma=sa, direction_kappa=kb)
    ref, _ = group_marginal_log_likelihood(y, g, mu, eta, **kw)
    real = adaptive_jax.find_modes
    seen = []

    def small_device(c_u, *args, **kwargs):
        seen.append(c_u.shape[0])
        if c_u.shape[0] > 4:
            raise RuntimeError("RESOURCE_EXHAUSTED: Out of memory while trying to allocate")
        return real(c_u, *args, **kwargs)

    monkeypatch.setattr(adaptive_jax, "find_modes", small_device)
    monkeypatch.setattr(adaptive_jax, "BATCH_SIZES", {})
    out, _ = group_marginal_log_likelihood(y, g, mu, eta, backend="jax", **kw)
    np.testing.assert_allclose(out, ref, rtol=0, atol=1e-10)
    # 20 -> 10 -> 5 run out of memory; 2 fits and is kept
    assert seen[:3] == [20, 10, 5] and set(seen[3:]) == {2}
    assert list(adaptive_jax.BATCH_SIZES.values()) == [2]
    # later chunks and calls start at the size that fitted
    seen.clear()
    out, _ = group_marginal_log_likelihood(y, g, mu, eta, backend="jax", chunk=7, **kw)
    np.testing.assert_allclose(out, ref, rtol=0, atol=1e-10)
    assert set(seen) == {2}


def test_jax_reports_when_one_draw_does_not_fit(monkeypatch):
    pytest.importorskip("jax")
    from unwrap.integrals.adaptive import jax as adaptive_jax

    def no_memory(*args, **kwargs):
        raise RuntimeError("RESOURCE_EXHAUSTED: Out of memory")

    monkeypatch.setattr(adaptive_jax, "find_modes", no_memory)
    monkeypatch.setattr(adaptive_jax, "BATCH_SIZES", {})
    y, g, mu, eta, x, kb, sa, sc = _data(S=4)
    with pytest.raises(MemoryError, match="single draw"):
        group_marginal_log_likelihood(y, g, mu, eta, concentration_sigma=sa[:4], backend="jax")


def test_jax_other_errors_are_not_retried(monkeypatch):
    pytest.importorskip("jax")
    from unwrap.integrals.adaptive import jax as adaptive_jax

    def broken(*args, **kwargs):
        raise ValueError("something else")

    monkeypatch.setattr(adaptive_jax, "find_modes", broken)
    y, g, mu, eta, x, kb, sa, sc = _data(S=4)
    with pytest.raises(ValueError, match="something else"):
        group_marginal_log_likelihood(y, g, mu, eta, concentration_sigma=sa[:4], backend="jax")


def test_jax_start_batch_from_device_memory(monkeypatch):
    pytest.importorskip("jax")
    from unwrap.integrals.adaptive import jax as adaptive_jax

    class Device:
        def memory_stats(self):
            return {"bytes_limit": 8 * 2 ** 30, "bytes_in_use": 0}

    monkeypatch.setattr(adaptive_jax.jax, "devices", lambda: [Device()])
    # 15,629 observations, 3 effects, float64: about 13 MB per draw -> 256
    assert adaptive_jax.first_batch_size(15629, 3, 8) == 256
    assert adaptive_jax.first_batch_size(15629, 3, 4) == 512
    assert adaptive_jax.first_batch_size(10 ** 9, 3, 8) == 1
    monkeypatch.setattr(adaptive_jax.jax, "devices", lambda: [object()])
    assert adaptive_jax.first_batch_size(100, 1, 8) is None


def test_jax_node_padding_has_zero_weight():
    pytest.importorskip("jax")
    from unwrap.integrals.adaptive import jax as adaptive_jax

    U, LW = adaptive_jax.pad_nodes(np.ones((33, 2)), np.zeros(33))
    assert U.shape == (40, 2) and np.isneginf(LW[33:]).all() and (LW[:33] == 0).all()
    U, LW = adaptive_jax.pad_nodes(np.ones((32, 1)), np.zeros(32))
    assert U.shape == (32, 1)


@pytest.mark.parametrize("name", ["conc", "vm_conc_exp", "vm_slope_exp", "two_slopes",
                                  "slope_only"])
def test_jax_qmc_matches_numpy(name):
    pytest.importorskip("jax")
    y, g, mu, eta, x, kb, sa, sc = _data(S=8)
    kw = {**_cases(x, kb[:8], sa[:8], sc[:8])[name], "rule": "qmc", "n_qmc": 256}
    ref, _ = group_marginal_log_likelihood(y, g, mu, eta, **kw)
    out, _ = group_marginal_log_likelihood(y, g, mu, eta, backend="jax", chunk=4, **kw)
    np.testing.assert_allclose(out, ref, rtol=0, atol=1e-8)
