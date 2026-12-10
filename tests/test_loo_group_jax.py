"""The JAX backend of the group integral agrees with the NumPy backend."""

import numpy as np
import pytest

from unwrap.inference import group_marginal_log_likelihood

pytest.importorskip("jax")


def _data(n_groups, n_per, d_slopes, seed, flipped=False):
    rng = np.random.default_rng(seed)
    n = n_groups * n_per
    group = np.repeat(np.arange(n_groups), n_per)
    x = rng.normal(size=(d_slopes, n))
    # Some groups head against the predicted direction, so the integrand
    # over the concentration intercept has two modes.
    centre = np.where(flipped & (group % 3 == 0), np.pi - 0.3, 0.2)
    y = rng.vonmises(centre, 2.0 + rng.gamma(2.0, 1.0, n))
    S = 3
    mu = rng.normal(0, 0.1, (S, n))
    eta = rng.normal(0.8, 0.2, (S, 1)) + 0.3 * x[:1] if d_slopes else rng.normal(0.8, 0.2, (S, n))
    slopes = [(rng.uniform(0.2, 0.6, S), x[i]) for i in range(d_slopes)]
    return y, group, mu, eta, slopes, rng.uniform(0.5, 1.5, S), rng.uniform(5, 40, S)


@pytest.mark.parametrize("rule, d_slopes", [("sinh", 0), ("gauss_hermite", 1), ("gauss_hermite", 2),
                                            ("qmc", 0), ("qmc", 2), ("qmc", 4)])
@pytest.mark.parametrize("link", ["exp", "softplus"])
@pytest.mark.parametrize("with_kb", [True, False])
@pytest.mark.parametrize("flipped", [False, True])
def test_jax_matches_numpy(rule, d_slopes, link, with_kb, flipped):
    y, group, mu, eta, slopes, sd_a, kb = _data(6, 25, d_slopes, seed=d_slopes + 11,
                                                flipped=flipped)
    kw = dict(direction_kappa=kb if with_kb else None, concentration_sigma=sd_a,
              concentration_slopes=slopes or None, kappa_link=link, rule=rule,
              n_nodes=5, n_qmc=256, chunk=2)
    a, la = group_marginal_log_likelihood(y, group, mu, eta, **kw)
    b, lb = group_marginal_log_likelihood(y, group, mu, eta, backend="jax", **kw)
    assert np.array_equal(la, lb)
    np.testing.assert_allclose(b, a, rtol=0, atol=1e-8)


def test_rejects_unknown_backend():
    y, group, mu, eta, _, sd_a, _ = _data(2, 5, 0, seed=0)
    with pytest.raises(ValueError):
        group_marginal_log_likelihood(y, group, mu, eta, concentration_sigma=sd_a,
                                      backend="torch")
