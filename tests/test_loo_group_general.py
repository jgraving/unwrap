"""General group effects in ``group_marginal_log_likelihood`` (``unwrap.group_integral``).

Each case is checked against a brute-force tensor grid over the effects,
with the likelihood written out independently below (small groups, so the
grid is cheap and accurate).
"""
from itertools import product

import numpy as np
import pytest
from scipy.special import i0e, logsumexp, log_softmax

from unwrap.loo import GroupEffect, group_marginal_log_likelihood

LOG_2PI = np.log(2 * np.pi)


def _loglik(y, mu, eta, logit, uniform):
    """Mixture log-likelihood per observation; mu, eta, logit: (..., n, K)."""
    kap = np.logaddexp(0.0, eta)
    comp = kap * (np.cos(y[:, None] - mu) - 1) - np.log(i0e(kap)) - LOG_2PI     # (..., n, K)
    if logit is None and not uniform and mu.shape[-1] == 1:
        return comp[..., 0]
    lg = logit if logit is not None else np.zeros_like(comp)
    if uniform:
        lg = np.concatenate([lg, np.zeros_like(lg[..., :1])], axis=-1)
        comp = np.concatenate([comp, np.full_like(comp[..., :1], -LOG_2PI)], axis=-1)
    return logsumexp(log_softmax(lg, axis=-1) + comp, axis=-1)


def _reference(y, mu, eta, logit, uniform, effects, scales, chol=None, n_z=None, n_b=None, zmax=8.0):
    """Brute-force log integral for one group and one draw.

    effects: list of (target, component, x or None, circular); scales: per
    effect, von Mises concentration or Normal SD; chol: Cholesky factor of
    the Normal effects' covariance (None: diagonal).
    """
    # Grid sizes keep the tensor grid near 2e6 points (trapezoid on smooth
    # periodic / Gaussian-tailed integrands converges geometrically).
    n_z = n_z or {1: 161, 2: 121, 3: 61}.get(len(effects), 25)
    n_b = n_b or {1: 721, 2: 361, 3: 121}.get(len(effects), 41)
    axes, logw = [], []
    for (t, k, x, circ), sc in zip(effects, scales):
        if circ:
            b = np.linspace(-np.pi, np.pi, n_b, endpoint=False)
            axes.append(b)
            logw.append(sc * (np.cos(b) - 1) - np.log(2 * np.pi * i0e(sc)) + np.log(2 * np.pi / n_b))
        else:
            z = np.linspace(-zmax, zmax, n_z)
            axes.append(z)
            logw.append(-0.5 * z * z - 0.5 * LOG_2PI + np.log(z[1] - z[0]))
    grids = np.meshgrid(*axes, indexing="ij")
    pts = np.stack([g.reshape(-1) for g in grids], axis=1)            # (Q, E)
    lw = sum(np.meshgrid(*logw, indexing="ij")).reshape(-1)
    normal = [i for i, e in enumerate(effects) if not e[3]]
    vals = pts.copy()
    if normal:
        L = np.diag([scales[i] for i in normal]) if chol is None else np.asarray(chol)
        vals[:, normal] = pts[:, normal] @ L.T
    m, e, lgt = (None if a is None else np.broadcast_to(a, (pts.shape[0],) + a.shape).copy()
                 for a in (mu, eta, logit))
    for i, (t, k, x, _) in enumerate(effects):
        add = vals[:, i][:, None] * (1.0 if x is None else x[None, :])
        {"mu": m, "kappa": e, "weight": lgt}[t][:, :, k] += add
    ll = _loglik(y, m, e, lgt, uniform).sum(axis=1)
    return float(logsumexp(ll + lw))


def _group_data(seed, n_groups=2, n_per=6, K=1, uniform=False):
    rng = np.random.default_rng(seed)
    n = n_groups * n_per
    group = np.repeat(np.arange(n_groups), n_per)
    y = rng.vonmises(0.3, 2.5, n)
    if uniform:
        y = np.where(rng.random(n) < 0.3, rng.uniform(-np.pi, np.pi, n), y)
    if K == 2:
        y = np.where(rng.random(n) < 0.4, rng.vonmises(2.5, 4.0, n), y)
    mu = np.zeros((n, K)) + (np.array([0.2, 2.4])[:K] if K == 2 else 0.2)
    eta = np.zeros((n, K)) + 1.5
    x = rng.normal(size=n)
    return y, group, mu, eta, x


def _compare(y, group, mu, eta, logit, uniform, effects, ref_effects, scales_per_draw,
             chol=None, tol=1e-4, **kw):
    """Run the package on two draws and compare every (draw, group) with the grid."""
    S = len(scales_per_draw[0])
    eff = []
    for (t, k, x, circ), sc in zip(effects, scales_per_draw):
        eff.append(GroupEffect(t, component=k, x=x, **({"kappa": sc} if circ else {"sigma": sc})))
    ll, labels, info = group_marginal_log_likelihood(
        y, group, np.broadcast_to(mu, (S,) + mu.shape), np.broadcast_to(eta, (S,) + eta.shape),
        weight_eta=None if logit is None else np.broadcast_to(logit, (S,) + logit.shape),
        uniform=uniform, effects=eff, effect_cholesky=chol, return_info=True, pair_batch=8, **kw)
    for s, g in product(range(S), range(labels.size)):
        sel = group == labels[g]
        xs = [(t, k, None if x is None else x[sel], c) for t, k, x, c in ref_effects]
        ref = _reference(y[sel], mu[sel], eta[sel], None if logit is None else logit[sel], uniform,
                         xs, [sc[s] for sc in scales_per_draw],
                         None if chol is None else chol[s])
        assert ll[s, g] == pytest.approx(ref, abs=tol), (s, g, info)
    return ll, info


jax = pytest.importorskip("jax")


def test_vmu_three_effects_nested():
    y, group, mu, eta, _ = _group_data(0, uniform=True)
    logit = np.full_like(mu, 1.0)
    eff = [("mu", 0, None, True), ("kappa", 0, None, False), ("weight", 0, None, False)]
    _, info = _compare(y, group, mu, eta, logit, True, eff, eff,
                       [np.array([4.0, 9.0]), np.array([0.8, 1.2]), np.array([1.0, 1.6])])
    assert info["rule"] == "nested"


def test_vmu_weight_only():
    y, group, mu, eta, _ = _group_data(1, uniform=True)
    logit = np.full_like(mu, 0.5)
    eff = [("weight", 0, None, False)]
    _compare(y, group, mu, eta, logit, True, eff, eff, [np.array([1.5, 0.5])])


def test_direction_slope_and_concentration():
    """A Normal slope on the mean direction (the old API has none)."""
    y, group, mu, eta, x = _group_data(2)
    eff = [("mu", 0, x, False), ("kappa", 0, None, False)]
    _compare(y, group, mu, eta, None, False, eff, eff, [np.array([0.3, 0.6]), np.array([0.7, 1.0])])


def test_two_component_mixture():
    y, group, mu, eta, _ = _group_data(3, K=2)
    logit = np.zeros_like(mu)
    logit[:, 1] = -0.3
    eff = [("mu", 0, None, True), ("weight", 1, None, False)]
    _compare(y, group, mu, eta, logit, False, eff, eff, [np.array([6.0, 3.0]), np.array([1.0, 0.6])])


def test_correlated_concentration_and_weight():
    y, group, mu, eta, _ = _group_data(4, uniform=True)
    logit = np.full_like(mu, 1.0)
    chol = np.array([np.linalg.cholesky(np.array([[0.8, 0.5], [0.5, 1.5]])),
                     np.linalg.cholesky(np.array([[1.2, -0.6], [-0.6, 0.9]]))])
    eff = [("kappa", 0, None, False), ("weight", 0, None, False)]
    _compare(y, group, mu, eta, logit, True, eff, eff, [np.ones(2), np.ones(2)], chol=chol)


def test_four_effects_use_qmc_with_diagnostic():
    y, group, mu, eta, x = _group_data(5, uniform=True)
    logit = np.full_like(mu, 1.0)
    eff = [("mu", 0, None, True), ("kappa", 0, None, False), ("weight", 0, None, False),
           ("kappa", 0, x, False)]
    with pytest.warns(UserWarning, match="quasi-Monte Carlo"):
        _, info = _compare(y, group, mu, eta, logit, True, eff, eff,
                           [np.array([5.0, 8.0]), np.array([0.6, 0.9]), np.array([0.8, 1.2]),
                            np.array([0.3, 0.5])],
                           tol=2e-2, n_qmc=4096)
    assert info["rule"] == "qmc"
    assert 0 <= info["qmc_max_diff"] < 2e-2


def test_general_path_matches_original_path():
    """A von Mises direction intercept and concentration intercept through
    ``effects`` agree with the original (closed-form direction) path."""
    y, group, mu, eta, _ = _group_data(6, n_per=10)
    S = 2
    kb, sa = np.array([6.0, 2.0]), np.array([0.9, 0.5])
    old, labels = group_marginal_log_likelihood(y, group, np.broadcast_to(mu[:, 0], (S, y.size)),
                                                np.broadcast_to(eta[:, 0], (S, y.size)),
                                                direction_kappa=kb, concentration_sigma=sa)
    new, labels2 = group_marginal_log_likelihood(
        y, group, np.broadcast_to(mu[:, 0], (S, y.size)), np.broadcast_to(eta[:, 0], (S, y.size)),
        effects=[GroupEffect("mu", kappa=kb), GroupEffect("kappa", sigma=sa)], pair_batch=8)
    np.testing.assert_array_equal(labels, labels2)
    np.testing.assert_allclose(new, old, atol=1e-5)


def test_numpy_backend_matches_jax():
    y, group, mu, eta, _ = _group_data(7, uniform=True)
    logit = np.full((2,) + mu.shape, 1.0)
    eff = [GroupEffect("mu", kappa=[4.0, 6.0]), GroupEffect("weight", sigma=[1.0, 1.4])]
    args = (y, group, np.broadcast_to(mu, (2,) + mu.shape), np.broadcast_to(eta, (2,) + eta.shape))
    a, _ = group_marginal_log_likelihood(*args, weight_eta=logit, effects=eff, backend="jax",
                                         pair_batch=8)
    b, _ = group_marginal_log_likelihood(*args, weight_eta=logit, effects=eff, backend="numpy",
                                         pair_batch=8)
    np.testing.assert_allclose(a, b, atol=1e-6)


def test_float32_is_close_to_float64():
    y, group, mu, eta, _ = _group_data(8, n_per=20, uniform=True)
    logit = np.full((2,) + mu.shape, 1.0)
    eff = [GroupEffect("mu", kappa=[4.0, 6.0]), GroupEffect("weight", sigma=[1.0, 1.4])]
    args = (y, group, np.broadcast_to(mu, (2,) + mu.shape), np.broadcast_to(eta, (2,) + eta.shape))
    a, _ = group_marginal_log_likelihood(*args, weight_eta=logit, effects=eff, pair_batch=8)
    b, _, info = group_marginal_log_likelihood(*args, weight_eta=logit, effects=eff, pair_batch=8,
                                               float32=True, return_info=True)
    np.testing.assert_allclose(b, a, atol=2e-3)
    assert info["float64_retries"] == 0


@pytest.mark.parametrize("population", [dict(direction_kappa=0.5), dict(direction_kappa=3.0),
                                        dict(direction_sigma=0.1), dict(direction_sigma=1.2),
                                        dict(direction_sigma=4.0)])
@pytest.mark.parametrize("n, kappa", [(2, 0.5), (100, 8.0)])
def test_a_direction_intercept_counts_the_circle_once(population, n, kappa):
    """Diffuse groups, whose direction can be anywhere, and narrow ones."""
    rng = np.random.default_rng(10)
    group = np.repeat(np.arange(5), n)
    y = rng.vonmises(rng.uniform(-np.pi, np.pi, 5)[group], kappa)
    args = y, group, np.zeros((1, 1)), np.full((1, 1), np.log(np.expm1(kappa)))
    exact, _ = group_marginal_log_likelihood(*args, **population)
    ((name, value),) = population.items()
    effect = GroupEffect("mu", **{name.removeprefix("direction_"): value})
    general, _ = group_marginal_log_likelihood(*args, effects=[effect], pair_batch=8)
    np.testing.assert_allclose(general, exact, atol=1e-6)


def test_diffuse_mixture_with_a_direction_intercept():
    """Few headings in both directions leave a group's direction open."""
    rng = np.random.default_rng(11)
    y, group = rng.uniform(-np.pi, np.pi, 8), np.repeat([0, 1], 4)
    mu, eta, logit = np.zeros((8, 1)), np.full((8, 1), 1.0), np.full((8, 1), 1.0)
    eff = [("mu", 0, None, True), ("weight", 0, None, False)]
    _compare(y, group, mu, eta, logit, True, eff, eff, [np.array([0.5, 3.0]), np.array([1.0, 0.6])])


def test_direction_intercept_and_slope():
    y, group, mu, eta, x = _group_data(12, n_per=12)
    eff = [("mu", 0, None, True), ("mu", 0, x, False)]
    _compare(y, group, mu, eta, None, False, eff, eff, [np.array([4.0, 9.0]), np.array([0.2, 0.3])],
             tol=2e-3)


@pytest.mark.parametrize("kw, match", [
    (dict(effects=[GroupEffect("weight", sigma=1.0)]), "weight logits"),
    (dict(effects=[GroupEffect("kappa", component=1, sigma=1.0)]), "component 1"),
])
def test_rejects_inconsistent_effects(kw, match):
    y, group, mu, eta, _ = _group_data(9)
    with pytest.raises(ValueError, match=match):
        group_marginal_log_likelihood(y, group, mu[:, 0], eta[:, 0], **kw)


def test_group_effect_validation():
    with pytest.raises(ValueError, match="von Mises population"):
        GroupEffect("kappa", kappa=2.0)
    with pytest.raises(ValueError, match="exactly one"):
        GroupEffect("mu")
    with pytest.raises(ValueError, match="target"):
        GroupEffect("rho", sigma=1.0)


def test_no_effects_is_the_plain_likelihood():
    from scipy.stats import vonmises

    rng = np.random.default_rng(0)
    y, g = rng.vonmises(0.0, 2.0, 20), np.repeat(np.arange(4), 5)
    mu, eta = rng.normal(0, 0.2, (3, 20)), rng.normal(1, 0.2, (3, 20))
    ll, _ = group_marginal_log_likelihood(y, g, mu, eta, effects=[], backend="numpy")
    each = vonmises.logpdf(y, np.logaddexp(0, eta), loc=mu)
    np.testing.assert_allclose(ll, each.reshape(3, 4, 5).sum(axis=2), rtol=1e-12)


def test_qmc_in_single_precision():
    """More than three effects with ``float32=True`` agree with double precision."""
    pytest.importorskip("jax")
    rng = np.random.default_rng(1)
    y, g = rng.vonmises(0.0, 2.0, 20), np.repeat(np.arange(4), 5)
    x = rng.normal(size=20)
    kw = dict(effects=[GroupEffect("mu", kappa=5.0), GroupEffect("mu", x=x, sigma=0.3),
                       GroupEffect("kappa", sigma=0.5), GroupEffect("kappa", x=x, sigma=0.3)],
              backend="jax", n_qmc=256)
    mu, eta = np.zeros((3, 20)), np.ones((3, 20))
    with pytest.warns(UserWarning, match="quasi-Monte Carlo"):
        double, _ = group_marginal_log_likelihood(y, g, mu, eta, **kw)
        single, _ = group_marginal_log_likelihood(y, g, mu, eta, float32=True, **kw)
    np.testing.assert_allclose(single, double, rtol=0, atol=5e-3)
