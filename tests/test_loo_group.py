"""Tests for leave-one-group-out with integrated group effects
(``unwrap.loo.group_marginal_log_likelihood`` / ``loo_group_marginal``)."""
import numpy as np
import pytest
import arviz as az
from scipy.special import i0e, logsumexp
from scipy.stats import vonmises

from unwrap.group_integral.normal_direction import normal_direction_integral
from unwrap.loo import (
    GroupLOO, compare_elpd, group_marginal_log_likelihood, loo_group_marginal, psis_group_loo,
    relative_efficiency,
)


def _softplus(x):
    return np.logaddexp(0.0, x)


def _grid_reference(y, mu, eta, *, kb=None, sd_b=None, sd_a=None):
    """Brute-force log of the double integral on a dense grid (one group, one draw)."""
    if kb is not None:
        b = np.linspace(-np.pi, np.pi, 4001)[:-1]
        lb = kb * np.cos(b) - np.log(2 * np.pi * i0e(kb)) - kb
        db = np.log(b[1] - b[0])
    elif sd_b is not None:
        b = np.linspace(-9, 9, 4001) * sd_b
        lb = -0.5 * (b / sd_b) ** 2 - np.log(np.sqrt(2 * np.pi) * sd_b)
        db = np.log(b[1] - b[0])
    else:
        b, lb, db = np.zeros(1), np.zeros(1), 0.0
    if sd_a is not None:
        a = np.linspace(-9, 9, 1801) * sd_a
        la = -0.5 * (a / sd_a) ** 2 - np.log(np.sqrt(2 * np.pi) * sd_a)
        da = np.log(a[1] - a[0])
    else:
        a, la, da = np.zeros(1), np.zeros(1), 0.0
    kap = _softplus(eta[None, None, :] + a[:, None, None])           # (A, 1, n)
    m = mu[None, None, :] + b[None, :, None]                         # (1, B, n)
    ll = np.sum(kap * np.cos(y - m) - np.log(2 * np.pi * i0e(kap)) - kap, axis=-1)
    return float(logsumexp(ll + lb[None, :] + la[:, None]) + db + da)


@pytest.fixture
def one_group():
    rng = np.random.default_rng(1)
    n = 6
    y = rng.vonmises(0.4, 2.0, n)
    mu = np.stack([0.3 + 0.2 * np.arange(n) / n, -0.1 + 0.0 * np.arange(n)])   # (2, n)
    eta = np.stack([np.full(n, 1.0), 0.5 + 0.3 * np.arange(n) / n])
    return y, mu, eta


@pytest.mark.parametrize("case", [
    dict(),
    dict(sd_a=[0.7, 1.2]),
    dict(kb=[8.0, 3.0]),
    dict(sd_b=[0.4, 0.9]),
    dict(kb=[8.0, 3.0], sd_a=[0.7, 1.2]),
    dict(sd_b=[0.4, 0.9], sd_a=[0.7, 1.2]),
])
def test_marginal_matches_dense_grid(one_group, case):
    y, mu, eta = one_group
    ll, labels = group_marginal_log_likelihood(
        y, np.zeros(y.size, int), mu, eta,
        direction_kappa=case.get("kb"), direction_sigma=case.get("sd_b"),
        concentration_sigma=case.get("sd_a"))
    assert ll.shape == (2, 1) and labels.tolist() == [0]
    for s in range(2):
        ref = _grid_reference(y, mu[s], eta[s],
                              **{k: (None if v is None else v[s]) for k, v in case.items()})
        assert ll[s, 0] == pytest.approx(ref, abs=1e-6)


def test_no_offsets_is_sum_of_logpdfs(one_group):
    y, mu, eta = one_group
    ll, _ = group_marginal_log_likelihood(y, np.zeros(y.size), mu, eta)
    ref = vonmises.logpdf(y, _softplus(eta), loc=mu).sum(axis=1)
    np.testing.assert_allclose(ll[:, 0], ref, rtol=1e-12)


def test_groups_are_sorted_and_chunking_is_invisible():
    rng = np.random.default_rng(2)
    n, S = 40, 7
    group = rng.choice(["c", "a", "b"], n)
    y = rng.vonmises(0.0, 1.0, n)
    mu = rng.normal(0, 0.3, (S, n))
    eta = rng.normal(1, 0.3, (S, n))
    kw = dict(direction_kappa=np.full(S, 4.0), concentration_sigma=np.full(S, 0.5))
    ll, labels = group_marginal_log_likelihood(y, group, mu, eta, chunk=3, **kw)
    ll_all, _ = group_marginal_log_likelihood(y, group, mu, eta, chunk=100, **kw)
    assert labels.tolist() == ["a", "b", "c"]
    np.testing.assert_allclose(ll, ll_all, rtol=1e-13)
    # each column depends only on its own group's observations
    m = group == "b"
    ll_b, _ = group_marginal_log_likelihood(y[m], group[m], mu[:, m], eta[:, m], **kw)
    np.testing.assert_allclose(ll[:, 1], ll_b[:, 0], rtol=1e-13)


def test_rejects_two_direction_offsets(one_group):
    y, mu, eta = one_group
    with pytest.raises(ValueError):
        group_marginal_log_likelihood(y, np.zeros(y.size), mu, eta,
                                      direction_kappa=[1, 1], direction_sigma=[1, 1])


def _simulated_fit(n_groups=12, n_per=15, nc=2, nd=300, seed=3, shift=0.0):
    """A fake posterior for a kappa-random-intercept model, with draws near the truth."""
    rng = np.random.default_rng(seed)
    g = np.repeat(np.arange(n_groups), n_per)
    a = rng.normal(0, 0.6, n_groups)
    y = rng.vonmises(0.5, _softplus(1.2 + a[g]))
    mu = 0.5 + shift + rng.normal(0, 0.03, (nc, nd))
    eta0 = 1.2 + rng.normal(0, 0.05, (nc, nd))
    sigma = np.abs(0.6 + rng.normal(0, 0.05, (nc, nd)))
    idata = az.from_dict({
        "posterior": {"Intercept": mu, "kappa_Intercept": eta0, "kappa_1|g_sigma": sigma},
        "observed_data": {"y": y}})
    n = y.size
    mu_obs = np.broadcast_to(mu[..., None], (nc, nd, n))
    eta_obs = np.broadcast_to(eta0[..., None], (nc, nd, n))
    return idata, g, mu_obs, eta_obs


def test_loo_group_marginal_end_to_end():
    idata, g, mu, eta = _simulated_fit()
    res = loo_group_marginal(idata, g, mu=mu, eta=eta,
                             concentration_sigma="kappa_1|g_sigma", n_nodes=30)
    assert isinstance(res, GroupLOO)
    assert res.groups.tolist() == list(range(12))
    assert res.log_lik.dims == ("chain", "draw", "group")
    assert np.isfinite(res.elpd) and res.se > 0
    assert res.elpd_i.shape == res.pareto_k.shape == (12,)
    # the same posterior given as kappa through the inverse link
    res_k = loo_group_marginal(idata, g, mu=mu, kappa=_softplus(eta),
                               concentration_sigma="kappa_1|g_sigma", n_nodes=30)
    np.testing.assert_allclose(res_k.elpd_i, res.elpd_i, rtol=1e-9)
    # leaving a group out can only lower its score below the in-sample mean,
    # and with a posterior this tight not by much
    ll = res.log_lik.values.reshape(-1, 12)
    in_sample = logsumexp(ll, axis=0) - np.log(ll.shape[0])
    assert np.all(res.elpd_i <= in_sample + 1e-9)
    assert np.all(in_sample - res.elpd_i < 0.2)


def test_psis_uses_the_efficiency_of_each_groups_likelihood():
    """Autocorrelated draws have a relative efficiency below 1, and each group
    is smoothed with its own, as if it were scored alone with that value."""
    rng = np.random.default_rng(5)
    x = rng.normal(size=(4, 1000, 3))
    for t in range(1, 1000):  # AR(1) with a different correlation per group
        x[:, t] = [0.0, 0.5, 0.9] * x[:, t - 1] + np.sqrt(1 - np.square([0, 0.5, 0.9])) * x[:, t]
    log_lik = -2 - 0.3 * x ** 2
    res = psis_group_loo(log_lik, ["a", "b", "c"])
    r_eff = relative_efficiency(log_lik)
    np.testing.assert_allclose(res.info["r_eff"], r_eff)
    assert 0.8 < r_eff[0] < 1.3 and r_eff[2] < r_eff[1] < r_eff[0] and r_eff[2] < 0.3
    for i in range(3):
        two = az.from_dict({"posterior": {"_": x[..., 0]},
                            "log_likelihood": {"group": log_lik[..., [i, (i + 1) % 3]]}})
        alone = az.loo(two, pointwise=True, reff=float(r_eff[i]))
        np.testing.assert_allclose([res.elpd_i[i], res.pareto_k[i]],
                                   [alone.elpd_i.values[0], alone.pareto_k.values[0]])
    np.testing.assert_allclose(res.loo.elpd, res.elpd)
    # one chain: no estimate, as in ArviZ
    np.testing.assert_array_equal(relative_efficiency(log_lik[:1]), 1)


def test_needs_refit_lists_high_k_groups():
    idata, g, mu, eta = _simulated_fit()
    res = loo_group_marginal(idata, g, mu=mu, eta=eta,
                             concentration_sigma="kappa_1|g_sigma", threshold=-np.inf)
    assert res.needs_refit.tolist() == list(range(12))
    res = loo_group_marginal(idata, g, mu=mu, eta=eta,
                             concentration_sigma="kappa_1|g_sigma", threshold=np.inf)
    assert res.needs_refit.size == 0


def test_compare_elpd_ranks_and_pairs():
    idata, g, mu, eta = _simulated_fit()
    good = loo_group_marginal(idata, g, mu=mu, eta=eta, concentration_sigma="kappa_1|g_sigma")
    bad = loo_group_marginal(idata, g, mu=mu + 1.0, eta=eta,
                             concentration_sigma="kappa_1|g_sigma")
    table = compare_elpd({"bad": bad, "good": good})
    assert table["model"].tolist() == ["good", "bad"]
    assert table.loc[0, "delta_elpd"] == 0.0 and table.loc[0, "se_delta"] == 0.0
    assert table.loc[1, "delta_elpd"] == pytest.approx(bad.elpd - good.elpd)
    assert table.loc[1, "se_delta"] > 0


@pytest.mark.parametrize("kw", [dict(), dict(direction_kappa=4.0, concentration_sigma=0.6),
                                dict(direction_sigma=0.5, concentration_sigma=0.6)])
def test_group_level_predictors_use_sufficient_statistics(kw):
    """Predictors constant within groups take the sufficient-statistics path;
    it must agree with the per-observation path (forced by a 1e-9 jitter)."""
    rng = np.random.default_rng(4)
    n, S = 50, 5
    group = rng.integers(0, 7, n)
    y = rng.vonmises(0.2, 1.5, n)
    mu_g = rng.normal(0, 0.3, (S, 7))
    eta_g = rng.normal(1, 0.3, (S, 7))
    mu, eta = mu_g[:, group], eta_g[:, group]
    fast, _ = group_marginal_log_likelihood(y, group, mu, eta, n_nodes=30, **kw)
    jitter = np.zeros(n)
    jitter[0] = 1e-9                                     # breaks constancy
    assert not np.array_equal(eta, eta + jitter)
    slow, _ = group_marginal_log_likelihood(y, group, mu, eta + jitter, n_nodes=30, **kw)
    np.testing.assert_allclose(fast, slow, rtol=1e-8)


def test_concentration_slopes_match_monte_carlo():
    """A concentration intercept plus a slope integrated on the GH grid agrees
    with a large Monte Carlo average, and a vanishing slope SD reduces to the
    intercept-only result."""
    rng = np.random.default_rng(3)
    n = 30
    y = rng.vonmises(0.2, 3.0, n)
    x = rng.normal(size=n)
    mu = np.full((1, n), 0.1)
    eta = 1.0 + 0.3 * x[None, :]
    kb, sd_a, sd_c = 20.0, 0.5, 0.4
    ll, _ = group_marginal_log_likelihood(
        y, np.zeros(n), mu, eta, direction_kappa=kb, concentration_sigma=sd_a,
        concentration_slopes=[(sd_c, x)], kappa_link="exp", n_nodes=12)
    # Monte Carlo over a, c, with the direction offset in closed form.
    m = 200_000
    a = rng.normal(0, sd_a, m)[:, None]
    c = rng.normal(0, sd_c, m)[:, None]
    k = np.exp(eta + a + c * x[None, :])
    C = (k * np.cos(y - mu)).sum(1)
    S = (k * np.sin(y - mu)).sum(1)
    norm = -(np.log(2 * np.pi * i0e(k)) + k).sum(1)
    R = np.hypot(C + kb, S)
    lmc = norm + np.log(i0e(R)) + R - np.log(i0e(kb)) - kb
    ref = logsumexp(lmc) - np.log(m)
    assert ll[0, 0] == pytest.approx(ref, abs=0.02)
    ll0, _ = group_marginal_log_likelihood(
        y, np.zeros(n), mu, eta, direction_kappa=kb, concentration_sigma=sd_a,
        kappa_link="exp", n_nodes=12)
    ll1, _ = group_marginal_log_likelihood(
        y, np.zeros(n), mu, eta, direction_kappa=kb, concentration_sigma=sd_a,
        concentration_slopes=[(1e-9, x)], kappa_link="exp", n_nodes=12)
    # one dimension uses the sinh rule, two use adaptive Gauss-Hermite
    assert ll1[0, 0] == pytest.approx(ll0[0, 0], abs=1e-6)


def _dense_1d(y, mu, eta, sd_a, link, kb=None, n_pts=200_001, width=12.0):
    """Brute-force trapezoid over the concentration offset (one group, one draw)."""
    a = np.linspace(-width, width, n_pts) * sd_a
    k = link(eta[None, :] + a[:, None])
    norm = -np.sum(np.log(2 * np.pi * i0e(k)) + k, axis=1)
    if kb is None:
        ll = norm + np.sum(k * np.cos(y - mu), axis=1)
    else:
        R = np.hypot(np.sum(k * np.cos(y - mu), axis=1) + kb, np.sum(k * np.sin(y - mu), axis=1))
        ll = norm + np.log(i0e(R)) + R - np.log(i0e(kb)) - kb
    lp = -0.5 * (a / sd_a) ** 2 - np.log(np.sqrt(2 * np.pi) * sd_a)
    return float(logsumexp(ll + lp) + np.log(a[1] - a[0]))


@pytest.mark.parametrize("link_name, kb", [("softplus", None), ("softplus", 6.0),
                                           ("exp", None), ("exp", 6.0)])
def test_adaptive_is_accurate_for_large_groups(link_name, kb):
    """A group with many observations has a likelihood much narrower than
    the prior of its concentration offset. Prior-spread Gauss-Hermite nodes
    miss it; the adaptive rule does not."""
    rng = np.random.default_rng(5)
    n, sd_a = 300, 2.0
    link = _softplus if link_name == "softplus" else np.exp
    y = rng.vonmises(0.1, 3.0, n)
    mu = np.full(n, 0.05)
    eta = np.full(n, 0.3) + 0.2 * rng.normal(size=n)   # varies within the group
    ref = _dense_1d(y, mu, eta, sd_a, link, kb)
    kw = dict(direction_kappa=kb, concentration_sigma=sd_a, kappa_link=link_name)
    ll, _ = group_marginal_log_likelihood(y, np.zeros(n), mu[None], eta[None], **kw)
    assert ll[0, 0] == pytest.approx(ref, abs=1e-4)
    fine, _ = group_marginal_log_likelihood(y, np.zeros(n), mu[None], eta[None], step=0.15, **kw)
    assert fine[0, 0] == pytest.approx(ref, abs=1e-7)
    old, _ = group_marginal_log_likelihood(y, np.zeros(n), mu[None], eta[None],
                                           method="gauss_hermite", n_nodes=40, **kw)
    assert abs(old[0, 0] - ref) > 1e-2


def test_adaptive_slopes_match_dense_grid():
    """Intercept plus a slope (log link, von Mises direction offset) for a
    large group against a dense two-dimensional grid around the mode."""
    rng = np.random.default_rng(6)
    n, sd_a, sd_c, kb = 200, 0.6, 0.4, 10.0
    x = rng.normal(size=n)
    eta = 0.5 + 0.5 * x
    y = rng.vonmises(0.2, np.exp(eta + 0.3 - 0.2 * x))
    mu = np.zeros(n)

    def logf(a, c):
        k = np.exp(eta[None, :] + a[:, None] + c[:, None] * x[None, :])
        R = np.hypot(np.sum(k * np.cos(y), 1) + kb, np.sum(k * np.sin(y), 1))
        return (-np.sum(np.log(2 * np.pi * i0e(k)) + k, 1) + np.log(i0e(R)) + R
                - np.log(i0e(kb)) - kb - 0.5 * (a / sd_a) ** 2 - 0.5 * (c / sd_c) ** 2
                - np.log(2 * np.pi * sd_a * sd_c))

    # locate the peak on a coarse grid, then integrate a fine grid around it
    g = np.linspace(-3, 3, 241)
    A, C = np.meshgrid(g * sd_a, g * sd_c, indexing="ij")
    v = logf(A.ravel(), C.ravel())
    a0, c0 = A.ravel()[v.argmax()], C.ravel()[v.argmax()]
    fa = np.linspace(a0 - 1.0, a0 + 1.0, 1601)
    fc = np.linspace(c0 - 1.0, c0 + 1.0, 1601)
    A, C = np.meshgrid(fa, fc, indexing="ij")
    v = np.concatenate([logf(a, c) for a, c in zip(np.array_split(A.ravel(), 80),
                                                   np.array_split(C.ravel(), 80))]).reshape(A.shape)
    assert v[[0, -1], :].max() < v.max() - 30 and v[:, [0, -1]].max() < v.max() - 30
    ref = float(logsumexp(v) + np.log(fa[1] - fa[0]) + np.log(fc[1] - fc[0]))
    kw = dict(direction_kappa=kb, concentration_sigma=sd_a, concentration_slopes=[(sd_c, x)],
              kappa_link="exp")
    for nodes, tol in ((5, 1e-3), (7, 1e-4)):
        ll, _ = group_marginal_log_likelihood(y, np.zeros(n), mu[None], eta[None],
                                              n_nodes=nodes, **kw)
        assert ll[0, 0] == pytest.approx(ref, abs=tol)
    old, _ = group_marginal_log_likelihood(y, np.zeros(n), mu[None], eta[None],
                                           method="gauss_hermite", n_nodes=6, **kw)
    assert abs(old[0, 0] - ref) > 1e-2


def test_adaptive_callable_link_matches_named_link():
    rng = np.random.default_rng(7)
    n = 80
    group = rng.integers(0, 4, n)
    y = rng.vonmises(0.0, 2.0, n)
    mu = rng.normal(0, 0.2, (3, n))
    eta = rng.normal(0.8, 0.3, (3, n))
    kw = dict(direction_kappa=5.0, concentration_sigma=0.8)
    named, _ = group_marginal_log_likelihood(y, group, mu, eta, kappa_link="softplus", **kw)
    func, _ = group_marginal_log_likelihood(y, group, mu, eta, kappa_link=_softplus, **kw)
    np.testing.assert_allclose(func, named, atol=1e-6)


def test_rejects_unknown_method(one_group):
    y, mu, eta = one_group
    with pytest.raises(ValueError):
        group_marginal_log_likelihood(y, np.zeros(y.size), mu, eta, concentration_sigma=1.0,
                                      method="laplace")


@pytest.mark.parametrize("n, kb, sd_a, e0, link_name, seed", [
    (276, 20.66, 1.39, 1.26, "exp", 0),      # dominant high-kappa mode, minor low-kappa mode
    (24, 5.25, 1.89, -0.93, "softplus", 1),  # two modes of about equal height
    (74, 25.1, 1.75, -0.64, "softplus", 2),
    (60, 20.0, 0.55, 1.0, "exp", 3),
])
def test_adaptive_handles_two_modes(n, kb, sd_a, e0, link_name, seed):
    """A group heading against its predicted direction is explained either
    by kappa -> 0 or by a high kappa about the flipped direction (through the
    direction offset), so the integrand over the concentration offset has
    two modes. Both must be found and counted."""
    rng = np.random.default_rng(seed)
    y = rng.vonmises(np.pi - 0.3, 3.0, n)
    mu = np.zeros(n)
    eta = np.full(n, e0)
    link = _softplus if link_name == "softplus" else np.exp
    a = np.linspace(-14, 14, 400_001) * sd_a
    ref_parts = []
    for ch in np.array_split(a, 40):
        k = link(eta[None, :] + ch[:, None])
        R = np.hypot(np.sum(k * np.cos(y), 1) + kb, np.sum(k * np.sin(y), 1))
        ref_parts.append(-np.sum(np.log(2 * np.pi * i0e(k)) + k, 1) + np.log(i0e(R)) + R
                         - np.log(i0e(kb)) - kb - 0.5 * (ch / sd_a) ** 2
                         - np.log(np.sqrt(2 * np.pi) * sd_a))
    v = np.concatenate(ref_parts)
    ref = float(logsumexp(v) + np.log(a[1] - a[0]))
    ll, _ = group_marginal_log_likelihood(y, np.zeros(n), mu[None], eta[None],
                                          direction_kappa=kb, concentration_sigma=sd_a,
                                          kappa_link=link_name)
    assert ll[0, 0] == pytest.approx(ref, abs=1e-4)


def test_adaptive_two_modes_with_slope():
    """The same two modes with a concentration slope, against a dense 2D grid."""
    rng = np.random.default_rng(8)
    n, kb, sd_a, sd_c = 120, 20.0, 1.0, 0.4
    x = rng.normal(size=n)
    y = rng.vonmises(np.pi - 0.2, 3.0, n)
    eta = np.full(n, 0.8)

    def logf(A, C):
        k = np.exp(eta[None, :] + A[:, None] + C[:, None] * x[None, :])
        R = np.hypot(np.sum(k * np.cos(y), 1) + kb, np.sum(k * np.sin(y), 1))
        return (-np.sum(np.log(2 * np.pi * i0e(k)) + k, 1) + np.log(i0e(R)) + R
                - np.log(i0e(kb)) - kb - 0.5 * (A / sd_a) ** 2 - 0.5 * (C / sd_c) ** 2
                - np.log(2 * np.pi * sd_a * sd_c))

    ga = np.linspace(-9, 9, 1801) * sd_a
    gc = np.linspace(-7, 7, 701) * sd_c
    A, C = np.meshgrid(ga, gc, indexing="ij")
    v = np.concatenate([logf(a, c) for a, c in zip(np.array_split(A.ravel(), 200),
                                                   np.array_split(C.ravel(), 200))])
    ref = float(logsumexp(v) + np.log(ga[1] - ga[0]) + np.log(gc[1] - gc[0]))
    ll, _ = group_marginal_log_likelihood(
        y, np.zeros(n), np.zeros((1, n)), eta[None], direction_kappa=kb,
        concentration_sigma=sd_a, concentration_slopes=[(sd_c, x)], kappa_link="exp",
        n_nodes=7)
    assert ll[0, 0] == pytest.approx(ref, abs=2e-3)


def test_qmc_rule_matches_adaptive_gauss_hermite():
    """The QMC rule (defensive importance sampling around the modes) agrees
    with adaptive Gauss-Hermite, which matches a dense grid here, including a
    group heading against its predicted direction (two modes, each sampled
    by its own sequence)."""
    rng = np.random.default_rng(21)
    n_groups, n_per, S = 6, 40, 3
    n = n_groups * n_per
    group = np.repeat(np.arange(n_groups), n_per)
    x = rng.normal(size=(2, n))
    centre = np.where(group == 0, np.pi - 0.3, 0.2)
    y = rng.vonmises(centre, 3.0)
    mu = rng.normal(0, 0.1, (S, n))
    eta = rng.normal(0.8, 0.2, (S, 1)) + 0.3 * x[:1]
    kw = dict(direction_kappa=rng.uniform(5, 30, S), concentration_sigma=rng.uniform(0.5, 1.2, S),
              concentration_slopes=[(rng.uniform(0.2, 0.5, S), x[0]),
                                    (rng.uniform(0.2, 0.5, S), x[1])],
              kappa_link="exp")
    gh, _ = group_marginal_log_likelihood(y, group, mu, eta, rule="gauss_hermite", n_nodes=11, **kw)
    q, _ = group_marginal_log_likelihood(y, group, mu, eta, rule="qmc", n_qmc=4096, **kw)
    np.testing.assert_allclose(q, gh, rtol=0, atol=2e-3)


@pytest.mark.parametrize("n, kappa, sd_b", [(20, 2.0, 0.5), (100, 8.0, 1.2), (300, 2.0, 0.5),
                                            (100, 8.0, 0.05), (5, 0.5, 4.0)])
@pytest.mark.parametrize("sd_a", [None, 0.7])
def test_normal_direction_offset_with_many_headings(n, kappa, sd_b, sd_a):
    """A narrow likelihood far from the middle of a wide population."""
    rng = np.random.default_rng(n)
    group = np.repeat(np.arange(6), n)
    y = rng.vonmises(rng.normal(0, sd_b, 6)[group], kappa)
    eta = np.log(np.expm1(kappa))
    ll, _ = group_marginal_log_likelihood(y, group, np.zeros((1, 1)), np.full((1, 1), eta),
                                          direction_sigma=sd_b, concentration_sigma=sd_a)
    for g in range(6):
        mine = np.exp(1j * y[group == g]).sum()
        a = np.linspace(-9, 9, 1201) * sd_a if sd_a else np.zeros(1)
        log_a = -0.5 * (a / (sd_a or 1)) ** 2
        log_a -= logsumexp(log_a)
        b = np.linspace(-np.pi, np.pi, 3000, endpoint=False)
        log_b = logsumexp([-0.5 * ((b + 2 * np.pi * t) / sd_b) ** 2 for t in range(-8, 9)], axis=0)
        log_b -= logsumexp(log_b)
        k = _softplus(eta + a)[:, None]
        grid = (k * (mine.real * np.cos(b) + mine.imag * np.sin(b))
                - n * (np.log(2 * np.pi * i0e(k)) + k))
        assert ll[0, g] == pytest.approx(logsumexp(grid + log_a[:, None] + log_b), abs=1e-6)


def test_normal_direction_integral_and_its_derivatives():
    rng = np.random.default_rng(0)
    R, sd = 10 ** rng.uniform(-3, 7, 300), 10 ** rng.uniform(-2, 1, 300)
    peak = rng.uniform(-np.pi, np.pi, 300)
    C, S = R * np.cos(peak), R * np.sin(peak)
    value, *moments = normal_direction_integral(C, S, sd, moments=True)
    for i in range(300):
        width = 10 * sd[i] + np.pi
        b = np.arange(-width, width, 0.4 / np.sqrt(R[i] + 1 / sd[i] ** 2))
        h = C[i] * np.cos(b) + S[i] * np.sin(b) - 0.5 * (b / sd[i]) ** 2
        total = logsumexp(h)
        expected = total + np.log((b[1] - b[0]) / (sd[i] * np.sqrt(2 * np.pi)))
        assert value[i] == pytest.approx(expected, abs=1e-5)
        p = np.exp(h - total)
        assert moments[0][i] == pytest.approx(p @ np.cos(b), abs=1e-3)
        assert moments[1][i] == pytest.approx(p @ np.sin(b), abs=1e-3)
    assert normal_direction_integral(np.inf, 0.0, 1.0) == -np.inf


@pytest.mark.parametrize("as_xarray", [False, True])
def test_a_constant_parameter_with_as_many_draws_as_headings(as_xarray):
    """Bambi gives a kappa without predictors as (chain, draw)."""
    rng = np.random.default_rng(3)
    n = 60                                            # headings, and draws
    group, y = np.repeat(np.arange(6), 10), rng.vonmises(0, 3, n)
    mu = np.repeat(rng.normal(0, 0.1, (1, n, 1)), n, axis=2)
    kappa = np.linspace(1, 6, n)[None]
    idata = az.from_dict({"posterior": {"kappa": kappa, "sd": np.full((1, n), 0.4)}})
    full = loo_group_marginal(idata, group, y=y, mu=mu, kappa=np.repeat(kappa[..., None], n, 2),
                              direction_sigma="sd")
    given = [idata.posterior["kappa"], "kappa"] if as_xarray else [kappa]
    for value in given:
        short = loo_group_marginal(idata, group, y=y, mu=mu, kappa=value, direction_sigma="sd")
        np.testing.assert_allclose(short.log_lik, full.log_lik)
