"""Tests for leave-one-group-out with integrated group effects
(``unwrap.inference.group_marginal_log_likelihood`` / ``loo_group_marginal``)."""
import numpy as np
import pytest
import arviz as az
from scipy.special import i0e, logsumexp
from scipy.stats import vonmises

from unwrap.inference import (
    GroupLOO,
    compare_group_loo,
    group_marginal_log_likelihood,
    heldout_elpd,
    loo_group_marginal,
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
        # a Normal direction offset next to a wide concentration offset is the
        # sharpest integrand and needs more nodes for 1e-6
        y, np.zeros(y.size, int), mu, eta,
        n_nodes=100 if ("sd_b" in case and "sd_a" in case) else 60,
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


def test_heldout_elpd():
    ll = np.log(np.array([[0.1, 0.3], [0.2, 0.4]]))
    assert heldout_elpd(ll) == pytest.approx(np.log(0.25))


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
    in_sample = np.array([heldout_elpd(res.log_lik.values[..., j]) for j in range(12)])
    assert np.all(res.elpd_i <= in_sample + 1e-9)
    assert np.all(in_sample - res.elpd_i < 0.2)


def test_with_exact_and_needs_refit():
    idata, g, mu, eta = _simulated_fit()
    res = loo_group_marginal(idata, g, mu=mu, eta=eta,
                             concentration_sigma="kappa_1|g_sigma", threshold=-np.inf)
    assert res.needs_refit.tolist() == list(range(12))
    swapped = res.with_exact({3: -1.0, np.int64(5): -2.0})
    assert swapped.elpd_i[3] == -1.0 and swapped.elpd_i[5] == -2.0
    assert swapped.exact.sum() == 2 and 3 not in swapped.needs_refit
    assert res.exact.sum() == 0                           # original unchanged
    with pytest.raises(KeyError):
        res.with_exact({99: 0.0})


def test_compare_group_loo_ranks_and_pairs():
    idata, g, mu, eta = _simulated_fit()
    good = loo_group_marginal(idata, g, mu=mu, eta=eta, concentration_sigma="kappa_1|g_sigma")
    bad = loo_group_marginal(idata, g, mu=mu + 1.0, eta=eta,
                             concentration_sigma="kappa_1|g_sigma")
    table = compare_group_loo({"bad": bad, "good": good})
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
    assert ll1[0, 0] == pytest.approx(ll0[0, 0], abs=1e-8)
