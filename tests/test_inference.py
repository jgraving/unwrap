"""Tests for ``unwrap.posterior`` (Bambi response parameters) and the pointwise helpers of ``unwrap.loo``."""
import numpy as np
import pymc as pm
import xarray as xr
from arviz import InferenceData
from pytest import approx, mark, raises
from scipy.stats import vonmises

from unwrap.loo import (
    elpd_by_group, elpd_diff_from_pointwise, loo_pointwise, pareto_k_report, se_of_sum,
)
from unwrap.posterior import (
    crosscheck_vonmises_loglike, graph_free_rvs, graph_log_likelihood, graph_response_params,
)


# ---------------------------------------------------------------------------
# se_of_sum / elpd_diff_from_pointwise / pareto_k_report / elpd_by_group
# ---------------------------------------------------------------------------
def test_se_of_sum_known_value():
    # sqrt(3 * var([1, 2, 3], ddof=1)) = sqrt(3 * 1) = sqrt(3)
    assert se_of_sum([1.0, 2.0, 3.0]) == approx(np.sqrt(3.0))


def test_se_of_sum_constant_is_zero():
    assert se_of_sum([1.0, 1.0, 1.0, 1.0]) == approx(0.0)


def test_se_of_sum_single_value_is_nan():
    assert np.isnan(se_of_sum([1.0]))
    assert np.isnan(se_of_sum([]))


def test_se_of_sum_drops_nonfinite():
    assert se_of_sum([1.0, np.nan, 3.0]) == approx(se_of_sum([1.0, 3.0]))


def test_elpd_diff_from_pointwise():
    model_i = np.array([0.5, -0.25, 1.0])
    base_i = np.array([0.25, 0.25, 0.0])
    diff_i = model_i - base_i  # [0.25, -0.5, 1.0]
    diff, se = elpd_diff_from_pointwise(model_i, base_i)
    assert diff == approx(0.75)
    assert se == approx(se_of_sum(diff_i))


def test_elpd_diff_flattens_2d_pointwise():
    diff, se = elpd_diff_from_pointwise(np.zeros((2, 3)), np.ones((2, 3)))
    assert diff == approx(-6.0)
    assert se == approx(0.0)  # a constant difference has zero variance


def test_pareto_k_report_all_below_threshold():
    rep = pareto_k_report([0.1, 0.4, 0.69])
    assert rep["n"] == 3
    assert rep["n_gt"] == 0
    assert rep["max_k"] == approx(0.69)
    assert rep["mean_excess"] == 0.0
    assert rep["max_excess"] == 0.0


def test_pareto_k_report_with_excess():
    rep = pareto_k_report([0.1, 0.8, 0.95], threshold=0.7)
    assert rep["n"] == 3
    assert rep["n_gt"] == 2
    assert rep["max_k"] == approx(0.95)
    assert rep["mean_excess"] == approx((0.1 + 0.25) / 2)
    assert rep["max_excess"] == approx(0.25)


def test_pareto_k_report_counts_infinite_and_missing_values():
    rep = pareto_k_report([0.1, 0.9, np.inf, np.nan])
    assert (rep["n"], rep["n_gt"], rep["n_missing"]) == (4, 3, 1)
    assert rep["max_k"] == rep["max_excess"] == np.inf


def test_pareto_k_report_ignores_missing_values_in_the_largest():
    rep = pareto_k_report([0.1, 0.9, np.nan])
    assert (rep["n_gt"], rep["n_missing"]) == (2, 1)
    assert rep["max_k"] == approx(0.9)
    assert rep["mean_excess"] == approx(0.2)


@mark.parametrize("k", [[], [np.nan, np.nan]])
def test_pareto_k_report_without_values(k):
    rep = pareto_k_report(k)
    assert rep["n"] == rep["n_gt"] == rep["n_missing"] == len(k)
    assert np.isnan(rep["max_k"])


def test_elpd_by_group():
    sums = elpd_by_group([1.0, 2.0, 3.0, 4.0], ["b", "a", "b", "a"])
    assert sums.to_dict() == {"a": 6.0, "b": 4.0}


# ---------------------------------------------------------------------------
# loo_pointwise (synthetic InferenceData - az.loo needs posterior + log_likelihood)
# ---------------------------------------------------------------------------
def _make_idata(nchains=2, ndraws=200, nobs=50, seed=0):
    rng = np.random.default_rng(seed)
    posterior = xr.Dataset(
        {"x": (("chain", "draw", "obs_id"), rng.normal(size=(nchains, ndraws, 4)))}
    )
    log_likelihood = xr.Dataset(
        {"y": (("chain", "draw", "obs"), rng.normal(size=(nchains, ndraws, nobs)))}
    )
    sample_stats = xr.Dataset(
        {
            "diverging": (("chain", "draw"), np.zeros((nchains, ndraws), dtype=bool)),
            "energy": (("chain", "draw"), rng.normal(size=(nchains, ndraws))),
        }
    )
    return InferenceData.from_dict(
        {"posterior": posterior, "log_likelihood": log_likelihood, "sample_stats": sample_stats}
    )


def test_loo_pointwise_shapes_and_values():
    import arviz as az

    idata = _make_idata()
    loo_i, k, loo = loo_pointwise(idata)
    assert loo_i.shape == (50,)
    assert k.shape == (50,)
    assert np.isfinite(loo_i).all()
    # must agree with a direct az.loo call
    ref = az.loo(idata, pointwise=True)
    np.testing.assert_array_equal(loo_i, np.asarray(ref.elpd_i).reshape(-1))
    assert np.isfinite(loo.elpd)


def test_loo_pointwise_var_name_selects_the_log_likelihood():
    idata = _make_idata()
    loo_i_all, _, _ = loo_pointwise(idata)
    loo_i_sel, _, _ = loo_pointwise(idata, var_name="y")
    np.testing.assert_array_equal(loo_i_sel, loo_i_all)


# ---------------------------------------------------------------------------
# graph_free_rvs (stub model - only the free-RV names and the posterior are used)
# ---------------------------------------------------------------------------
class _FreeRV:
    def __init__(self, name):
        self.name = name


class _StubModel:
    def __init__(self, names):
        self._backend = type("Backend", (), {})()
        self._backend.model = type("PMModel", (), {})()
        self._backend.model.free_RVs = [_FreeRV(n) for n in names]

    @property
    def backend(self):
        return self._backend


def _make_bambi_like_idata(effect="kappa_1|Group", sigma_name="kappa_1|Group_sigma"):
    rng = np.random.default_rng(1)
    effect_vals = rng.normal(size=(2, 100, 3))
    sigma_vals = np.abs(rng.normal(size=(2, 100))) + 0.1
    posterior = xr.Dataset(
        {
            "kappa_Intercept": (("chain", "draw"), rng.normal(size=(2, 100))),
            effect: (("chain", "draw", "group"), effect_vals),
            sigma_name: (("chain", "draw"), sigma_vals),
        }
    )
    return InferenceData.from_dict({"posterior": posterior})


def test_graph_free_rvs_reconstructs_missing_offsets():
    idata = _make_bambi_like_idata()
    model = _StubModel(["kappa_Intercept", "kappa_1|Group_offset", "kappa_1|Group_sigma"])
    aug = graph_free_rvs(idata, model)
    ds = aug.posterior.to_dataset()
    assert "kappa_1|Group_offset" in ds.data_vars
    # offset = effect / sigma with sigma broadcast over the group dim
    expected = idata.posterior["kappa_1|Group"].values / idata.posterior[
        "kappa_1|Group_sigma"
    ].values[..., None]
    np.testing.assert_array_equal(ds["kappa_1|Group_offset"].values, expected)
    # the original idata is untouched
    assert "kappa_1|Group_offset" not in idata.posterior.to_dataset().data_vars


def test_graph_free_rvs_noop_when_all_stored():
    idata = _make_bambi_like_idata()
    model = _StubModel(["kappa_Intercept", "kappa_1|Group", "kappa_1|Group_sigma"])
    assert graph_free_rvs(idata, model) is idata


def test_graph_free_rvs_zero_sigma_gives_zero_offset():
    idata = _make_bambi_like_idata()
    ds = idata.posterior.to_dataset()
    ds["kappa_1|Group_sigma"] = (ds["kappa_1|Group_sigma"].dims,
                                 np.zeros_like(ds["kappa_1|Group_sigma"].values, dtype=float))
    idata2 = InferenceData.from_dict({"posterior": ds})
    model = _StubModel(["kappa_Intercept", "kappa_1|Group_offset", "kappa_1|Group_sigma"])
    aug = graph_free_rvs(idata2, model)
    got = aug.posterior.to_dataset()["kappa_1|Group_offset"].values
    # divide only where s != 0, with the out-array pre-filled with zeros
    assert (got == 0.0).all()


# ---------------------------------------------------------------------------
# graph_response_params + crosscheck_vonmises_loglike (real small PyMC graph, no sampling)
# ---------------------------------------------------------------------------
def _small_vonmises_setup():
    """Two observed angles under a (mu(x), kappa(exp(x))) von Mises density."""
    with pm.Model() as pm_model:
        x = pm.Normal("x", 0.0, 1.0, shape=2)
        pm.Deterministic("mu", x)
        pm.Deterministic("kappa", pm.math.exp(x))
        pm.VonMises("y", mu=x, kappa=pm.math.exp(x), observed=_THETA)
    # all free RVs are stored -> graph_free_rvs is a no-op on this idata
    rng = np.random.default_rng(7)
    x_vals = rng.normal(size=(4, 25, 2))
    posterior = xr.Dataset({"x": (("chain", "draw", "obs_dim"), x_vals)})
    ll = vonmises.logpdf(_THETA, kappa=np.exp(x_vals), loc=x_vals)
    log_likelihood = xr.Dataset({"y": (("chain", "draw", "obs_dim"), ll)})
    sample_stats = xr.Dataset(
        {"diverging": (("chain", "draw"), np.zeros((4, 25), dtype=bool))}
    )
    idata = InferenceData.from_dict(
        {"posterior": posterior, "log_likelihood": log_likelihood, "sample_stats": sample_stats}
    )
    # bambi-specific wrapper: .backend.model is the PyMC model
    wrapper = type("ModelWrapper", (), {})()
    wrapper.backend = type("Backend", (), {"model": pm_model})()
    return idata, wrapper


_THETA = np.array([0.5, -1.25])


def test_graph_response_params_reads_actual_links():
    idata, wrapper = _small_vonmises_setup()
    params = graph_response_params(idata, wrapper, ["mu", "kappa"])
    x = idata.posterior["x"].values
    np.testing.assert_array_equal(params["mu"].values, x)
    np.testing.assert_allclose(params["kappa"].values, np.exp(x))


def test_graph_response_params_rejects_nonfinite():
    idata, wrapper = _small_vonmises_setup()
    ds = idata.posterior.to_dataset()
    ds["x"] = (ds["x"].dims, np.full(ds["x"].shape, np.nan))
    idata2 = InferenceData.from_dict(
        {"posterior": ds, "log_likelihood": idata.log_likelihood.to_dataset(),
         "sample_stats": idata.sample_stats.to_dataset()}
    )
    with raises(AssertionError, match="non-finite"):
        graph_response_params(idata2, wrapper, ["mu", "kappa"])


def _assert_same_log_likelihood(a, b):
    a, b = a.log_likelihood.to_dataset(), b.log_likelihood.to_dataset()
    assert set(a.data_vars) == set(b.data_vars)
    for name in a.data_vars:
        assert a[name].dims == b[name].dims
        np.testing.assert_array_equal(a[name]["chain"].values, b[name]["chain"].values)
        np.testing.assert_array_equal(a[name]["draw"].values, b[name]["draw"].values)
        np.testing.assert_allclose(a[name].values, b[name].values, rtol=1e-12, atol=1e-12)


def test_graph_log_likelihood_chunked_matches_unchunked_pymc_graph():
    idata, wrapper = _small_vonmises_setup()
    full = graph_log_likelihood(idata, wrapper, chunk=None)
    np.testing.assert_allclose(full.log_likelihood["y"].values,
                               idata.log_likelihood["y"].values, rtol=1e-12)
    # 25 draws in chunks of 7 leaves a short last chunk; 1 is the extreme.
    for chunk in (7, 1, 25, 1000):
        _assert_same_log_likelihood(graph_log_likelihood(idata, wrapper, chunk=chunk), full)


def test_graph_log_likelihood_rejects_bad_chunk():
    idata, wrapper = _small_vonmises_setup()
    for chunk in (0, -3):
        with raises(ValueError, match="chunk"):
            graph_log_likelihood(idata, wrapper, chunk=chunk)


def test_crosscheck_vonmises_loglike_passes_for_matching_fit():
    idata, wrapper = _small_vonmises_setup()
    params = graph_response_params(idata, wrapper, ["mu", "kappa"])
    got = crosscheck_vonmises_loglike(
        idata, params["mu"], params["kappa"], _THETA, response="y"
    )
    np.testing.assert_allclose(got, idata.log_likelihood["y"].values)


def test_crosscheck_vonmises_loglike_fails_for_wrong_stored_likelihood():
    idata, wrapper = _small_vonmises_setup()
    params = graph_response_params(idata, wrapper, ["mu", "kappa"])
    ds = idata.log_likelihood.to_dataset()
    ds["y"] = (ds["y"].dims, ds["y"].values - 1.0)  # shift the stored ll
    idata2 = InferenceData.from_dict(
        {"posterior": idata.posterior.to_dataset(), "log_likelihood": ds,
         "sample_stats": idata.sample_stats.to_dataset()}
    )
    with raises(AssertionError):
        crosscheck_vonmises_loglike(
            idata2, params["mu"], params["kappa"], _THETA, response="y"
        )


# ---------------------------------------------------------------------------
# Centred predictors: Bambi stores uncentred intercepts, the graph centres X
# ---------------------------------------------------------------------------
def _centred_fit(chains=1, draws=30):
    """A short real Bambi fit with centred predictors, plus the same model
    built uncentred: a continuous and a categorical common term in both
    components (nonzero predictor means) and an animal effect on kappa."""
    import bambi as bmb
    import pandas as pd
    from unwrap.link.bambi import LINKS

    rng = np.random.default_rng(3)
    n = 60
    df = pd.DataFrame({
        "x": rng.uniform(1.0, 3.0, n),                       # mean far from 0
        "cue": pd.Categorical(rng.choice(["a", "b", "c"], n)),
        "animal": pd.Categorical(np.repeat(np.arange(6), n // 6)),
    })
    df["y"] = vonmises.rvs(4.0, loc=0.4 * df["x"], random_state=rng)
    formula = bmb.Formula("y ~ x + cue", "kappa ~ x + cue + (1 | animal)")
    link = {"mu": "identity", "kappa": LINKS["softplus"]}

    def build(center):
        return bmb.Model(formula, df, family="vonmises", link=link,
                         center_predictors=center)

    model = build(True)
    idata = model.fit(draws=draws, tune=30, chains=chains, cores=1, random_seed=7,
                      progressbar=False, compute_convergence_checks=False)
    uncentred = build(False)
    uncentred.build()
    return df, model, uncentred, idata


def _reference_params(df, uncentred, idata):
    """mu and kappa from the stored (uncentred) posterior evaluated through
    the uncentred model's graph, which uses the stored values as they are."""
    return pm.compute_deterministics(
        graph_free_rvs(idata, uncentred), var_names=["mu", "kappa"],
        model=uncentred.backend.model, progressbar=False)


def test_graph_response_params_with_centred_predictors():
    df, model, uncentred, idata = _centred_fit()
    ref = _reference_params(df, uncentred, idata)
    got = graph_response_params(idata, model, ["mu", "kappa"])
    np.testing.assert_allclose(np.cos(got["mu"].values - ref["mu"].values), 1.0, atol=1e-12)
    np.testing.assert_allclose(got["kappa"].values, ref["kappa"].values, rtol=1e-10)
    # Hand-computed mean direction for the continuous term alone.
    post = idata.posterior
    eta = (post["Intercept"].values[..., None]
           + post["x"].values[..., None] * df["x"].to_numpy()
           + np.where(df["cue"].to_numpy() == "b", 1.0, 0.0) * post["cue"].sel(cue_dim="b").values[..., None]
           + np.where(df["cue"].to_numpy() == "c", 1.0, 0.0) * post["cue"].sel(cue_dim="c").values[..., None])
    np.testing.assert_allclose(np.cos(got["mu"].values - eta), 1.0, atol=1e-12)


def test_graph_free_rvs_matches_bambi_recentring():
    _, model, _, idata = _centred_fit()
    if not hasattr(model, "_re_center_intercept"):
        return  # older Bambi has no reference implementation
    ours = graph_free_rvs(idata, model).posterior
    theirs = model._re_center_intercept(idata)["posterior"]
    for name in ("Intercept", "kappa_Intercept"):
        np.testing.assert_allclose(ours[name].values, theirs[name].values, rtol=1e-12)


def test_graph_log_likelihood_chunked_matches_unchunked_bambi():
    df, model, _, idata = _centred_fit(chains=2, draws=23)
    full = graph_log_likelihood(idata, model, chunk=None)
    chunked = graph_log_likelihood(idata, model, chunk=5)
    _assert_same_log_likelihood(chunked, full)
    assert chunked.log_likelihood["y"].shape == (2, 23, len(df))
    np.testing.assert_allclose(chunked.log_likelihood["y"].values.sum(),
                               full.log_likelihood["y"].values.sum(), rtol=1e-12)
    np.testing.assert_array_equal(chunked.posterior["Intercept"].values,
                                  idata.posterior["Intercept"].values)


def test_graph_log_likelihood_with_centred_predictors_keeps_posterior():
    df, model, uncentred, idata = _centred_fit()
    ref = _reference_params(df, uncentred, idata)
    out = graph_log_likelihood(idata, model)
    expected = vonmises.logpdf(df["y"].to_numpy(), ref["kappa"].values, loc=ref["mu"].values)
    np.testing.assert_allclose(out.log_likelihood["y"].values, expected, rtol=1e-10, atol=1e-10)
    # The returned fit keeps Bambi's stored (uncentred) intercepts.
    np.testing.assert_array_equal(out.posterior["Intercept"].values,
                                  idata.posterior["Intercept"].values)
    assert "log_likelihood" not in idata.children
