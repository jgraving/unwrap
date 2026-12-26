"""``check_convergence`` against ``circular_summary`` and the single-angle diagnostics."""
import arviz as az
import numpy as np
import pytest
import xarray as xr
from numpy.testing import assert_allclose

from unwrap.circular import wrap_pi
from unwrap.diagnostics import check_convergence, circular_ess, circular_rhat, circular_summary


def fit(seed=0, divergences=0, **extra):
    rng = np.random.default_rng(seed)
    shape = (4, 1000)
    diverging = np.zeros(shape, bool)
    diverging[0, :divergences] = True
    direction = wrap_pi(np.pi + 0.2 * rng.normal(size=(*shape, 3)))   # on the seam
    posterior = {"Intercept": rng.normal(size=shape), "direction": direction,
                 "slope": rng.normal(size=(*shape, 2, 2)), **extra}
    return az.from_dict({"posterior": posterior, "sample_stats": {"diverging": diverging}},
                        coords={"animal": ["a", "b", "c"]}, dims={"direction": ["animal"]})


def test_values_match_the_other_diagnostics():
    idata = fit()
    check = check_convergence(idata, angles=["direction"])
    summary = circular_summary(idata, circ_var_names=["direction"])
    assert set(check.table.index) == set(summary.index)
    for column in ("r_hat", "ess_bulk"):
        assert_allclose(check.table[column], summary[column].astype(float)[check.table.index])
    # az.summary takes the tail at the ends of its interval; the check at 5% and 95%.
    assert_allclose(check.table.loc["Intercept", "ess_tail"],
                    az.ess(idata.posterior["Intercept"].to_numpy(), method="tail", prob=(0.05, 0.95)))
    one = idata.posterior["direction"].sel(animal="b").to_numpy()
    assert_allclose(check.table.loc["direction[b]"],
                    [circular_rhat(one), circular_ess(one), circular_ess(one, "tail")])
    assert check.passed and check.failed.empty
    assert check.max_rhat == check.table["r_hat"].max()
    assert check.max_rhat_param == check.table["r_hat"].idxmax()


def test_an_angle_at_the_seam_needs_to_be_named():
    turned = fit()
    turned.posterior["direction"][0] += 2 * np.pi          # one chain a whole turn away
    assert check_convergence(turned, angles=["direction"]).passed
    failed = check_convergence(turned).failed
    assert set(failed.index) == {"direction[a]", "direction[b]", "direction[c]"}


def test_failures_are_reported():
    rng = np.random.default_rng(1)
    split = rng.normal(size=(4, 1000)) + np.array([0, 0, 0, 5])[:, None]
    check = check_convergence(fit(split=split, divergences=2), angles=["direction"])
    assert not check.passed and list(check.failed.index) == ["split"]
    assert check.divergences == 2 and check.max_rhat_param == "split"
    assert "FAILED" in str(check) and "split" in str(check)
    kept = check_convergence(fit(split=split, divergences=2), ["direction"], exclude="^split$",
                             max_divergences=2)
    assert kept.passed
    assert check_convergence(fit(split=split), ["direction"],
                             var_names=["Intercept", "direction"]).passed


def test_missing_draws_fail():
    bad = np.random.default_rng(2).normal(size=(4, 1000))
    bad[1, 5] = np.nan
    check = check_convergence(fit(bad=bad), angles=["direction"])
    assert not check.passed and list(check.failed.index) == ["bad"]
    assert np.isnan(check.max_rhat) and check.max_rhat_param == "bad"


def test_values_per_observation_are_left_out():
    idata = fit()
    idata.posterior["mu"] = xr.DataArray(np.zeros((4, 1000, 5)), dims=("chain", "draw", "__obs__"))
    assert check_convergence(idata, ["direction"]).as_dict()["n_params"] == 8


def test_unknown_names_are_refused():
    with pytest.raises(KeyError, match="heading"):
        check_convergence(fit(), angles=["heading"])


def test_a_fit_without_sampler_statistics_is_refused():
    with pytest.raises(ValueError, match="divergences"):
        check_convergence(az.from_dict({"posterior": {"x": np.zeros((4, 10))}}))


def test_a_missing_value_is_the_worst_of_its_variable():
    broken = fit()
    broken.posterior["direction"][0, 0, 1] = np.nan
    worst = check_convergence(broken, angles=["direction"]).by_variable()
    assert np.isnan(worst.loc["direction", "max_r_hat"])
    assert np.isfinite(worst.loc["slope", "max_r_hat"])


def test_a_check_of_no_parameters_is_refused():
    with pytest.raises(ValueError, match="no parameter is left"):
        check_convergence(fit(), exclude=".*")
