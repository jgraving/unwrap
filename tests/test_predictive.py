"""Posterior predictive checks: exact cases, calibration and wrong models."""
import bambi as bmb
import numpy as np
import pandas as pd
import pytest
import xarray as xr
from numpy.testing import assert_allclose

from unwrap.link.bambi import LINKS
from unwrap.posterior import graph_response_params
from unwrap.predictive import predictive_check, quantile_bins, simulate_headings
from unwrap.vonmises import resultant_length_from_concentration


def test_simulated_headings_follow_the_parameters():
    mu = np.array([3.0, 3.0]) * np.ones((40000, 1))
    y = simulate_headings(mu, 5.0, np.array([1.0, 0.4]), seed=1)
    assert y.shape == (40000, 2) and (y >= -np.pi).all() and (y < np.pi).all()
    z = np.exp(1j * y).mean(axis=0)
    assert_allclose(np.abs(z), resultant_length_from_concentration(5.0) * np.array([1.0, 0.4]), atol=0.015)
    assert_allclose(np.angle(z), 3.0, atol=0.03)


def data(kappa=3.0, seed=0):
    rng = np.random.default_rng(seed)
    treatment = np.repeat(["a", "b"], 100)
    mu = np.where(treatment == "a", 0.0, 3.1)
    return (rng.vonmises(mu, kappa), simulate_headings(np.tile(mu, (300, 1)), 3.0, seed=1),
            pd.DataFrame({"treatment": treatment, "animal": np.tile(np.arange(10), 20)}))


def test_a_true_model_passes_and_a_wrong_one_does_not():
    y, y_rep, table = data()
    for statistic in ("resultant_length", "mean_direction", "alignment"):
        check = predictive_check(y, y_rep, table["treatment"], statistic=statistic, prob=0.99)
        assert list(check["treatment"]) == ["a", "b"] and check["inside"].all()
    spread, y_rep, table = data(kappa=0.5)
    assert not predictive_check(spread, y_rep, table["treatment"])["inside"].any()


def test_mean_direction_across_the_seam():
    y, y_rep, table = data()
    row = predictive_check(y, y_rep, table["treatment"], statistic="mean_direction").iloc[1]
    for name in ("boot", "ppc"):
        assert row[f"{name}_low"] <= row[f"{name}_mean"] <= row[f"{name}_high"]
        assert row[f"{name}_high"] - row[f"{name}_low"] < 0.4
        assert abs(np.angle(np.exp(1j * (row[f"{name}_mean"] - 3.1)))) < 0.2


def test_groups_and_values():
    y, y_rep, table = data()
    check = predictive_check(y, y_rep, table, n_boot=0)
    assert len(check) == 20 and (check["n"] == 10).all() and "boot_mean" not in check
    rows = (table["treatment"] == "b") & (table["animal"] == 3)
    row = check[(check["treatment"] == "b") & (check["animal"] == 3)].iloc[0]
    assert_allclose(row["observed"], np.abs(np.exp(1j * y[rows]).mean()))
    assert_allclose(row["ppc_mean"], np.abs(np.exp(1j * y_rep[:, rows]).mean(axis=1)).mean())
    whole = predictive_check(y, y_rep.reshape(3, 100, 200), statistic=lambda a, axis: a.max(axis=axis))
    assert len(whole) == 1 and whole.loc[0, "observed"] == y.max()


def test_resampling_individuals_widens_the_interval():
    """Animals that each keep their own direction are few independent units."""
    rng = np.random.default_rng(2)
    animal = np.repeat(np.arange(8), 100)
    y = rng.vonmises(rng.vonmises(0, 2, 8)[animal], 20.0)
    width = {}
    for name, individual in (("headings", None), ("animals", animal)):
        c = predictive_check(y, y[None], group=individual, n_boot=300)
        width[name] = float((c["boot_high"] - c["boot_low"]).iloc[0])
    assert width["animals"] > 3 * width["headings"]


def test_quantile_bins_hold_equal_numbers():
    bins = quantile_bins(np.random.default_rng(0).gamma(2, size=1000), 4)
    assert_allclose(np.bincount(bins), 250)


def test_wrong_input_is_refused():
    y, y_rep, table = data()
    with pytest.raises(ValueError, match="one column per observed heading"):
        predictive_check(y[:-1], y_rep)
    with pytest.raises(ValueError, match="unknown statistic"):
        predictive_check(y, y_rep, statistic="mean")
    with pytest.raises(ValueError, match="one label"):
        predictive_check(y, y_rep, table["treatment"][:5])


@pytest.mark.parametrize("kappa_formula", [True, False])
def test_with_a_bambi_model(kappa_formula):
    """The documented steps, with simulations from Bambi and from the parameters."""
    y, _, table = data()
    table["heading"] = np.angle(np.exp(1j * y))
    formulas = ["heading ~ treatment", "kappa ~ 1"] if kappa_formula else ["heading ~ treatment"]
    model = bmb.Model(bmb.Formula(*formulas), table, family="vonmises",
                      link={"mu": "identity", "kappa": LINKS["softplus"]})
    model.build()
    values = {"Intercept": 0.0, "treatment": [3.1],
              **({"kappa_Intercept": np.log(np.expm1(3.0))} if kappa_formula else {"kappa": 3.0})}
    idata = xr.DataTree.from_dict({"posterior": xr.Dataset({
        name: (("chain", "draw", *["treatment_dim"] * np.ndim(v)), np.zeros((2, 150, *np.shape(v))) + v)
        for name, v in values.items()}, coords={"chain": [0, 1], "draw": range(150), "treatment_dim": ["b"]})})
    params = graph_response_params(idata, model, ["mu", "kappa"])
    simulated = simulate_headings(params["mu"], params["kappa"])
    model.predict(idata, kind="response", random_seed=1)
    for y_rep in (simulated, idata.posterior_predictive["heading"]):
        check = predictive_check(table["heading"], y_rep, by=table[["treatment"]],
                                 group=table["animal"], n_boot=50, prob=0.99)
        assert check["inside"].all()
        assert_allclose(check["ppc_mean"], resultant_length_from_concentration(3.0), atol=0.02)


def test_missing_values_are_refused():
    y, mu, kappa = np.zeros(4), np.zeros((10, 4)), np.ones((10, 4))
    y_rep = simulate_headings(mu, kappa)
    with pytest.raises(ValueError, match="1 of 4 headings are missing"):
        predictive_check(np.array([0, np.nan, 0, 0]), y_rep)
    with pytest.raises(ValueError, match="no label"):
        predictive_check(y, y_rep, ["a", None, "b", "b"])
    with pytest.raises(ValueError, match="1 of 3 values are missing"):
        quantile_bins([1.0, np.nan, 2.0], 2)


def test_alignment_is_the_mean_cosine():
    y = np.array([0.0, 0.5, -1.0])
    table = predictive_check(y, np.tile(y, (20, 1)), statistic="alignment")
    assert_allclose(table["observed"], np.cos(y).mean())
