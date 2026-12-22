"""The one-direction-per-locust and own-direction models of the locust marching study."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("pymc")
pytest.importorskip("bambi")
pd = pytest.importorskip("pandas")
az = pytest.importorskip("arviz")

NOTEBOOKS = Path(__file__).resolve().parents[1] / "notebooks"
if str(NOTEBOOKS) not in sys.path:
    sys.path.insert(0, str(NOTEBOOKS))

posthoc = pytest.importorskip("locust_marching.posthoc")
from locust_marching import models  # noqa: E402


@pytest.fixture(scope="module")
def steps():
    rng = np.random.default_rng(3)
    n = np.array([2, 5, 9, 14])
    i = np.repeat(np.arange(4), n)
    return pd.DataFrame({
        "animal_id": pd.Categorical([f"a{j}" for j in i]),
        "y": rng.vonmises(np.array([0.2, -1.0, 2.5, 0.0])[i], np.array([1.0, 4.0, 2.0, 8.0])[i]),
        "t_density": np.array([-1.0, 1.0, 0.0, 1.0])[i],
        "t_order": np.array([-1.0, -0.2, 0.6, 1.0])[i]})


@pytest.fixture(scope="module")
def draws():
    rng = np.random.default_rng(4)
    shape = (2, 3)
    return az.from_dict(
        {"posterior": {
            "mu_intercept": rng.normal(0, 0.2, shape), "sigma": rng.uniform(0.8, 1.6, shape),
            "kappa_intercept": rng.normal(2.0, 0.2, shape),
            "kmu_intercept": rng.normal(1.5, 0.2, shape),
            **{f"{k}_{t}": rng.normal(0.5, 0.2, shape)
               for k in ("kappa", "kmu") for t in models.TERMS}}})


def test_mean_direction_table_has_one_row_per_animal(steps):
    means = posthoc.mean_direction_table(steps)
    assert len(means) == 4
    first = steps[steps["animal_id"] == "a1"]["y"]
    assert means["y"][1] == pytest.approx(np.angle(np.exp(1j * first).sum()))


def test_held_out_likelihood_matches_direct_integration(steps, draws):
    """Integrate the direction and the concentration offset numerically."""
    from scipy.special import i0e

    ll = posthoc.own_direction_log_lik(draws, steps)
    X = models.animal_predictors(steps).to_numpy()
    post = draws.posterior
    phi = np.linspace(-np.pi, np.pi, 400, endpoint=False)
    z = np.linspace(-9, 9, 1201)
    logpdf = lambda y, m, k: k * (np.cos(y - m) - 1) - np.log(2 * np.pi * i0e(k))  # noqa: E731
    for d, (c, s) in enumerate(np.ndindex(2, 3)):
        p = {v: post[v].values[c, s] for v in post.data_vars}
        slope = {k: np.array([p[f"{k}_{t}"] for t in models.TERMS]) for k in ("kappa", "kmu")}
        for a in range(4):
            y = steps.loc[steps["animal_id"] == f"a{a}", "y"].to_numpy()
            kmu = np.logaddexp(0, p["kmu_intercept"] + X[a] @ slope["kmu"])
            k = np.logaddexp(0, p["kappa_intercept"] + X[a] @ slope["kappa"] + p["sigma"] * z)
            joint = (logpdf(y[:, None, None], phi[:, None], k).sum(0)
                     + logpdf(phi, p["mu_intercept"], kmu)[:, None]
                     - 0.5 * z ** 2 - 0.5 * np.log(2 * np.pi))
            total = np.exp(joint).sum() * (phi[1] - phi[0]) * (z[1] - z[0])
            assert ll[d, a] == pytest.approx(np.log(total), abs=1e-4)


def test_a_small_between_animal_sd_needs_a_finer_grid(steps, draws):
    small = draws.copy()
    small.posterior["sigma"] = small.posterior["sigma"] * 0.01
    with pytest.raises(ValueError, match="smaller step"):
        posthoc.own_direction_log_lik(small, steps)


def test_models_have_the_parameters_the_summaries_read(steps):
    own = models.own_direction_model(steps)
    assert {v.name for v in own.free_RVs} == {
        "mu_intercept", "sigma", "u_raw",
        *(f"{k}_{t}" for k in ("kappa", "kmu") for t in ("intercept", *models.TERMS))}
    first = models.mean_direction_model(posthoc.mean_direction_table(steps))
    assert {v.name for v in first.backend.model.free_RVs} >= {"Intercept", "kappa_Intercept",
                                                              "kappa_t_order"}


def test_order_effects_rows(steps, draws):
    table = posthoc.order_effects(draws, steps)
    assert set(table["quantity"]) == {"straightness", "agreement"}
    assert (table["low"] <= table["mean"]).all() and (table["mean"] <= table["high"]).all()
    assert table["high"].max() < 1


@pytest.mark.parametrize("rhs", [rhs for _, rhs in models.MODELS])
def test_own_direction_candidates_build_and_score(steps, rhs):
    model = models.own_direction_model(steps, rhs)
    names = {v.name for v in model.free_RVs}
    terms = models._terms(rhs)
    assert names == {"mu_intercept", "sigma", "u_raw",
                     *(f"{k}_{t}" for k in ("kappa", "kmu") for t in ("intercept", *terms))}
    post = {n: np.ones((1, 2)) for n in names - {"u_raw"}}
    ll = posthoc.own_direction_log_lik(az.from_dict({"posterior": post}), steps)
    assert ll.shape == (2, 4) and np.isfinite(ll).all()


def test_integrated_likelihood_matches_the_sampled_directions(steps):
    """The model's likelihood is the integral over each animal's direction."""
    from scipy.special import i0e

    model = models.own_direction_model(steps)
    point = model.initial_point()
    rng = np.random.default_rng(5)
    point = {k: np.asarray(rng.normal(0.3, 0.3, np.shape(v))) for k, v in point.items()}
    got = float(model.compile_logp(vars=model.potentials)(point))
    X = models.animal_predictors(steps).to_numpy()
    eta = {k: point[f"{k}_intercept"] + X @ [point[f"{k}_{t}"] for t in models.TERMS]
           for k in ("kappa", "kmu")}
    kappa = np.logaddexp(0, eta["kappa"] + np.exp(point["sigma_log__"]) * point["u_raw"])
    kmu = np.logaddexp(0, eta["kmu"])
    mu = point[next(k for k in point if k.startswith("mu_intercept"))]
    phi = np.linspace(-np.pi, np.pi, 2000, endpoint=False)
    logpdf = lambda y, m, k: k * (np.cos(y - m) - 1) - np.log(2 * np.pi * i0e(k))  # noqa: E731
    want = sum(np.log(np.exp(
        logpdf(steps.loc[steps["animal_id"] == f"a{a}", "y"].to_numpy()[:, None], phi,
               kappa[a]).sum(0) + logpdf(phi, mu, kmu[a])).sum() * (phi[1] - phi[0]))
        for a in range(4))
    assert got == pytest.approx(want, abs=1e-6)


def test_own_directions_match_the_conditional_posterior(steps):
    """Many draws at one parameter value against a direct evaluation."""
    X = models.animal_predictors(steps).to_numpy()
    value = {"mu_intercept": 0.3, "sigma": 0.7, "kappa_intercept": 1.5, "kmu_intercept": 1.0,
             **{f"{k}_{t}": 0.4 for k in ("kappa", "kmu") for t in models.TERMS}}
    u = np.array([-1.0, 0.0, 0.5, 1.0])
    post = {k: np.full((1, 20000), v) for k, v in value.items()}
    post["u_raw"] = np.broadcast_to(u, (1, 20000, 4)).copy()
    draws = posthoc.own_directions(az.from_dict({"posterior": post}), steps)
    phi = np.linspace(-np.pi, np.pi, 2000, endpoint=False)
    for a in range(4):
        y = steps.loc[steps["animal_id"] == f"a{a}", "y"].to_numpy()
        eta = X[a].sum() * 0.4
        k, kmu = np.logaddexp(0, 1.5 + eta + 0.7 * u[a]), np.logaddexp(0, 1.0 + eta)
        logp = k * np.cos(y[:, None] - phi).sum(0) + kmu * np.cos(phi - 0.3)
        p = np.exp(logp - logp.max())
        want = (p * np.exp(1j * phi)).sum() / p.sum()
        assert abs(np.exp(1j * draws[:, a]).mean() - want) < 0.03
