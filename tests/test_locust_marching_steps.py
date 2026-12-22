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
from locust_marching import fit, models  # noqa: E402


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
            "mu": rng.normal(0, 0.2, shape), "sigma": rng.uniform(0.8, 1.6, shape),
            "kappa_intercept": rng.normal(2.0, 0.2, shape),
            "kmu_intercept": rng.normal(1.5, 0.2, shape),
            "kappa_slope": rng.normal(0.5, 0.2, (*shape, 3)),
            "kmu_slope": rng.normal(0.5, 0.2, (*shape, 3))}},
        coords={"term": models.TERMS}, dims={"kappa_slope": ["term"], "kmu_slope": ["term"]})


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
        for a in range(4):
            y = steps.loc[steps["animal_id"] == f"a{a}", "y"].to_numpy()
            kmu = np.logaddexp(0, p["kmu_intercept"] + X[a] @ p["kmu_slope"])
            k = np.logaddexp(0, p["kappa_intercept"] + X[a] @ p["kappa_slope"] + p["sigma"] * z)
            joint = (logpdf(y[:, None, None], phi[:, None], k).sum(0)
                     + logpdf(phi, p["mu"], kmu)[:, None]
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
        "kappa_intercept", "kappa_slope", "sigma", "z", "kmu_intercept", "kmu_slope",
        "mu", "direction"}
    first = models.mean_direction_model(posthoc.mean_direction_table(steps))
    assert {v.name for v in first.backend.model.free_RVs} >= {"Intercept", "kappa_Intercept",
                                                              "kappa_t_order"}


def test_order_effects_rows(steps, draws):
    table = posthoc.order_effects(draws, steps)
    assert set(table["quantity"]) == {"concentration", "agreement"}
    assert (table["low"] <= table["mean"]).all() and (table["mean"] <= table["high"]).all()
    assert table["high"].max() < 1


@pytest.mark.parametrize("rhs", [rhs for _, rhs in models.MODELS])
def test_own_direction_candidates_build_and_score(steps, rhs):
    model = models.own_direction_model(steps, rhs)
    names = {v.name for v in model.free_RVs}
    assert ("kmu_slope" in names) == ("kappa_slope" in names) == bool(rhs)
    assert np.isfinite(model.compile_logp()(model.initial_point()))
    terms = models._terms(rhs)
    post = {"mu": np.zeros((1, 2)), "sigma": np.ones((1, 2)),
            "kappa_intercept": np.full((1, 2), 2.0), "kmu_intercept": np.ones((1, 2))}
    slopes = {f"{k}_slope": np.zeros((1, 2, len(terms))) for k in ("kappa", "kmu") if terms}
    idata = az.from_dict({"posterior": post | slopes}, coords={"term": terms},
                         dims={k: ["term"] for k in slopes})
    assert posthoc.own_direction_log_lik(idata, steps).shape == (2, 4)


def test_gate_reports_each_quantity_that_misses_it(steps):
    """A direction at the seam passes, a poorly mixed one is listed."""
    rng = np.random.default_rng(6)
    shape = (4, 1000)
    direction = np.pi + rng.normal(0, 0.2, (*shape, 4))
    direction[..., 2] = np.cumsum(rng.normal(0, 0.02, shape), axis=1)
    direction = (direction + np.pi) % (2 * np.pi) - np.pi
    post = {v: rng.normal(1, 0.1, shape) for v in ("mu", "sigma", "kappa_intercept")}
    idata = az.from_dict({"posterior": {**post, "direction": direction},
                          "sample_stats": {"diverging": np.zeros(shape, bool)}})
    g = posthoc.own_direction_gate(idata)
    assert set(g["failed"]) == {"direction[2]"}
    assert not g["passed"] and g["n_params"] == 7


def _pdf_grid(steps, a, kappa, kmu, mu, size=2000):
    """log p(headings of animal a, direction phi) on a grid of phi."""
    from scipy.special import i0e

    phi = np.linspace(-np.pi, np.pi, size, endpoint=False)
    logpdf = lambda y, m, k: k * (np.cos(y - m) - 1) - np.log(2 * np.pi * i0e(k))  # noqa: E731
    y = steps.loc[steps["animal_id"] == f"a{a}", "y"].to_numpy()[:, None]
    return phi, logpdf(y, phi, kappa).sum(0) + logpdf(phi, mu, kmu)


@pytest.mark.parametrize("rhs", [rhs for _, rhs in models.MODELS])
def test_integrated_version_is_the_sampled_model(steps, rhs):
    """Same parameters, and a likelihood equal to the sampled model's with
    each direction integrated numerically."""
    sampled = models.own_direction_model(steps, rhs)
    model = models.own_direction_model(steps, rhs, integrate=True)
    assert ({v.name for v in sampled.free_RVs} - {v.name for v in model.free_RVs}
            == {"direction"})
    rng = np.random.default_rng(5)
    point = {k: np.asarray(rng.normal(0.3, 0.3, np.shape(v)))
             for k, v in model.initial_point().items()}
    X = models.animal_predictors(steps, models._terms(rhs)).to_numpy()
    eta = {k: point[f"{k}_intercept"] + X @ point.get(f"{k}_slope", np.zeros(X.shape[1]))
           for k in ("kappa", "kmu")}
    kappa = np.logaddexp(0, eta["kappa"] + np.exp(point["sigma_log__"]) * point["z"])
    kmu = np.logaddexp(0, eta["kmu"])
    mu = point[next(k for k in point if k.startswith("mu"))]
    want = 0.0
    for a in range(4):
        phi, logp = _pdf_grid(steps, a, kappa[a], kmu[a], mu)
        want += np.log(np.exp(logp).sum() * (phi[1] - phi[0]))
    assert float(model.compile_logp(vars=model.potentials)(point)) == pytest.approx(want, abs=1e-6)


def test_directions_drawn_afterwards_match_the_conditional_posterior(steps):
    X = models.animal_predictors(steps).to_numpy()
    S, z = 20000, np.array([-1.0, 0.0, 0.5, 1.0])
    post = {"mu": np.full((1, S), 0.3), "sigma": np.full((1, S), 0.7),
            "kappa_intercept": np.full((1, S), 1.5), "kmu_intercept": np.full((1, S), 1.0),
            "kappa_slope": np.full((1, S, 3), 0.4), "kmu_slope": np.full((1, S, 3), 0.4),
            "z": np.broadcast_to(z, (1, S, 4)).copy()}
    idata = az.from_dict({"posterior": post}, coords={"term": models.TERMS},
                         dims={"kappa_slope": ["term"], "kmu_slope": ["term"]})
    draws = posthoc.own_directions(idata, steps)
    for a in range(4):
        eta = 0.4 * X[a].sum()
        phi, logp = _pdf_grid(steps, a, np.logaddexp(0, 1.5 + eta + 0.7 * z[a]),
                              np.logaddexp(0, 1.0 + eta), 0.3)
        p = np.exp(logp - logp.max())
        want = (p * np.exp(1j * phi)).sum() / p.sum()
        assert abs(np.exp(1j * draws[:, a]).mean() - want) < 0.03


def test_only_the_sampled_own_direction_fits_take_more_draws():
    draws = {name: fit.step_meta(name)["draws"] for name in
             (fit.MEAN_DIRECTION, *(fit.own_direction_name(rhs, integrate)
                                    for _, rhs in models.MODELS for integrate in (False, True)))}
    for name, n in draws.items():
        sampled = name.startswith(fit.OWN_DIRECTION) and not name.endswith("_integrated")
        assert n == (3000 if sampled else 1000)


@pytest.mark.parametrize("divergences, accepted", [(1, True), (2, False)])
def test_one_accepted_divergence_in_the_order_fit_only(steps, monkeypatch, divergences, accepted):
    monkeypatch.setattr(fit, "load_or_fit_own_direction", lambda model, df, rhs, seed: rhs)
    monkeypatch.setattr(fit.models, "own_direction_model", lambda df, rhs: None)

    def gate(name):
        return lambda rhs: {"failed": {}, "divergences": divergences * (rhs == name)}

    monkeypatch.setattr(fit.posthoc, "own_direction_gate", gate("t_order"))
    if accepted:
        assert fit.fit_own_direction(steps)[1]["divergences"].sum() == 1
    else:
        with pytest.raises(RuntimeError, match="Order failed"):
            fit.fit_own_direction(steps)
    monkeypatch.setattr(fit.posthoc, "own_direction_gate", gate("t_density"))
    with pytest.raises(RuntimeError, match="Density failed"):
        fit.fit_own_direction(steps)
