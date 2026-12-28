"""The one-direction-per-locust and direction-agreement models of the locust marching study."""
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
from locust_marching import data, fit, models  # noqa: E402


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
            "mu": rng.normal(0, 0.2, shape), "sigma": rng.uniform(0.4, 0.8, shape),
            "kappa_intercept": rng.normal(0.8, 0.2, shape),
            "kmu_intercept": rng.normal(1.5, 0.2, shape),
            "kappa_slope": rng.normal(0.5, 0.2, (*shape, 3)),
            "kmu_slope": rng.normal(0.5, 0.2, (*shape, 3))}},
        coords={"term": models.TERMS}, dims={"kappa_slope": ["term"], "kmu_slope": ["term"]})


def test_mean_direction_table_has_one_row_per_animal(steps):
    means = data.mean_direction_table(steps)
    assert len(means) == 4
    first = steps[steps["animal_id"] == "a1"]["y"]
    assert means["y"][1] == pytest.approx(np.angle(np.exp(1j * first).sum()))


def test_held_out_likelihood_matches_direct_integration(steps, draws):
    """Integrate the direction and the concentration offset numerically."""
    from scipy.special import i0e

    ll = posthoc.direction_agreement_log_lik(draws, steps)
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
            k = np.exp(p["kappa_intercept"] + X[a] @ p["kappa_slope"] + p["sigma"] * z)
            joint = (logpdf(y[:, None, None], phi[:, None], k).sum(0)
                     + logpdf(phi, p["mu"], kmu)[:, None]
                     - 0.5 * z ** 2 - 0.5 * np.log(2 * np.pi))
            total = np.exp(joint).sum() * (phi[1] - phi[0]) * (z[1] - z[0])
            assert ll[d, a] == pytest.approx(np.log(total), abs=1e-4)


def test_a_small_between_animal_sd_needs_a_finer_grid(steps, draws):
    small = draws.copy()
    small.posterior["sigma"] = small.posterior["sigma"] * 0.01
    with pytest.raises(ValueError, match="smaller step"):
        posthoc.direction_agreement_log_lik(small, steps)


def test_models_have_the_parameters_the_summaries_read(steps):
    sampled = models.direction_agreement_model(steps, integrate=False)
    assert {v.name for v in sampled.free_RVs} == {
        "kappa_intercept", "kappa_slope", "sigma", "z", "kmu_intercept", "kmu_slope",
        "mu", "direction"}
    first = models.mean_direction_model(data.mean_direction_table(steps))
    assert {v.name for v in first.backend.model.free_RVs} >= {"Intercept", "kappa_Intercept",
                                                              "kappa_t_order"}


def test_order_effects_rows(steps, draws):
    table = posthoc.order_effects(draws, steps)
    assert set(table["quantity"]) == {"within", "between"}
    assert (table["low"] <= table["mean"]).all() and (table["mean"] <= table["high"]).all()
    assert table["high"].max() < 1


@pytest.mark.parametrize("rhs", [rhs for _, rhs in models.MODELS])
def test_direction_agreement_candidates_build_and_score(steps, rhs):
    model = models.direction_agreement_model(steps, rhs, integrate=False)
    names = {v.name for v in model.free_RVs}
    assert ("kmu_slope" in names) == ("kappa_slope" in names) == bool(rhs)
    assert np.isfinite(model.compile_logp()(model.initial_point()))
    terms = models.formula_terms(rhs)
    post = {"mu": np.zeros((1, 2)), "sigma": np.ones((1, 2)),
            "kappa_intercept": np.full((1, 2), 2.0), "kmu_intercept": np.ones((1, 2))}
    slopes = {f"{k}_slope": np.zeros((1, 2, len(terms))) for k in ("kappa", "kmu") if terms}
    idata = az.from_dict({"posterior": post | slopes}, coords={"term": terms},
                         dims={k: ["term"] for k in slopes})
    assert posthoc.direction_agreement_log_lik(idata, steps).shape == (2, 4)


def test_simple_gate_measures_angles_on_the_circle():
    """A mean direction at the seam passes, as it does anywhere else."""
    x = np.random.default_rng(6).normal(0, 0.2, (4, 1000))
    gates = []
    for centre in (0.0, np.pi):
        y = (x + centre + np.pi) % (2 * np.pi) - np.pi
        idata = az.from_dict({"posterior": {"Intercept": y},
                              "sample_stats": {"diverging": np.zeros(x.shape, bool)}})
        gates.append(posthoc.sampling_gates(idata))
    assert all(g["passed"] for g in gates)
    assert gates[1]["min_ess_tail"] == pytest.approx(gates[0]["min_ess_tail"], rel=1e-6)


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
    g = posthoc.sampling_gates(idata)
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
    sampled = models.direction_agreement_model(steps, rhs, integrate=False)
    model = models.direction_agreement_model(steps, rhs, integrate=True)
    assert ({v.name for v in sampled.free_RVs} - {v.name for v in model.free_RVs}
            == {"direction"})
    rng = np.random.default_rng(5)
    point = {k: np.asarray(rng.normal(0.3, 0.3, np.shape(v)))
             for k, v in model.initial_point().items()}
    X = models.animal_predictors(steps, models.formula_terms(rhs)).to_numpy()
    eta = {k: point[f"{k}_intercept"] + X @ point.get(f"{k}_slope", np.zeros(X.shape[1]))
           for k in ("kappa", "kmu")}
    kappa = np.exp(eta["kappa"] + np.exp(point["sigma_log__"]) * point["z"])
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
    draws = posthoc.individual_directions(idata, steps)
    for a in range(4):
        eta = 0.4 * X[a].sum()
        phi, logp = _pdf_grid(steps, a, np.exp(1.5 + eta + 0.7 * z[a]),
                              np.logaddexp(0, 1.0 + eta), 0.3)
        p = np.exp(logp - logp.max())
        want = (p * np.exp(1j * phi)).sum() / p.sum()
        assert abs(np.exp(1j * draws[:, a]).mean() - want) < 0.03


def test_only_the_sampled_direction_agreement_fits_take_more_draws():
    draws = {name: fit.step_meta(name)["draws"] for name in
             (fit.MEAN_DIRECTION, fit.INDIVIDUAL_DIRECTION, *(fit.direction_agreement_name(rhs, integrate)
                                    for _, rhs in models.MODELS for integrate in (False, True)))}
    for name, n in draws.items():
        sampled = name != fit.MEAN_DIRECTION and not name.endswith("_integrated")
        assert n == (3000 if sampled else 1000)


@pytest.mark.parametrize("divergences, accepted", [(1, True), (2, False)])
def test_an_accepted_divergence_counts_for_its_own_fit_only(steps, monkeypatch, divergences,
                                                            accepted):
    monkeypatch.setattr(fit, "ACCEPTED_DIVERGENCES",
                        {fit.direction_agreement_name("t_order", False): 1})
    monkeypatch.setattr(fit, "load_or_fit_direction_agreement", lambda model, df, rhs, seed, integrate: rhs)
    monkeypatch.setattr(fit.models, "direction_agreement_model", lambda df, rhs, integrate: None)

    def gate(name):
        return lambda rhs: {"failed": {}, "divergences": divergences * (rhs == name)}

    monkeypatch.setattr(fit.posthoc, "sampling_gates", gate("t_order"))
    if accepted:
        assert fit.fit_direction_agreement(steps, integrate=False)[1]["divergences"].sum() == 1
        with pytest.raises(RuntimeError, match="t_order_integrated failed"):
            fit.fit_direction_agreement(steps)
    else:
        with pytest.raises(RuntimeError, match="t_order failed"):
            fit.fit_direction_agreement(steps, integrate=False)
    monkeypatch.setattr(fit.posthoc, "sampling_gates", gate("t_density"))
    with pytest.raises(RuntimeError, match="t_density failed"):
        fit.fit_direction_agreement(steps, integrate=False)


@pytest.fixture(scope="module", params=[False, True], ids=["one agreement", "by order"])
def individual_fit(request, steps):
    """The Bambi model with prior-like draws under the names Bambi gives them."""
    by_order = request.param
    model = models.individual_direction_model(steps, by_order)
    rng = np.random.default_rng(7)
    shape, dims, post = (2, 8), {}, {}
    pm_model = model.backend.model
    for v in [*pm_model.free_RVs, *pm_model.deterministics]:
        names = [str(d) for d in pm_model.named_vars_to_dims.get(v.name) or ()]
        if "__obs__" in names:
            continue
        size = [len(pm_model.coords[d]) for d in names]
        x = rng.uniform(0.6, 1.6, (*shape, *size))
        post[v.name], dims[v.name] = x, names
    coords = {d: list(pm_model.coords[d]) for names in dims.values() for d in names}
    idata = az.from_dict({"posterior": post, "sample_stats": {"diverging": np.zeros(shape, bool)}},
                         coords=coords, dims=dims)
    return by_order, model, idata


def test_individual_direction_model_has_no_intercept_for_the_direction(individual_fit):
    by_order, model, _ = individual_fit
    names = {v.name for v in model.backend.model.free_RVs}
    assert "Intercept" not in names
    assert ("1|animal_id_mu" in names) == (not by_order)
    # one agreement, or one for each of the four order levels of the table
    assert sum(n.endswith("_kappa") for n in names) == (4 if by_order else 1)


def test_standard_names_keep_each_animals_values(steps, individual_fit):
    by_order, _, idata = individual_fit
    post = posthoc.standard_names(idata, steps).posterior
    for j in range(4):
        name, factor = ((f"is_L{j}|locust_L{j}", f"locust_L{j}__factor_dim") if by_order
                        else ("1|animal_id", "animal_id__factor_dim"))
        want = idata.posterior[name].sel({factor: f"a{j}"}).values.reshape(2, 8)
        np.testing.assert_array_equal(post["direction"].values[..., j], want)
    assert "mu" in post or by_order
    g = posthoc.sampling_gates(posthoc.standard_names(idata, steps))
    assert g["n_params"] == 4 + 1 + 4 + 4 + (4 if by_order else 2)


def test_individual_direction_scores_match_the_full_model_without_slopes(steps, individual_fit):
    """The same numbers in the full model's parameters give the same scores."""
    by_order, _, idata = individual_fit
    fitted = posthoc.standard_names(idata, steps)
    ll = posthoc.direction_agreement_log_lik(fitted, steps)
    post = fitted.posterior
    X = models.animal_predictors(steps)
    raw = steps.groupby("animal_id", observed=True)[["t_density", "t_order"]].first()
    raw["t_density:t_order"] = raw["t_density"] * raw["t_order"]
    shift = (raw - X).iloc[0].to_numpy()
    slope = np.stack([post[f"kappa_{t}"].values for t in models.TERMS], -1)
    for a in range(4):
        k = post["agreement"].values
        k = k[..., a] if by_order else k
        same = az.from_dict({"posterior": {
            "mu": post["mu"].values if not by_order else np.zeros((2, 8)),
            "sigma": post["sigma"].values, "kappa_slope": slope,
            "kappa_intercept": post["kappa_intercept"].values + slope @ shift,
            "kmu_intercept": np.log(np.expm1(k)), "kmu_slope": np.zeros((2, 8, 3))}},
            coords={"term": models.TERMS},
            dims={"kappa_slope": ["term"], "kmu_slope": ["term"]})
        np.testing.assert_allclose(ll[:, a], posthoc.direction_agreement_log_lik(same, steps)[:, a])


def test_individual_direction_effects_by_order(steps, individual_fit):
    by_order, _, idata = individual_fit
    table = posthoc.order_effects(posthoc.standard_names(idata, steps), steps)
    agreement = table[table["quantity"] == "between"]
    assert len(table) == 8 and agreement["mean"].nunique() == (4 if by_order else 1)


def test_step_comparison_pairs_the_animals():
    a = pd.Series([-1.0, -2.0, -3.0], index=["x", "y", "z"])
    b = pd.Series([-1.0, -1.5, -2.0], index=["z", "y", "x"])  # another order of animals
    table = posthoc.step_comparison({"first": a, "second": b})
    assert table["gain"][1] == pytest.approx(1.5) and table["better"][1] == 2


def test_new_animal_predictions_match_simulated_animals():
    """The alignment and the densities at the two levels against animals drawn
    from the model."""
    rng = np.random.default_rng(8)
    mu, eta, kmu, sigma = (np.array([[v]]) for v in (0.3, 0.5, 1.7, 0.6))
    theta = np.linspace(-np.pi, np.pi, 400, endpoint=False)
    pdfs = posthoc.level_pdfs(theta[None, :], mu, eta, kmu)
    align = posthoc.new_animal_alignment(mu, eta, kmu, sigma)[0, 0]
    n = 400_000
    kappa = np.exp(0.5 + 0.6 * rng.normal(size=n))
    y = rng.vonmises(rng.vonmises(0.3, 1.7, n), kappa)
    assert np.cos(y).mean() == pytest.approx(align, abs=0.005)
    simulated = {"between": rng.vonmises(0.3, 1.7, n), "within": rng.vonmises(0.3, np.exp(0.5), n)}
    for level, angles in simulated.items():
        pdf = pdfs[level][0]
        assert pdf.sum() * (theta[1] - theta[0]) == pytest.approx(1.0)
        density = np.histogram(angles, bins=20, range=(-np.pi, np.pi), density=True)[0]
        np.testing.assert_allclose(density, pdf.reshape(20, 20).mean(1), atol=0.01)


@pytest.fixture(scope="module")
def full_fit(steps):
    """The stimulus columns of the figures and a fit with every animal's draws."""
    df = steps.assign(order=(steps["t_order"] + 1) / 2, density=8.0 ** (steps["t_density"] + 1))
    rng = np.random.default_rng(9)
    shape = (2, 20)
    post = {"mu": rng.normal(0, 0.1, shape), "sigma": rng.uniform(0.8, 1.2, shape),
            "kappa_intercept": rng.normal(2, 0.1, shape), "kmu_intercept": rng.normal(1, 0.1, shape),
            "kappa_slope": rng.normal(0.5, 0.1, (*shape, 3)),
            "kmu_slope": rng.normal(0.5, 0.1, (*shape, 3)),
            "z": rng.normal(size=(*shape, 4)),
            "direction": np.array([0.2, -1.0, 2.5, 0.0]) + rng.normal(0, 0.05, (*shape, 4))}
    return df, az.from_dict(
        {"posterior": post}, coords={"term": models.TERMS, "locust": [f"a{j}" for j in range(4)]},
        dims={"kappa_slope": ["term"], "kmu_slope": ["term"], "z": ["locust"],
              "direction": ["locust"]})


def test_population_level_uses_the_scaled_predictors(full_fit):
    df, idata = full_fit
    first = df.groupby("animal_id", observed=True).first()
    X = data.design_matrix(first["order"].to_numpy(), first["density"].to_numpy())
    np.testing.assert_allclose(posthoc.population_draws(idata, df, X)[1],
                               posthoc.direction_agreement_eta(idata, df, "kappa"))


def test_checks_simulate_each_animals_direction_agreement(full_fit):
    df, idata = full_fit
    table = posthoc.individual_ppc(df, idata, n_draws=40).set_index("animal_id")
    assert table.loc["a2", "mean"] < 0 < table.loc["a3", "mean"]
    check = posthoc.condition_ppc(idata, df, n_draws=20, min_steps=1)
    assert len(check) == 12 and check["mean"].between(-1, 1).all()


def test_figures_of_the_full_model_draw(full_fit, monkeypatch):
    import matplotlib
    matplotlib.use("Agg")
    from locust_marching import plots

    df, idata = full_fit
    for draw in (plots.plot_alignment, plots.plot_polar_pdfs, plots.plot_individual_ppc):
        draw(idata, df, save=False)
    plots.plot_condition_ppc(posthoc.condition_ppc(idata, df, n_draws=20, min_steps=1), save=False)


def test_notebook_writes_out_the_model_of_step_2(steps):
    """The Bambi model spelled out in the notebook is the one that was fitted."""
    import json

    import bambi as bmb

    nb = json.loads((NOTEBOOKS / "locust_marching/locust_marching.ipynb").read_text("utf-8"))
    source = "".join(next(c for c in nb["cells"] if c["id"] == "step2-fit")["source"])
    scope = {"bmb": bmb, "np": np, "df": steps}
    exec(source.split("print(individual_model)")[0], scope)  # noqa: S102
    model = scope["individual_model"]
    model.build()
    reference = models.individual_direction_model(steps)
    assert str(model) == str(reference)
    a, b = model.backend.model, reference.backend.model
    assert a.point_logps() == b.point_logps()


def test_drawings_of_the_stimulus_include_identical_headings():
    """Order 1 has no finite concentration, and both drawings show it."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from locust_marching import trajectory_plots

    plt.close("all")
    trajectory_plots.plot_order_density_trajectories(save=False)
    trajectory_plots.plot_order_density_pairwise_trajectories(save=False)
    assert len(plt.get_fignums()) == 2
    plt.close("all")


def test_population_table_describes_every_parameter():
    """Fits of both kinds of model give one described row per population parameter."""
    rng = np.random.default_rng(0)
    x = lambda *shape: rng.normal(1.0, 0.1, (2, 50, *shape))  # noqa: E731
    slopes = {"kappa_slope": x(3), "kmu_slope": x(3)}
    full = az.from_dict(
        {"posterior": {"mu": x(), "kappa_intercept": x(), "kmu_intercept": x(), "sigma": x(),
                       "z": x(4), **slopes}},
        coords={"term": models.TERMS}, dims={name: ["term"] for name in slopes})
    bambi = az.from_dict({"posterior": {
        "mu": x(), "agreement": x(), "kappa_intercept": x(), "sigma": x(), "direction": x(4),
        **{f"kappa_{t}": x() for t in models.TERMS}}})
    first = az.from_dict({"posterior": {
        "Intercept": x(), "kappa_Intercept": x(),
        **{f"{p}{t}": x() for p in ("", "kappa_") for t in models.TERMS}}})
    for idata, n in ((full, 10), (bambi, 7), (first, 8)):
        table = posthoc.population_table(idata)
        assert len(table) == n and table.index.is_unique
        assert list(table) == ["mean", "low", "high", "name in the code"]


def test_effects_table_has_one_row_per_order():
    effects = pd.DataFrame([dict(quantity=q, order=o, mean=0.5, low=0.4, high=0.6)
                            for q in ("within", "between") for o in (0.0, 0.2, 1.0)])
    table = posthoc.effects_table(effects)
    assert list(table) == ["within", "between"] and list(table.index) == [0.0, 0.2, 1.0]
    assert table.loc[0.2, "within"] == "0.50 [0.40, 0.60]"


def test_condition_summaries_separate_the_two_levels():
    """Two conditions: consistent animals in opposite directions, and
    inconsistent animals that agree. Animals with few headings count only
    between animals."""
    z = np.array([0.9, -0.9, 0.2, 0.2, 1.0])
    n = np.array([20, 20, 20, 20, 2])
    out = posthoc.condition_summaries(z.astype(complex), n, np.array([0, 0, 1, 1, 1]))
    np.testing.assert_allclose(out["within"], [0.9, 0.2])
    np.testing.assert_allclose(out["between"], [0.0, 1.0], atol=1e-12)
    np.testing.assert_allclose(out["alignment"], [0.0, 1.4 / 3], atol=1e-12)


def test_condition_ppc_covers_data_from_the_model():
    """Data simulated with the parameters of the fit lie inside most intervals."""
    rng = np.random.default_rng(4)
    animals = pd.DataFrame([(d, o) for d in (1.0, 64.0) for o in (0.0, 1.0) for _ in range(12)],
                           columns=["density", "order"])
    animals["t_density"] = np.log2(animals["density"]) / 3 - 1
    animals["t_order"] = 2 * animals["order"] - 1
    direction, kappa = rng.vonmises(0.0, np.where(animals["order"] == 1, 8.0, 0.5)), 2.0
    df = animals.loc[animals.index.repeat(25)].rename_axis("animal_id").reset_index()
    df["y"] = rng.vonmises(direction[df["animal_id"]], kappa)
    slope = (np.log(np.expm1(8.0)) - np.log(np.expm1(0.5))) / 2
    middle = (np.log(np.expm1(8.0)) + np.log(np.expm1(0.5))) / 2
    full = lambda v: np.full((1, 400), v)  # noqa: E731
    idata = az.from_dict(
        {"posterior": {"mu": full(0.0), "sigma": full(0.01), "kappa_intercept": full(np.log(kappa)),
                       "kmu_intercept": full(middle), "kappa_slope": np.zeros((1, 400, 3)),
                       "kmu_slope": np.broadcast_to([0.0, slope, 0.0], (1, 400, 3)).copy()}},
        coords={"term": models.TERMS},
        dims={"kappa_slope": ["term"], "kmu_slope": ["term"]})
    check = posthoc.condition_ppc(idata, df, n_draws=300)
    assert len(check) == 12 and (check["low"] <= check["high"]).all()
    assert check["observed"].between(check["low"], check["high"]).sum() >= 9
