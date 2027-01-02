"""The consensus model of the zebra headings: its density, its steps, the held-out likelihood,
the comparisons and the simulations."""
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import xarray as xr

pytest.importorskip("pymc")
pytest.importorskip("formulae")
pytest.importorskip("joblib")
pytest.importorskip("numba")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))
from unwrap.vonmises import vonmises_logpdf, vonmises_pdf  # noqa: E402
from zebra_group_escape import consensus, data  # noqa: E402
from zebra_group_escape import consensus_results as results  # noqa: E402
from zebra_group_escape.checks import full_model, recovery  # noqa: E402

FULL_MODEL = consensus.FULL_MODEL
#: Every model that is written in PyMC.
MODELS = {**{k: m for k, m in consensus.MODELS.items() if m is not None}, **consensus.WITHOUT,
          **full_model.CHANGED_MODELS}
#: The two directions, and the approach only.
TWO_DIRECTIONS = {"kappa_neighbor": "Approach + (Approach | Individual)",
                  "kappa_previous": "Approach + (Approach | Individual)", "kappa_group": None}
COEFFICIENTS = np.array([0.3, 1.1, 0.9, 0.6])


@pytest.fixture(scope="module")
def steps():
    """Two individuals with 12 uninterrupted steps each, the last 6 after the approach."""
    rng, n = np.random.default_rng(3), 24
    step = np.tile(np.arange(n // 2), 2)
    df = pd.DataFrame({"Individual": np.repeat(["a-1", "a-2"], n // 2), "Flight": "a", "Step": step,
                       "FrameStart": 10 * step, "FrameEnd": 10 * (step + 1),
                       "Approach": np.repeat([0, 1, 0, 1], n // 4),
                       **{c: rng.normal(size=n) for c in ("FocalSpeed", "FocalSpeedSquared", "NeighborSpeed",
                                                          "NeighborDistance", "NeighborAlignment")},
                       **{c: rng.uniform(-3, 3, n) for c in ("Heading", "NeighborDirection", "PreviousHeading")}})
    return df.assign(RelativePreviousHeading=df["PreviousHeading"] - df["NeighborDirection"])


def made_up_fit(steps, model, mean=None, sd=0.3, draws=20):
    """A stand-in for a fit of ``model``, with the individuals' coefficients drawn from the population."""
    rng, individuals, d = np.random.default_rng(0), ["a-1", "a-2"], {}
    for i, (concentration, term) in enumerate(model.coefficients()):
        name = f"{concentration}_{term}"
        b = rng.normal(0.5, 0.1, (1, draws)) if mean is None else np.full((1, draws), mean[i])
        d[name] = (("chain", "draw"), b)
        if model.differs(concentration, term):
            d[f"{name}_sd"] = (("chain", "draw"), np.full((1, draws), sd))
            d[f"{name}_individual"] = (("chain", "draw", "individual"),
                                       b[..., None] + sd * rng.standard_normal((1, draws, len(individuals))))
    labels = list(consensus.flight_approach(steps)[1])
    if model.kappa_group is not None:
        d["group_vector"] = (("chain", "draw", "flight_approach", "component"),
                             rng.normal(0, 1, (1, draws, len(labels), 2)))
        d["kappa_group_FocalSpeed"] = (("chain", "draw"), rng.normal(0, 0.3, (1, draws)))
    return SimpleNamespace(posterior=xr.Dataset(d, coords={"individual": individuals, "flight_approach": labels}))


def test_the_density_has_one_cosine_per_direction(steps):
    V = consensus.sum_of_vectors(COEFFICIENTS, steps, consensus.HeadingModel(**TWO_DIRECTIONS))
    x = steps["Approach"].to_numpy()
    grid = np.linspace(-3, 3, 7)[:, None]
    expected = (np.exp(0.3 + 1.1 * x) * np.cos(grid - steps["NeighborDirection"].to_numpy())
                + np.exp(0.9 + 0.6 * x) * np.cos(grid - steps["PreviousHeading"].to_numpy()))
    difference = vonmises_logpdf(grid, np.angle(V), np.abs(V)) - expected
    assert difference == pytest.approx(np.broadcast_to(difference[0], difference.shape))


@pytest.mark.parametrize("name", list(MODELS))
def test_the_pymc_model_has_the_likelihood_of_the_summaries(steps, name):
    heading_model = MODELS[name]
    model = consensus.build_model(steps, heading_model)
    rng = np.random.default_rng(1)
    point = {k: np.asarray(v) + rng.normal(0, 0.3, np.shape(v)) for k, v in model.initial_point().items()}
    rvs = model.free_RVs + model.deterministics
    values = model.compile_fn(model.replace_rvs_by_values(rvs), inputs=model.value_vars,
                              on_unused_input="ignore")(point)
    dims = {v.name: tuple(model.named_vars_to_dims.get(v.name) or ()) for v in rvs}
    idata = SimpleNamespace(posterior=xr.Dataset(
        {v.name: (("chain", "draw", *dims[v.name]), np.asarray(x)[None, None]) for v, x in zip(rvs, values)},
        coords={k: list(v) for k, v in model.coords.items()}))
    mu, kappa = consensus.step_parameters(idata, steps, np.array([0]), heading_model)
    got = model.compile_logp(vars=model["Heading"])(point)
    assert got == pytest.approx(vonmises_logpdf(steps["Heading"].to_numpy(), mu, kappa).sum(), rel=1e-6)


@pytest.mark.parametrize("sd, link", [(0.3, "log"), (0.01, "log"), (1.0, "log"), (1.0, "softplus")])
def test_the_held_out_likelihood_matches_plain_monte_carlo(steps, sd, link):
    pytest.importorskip("jax")  # runs in the JAX job of tests.yml
    from scipy.special import logsumexp

    make = consensus.HeadingModel if link == "log" else full_model.SoftplusModel
    model = make(**TWO_DIRECTIONS)
    parameters = model, COEFFICIENTS, np.full(4, 0.3), np.zeros(len(steps), complex)
    steps = recovery.simulate(steps, parameters, 1)
    idata = made_up_fit(steps, model, COEFFICIENTS, sd)
    got, individuals = consensus.held_out_log_lik(idata, steps, np.arange(2), model)
    b = COEFFICIENTS + sd * np.random.default_rng(1).standard_normal((200_000, 4))
    for i, individual in enumerate(individuals):
        d = steps[steps["Individual"] == individual]
        V = consensus.sum_of_vectors(b[:, None], d, model)
        ll = vonmises_logpdf(d["Heading"].to_numpy(), np.angle(V), np.abs(V)).sum(-1)
        assert got[0, i] == pytest.approx(logsumexp(ll) - np.log(len(b)), abs=0.03)


def test_the_steps_of_the_models_directly_follow_another_step():
    rng = np.random.default_rng(0)
    table = pd.DataFrame({"Individual": ["a"] * 4 + ["b"] * 3, "Step": [0, 1, 2, 4, 0, 1, 2],
                          "FrameStart": [0, 10, 25, 50, 0, 8, 20], "FrameEnd": [10, 20, 40, 60, 8, 20, 30],
                          **{c: rng.uniform(0.1, 0.9, 7) for c in
                             ("Heading", "NeighborDirection", "NeighborAlignment_R", "FocalSpeed_mps",
                              "NeighborDistance_m", "NeighborSpeed_mps")}})
    got = data.with_previous_heading(table)
    # not the first step of an individual, a step after a gap in the frames, or one after a missing step
    assert list(zip(got["Individual"], got["Step"])) == [("a", 1), ("b", 1), ("b", 2)]
    assert got["PreviousHeading"].to_numpy() == pytest.approx(table["Heading"].to_numpy()[[0, 4, 5]])
    assert got["RelativePreviousHeading"].to_numpy() == pytest.approx(
        (got["PreviousHeading"] - got["NeighborDirection"]).to_numpy())
    assert got["FocalSpeed"].mean() == pytest.approx(0) and got["FocalSpeed"].std() == pytest.approx(1)


def test_the_results_agree_with_the_model(steps):
    idata = made_up_fit(steps, FULL_MODEL)
    b, individuals = consensus.individual_coefficients(idata, FULL_MODEL)
    draws, rows = np.arange(20), [individuals.index(i) for i in steps["Individual"]]
    mu, kappa = consensus.step_parameters(idata, steps, draws, FULL_MODEL)
    relative, same_kappa = results.relative_parameters(idata, steps, draws, b[:, rows])
    assert same_kappa == pytest.approx(kappa)
    assert vonmises_pdf(0.0, relative, kappa) == pytest.approx(
        vonmises_pdf(steps["NeighborDirection"].to_numpy(), mu, kappa))

    split = results.approach_decomposition(idata, steps, n_draws=20, n_pairs=50, n_theta=721)
    parts = split["contrib"].set_index("factor")["mean"]
    assert parts["Total"] == pytest.approx(split["R"]["after"][0] - split["R"]["before"][0])
    assert parts["Total"] == pytest.approx(parts.drop(["Total", "Indirect"]).sum())
    for density in split["density"].values():
        assert np.trapezoid(density, split["theta"]) == pytest.approx(1, abs=1e-6)


def test_a_different_model_is_not_taken_for_the_saved_one(steps):
    saved = consensus.build_model(steps)
    assert consensus.same_density(consensus.build_model(steps), saved)
    other = consensus.build_model(steps.assign(NeighborDistance=2 * steps["NeighborDistance"]))
    assert not consensus.same_density(other, saved)


def features(model):
    """What a model depends on, as ``{(concentration, predictor)}``."""
    return {(name, part) for name, term in model.coefficients() for part in term.split(":")
            } | ({("kappa_group", "direction")} if model.kappa_group else set()
                 ) | ({("kappa_group", "FocalSpeed")} if model.group_speed else set())


def test_each_model_adds_one_feature_to_the_one_before():
    models = list(consensus.MODELS.values())
    assert models[0] is None and models[-1] == FULL_MODEL == consensus.MODELS[consensus.FULL]
    added = [features(b) - features(a) for a, b in zip(models[1:], models[2:])]
    assert all(features(a) < features(b) for a, b in zip(models[1:], models[2:]))
    assert added == [
        {("kappa_previous", "FocalSpeed"), ("kappa_group", "FocalSpeed")},
        {("kappa_neighbor", part) for part in ("Intercept", "Approach", "FocalSpeed")},
        {("kappa_neighbor", "NeighborAlignment")}, {("kappa_neighbor", "NeighborSpeed")},
        {("kappa_neighbor", "NeighborDistance")}]


def test_the_models_without_one_feature():
    left_out = {"Without previous heading": lambda c, p: c == "kappa_previous",
                "Without focal speed": lambda c, p: p == "FocalSpeed",
                "Without neighbor direction": lambda c, p: c == "kappa_neighbor",
                "Without neighbor alignment": lambda c, p: p == "NeighborAlignment",
                "Without neighbor speed": lambda c, p: p == "NeighborSpeed",
                "Without neighbor distance": lambda c, p: p == "NeighborDistance",
                "Without group mean direction": lambda c, p: c == "kappa_group"}
    assert list(consensus.WITHOUT) == list(left_out)
    for name, is_left_out in left_out.items():
        expected = {f for f in features(FULL_MODEL) if not is_left_out(*f)}
        assert features(consensus.WITHOUT[name]) == expected, name


def test_every_reported_fit_is_pinned():
    for file in consensus.FIT_FILES.values():
        assert len(consensus.PIN_SHA256[f"fit_cache/zebra_consensus_{file}.nc"]) == 64
    assert list(consensus.FIT_FILES) == list(consensus.MODELS)
    assert list(consensus.model_table()["model"]) == list(consensus.MODELS)


def test_thinned_steps_use_every_step_once():
    table = pd.DataFrame({"Individual": ["a"] * 5 + ["b"] * 3, "FrameStart": [0, 10, 20, 50, 60, 0, 8, 20],
                          "FrameEnd": [10, 20, 40, 60, 70, 8, 20, 30]})
    assert list(full_model.position_in_sequence(table)) == [0, 1, 2, 0, 1, 0, 1, 2]


def test_simulated_headings_depend_on_the_simulated_step_before(steps):
    model = consensus.HeadingModel(**TWO_DIRECTIONS)
    parameters = model, COEFFICIENTS, np.full(4, 0.3), np.zeros(len(steps), complex)
    s = recovery.simulate(steps, parameters, 1)
    same = s["Individual"].to_numpy()[1:] == s["Individual"].to_numpy()[:-1]
    assert s["PreviousHeading"].to_numpy()[1:][same] == pytest.approx(s["Heading"].to_numpy()[:-1][same])


def test_simulated_headings_have_the_known_concentration(steps):
    """With a very high ``kappa_neighbor`` alone, every heading is the neighbor direction."""
    model = consensus.HeadingModel(kappa_neighbor="Approach + (Approach | Individual)", kappa_group=None)
    parameters = model, np.array([np.log(1e4), 0.0]), np.zeros(2), np.zeros(len(steps), complex)
    simulated = recovery.simulate(steps, parameters, seed=1)
    assert np.cos(simulated["Heading"] - steps["NeighborDirection"]).min() > 0.99
    assert recovery.true_kappa_neighbor(steps, parameters) == pytest.approx((1e4, 1e4))


def test_the_notebook_writes_the_models_of_the_saved_fits(steps):
    import json

    import pymc as pm
    import pytensor.tensor as pt

    path = Path(__file__).resolve().parents[1] / "notebooks/zebra_group_escape/zebra_group_escape.ipynb"
    cells = ["".join(c["source"]) for c in json.loads(path.read_text(encoding="utf-8"))["cells"]
             if c["cell_type"] == "code"]
    models = {}
    names = {"np": np, "pd": pd, "pm": pm, "pt": pt, "steps": steps, "df_steps": None, "fits": {},
             "consensus": SimpleNamespace(load_fit=lambda name, _, model: models.setdefault(name, model),
                                          MODELS=consensus.MODELS),
             "consensus_results": SimpleNamespace(estimates=lambda *_: pd.Series(dtype=float))}
    for cell in cells:
        if "heading_model(" in cell:
            exec(cell, names)
    assert list(models) == [name for name, model in consensus.MODELS.items() if model is not None]
    for name, model in models.items():
        assert consensus.same_density(model, consensus.build_model(steps, consensus.MODELS[name])), name
