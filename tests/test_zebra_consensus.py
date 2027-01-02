"""The consensus model of the zebras: its density, its limits and the held-out likelihood."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))
check = pytest.importorskip("zebra_group_escape.checks.consensus")
full_model = pytest.importorskip("zebra_group_escape.checks.full_model")
study = pytest.importorskip("zebra_group_escape.consensus")
pytest.importorskip("pymc")


@pytest.fixture(scope="module")
def steps():
    rng = np.random.default_rng(3)
    n = 24
    return pd.DataFrame({"Track": np.repeat(["a-1", "a-2"], n // 2), "Observation": "a",
                         "GroupAlignment": rng.uniform(0, 1, n), "SpeedZ": rng.normal(size=n),
                         "NeighborSpeedZ": rng.normal(size=n), "DistanceZ": rng.normal(size=n), "AlignmentZ": rng.normal(size=n),
                         "Step": np.tile(np.arange(n // 2), 2), "Approach": np.repeat([0, 1, 0, 1], n // 4),
                         **{c: rng.uniform(-3, 3, n) for c in ("Heading", "GroupHeading", "PreviousHeading")}})


def posterior(tracks, draws=4, sd=0.3, seed=0):
    """A stand-in for a fit, with its zebras' coefficients drawn from the population."""
    import xarray as xr
    from types import SimpleNamespace

    rng = np.random.default_rng(seed)
    d = {}
    for c, m in zip(check.COEFFICIENTS, (0.3, 1.1, 0.9, 0.6)):
        d[c] = (("chain", "draw"), np.full((1, draws), m))
        d[f"{c}_sd"] = (("chain", "draw"), np.full((1, draws), sd))
        d[f"{c}_zebra"] = (("chain", "draw", "zebra"), m + sd * rng.standard_normal((1, draws, len(tracks))))
    return SimpleNamespace(posterior=xr.Dataset(d, coords={"zebra": tracks}))


def test_the_density_has_one_cosine_per_direction(steps):
    from unwrap.vonmises import vonmises_logpdf

    V = study.resultant(np.array([0.3, 1.1, 0.9, 0.6]), steps)
    x = steps["Approach"].to_numpy()
    grid = np.linspace(-3, 3, 7)[:, None]
    expected = (np.exp(0.3 + 1.1 * x) * np.cos(grid - steps["GroupHeading"].to_numpy())
                + np.exp(0.9 + 0.6 * x) * np.cos(grid - steps["PreviousHeading"].to_numpy()))
    difference = vonmises_logpdf(grid, np.angle(V), np.abs(V)) - expected
    assert difference == pytest.approx(np.broadcast_to(difference[0], difference.shape))


ALL_SPECS = {**study.MODELS, **full_model.SPECS}


@pytest.mark.parametrize("name", list(ALL_SPECS))
def test_the_model_has_the_likelihood_of_the_summaries(steps, name):
    import xarray as xr
    from types import SimpleNamespace
    from unwrap.vonmises import vonmises_logpdf

    spec = ALL_SPECS[name]
    steps = steps.assign(**dict.fromkeys({"AlignmentZ", "SpeedSq"} - set(steps), steps["SpeedZ"]**2))
    model = study.build_model(steps, spec)
    rng = np.random.default_rng(1)
    point = {k: np.asarray(v) + rng.normal(0, 0.3, np.shape(v)) for k, v in model.initial_point().items()}
    rvs = model.free_RVs + model.deterministics
    values = model.compile_fn(model.replace_rvs_by_values(rvs), inputs=model.value_vars,
                              on_unused_input="ignore")(point)
    dims = {v.name: tuple(model.named_vars_to_dims.get(v.name) or ()) for v in rvs}
    idata = SimpleNamespace(posterior=xr.Dataset(
        {v.name: (("chain", "draw", *dims[v.name]), np.asarray(x)[None, None]) for v, x in zip(rvs, values)},
        coords={k: list(v) for k, v in model.coords.items()}))
    mu, kappa = study.step_parameters(idata, steps, np.array([0]), spec)
    got = model.compile_logp(vars=model["Heading"])(point)
    assert got == pytest.approx(vonmises_logpdf(steps["Heading"].to_numpy(), mu, kappa).sum(), rel=1e-6)


@pytest.mark.parametrize("sd, link", [(0.3, "log"), (0.01, "log"), (1.0, "log"), (1.0, "softplus")])
def test_the_held_out_likelihood_matches_plain_monte_carlo(steps, sd, link):
    pytest.importorskip("jax")  # runs in the JAX job of tests.yml
    from scipy.special import logsumexp
    from unwrap.vonmises import vonmises_logpdf

    spec = study.Spec(link=link)
    idata = posterior(["a-1", "a-2"], sd=sd)
    steps = check.simulate(steps, "both", 1)
    got, tracks = study.held_out_log_lik(idata, steps, np.arange(2), spec)
    b = np.array([0.3, 1.1, 0.9, 0.6]) + sd * np.random.default_rng(1).standard_normal((200_000, 4))
    for i, track in enumerate(tracks):
        d = steps[steps["Track"] == track]
        V = study.resultant(b[:, None], d, spec)
        ll = vonmises_logpdf(d["Heading"].to_numpy(), np.angle(V), np.abs(V)).sum(-1)
        assert got[0, i] == pytest.approx(logsumexp(ll) - np.log(len(b)), abs=0.03)


def test_simulated_headings_follow_the_simulated_step_before(steps):
    s = check.simulate(steps, "both", 1)
    same = s["Track"].to_numpy()[1:] == s["Track"].to_numpy()[:-1]
    assert s["PreviousHeading"].to_numpy()[1:][same] == pytest.approx(s["Heading"].to_numpy()[:-1][same])


def test_the_steps_of_the_models_directly_follow_another_step():
    from zebra_group_escape import data

    rng = np.random.default_rng(0)
    table = pd.DataFrame({"Track": ["a"] * 4 + ["b"] * 3, "Step": [0, 1, 2, 4, 0, 1, 2],
                          "FrameStart": [0, 10, 25, 50, 0, 8, 20], "FrameEnd": [10, 20, 40, 60, 8, 20, 30],
                          **{c: rng.uniform(0.1, 0.9, 7) for c in
                             ("Heading", "GroupHeading", "GroupAlignment", "Speed", "GroupDistance", "NeighborSpeed")}})
    got = data.with_previous_heading(table)
    # not the first step of a track, a step after a gap in the frames, or one after a missing step
    assert list(zip(got["Track"], got["Step"])) == [("a", 1), ("b", 1), ("b", 2)]
    assert got["PreviousHeading"].to_numpy() == pytest.approx(table["Heading"].to_numpy()[[0, 4, 5]])
    assert got["OwnRel"].to_numpy() == pytest.approx((got["PreviousHeading"] - got["GroupHeading"]).to_numpy())
    assert got["SpeedZ"].mean() == pytest.approx(0) and got["SpeedZ"].std() == pytest.approx(1)


def fitted(steps, spec):
    """A stand-in for a fit of ``spec``."""
    import xarray as xr
    from types import SimpleNamespace

    rng, tracks, d = np.random.default_rng(0), ["a-1", "a-2"], {}
    for part, term in spec.coefficients():
        name = f"{part}_{term}"
        d[name] = (("chain", "draw"), rng.normal(0.5, 0.1, (1, 20)))
        if spec.varies(term):
            d[f"{name}_sd"] = (("chain", "draw"), np.full((1, 20), 0.3))
            d[f"{name}_zebra"] = (("chain", "draw", "zebra"), rng.normal(0.5, 0.3, (1, 20, 2)))
    labels = list(study.course_code(steps)[1])
    d["course_vector"] = (("chain", "draw", "course", "axis"), rng.normal(0, 1, (1, 20, len(labels), 2)))
    d["course_SpeedZ"] = (("chain", "draw"), rng.normal(0, 0.3, (1, 20)))
    return SimpleNamespace(posterior=xr.Dataset(d, coords={"zebra": tracks, "course": labels}))


def test_the_results_agree_with_the_model(steps):
    from unwrap.vonmises import vonmises_pdf
    from zebra_group_escape import consensus_results as results

    steps = steps.assign(OwnRel=steps["PreviousHeading"] - steps["GroupHeading"])
    idata = fitted(steps, study.SPEC)
    b, tracks = study.zebra_coefficients(idata, study.SPEC)
    draws, rows = np.arange(20), [tracks.index(t) for t in steps["Track"]]
    mu, kappa = study.step_parameters(idata, steps, draws, study.SPEC)
    rel, same_kappa = results.relative_parameters(idata, steps, draws, b[:, rows])
    assert same_kappa == pytest.approx(kappa)
    assert vonmises_pdf(0.0, rel, kappa) == pytest.approx(
        vonmises_pdf(steps["GroupHeading"].to_numpy(), mu, kappa))

    split = results.approach_decomposition(idata, steps, n_draws=20, n_pairs=50, n_theta=721)
    parts = split["contrib"].set_index("factor")["mean"]
    assert parts["Total"] == pytest.approx(split["R"]["post"][0] - split["R"]["pre"][0])
    assert parts["Total"] == pytest.approx(parts.drop(["Total", "Indirect"]).sum())
    for density in split["density"].values():
        assert np.trapezoid(density, split["theta"]) == pytest.approx(1, abs=1e-6)


def test_a_different_model_is_not_taken_for_the_pinned_one(steps):
    spec = study.SPEC
    assert study.same_density(study.build_model(steps, spec), study.build_model(steps, spec))
    other = study.build_model(steps.assign(DistanceZ=2 * steps["DistanceZ"]), spec)
    assert not study.same_density(other, study.build_model(steps, spec))


def test_thinned_steps_use_every_step_once():
    table = pd.DataFrame({"Track": ["a"] * 5 + ["b"] * 3, "FrameStart": [0, 10, 20, 50, 60, 0, 8, 20],
                          "FrameEnd": [10, 20, 40, 60, 70, 8, 20, 30]})
    assert list(full_model.position_in_run(table)) == [0, 1, 2, 0, 1, 0, 1, 2]


def test_the_models_without_one_feature():
    """Each differs from the full model only in the terms of the feature that it leaves out."""
    terms = {"full_without_previous_heading": lambda part, term: part == "own",
             "full_without_focal_speed": lambda part, term: term.split(":")[-1] == "SpeedZ",
             "without_alignment": lambda part, term: term.split(":")[-1] == "AlignmentZ",
             "full_without_neighbor_speed": lambda part, term: term.split(":")[-1] == "NeighborSpeedZ"}
    for name, dropped in terms.items():
        spec = study.MODELS[name]
        assert spec.coefficients() == [c for c in study.SPEC.coefficients() if not dropped(*c)], name
        assert not spec.each_neighbor
        assert spec.course and spec.course_speed == (name != "full_without_focal_speed")


def test_the_simulated_headings_follow_the_known_parameters(steps):
    """A zebra that only follows its neighbors, very closely, has their direction."""
    from zebra_group_escape.checks import recovery

    spec = study.Spec(own=None)
    df = steps.assign(FrameStart=0, FrameEnd=1)
    truth = spec, np.array([np.log(1e4), 0.0]), np.zeros(2), np.zeros(len(df), complex)
    simulated = recovery.simulate(df, truth, seed=1)
    assert np.cos(simulated["Heading"] - df["GroupHeading"]).min() > 0.99
    assert recovery.true_following(df, truth) == pytest.approx((1e4, 1e4))
