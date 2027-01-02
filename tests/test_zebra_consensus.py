"""The consensus model of the zebras: its density, its limits and the held-out likelihood."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))
check = pytest.importorskip("zebra_group_escape.checks.consensus")
pytest.importorskip("pymc")


@pytest.fixture(scope="module")
def steps():
    rng = np.random.default_rng(3)
    n = 24
    return pd.DataFrame({"Track": np.repeat(["a-1", "a-2"], n // 2), "Observation": "a",
                         "GroupAlignment": rng.uniform(0, 1, n), "SpeedZ": rng.normal(size=n),
                         "NeighborSpeedZ": rng.normal(size=n), "DistanceZ": rng.normal(size=n),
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

    V = check.resultant(np.array([0.3, 1.1, 0.9, 0.6]), steps)
    x = steps["Approach"].to_numpy()
    grid = np.linspace(-3, 3, 7)[:, None]
    expected = (np.exp(0.3 + 1.1 * x) * np.cos(grid - steps["GroupHeading"].to_numpy())
                + np.exp(0.9 + 0.6 * x) * np.cos(grid - steps["PreviousHeading"].to_numpy()))
    difference = vonmises_logpdf(grid, np.angle(V), np.abs(V)) - expected
    assert difference == pytest.approx(np.broadcast_to(difference[0], difference.shape))


@pytest.mark.parametrize("name", list(check.MODELS))
def test_the_model_has_the_likelihood_of_the_summaries(steps, name):
    import xarray as xr
    from types import SimpleNamespace
    from unwrap.vonmises import vonmises_logpdf

    spec = check.MODELS[name]
    model = check.build_model(steps, spec)
    rng = np.random.default_rng(1)
    point = {k: np.asarray(v) + rng.normal(0, 0.3, np.shape(v)) for k, v in model.initial_point().items()}
    rvs = model.free_RVs + model.deterministics
    values = model.compile_fn(model.replace_rvs_by_values(rvs), inputs=model.value_vars,
                              on_unused_input="ignore")(point)
    dims = {v.name: tuple(model.named_vars_to_dims.get(v.name) or ()) for v in rvs}
    idata = SimpleNamespace(posterior=xr.Dataset(
        {v.name: (("chain", "draw", *dims[v.name]), np.asarray(x)[None, None]) for v, x in zip(rvs, values)},
        coords={k: list(v) for k, v in model.coords.items()}))
    mu, kappa = check.step_parameters(idata, steps, np.array([0]), spec)
    got = model.compile_logp(vars=model["Heading"])(point)
    assert got == pytest.approx(vonmises_logpdf(steps["Heading"].to_numpy(), mu, kappa).sum(), rel=1e-6)


@pytest.mark.parametrize("sd", [0.3, 0.01, 1.0])
def test_the_held_out_likelihood_matches_plain_monte_carlo(steps, sd):
    pytest.importorskip("jax")  # runs in the JAX job of tests.yml
    from scipy.special import logsumexp
    from unwrap.vonmises import vonmises_logpdf

    idata = posterior(["a-1", "a-2"], sd=sd)
    steps = check.simulate(steps, "both", 1)
    got, tracks = check.held_out_log_lik(idata, steps, np.arange(2))
    b = np.array([0.3, 1.1, 0.9, 0.6]) + sd * np.random.default_rng(1).standard_normal((200_000, 4))
    for i, track in enumerate(tracks):
        d = steps[steps["Track"] == track]
        V = check.resultant(b[:, None], d)
        ll = vonmises_logpdf(d["Heading"].to_numpy(), np.angle(V), np.abs(V)).sum(-1)
        assert got[0, i] == pytest.approx(logsumexp(ll) - np.log(len(b)), abs=0.03)


def test_simulated_headings_follow_the_simulated_step_before(steps):
    s = check.simulate(steps, "both", 1)
    same = s["Track"].to_numpy()[1:] == s["Track"].to_numpy()[:-1]
    assert s["PreviousHeading"].to_numpy()[1:][same] == pytest.approx(s["Heading"].to_numpy()[:-1][same])
