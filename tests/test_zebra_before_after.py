"""The Bambi model of the zebras before and after the approach, against the same model in PyMC."""
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pymc as pm
import pytest
import xarray as xr

bmb = pytest.importorskip("bambi")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "notebooks"))

from unwrap import pinned  # noqa: E402
from unwrap.distributions import log_i0  # noqa: E402
from unwrap.circular import resultant_vectors  # noqa: E402
from unwrap.families import MarginalVonMises  # noqa: E402
from zebra_group_escape import before_after  # noqa: E402

#: ``{Bambi name: PyMC name}`` of the reported model.
NAMES = {"Observation:Condition": "mu", "kappa_Observation:Condition": "log_kappa",
         "kappa_mu_Observation:Condition": "log_kappa_mu",
         "kappa_1|Track_sigma": "sd_zebra", "kappa_1|Track_offset": "z_u",
         "kappa_Approach|Track_sigma": "sd_zebra_approach", "kappa_Approach|Track_offset": "z_v"}


@pytest.fixture(scope="module")
def df_steps():
    """Three zebras per flight with 6 steps before and 4 after the approach."""
    rng = np.random.default_rng(0)
    rows = [(f"observation{f}", f"observation{f}-{z}", a, step)
            for f in before_after.FLIGHTS for z in range(3) for a, k in ((0, 6), (1, 4))
            for step in range(k)]
    df = pd.DataFrame(rows, columns=["Observation", "Track", "Approach", "Step"])
    df["Observation"] = df["Observation"].astype("category")
    df["Condition"] = pd.Categorical(np.where(df["Approach"] == 1, "post-approach", "pre-approach"),
                                     categories=["pre-approach", "post-approach"], ordered=True)
    df["Heading"] = rng.vonmises(1.0, 2.0, len(df))
    return df


def pymc_model(individuals, kappa_mu_sd=2.0):
    """The model written out in PyMC."""
    levels = before_after.LEVELS
    level = [levels.index(f"{o}, {c}") for o, c in zip(individuals["Observation"], individuals["Condition"])]
    names = sorted(individuals["Track"].unique())
    zebra = [names.index(t) for t in individuals["Track"]]
    n, C, S, after = (individuals[c].to_numpy(float) for c in ("n", "C", "S", "Approach"))
    with pm.Model() as model:
        mu = pm.Normal("mu", 0, 2 * np.pi, shape=8)
        log_kappa = pm.Normal("log_kappa", np.log(2), 1, shape=8)
        log_kappa_mu = pm.Normal("log_kappa_mu", np.log(2), kappa_mu_sd, shape=8)
        u = pm.HalfNormal("sd_zebra", 2) * pm.Normal("z_u", shape=len(names))
        v = pm.HalfNormal("sd_zebra_approach", 1) * pm.Normal("z_v", shape=len(names))
        kappa = pm.math.exp(log_kappa[level] + u[zebra] + v[zebra] * after)
        kappa_mu = pm.math.exp(log_kappa_mu[level])
        x = kappa * C + kappa_mu * pm.math.cos(mu[level])
        y = kappa * S + kappa_mu * pm.math.sin(mu[level])
        pm.Potential("headings", log_i0(pm.math.sqrt(x ** 2 + y ** 2 + 1e-12)) - log_i0(kappa_mu)
                     - n * (log_i0(kappa) + np.log(2 * np.pi)))
    return model


def test_zebra_table_sums_the_headings_of_each_zebra_and_period(df_steps):
    table = before_after.individual_table(df_steps)
    assert len(table) == 24 and table["n"].sum() == len(df_steps)
    row = table.iloc[1]
    steps = df_steps[(df_steps["Track"] == row["Track"]) & (df_steps["Approach"] == row["Approach"])]
    assert row["C"] == pytest.approx(np.cos(steps["Heading"]).sum())
    assert row["S"] == pytest.approx(np.sin(steps["Heading"]).sum())
    assert before_after.individual_table(df_steps, every=2)["n"].tolist() == [3, 3, 3, 2, 2, 2] * 4


def test_the_prior_of_the_mean_directions_is_uniform_on_the_circle():
    theta = np.linspace(-np.pi, np.pi, 50)[:, None] + 2 * np.pi * np.arange(-20, 21)
    sd = before_after.DIRECTION_SD
    wrapped = (np.exp(-theta ** 2 / (2 * sd ** 2)) / np.sqrt(2 * np.pi * sd ** 2)).sum(axis=1)
    np.testing.assert_allclose(wrapped, 1 / (2 * np.pi), rtol=1e-8)


def same_density(model, reference):
    """Joint log densities of the Bambi and the PyMC model at three random points."""
    model.build()
    graph = model.backend.model
    # The data are a potential in PyMC and an observed variable in Bambi.
    ours, theirs = graph.compile_logp(), reference.compile_logp()
    start, rng, out = graph.initial_point(), np.random.default_rng(0), []
    for _ in range(3):
        point = {k: rng.normal(0, 0.5, np.shape(v)) for k, v in start.items()}
        other = {reference.rvs_to_values[reference[name]].name: point[graph.rvs_to_values[graph[ours_name]].name]
                 for ours_name, name in NAMES.items()}
        out.append((float(ours(point)), float(theirs(other))))
    return np.array(out).T


def test_bambi_model_is_the_pymc_model(df_steps):
    individuals = before_after.individual_table(df_steps)
    model = before_after.build_model(individuals, by_flight=True)
    np.testing.assert_allclose(*same_density(model, pymc_model(individuals)))
    ours, theirs = same_density(model, pymc_model(individuals, kappa_mu_sd=1.0))
    assert (abs(ours - theirs) > 0.1).all()


def test_notebook_writes_the_model_of_the_pinned_fit(df_steps):
    notebook = json.loads((ROOT / "notebooks/zebra_group_escape/zebra_group_escape.ipynb").read_text(
        encoding="utf-8"))
    table, model = [next("".join(c["source"]) for c in notebook["cells"]
                         if c["cell_type"] == "code" and text in "".join(c["source"]))
                    for text in ("resultant_vectors(df_steps", "family=MarginalVonMises(")]
    names = {"bmb": bmb, "np": np, "MarginalVonMises": MarginalVonMises, "df_steps": df_steps,
             "resultant_vectors": resultant_vectors, "before_after": before_after,
             "display": lambda *_: None}
    exec(table.split("display(")[0], names)
    exec(model.split("# Loads the pinned fit")[0], names)
    individuals = before_after.individual_table(df_steps)
    pd.testing.assert_frame_equal(names["individuals"], individuals)
    pinned.check_same_model(names["before_after_model"],
                            before_after.build_model(individuals, by_flight=True))


@pytest.mark.parametrize("agreement, by_flight", [("main", True), ("main", False), ("locust", True)])
def test_quantities_match_the_predicted_parameters(df_steps, agreement, by_flight):
    individuals = before_after.individual_table(df_steps)
    model = before_after.build_model(individuals, agreement, by_flight)
    model.build()
    graph, rng, post = model.backend.model, np.random.default_rng(1), {}
    for rv in [*graph.free_RVs, *graph.deterministics]:
        if rv.name.endswith("_offset") or rv.name in ("mu", "kappa", "kappa_mu"):
            continue
        dims = tuple(graph.named_vars_to_dims.get(rv.name) or ())
        coords = {d: list(graph.coords[d]) for d in dims}
        post[rv.name] = xr.DataArray(
            abs(rng.normal(0.5, 0.3, (2, 10, *map(len, coords.values())))),
            dims=("chain", "draw", *dims), coords={"chain": range(2), "draw": range(10), **coords})
    idata = xr.DataTree.from_dict({"posterior": xr.Dataset(post)})
    q = before_after.quantities(idata, individuals, agreement)
    model.predict(idata, kind="response_params")
    predicted = idata["posterior"]
    for i, row in individuals.iterrows():
        name = f"{row['Observation'][-3:]}_{before_after.PERIODS[row['Approach']]}"
        k = before_after.FLIGHT_PERIODS.index(name)
        tracks, kappa = q["kappa_individual"][name]
        for ours, theirs in ((kappa[:, tracks.index(row["Track"])], "kappa"),
                             (q["kappa_mu"][:, k], "kappa_mu"), (q["mu"][:, k], "mu")):
            np.testing.assert_allclose(ours, predicted[theirs].values[..., i].reshape(-1))
        assert q["direction"][name][1].shape == kappa.shape
    assert before_after.summary_table(idata, individuals).shape == (8, 5) if agreement == "main" else True
