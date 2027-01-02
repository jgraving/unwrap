"""Does the approach effect hold with each zebra's own previous heading in the model?

The study's model takes the neighbor direction as the mean direction of a
step, so a zebra that holds its course while its neighbors hold the same one
counts as following them. Here the mean direction lies between the neighbor
direction and the zebra's own heading on its previous step:

    mu = direction of ((1 - w) * neighbor direction + w * own previous heading)
         + shift of the period + offset of the zebra

with one weight ``w`` before and one after the approach, each uniform between
0 and 1. Bambi cannot write this mean, so :func:`build_model` is a PyMC model.
With ``w = 0`` it is the study's "+ neighbor alignment" model, with the same
names, priors and concentration (``tests/test_zebra_previous_heading.py``).

Six models (:data:`VERSIONS`), which change one thing at a time. All predict
the same headings, the steps with a directly preceding step (the ``prev``
window of ``lagged_predictors.py``):

* ``same``: the study's model;
* ``same_own``: the same with the own previous heading;
* ``before``: every neighbor and speed predictor and the neighbor direction
  from the previous step (``prev_h`` in ``lagged_predictors.py``);
* ``before_own``: the same with the own previous heading;
* ``just_before`` and ``just_before_own``: the predictors and the neighbor direction from
  the last half second before the step.

Answer: with the neighbors during the step, the approach effect is nearly the same (0.93),
and 0.67 [0.54, 0.81] remains with the own previous heading, relative to the neighbors, held
as before the approach. With the neighbors of the previous step, 0.05 [0.01, 0.10] of 0.40
remains. ``consensus.py`` goes on from here, with a concentration for each direction. The
tables of both scripts are in ``results/consensus/``.

Stages::

    python notebooks/zebra_group_escape/checks/previous_heading.py fit --out DIR --version same_own
    python notebooks/zebra_group_escape/checks/previous_heading.py summarize --out DIR --version same_own
    python notebooks/zebra_group_escape/checks/previous_heading.py compare --out DIR

``summarize`` writes the leave-one-zebra-out scores, the split of the approach
effect, the correlation left between steps and the predictive checks of one
version, and ``compare`` puts the versions side by side.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np
import pandas as pd

from unwrap.circular import wrap_pi
from zebra_group_escape import data, models
from zebra_group_escape.checks import lagged_predictors
from zebra_group_escape.step_terms import SUMMARY_HDI_PROB, flat_draws

#: version -> (window of ``lagged_predictors.lagged_table``, own previous heading in the mean)
VERSIONS = {"same": ("prev_same_step", False), "same_own": ("prev_same_step", True),
            "before": ("prev_h", False), "before_own": ("prev_h", True),
            "just_before": ("0.5s_h", False), "just_before_own": ("0.5s_h", True)}
TERMS = models.ALL_TERMS
SEED = 42
#: The weight of the own previous heading, before and after the approach.
WEIGHTS = ("own_weight_pre", "own_weight_post")
OWN = "Own previous heading"


def step_table(version, study=None, data_root=None):
    """The steps of ``version`` with ``PreviousHeading``, ``OwnRel`` (the previous
    heading relative to ``GroupHeading``) and ``NeighborsNow`` and
    ``AlignmentNow`` (the neighbor direction and alignment during the step, for the bins of
    the predictive checks)."""
    if study is None:
        study = data.build_step_table(data_root=data_root, neighbor_k=lagged_predictors.K)
    df, same = lagged_predictors.lagged_table(VERSIONS[version][0], study, data_root)
    previous = study.set_index(["Track", "Step"])["Heading"]
    df["PreviousHeading"] = previous.reindex(list(zip(df["Track"], df["Step"] - 1))).to_numpy(float)
    df["OwnRel"] = wrap_pi(df["PreviousHeading"] - df["GroupHeading"])
    df["NeighborsNow"] = same["GroupHeading"].to_numpy(float)
    df["AlignmentNow"] = same["GroupAlignment"].to_numpy(float)
    # the half second also exists before some steps without a directly preceding step
    found = df["PreviousHeading"].notna() & (previous_end(df, study) == df["FrameStart"])
    return df if found.all() else lagged_predictors.standardize(df[found]).reset_index(drop=True)


def previous_end(df, study):
    """Last frame of the step before each step of ``df`` (NaN without one)."""
    end = study.set_index(["Track", "Step"])["FrameEnd"]
    return end.reindex(list(zip(df["Track"], df["Step"] - 1))).to_numpy(float)


def build_model(df, own):
    """The PyMC model on ``df``, with the own previous heading in the mean if ``own``.

    The names are those of the Bambi model of the study, so its summaries read the fit."""
    import pymc as pm
    import pytensor.tensor as pt

    x = df["Approach"].to_numpy(float)
    code, tracks = pd.factorize(df["Track"].astype(str), sort=True)
    dim = "Track__factor_dim"
    with pm.Model(coords={dim: tracks}) as model:
        shift = pm.VonMises("Intercept", mu=0, kappa=1e-6)
        approach = pm.VonMises("Approach", mu=0, kappa=2.0)
        spread = pm.LogNormal("1|Track_kappa", mu=np.log(30.0), sigma=0.5)
        zebra = pm.VonMises("1|Track", mu=0, kappa=spread, dims=dim)
        direction = df["GroupHeading"].to_numpy(float)
        if own:
            pre, post = (pm.Uniform(name, 0, 1) for name in WEIGHTS)
            w = pre * (1 - x) + post * x
            o = df["OwnRel"].to_numpy(float)
            direction = direction + pt.arctan2(w * np.sin(o), 1 - w + w * np.cos(o))
        mu = direction + shift + approach * x + zebra[code]

        eta = pm.Normal("kappa_Intercept", np.log(2.0), 1.0) + pm.Normal("kappa_Approach", 0, 2.0) * x
        for t in TERMS:
            eta = eta + pm.Normal(f"kappa_{t}", 0, 1.0) * df[t].to_numpy(float)
        for t in TERMS:
            eta = eta + pm.Normal(f"kappa_Approach:{t}", 0, 1.0) * (x * df[t].to_numpy(float))
        for t, column in [("1", 1.0), ("Approach", x)] + [(t, df[t].to_numpy(float)) for t in TERMS]:
            sigma = pm.HalfNormal(f"kappa_{t}|Track_sigma", 2.0 if t == "1" else 1.0)
            offset = pm.Normal(f"kappa_{t}|Track_offset", 0, 1, dims=dim)
            eta = eta + pm.Deterministic(f"kappa_{t}|Track", offset * sigma, dims=dim)[code] * column
        pm.VonMises("Heading", mu=mu, kappa=pt.exp(eta), observed=df["Heading"].to_numpy(float))
    return model


def own_weight(post, x):
    """``(draws, steps)`` weight of the own previous heading at the approach indicator ``x``
    (zeros for a version without it)."""
    x = np.asarray(x, float)
    if WEIGHTS[0] not in post:
        return np.zeros((post.sizes["chain"] * post.sizes["draw"], x.size))
    pre, post_ = (np.asarray(post[name]).reshape(-1, 1) for name in WEIGHTS)
    return pre * (1 - x) + post_ * x


def turn_toward_own(w, own_rel):
    """Angle from the neighbor direction to the mean of the two directions (radians)."""
    return np.arctan2(w * np.sin(own_rel), 1 - w + w * np.cos(own_rel))


def fit(out, version, df, sampling=None):
    """Sample ``version`` and save ``fit_<version>.nc`` with its convergence gate."""
    import pymc as pm
    from zebra_group_escape import posthoc

    settings = {**models.MODEL_SAMPLING, **(sampling or {})}
    start = time.time()
    with build_model(df, VERSIONS[version][1]):
        idata = pm.sample(random_seed=SEED, progressbar=False, nuts_sampler="numpyro",
                          nuts_sampler_kwargs={"chain_method": "vectorized"}, **settings)
    gate = posthoc.fit_gate(idata)
    gate.update(version=version, n_obs=len(df), seed=SEED, seconds=round(time.time() - start, 1), **settings)
    idata.to_netcdf(Path(out) / f"fit_{version}.nc")
    (Path(out) / f"gate_{version}.json").write_text(json.dumps(gate, indent=2, default=float) + "\n")
    print(json.dumps(gate, indent=2, default=float))
    return idata


def load_fit(out, version):
    import xarray

    tree = xarray.open_datatree(Path(out) / f"fit_{version}.nc")
    try:
        return tree.load()
    finally:
        tree.close()


def group_loo(idata, df, *, thin=4, backend=None):
    """Leave-one-zebra-out scores, as in ``model_comparison.group_loo_comparison``."""
    from unwrap.loo import loo_group_marginal
    from zebra_group_escape.model_comparison import fixed_parts

    idata = idata.isel(draw=slice(None, None, thin))
    mu, eta = fixed_parts(idata.posterior, df)
    mu = mu + turn_toward_own(own_weight(idata.posterior, df["Approach"]), df["OwnRel"].to_numpy(float))
    if backend is None:
        import importlib.util
        backend = "jax" if importlib.util.find_spec("jax") else "numpy"
    res = loo_group_marginal(
        idata, df["Track"].astype(str).to_numpy(), mu=mu, eta=eta, y=df["Heading"].to_numpy(float),
        direction_kappa="1|Track_kappa", concentration_sigma="kappa_1|Track_sigma",
        concentration_slopes=[(f"kappa_{c}|Track_sigma", df[c].to_numpy(float))
                              for c in ("Approach", *TERMS)],
        n_nodes=7, rule="qmc", n_qmc=1024, kappa_link="exp", backend=backend)
    return pd.DataFrame({"elpd_i": np.asarray(res.elpd_i, float), "pareto_k": np.asarray(res.pareto_k, float)},
                        index=pd.Index(np.asarray(res.groups).astype(str), name="Track"))


def population_response(idata, *, n_draws=400, n_individuals=8, seed=0):
    """A function from a table of steps to the predictive density of headings at the
    neighbor direction (per radian) for zebras drawn from the population, per draw."""
    from zebra_group_escape.decomposition import draw_new_individuals, kappa_and_mu
    from zebra_group_escape.step_terms import window_density

    rng = np.random.default_rng(seed)
    post = idata.posterior
    total = post.sizes["chain"] * post.sizes["draw"]
    # draw_new_individuals picks its posterior draws first, so the same generator gives them
    picked = np.sort(np.random.default_rng(seed).choice(total, min(n_draws, total), replace=False))
    individuals = draw_new_individuals(post, list(TERMS), n_draws, n_individuals, rng)

    def response(steps):
        a = float(steps["Approach"].iloc[0])
        kappa, mu = kappa_and_mu(individuals, (a, {t: steps[t].to_numpy(float) for t in TERMS}))
        w = own_weight(post, [a])[picked]
        mu = mu + turn_toward_own(w, steps["OwnRel"].to_numpy(float)[None])[:, None, :]
        return window_density(mu, kappa).mean(axis=(1, 2))

    return response, rng


def approach_effect(idata, df, *, n_pairs=800, prob=SUMMARY_HDI_PROB, **kwargs):
    """The split of the approach effect, with the own previous heading as a factor.

    The change in the predictive density at the neighbor direction, as
    ``posthoc.approach_decomposition``. In a version with the own previous heading,
    zebras that already faced the neighbor direction on the step before are more likely
    to face it now, so that heading is a fifth factor. ``Own heading held`` is the
    effect when every step keeps the previous heading, relative to the neighbors, of a
    step from before the approach."""
    from unwrap.intervals import linear_hdi
    from unwrap.mediation import split_effect

    response, rng = population_response(idata, **kwargs)
    mediators = {"Speed": ["SpeedZ", "NeighborSpeedZ"], "Neighbor distance": ["DistanceZ"],
                 "Neighbor alignment": ["AlignmentZ"]}
    own = WEIGHTS[0] in idata.posterior
    if own:
        mediators[OWN] = ["OwnRel"]
    split = split_effect(response, df[["Approach", *TERMS, "OwnRel"]], "Approach", mediators,
                         n_pairs=n_pairs, seed=rng)
    table = split.table(prob)
    rows = {"Before the approach": split.control, "After the approach": split.treated}
    if own:
        rows["Own heading held"] = (split.responses[frozenset(split.contributions) - {OWN}] - split.control)
    extra = [{"factor": name, "mean": float(d.mean()),
              **dict(zip(("lo", "hi"), linear_hdi(d, prob)))} for name, d in rows.items()]
    return pd.concat([table, pd.DataFrame(extra)], ignore_index=True)


def effect_by_disagreement(idata, df, angles=(0, 45, 90, 135), *, n_steps=800, prob=SUMMARY_HDI_PROB,
                           seed=0):
    """The density at the neighbor direction before and after the approach, when the zebra's
    previous heading is ``angles`` degrees from it, on the steps of each period."""
    from unwrap.intervals import linear_hdi

    response, _ = population_response(idata, seed=seed)
    rng = np.random.default_rng(seed)
    steps = {a: df[df["Approach"] == a].sample(n_steps, replace=True, random_state=rng.integers(2**31))
             for a in (0, 1)}
    rows = []
    for angle in angles:
        side = np.deg2rad(angle) * np.where(np.arange(n_steps) % 2, 1, -1)
        d = {a: response(s.assign(OwnRel=side)) for a, s in steps.items()}
        for name, v in (("before", d[0]), ("after", d[1]), ("change", d[1] - d[0])):
            lo, hi = linear_hdi(v, prob)
            rows.append({"degrees": angle, "period": name, "mean": float(v.mean()), "lo": lo, "hi": hi})
    return pd.DataFrame(rows)


def step_parameters(idata, df, draws):
    """``(draws, steps)`` mean direction and concentration of every step."""
    from zebra_group_escape.step_terms import group_draws, step_kappa_eta

    x = df["Approach"].to_numpy(float)
    zebra, labels = group_draws(idata, "1|Track")
    j = np.array([labels.index(t) for t in df["Track"].astype(str)])
    w = own_weight(idata.posterior, x)[draws]
    mu = (df["GroupHeading"].to_numpy(float) + turn_toward_own(w, df["OwnRel"].to_numpy(float))
          + flat_draws(idata, "Intercept")[draws][:, None]
          + flat_draws(idata, "Approach")[draws][:, None] * x + zebra[draws][:, j])
    return mu, models.kappa_from_eta(step_kappa_eta(idata, df, draws))


def left_over_correlation(idata, df, lags=range(1, 6), n_draws=300, *, parameters_of=step_parameters):
    """Correlation between steps that the fit does not explain, by lag. ``parameters_of``
    gives the mean direction and the concentration of every step (:func:`step_parameters`)."""
    from unwrap.autocorrelation import Steps, expected_vector, residual_autocorrelation

    total = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    draws = np.linspace(0, total - 1, n_draws).astype(int)
    steps = Steps(df["Track"].astype(str), sequence=df["Approach"], position=df["Step"])
    return residual_autocorrelation(df["Heading"], expected_vector(*parameters_of(idata, df, draws)),
                                    steps, lags)


def new_zebra_parameters(idata, df, draws, seed):
    """:func:`step_parameters` for zebras drawn from the population."""
    from zebra_group_escape.ppc import new_individuals

    return step_parameters(new_individuals(idata, seed), df, draws)


def predictive_checks(idata, df, *, n_draws=400, n_bins=8, prob=SUMMARY_HDI_PROB, seed=123,
                      parameters_of=new_zebra_parameters):
    """Mean direction by neighbor direction and resultant length by alignment.

    The checks of ``ppc.ppc_direction_stats`` and ``ppc.ppc_stats`` for zebras drawn from
    the population. Every version is checked against the neighbor direction and
    alignment during the step, so the bins are the same. Angles are in degrees."""
    from unwrap.predictive import predictive_check, quantile_bins
    from zebra_group_escape.ppc import PERIODS

    rng = np.random.default_rng(seed)
    total = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    draws = rng.choice(total, min(n_draws, total), replace=False)
    mu, kappa = parameters_of(idata, df, draws, seed)
    now = df["NeighborsNow"].to_numpy(float)
    simulated = wrap_pi(rng.vonmises(mu, kappa) - now)
    observed = wrap_pi(df["Heading"].to_numpy(float) - now)
    centre = np.angle(np.exp(1j * now).mean())
    keys = {"mean_direction": wrap_pi(now - centre), "resultant_length": df["AlignmentNow"].to_numpy(float)}
    period, tables = df["Approach"].to_numpy(int), []
    for statistic, key in keys.items():
        bins = quantile_bins(key, n_bins)
        t = predictive_check(observed, simulated, {"Condition": period, "bin": bins},
                             statistic=statistic, prob=prob)
        angles = ["observed", "ppc_mean", "ppc_low", "ppc_high"]
        t["inside"] = ((t["observed"] >= t["ppc_low"]) & (t["observed"] <= t["ppc_high"])
                       if statistic == "resultant_length" else
                       wrap_pi(t["observed"] - t["ppc_low"]) % (2 * np.pi)
                       <= (t["ppc_high"] - t["ppc_low"]) % (2 * np.pi))
        t["gap"] = t["observed"] - t["ppc_mean"]
        if statistic == "mean_direction":
            t["gap"] = np.rad2deg(wrap_pi(t["gap"]))
            t[angles] = np.rad2deg(t[angles])
        t["steps"] = [int(((period == c) & (bins == b)).sum()) for c, b in zip(t["Condition"], t["bin"])]
        t["Condition"] = t["Condition"].map(PERIODS)
        t.insert(0, "statistic", statistic)
        tables.append(t)
    return pd.concat(tables, ignore_index=True)


def parameters(idata, prob=SUMMARY_HDI_PROB):
    """Mean and HDI of the population parameters."""
    from unwrap.intervals import linear_hdi

    rows = []
    for name in idata.posterior.data_vars:
        if idata.posterior[name].ndim == 2:
            d = flat_draws(idata, name)
            centre = np.angle(np.exp(1j * d).mean()) if name in ("Intercept", "Approach") else 0.0
            d = centre + (wrap_pi(d - centre) if centre else d)
            rows.append((name, float(d.mean()), *linear_hdi(d, prob)))
    return pd.DataFrame(rows, columns=["parameter", "mean", "lo", "hi"])


def summarize(out, version, df):
    """Write every summary of one fit as ``<summary>_<version>.csv``."""
    out = Path(out)
    idata = load_fit(out, version)
    tables = {"parameters": parameters(idata), "effect": approach_effect(idata, df),
              "correlation": left_over_correlation(idata, df), "checks": predictive_checks(idata, df)}
    if VERSIONS[version][1]:
        tables["disagreement"] = effect_by_disagreement(idata, df)
    for name, table in tables.items():
        table.to_csv(out / f"{name}_{version}.csv", index=False)
        print(f"\n{version}: {name}\n{table.round(3).to_string()}")
    group_loo(idata, df).to_csv(out / f"loio_{version}.csv")


def compare(out, reference="same"):
    """One row per version: gate, held-out zebras against ``reference``, effect and checks."""
    from unwrap.loo import compare_elpd

    out = Path(out)
    found = [v for v in VERSIONS if (out / f"loio_{v}.csv").exists()]
    scores = {v: pd.read_csv(out / f"loio_{v}.csv", index_col="Track", dtype={"Track": str}) for v in found}
    elpd = compare_elpd({v: s["elpd_i"] for v, s in scores.items()}, reference=reference).set_index("model")
    rows = []
    for v in found:
        gate = json.loads((out / f"gate_{v}.json").read_text())
        effect = pd.read_csv(out / f"effect_{v}.csv", index_col="factor")
        checks = pd.read_csv(out / f"checks_{v}.csv")
        inside = checks.groupby("statistic")["inside"].sum()
        gaps = checks[checks["statistic"] == "mean_direction"].groupby("Condition")["gap"]
        k = scores[v]["pareto_k"]
        rows.append({
            "version": v, "steps": gate["n_obs"], "divergences": gate["divergences"],
            "max_r_hat": gate["max_r_hat"], "min_ess_bulk": gate["min_ess_bulk"],
            "elpd": elpd.loc[v, "elpd"], "delta_elpd": elpd.loc[v, "delta_elpd"],
            "se_delta": elpd.loc[v, "se_delta"], "zebras_better": elpd.loc[v, "n_better"],
            "pareto_k_above_0.7": " ".join(k.index[k > 0.7]),
            **{f"{name}_{c}": effect.loc[f, c] for name, f in
               (("total", "Total"), ("own_held", "Own heading held")) if f in effect.index
               for c in ("mean", "lo", "hi")},
            "correlation_lag1": pd.read_csv(out / f"correlation_{v}.csv")["mean"].iloc[0],
            "direction_bins_inside": int(inside["mean_direction"]),
            "length_bins_inside": int(inside["resultant_length"]),
            "worst_gap_pre_deg": gaps.agg(lambda g: g.abs().max())["pre-approach"],
            "worst_gap_post_deg": gaps.agg(lambda g: g.abs().max())["post-approach"]})
    table = pd.DataFrame(rows)
    table.to_csv(out / "comparison.csv", index=False)
    print(table.T.to_string())
    return table


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("stage", choices=("fit", "summarize", "compare"))
    p.add_argument("--out", required=True)
    p.add_argument("--version", choices=tuple(VERSIONS), default="same_own")
    p.add_argument("--data-root", default=None)
    p.add_argument("--draws", type=int, default=None, help="fewer draws and tuning steps, for a test run")
    a = p.parse_args(argv)
    Path(a.out).mkdir(parents=True, exist_ok=True)
    if a.stage == "compare":
        compare(a.out)
        return
    df = step_table(a.version, data_root=a.data_root)
    if a.stage == "fit":
        fit(a.out, a.version, df, None if a.draws is None else {"draws": a.draws, "tune": a.draws})
    else:
        summarize(a.out, a.version, df)


if __name__ == "__main__":
    main()
