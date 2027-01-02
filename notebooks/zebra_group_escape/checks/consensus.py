"""Following the neighbors or holding course? A consensus model of the zebras.

The density of a heading has one term for the neighbor direction and one for the
zebra's own heading on its previous step::

    log p(y[t]) = kappa_nbr cos(y[t] - neighbors[t]) + kappa_own cos(y[t] - y[t-1]) + const

The sum of the two cosines is one cosine, so the heading is von Mises. Its mean direction
and its concentration are the direction and the length of

    V[t] = kappa_nbr (cos, sin)(neighbors[t]) + kappa_own (cos, sin)(y[t-1]),

so the concentration is lower when the two directions disagree. This is the consensus
error model of Rivest et al. (2016, JRSS C) and the directional part of the random walk
of Nicosia et al. (2017, CSDA, eq. 5), with one target. ``kappa_nbr`` is called following
and ``kappa_own`` persistence. Both are log-linear in the approach, with an intercept and
an approach effect for each zebra. As ``kappa_own`` goes to 0 the model becomes "Approach
only" of the study, without the shifts of the mean direction from the neighbors'.

Zebras that all keep to one course look as if they follow each other. ``course=True`` adds
a third term, a fixed vector for each flight and period (a direction that all its zebras
share, and how strongly they keep to it).

Fits (:data:`FITS`), all to the same steps as ``previous_heading.py``, with the neighbors
during the step (``same``) or during the previous step (``before``).

Stages::

    python notebooks/zebra_group_escape/checks/consensus.py recover --out DIR --scenario both --seed 1
    python notebooks/zebra_group_escape/checks/consensus.py fit --out DIR --name same_consensus
    python notebooks/zebra_group_escape/checks/consensus.py summarize --out DIR --name same_consensus
    python notebooks/zebra_group_escape/checks/consensus.py collect --out DIR

``recover`` simulates headings from known coefficients (:data:`SCENARIOS`) along the
observed neighbor directions, and fits the models with and without the shared course.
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

from unwrap.circular import circular_mean
from unwrap.intervals import linear_hdi
from zebra_group_escape import models
from zebra_group_escape.checks import previous_heading
from zebra_group_escape.step_terms import SUMMARY_HDI_PROB

SEED = 42
#: name -> (steps of ``previous_heading.VERSIONS``, model)
FITS = {f"{timing}_{model}": (timing, model)
        for model in ("approach_only", "consensus", "consensus_course") for timing in ("same", "before")}
#: The concentration terms, and the coefficients of each.
PARTS = {"nbr": "following", "own": "persistence"}
COEFFICIENTS = ("nbr_Intercept", "nbr_Approach", "own_Intercept", "own_Approach")
#: Prior SD of each coefficient and scale of its differences between zebras, those of the
#: study's intercept and approach effect.
PRIORS = {"Intercept": (np.log(2.0), 1.0, 2.0), "Approach": (0.0, 2.0, 1.0)}
#: Prior SD of each component of the shared course.
COURSE_SD = 3.0

#: Simulated coefficients, in the order of :data:`COEFFICIENTS`. The levels are near the
#: maximum likelihood estimates for the observed steps without differences between
#: zebras (0.3, 1.1, 0.9, 0.6). ``shared_course``: no following at all, and a course per
#: flight and period, of length :data:`COURSE_LENGTH`, in the observed mean direction.
SCENARIOS = {"both": (0.3, 1.1, 0.9, 0.6), "following_only": (0.3, 1.1, 0.9, 0.0),
             "persistence_only": (0.3, 0.0, 0.9, 1.1), "shared_course": (-np.inf, 0.0, 0.9, 0.6)}
COURSE_LENGTH = (1.35, 4.0)
#: Simulated SDs between zebras.
SIMULATED_SD = (0.4, 0.3, 0.4, 0.3)
RECOVERY_SAMPLING = {"draws": 1000, "tune": 1000, "chains": 4, "target_accept": 0.95}


def unit(angle):
    return np.exp(1j * np.asarray(angle, float))


def course_code(df):
    """The flight and period of each step as a number, and their labels."""
    label = df["Observation"].astype(str) + np.where(df["Approach"] == 1, ", after", ", before")
    return pd.factorize(label, sort=True)


def build_model(df, course=False):
    """The consensus model on ``df``, with a shared course per flight and period if ``course``."""
    import pymc as pm
    import pytensor.tensor as pt

    x = df["Approach"].to_numpy(float)
    zebra, tracks = pd.factorize(df["Track"].astype(str), sort=True)
    target = {"nbr": unit(df["GroupHeading"]), "own": unit(df["PreviousHeading"])}
    coords = {"zebra": tracks}
    if course:
        code, labels = course_code(df)
        coords.update(course=labels, axis=["cos", "sin"])
    with pm.Model(coords=coords) as model:
        C = S = 0.0
        for part, u in target.items():
            value = {}
            for term, (center, sd, between) in PRIORS.items():
                name = f"{part}_{term}"
                mean = pm.Normal(name, center, sd)
                sigma = pm.HalfNormal(f"{name}_sd", between)
                z = pm.Normal(f"{name}_z", 0, 1, dims="zebra")
                value[term] = pm.Deterministic(f"{name}_zebra", mean + sigma * z, dims="zebra")
            kappa = pt.exp(value["Intercept"][zebra] + value["Approach"][zebra] * x)
            C, S = C + kappa * u.real, S + kappa * u.imag
        if course:
            c = pm.Normal("course_vector", 0, COURSE_SD, dims=("course", "axis"))
            C, S = C + c[code, 0], S + c[code, 1]
        pm.VonMises("Heading", pt.arctan2(S, C), pt.sqrt(C**2 + S**2 + 1e-12),
                    observed=df["Heading"].to_numpy(float))
    return model


def sample(model, **settings):
    import pymc as pm

    with model:
        return pm.sample(progressbar=False, nuts_sampler="numpyro",
                         nuts_sampler_kwargs={"chain_method": "vectorized"}, **settings)


def gate(idata):
    """Divergences, and R-hat and bulk ESS of every sampled quantity."""
    from unwrap.diagnostics import check_convergence

    check = check_convergence(idata, [], var_names=list(idata.posterior.data_vars), min_ess_tail=0)
    return {"divergences": check.divergences, "flagged": len(check.failed),
            "max_r_hat": check.max_rhat, "min_ess_bulk": check.min_ess_bulk}


def draws_of(idata, name):
    a = idata.posterior[name].transpose("chain", "draw", ...).to_numpy()
    return a.reshape(-1, *a.shape[2:])


def zebra_coefficients(idata):
    """``(draws, zebras, 4)`` coefficients of every zebra, and the zebras."""
    return (np.stack([draws_of(idata, f"{c}_zebra") for c in COEFFICIENTS], -1),
            [str(t) for t in idata.posterior["zebra"].to_numpy()])


def resultant(b, df, course=0.0):
    """The vector V of each step as a complex number. ``b`` is ``(..., steps or 1, 4)``."""
    x = df["Approach"].to_numpy(float)
    return (np.exp(b[..., 0] + b[..., 1] * x) * unit(df["GroupHeading"])
            + np.exp(b[..., 2] + b[..., 3] * x) * unit(df["PreviousHeading"]) + course)


def course_of(idata, df, draws):
    """The shared course of each step, ``(draws, steps)``, or 0 without one."""
    if "course_vector" not in idata.posterior:
        return 0.0
    labels = [str(v) for v in idata.posterior["course"].to_numpy()]
    code, names = course_code(df)
    j = np.array([labels.index(n) for n in names])[code]
    c = draws_of(idata, "course_vector")[draws]
    return c[:, j, 0] + 1j * c[:, j, 1]


def step_parameters(idata, df, draws):
    """``(draws, steps)`` mean direction and concentration of every step."""
    b, tracks = zebra_coefficients(idata)
    j = np.array([tracks.index(t) for t in df["Track"].astype(str)])
    V = resultant(b[draws][:, j], df, course_of(idata, df, draws))
    return np.angle(V), np.abs(V)


def population_coefficients(idata, draws, n, rng):
    """Coefficients of ``n`` zebras drawn from the population for each draw, ``(draws, n, 4)``."""
    mean, sd = (np.stack([draws_of(idata, c + s)[draws] for c in COEFFICIENTS], -1) for s in ("", "_sd"))
    return mean[:, None] + sd[:, None] * rng.standard_normal((len(mean), n, 4))


def new_zebra_parameters(idata, df, draws, seed):
    """:func:`step_parameters` for zebras drawn from the population."""
    zebra, tracks = pd.factorize(df["Track"].astype(str))
    b = population_coefficients(idata, draws, len(tracks), np.random.default_rng(seed))
    V = resultant(b[:, zebra], df, course_of(idata, df, draws))
    return np.angle(V), np.abs(V)


def coefficient_table(idata, prob=SUMMARY_HDI_PROB):
    """The population coefficients (log scale), each concentration of an average zebra before
    and after the approach, the shared courses, and the probability of an increase."""
    d = {c: draws_of(idata, c) for c in COEFFICIENTS}
    d.update({f"{c}_sd": draws_of(idata, f"{c}_sd") for c in COEFFICIENTS})
    for part, name in PARTS.items():
        d[f"{name}, before"] = np.exp(d[f"{part}_Intercept"])
        d[f"{name}, after"] = np.exp(d[f"{part}_Intercept"] + d[f"{part}_Approach"])
    if "course_vector" in idata.posterior:
        c = draws_of(idata, "course_vector")
        for k, label in enumerate(idata.posterior["course"].to_numpy()):
            d[f"course length, {label}"] = np.hypot(c[:, k, 0], c[:, k, 1])
    return pd.DataFrame([{"quantity": name, "mean": float(v.mean()),
                          **dict(zip(("lo", "hi"), linear_hdi(v, prob))),
                          "probability_above_0": float((v > 0).mean())} for name, v in d.items()])


def density_effect(idata, df, *, n_draws=400, n_steps=800, n_individuals=8, prob=SUMMARY_HDI_PROB, seed=0):
    """The approach effect on the density at the neighbor direction, as in the study.

    ``Total`` is its change between steps of the two periods. ``Own heading held`` keeps the
    previous headings, relative to the neighbors, of steps from before the approach. The
    shared course is a compass direction, so a fit with one is left out."""
    from zebra_group_escape.step_terms import window_density

    rng = np.random.default_rng(seed)
    total = len(draws_of(idata, COEFFICIENTS[0]))
    b = population_coefficients(idata, rng.choice(total, min(n_draws, total), replace=False), n_individuals, rng)
    own = {a: rng.choice(df.loc[df["Approach"] == a, "OwnRel"], n_steps) for a in (0, 1)}

    def response(approach, angles):
        steps = pd.DataFrame({"Approach": approach, "GroupHeading": 0.0, "PreviousHeading": angles})
        V = resultant(b[:, :, None], steps)
        return window_density(np.angle(V), np.abs(V)).mean((1, 2))

    before, after, held = response(0, own[0]), response(1, own[1]), response(1, own[0])
    rows = {"Before the approach": before, "After the approach": after, "Total": after - before,
            "Own heading held": held - before}
    for degrees in (0, 45, 90, 135):
        angle = np.deg2rad([degrees, -degrees])
        rows[f"Change with the own heading {degrees} degrees away"] = response(1, angle) - response(0, angle)
    return pd.DataFrame([{"quantity": name, "mean": float(v.mean()),
                          **dict(zip(("lo", "hi"), linear_hdi(v, prob)))} for name, v in rows.items()])


def held_out_log_lik(idata, df, draws, n_points=2048, seed=1):
    """Log likelihood of each zebra's headings as a zebra that was left out, (draws, zebras).

    Its four coefficients are integrated out by importance sampling, with quasi-random
    points from a multivariate Student t around the zebra's own posterior."""
    from scipy.special import logsumexp
    from scipy.stats import chi2, multivariate_t, norm, qmc

    from unwrap.vonmises import vonmises_logpdf

    b, tracks = zebra_coefficients(idata)
    mean, sd = (np.stack([draws_of(idata, c + s)[draws] for c in COEFFICIENTS], -1) for s in ("", "_sd"))
    course = course_of(idata, df, draws)
    zebra = df["Track"].astype(str).to_numpy()
    u = np.clip(qmc.Sobol(5, seed=seed).random(n_points), 1e-10, 1 - 1e-10)
    t = norm.ppf(u[:, :4]) / np.sqrt(chi2.ppf(u[:, 4:], 5) / 5)
    out = np.empty((len(mean), len(tracks)))
    for i, track in enumerate(tracks):
        rows = np.flatnonzero(zebra == track)
        d, own = df.iloc[rows], b[:, i]
        shape = 1.5 * np.cov(own.T) + 1e-6 * np.eye(4)
        points = own.mean(0) + t @ np.linalg.cholesky(shape).T
        log_q = multivariate_t.logpdf(points, own.mean(0), shape, df=5)
        y = d["Heading"].to_numpy(float)

        def log_lik(c):
            V = resultant(points[:, None], d, c)
            return vonmises_logpdf(y, np.angle(V), np.abs(V)).sum(-1)

        fixed = None if np.ndim(course) else log_lik(0.0)
        for k in range(len(mean)):
            ll = fixed if fixed is not None else log_lik(course[k, rows])
            out[k, i] = logsumexp(ll - log_q + norm.logpdf(points, mean[k], sd[k]).sum(-1)) - np.log(n_points)
    return out, tracks


def group_loo(idata, df):
    """Leave-one-zebra-out ELPD and Pareto k of every zebra."""
    from unwrap.loo import psis_group_loo

    chains, n = (idata.posterior.sizes[k] for k in ("chain", "draw"))
    with_course = "course_vector" in idata.posterior
    # a course makes the likelihood of every point depend on the draw, so use fewer of both
    kept = np.arange(0, n, max(1, n * chains // (1000 if with_course else 4000)))
    draws = (np.arange(chains)[:, None] * n + kept).ravel()
    log_lik, tracks = held_out_log_lik(idata, df, draws, n_points=512 if with_course else 4096)
    res = psis_group_loo(log_lik.reshape(chains, kept.size, -1), tracks)
    return pd.DataFrame({"elpd_i": np.asarray(res.elpd_i, float), "pareto_k": np.asarray(res.pareto_k, float)},
                        index=pd.Index(np.asarray(res.groups).astype(str), name="Track"))


# --- recovery -------------------------------------------------------------


def simulate(df, scenario, seed):
    """``df`` with headings simulated from :data:`SCENARIOS`, one step after another.

    The neighbor directions are the observed ones. The first step of each uninterrupted
    sequence starts from the observed previous heading, and the others from the simulated one."""
    rng = np.random.default_rng(seed)
    df = df.sort_values(["Track", "Step"]).reset_index(drop=True)
    zebra, tracks = pd.factorize(df["Track"].astype(str), sort=True)
    b = np.array(SCENARIOS[scenario]) + np.array(SIMULATED_SD) * rng.standard_normal((len(tracks), 4))
    course = np.zeros(len(df), complex)
    if scenario == "shared_course":
        code, labels = course_code(df)
        direction = np.array([circular_mean(df["Heading"].to_numpy()[code == k]) for k in range(len(labels))])
        course = np.array(COURSE_LENGTH)[df["Approach"].to_numpy(int)] * unit(direction)[code]
    x, step = df["Approach"].to_numpy(float), df["Step"].to_numpy(int)
    nbr = np.exp(b[zebra, 0] + b[zebra, 1] * x) * unit(df["GroupHeading"]) + course
    own = np.exp(b[zebra, 2] + b[zebra, 3] * x)
    y, previous = np.empty(len(df)), df["PreviousHeading"].to_numpy(float).copy()
    for t in range(len(df)):
        if t and zebra[t] == zebra[t - 1] and step[t] == step[t - 1] + 1:
            previous[t] = y[t - 1]
        V = nbr[t] + own[t] * unit(previous[t])
        y[t] = rng.vonmises(np.angle(V), np.abs(V))
    return df.assign(Heading=y, PreviousHeading=previous)


def recover(out, df, scenario, seed, sampling=None):
    """Fit both consensus models to one simulated data set and save the estimates."""
    simulated, tables = simulate(df, scenario, seed), []
    for course in (False, True):
        start = time.time()
        idata = sample(build_model(simulated, course), random_seed=seed,
                       **{**RECOVERY_SAMPLING, **(sampling or {})})
        table = coefficient_table(idata).set_index("quantity").loc[list(COEFFICIENTS)].reset_index()
        table["truth"] = SCENARIOS[scenario]
        table["covered"] = (table["lo"] <= table["truth"]) & (table["truth"] <= table["hi"])
        tables.append(table.assign(scenario=scenario, seed=seed, course=course, **gate(idata),
                                   seconds=round(time.time() - start, 1)))
    table = pd.concat(tables, ignore_index=True)
    table.to_csv(Path(out) / f"recovery_{scenario}_{seed}.csv", index=False)
    print(table.round(3).to_string())


# --- fits to the observed headings -----------------------------------------


def step_table(timing, data_root=None):
    return previous_heading.step_table(timing, data_root=data_root)


def fit(out, name, df, sampling=None):
    """Sample the fit ``name`` and save it with its convergence gate."""
    from zebra_group_escape import posthoc

    settings = {**models.MODEL_SAMPLING, "random_seed": SEED, **(sampling or {})}
    kind, start = FITS[name][1], time.time()
    if kind == "approach_only":
        model = models.build_model("Approach only", df)
        idata = model.fit(progressbar=False, inference_method="numpyro",
                          nuts={"chain_method": "vectorized"}, **settings)
        checks = posthoc.fit_gate(idata)
    else:
        idata = sample(build_model(df, kind == "consensus_course"), **settings)
        checks = gate(idata)
    checks.update(name=name, n_obs=len(df), seconds=round(time.time() - start, 1), **settings)
    idata.to_netcdf(Path(out) / f"fit_{name}.nc")
    (Path(out) / f"gate_{name}.json").write_text(json.dumps(checks, indent=2, default=float) + "\n")
    print(json.dumps(checks, indent=2, default=float))


def summarize(out, name, df):
    """Write every summary of one fit as ``<summary>_<name>.csv``."""
    from zebra_group_escape import posthoc

    out, kind = Path(out), FITS[name][1]
    idata = previous_heading.load_fit(out, name)
    if kind == "approach_only":
        tables = {"parameters": previous_heading.parameters(idata),
                  "correlation": previous_heading.left_over_correlation(idata, df),
                  "checks": previous_heading.predictive_checks(idata, df)}
        scores = posthoc.group_loo_comparison({"Approach only": (None, idata)}, df).attrs
        loio = pd.DataFrame({k: scores[k]["Approach only"] for k in ("elpd_i", "pareto_k")})
        loio.index.name = "Track"
    else:
        tables = {"parameters": coefficient_table(idata),
                  "correlation": previous_heading.left_over_correlation(
                      idata, df, parameters_of=step_parameters),
                  "checks": previous_heading.predictive_checks(
                      idata, df, parameters_of=new_zebra_parameters)}
        if kind == "consensus":
            tables["effect"] = density_effect(idata, df)
        loio = group_loo(idata, df)
    for key, table in tables.items():
        table.to_csv(out / f"{key}_{name}.csv", index=False)
        print(f"\n{name}: {key}\n{table.round(3).to_string()}")
    loio.to_csv(out / f"loio_{name}.csv")
    print(f"{name}: ELPD {loio['elpd_i'].sum():.1f}, Pareto k > 0.7: "
          f"{list(loio.index[loio['pareto_k'] > 0.7])}")


def collect(out, reference="same"):
    """One row per fit, with those of ``previous_heading.py`` in the same folder, and the
    recovery of each coefficient by scenario."""
    from unwrap.loo import compare_elpd

    out = Path(out)
    found = [n for n in (*previous_heading.VERSIONS, *FITS) if (out / f"loio_{n}.csv").exists()]
    if found:
        scores = {n: pd.read_csv(out / f"loio_{n}.csv", index_col="Track", dtype={"Track": str}) for n in found}
        reference = reference if reference in found else found[0]
        elpd = compare_elpd({n: s["elpd_i"] for n, s in scores.items()}, reference=reference).set_index("model")
        rows = []
        for n in found:
            checks = pd.read_csv(out / f"checks_{n}.csv")
            g = json.loads((out / f"gate_{n}.json").read_text())
            inside = checks.groupby(["statistic", "Condition"])["inside"].sum()
            k = scores[n]["pareto_k"]
            rows.append({"fit": n, **{c: g[c] for c in ("n_obs", "divergences", "max_r_hat", "min_ess_bulk")},
                         **{c: elpd.loc[n, c] for c in ("elpd", "delta_elpd", "se_delta", "n_better")},
                         "pareto_k_above_0.7": " ".join(k.index[k > 0.7]),
                         "correlation_lag1": pd.read_csv(out / f"correlation_{n}.csv")["mean"].iloc[0],
                         **{f"{s}, {c}, bins inside of 8": int(v) for (s, c), v in inside.items()}})
        table = pd.DataFrame(rows)
        table.to_csv(out / "comparison_all.csv", index=False)
        print(table.T.to_string())
    files = sorted(out.glob("recovery_*_*.csv"))
    if files:
        r = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
        r.to_csv(out / "recovery.csv", index=False)
        s = r.groupby(["scenario", "course", "quantity"], sort=False).agg(
            truth=("truth", "first"), mean=("mean", "mean"), lowest=("mean", "min"), highest=("mean", "max"),
            covered=("covered", "sum"), increase_certain=("lo", lambda v: int((v > 0).sum())),
            datasets=("seed", "nunique"), divergences=("divergences", "max"), max_r_hat=("max_r_hat", "max"))
        s.to_csv(out / "recovery_summary.csv")
        print(s.round(3).to_string())


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("stage", choices=("recover", "fit", "summarize", "collect"))
    p.add_argument("--out", required=True)
    p.add_argument("--name", choices=tuple(FITS), default="same_consensus")
    p.add_argument("--scenario", choices=tuple(SCENARIOS), default="both")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--data-root", default=None)
    p.add_argument("--draws", type=int, default=None, help="fewer draws and tuning steps, for a test run")
    a = p.parse_args(argv)
    Path(a.out).mkdir(parents=True, exist_ok=True)
    short = None if a.draws is None else {"draws": a.draws, "tune": a.draws}
    if a.stage == "collect":
        collect(a.out)
        return
    df = step_table("same" if a.stage == "recover" else FITS[a.name][0], data_root=a.data_root)
    if a.stage == "recover":
        recover(a.out, df, a.scenario, a.seed, short)
    elif a.stage == "fit":
        fit(a.out, a.name, df, short)
    else:
        summarize(a.out, a.name, df)


if __name__ == "__main__":
    main()
