"""Simulations of the conditions in which the paper's models are used.

``fit.py`` checks two basic model forms in one favorable design. The six
studies here vary the design, to show where the models recover the truth and
where they do not:

* ``individual_directions``: every individual has its own mean direction, and a
  covariate changes how closely the individuals agree, how concentrated each
  individual is, both or neither (the locust order-density model). One more
  candidate has a single direction that all individuals share;
* ``few_individuals``: 5 to 40 individuals tested with and without a
  treatment, whose directions agree closely or loosely, under a narrow and a
  wide prior on that agreement (the beetle and bat designs);
* ``two_directions``: headings around two directions 60 to 180 degrees apart,
  with equal or unequal weights, against one direction (the locust decision
  model), and headings around one direction with correlated steps;
* ``part_directed``: a directed and a uniform component, for a range of
  concentrations and mixture weights of the von Mises component (the bat model),
  against a von Mises, and von Mises headings with and without correlated steps;
* ``correlated_steps``: headings that depend on the previous ones, fitted as if
  they were independent, on all steps and on every second and fourth step;
* ``locust_directions``: the locust order-density model on simulated locusts with
  the density, order and number of headings of the real ones, with independent steps and
  with steps correlated like those of the real locusts, and with effects on how closely the locusts agree, on how
  concentrated each one is, on both or on neither.

Correlated headings come from a Gaussian copula (:func:`correlated_headings`), or for
``locust_directions`` from a process that also curves (:func:`wandering_headings`),
so their marginal distribution is exactly the one of the fitted model. The
correlation changes how much information the steps carry, not the distribution
that the model describes, so these simulations check the uncertainty: the width of
the intervals and the size of ELPD differences.

Usage::

    python paper_figures/simulation_recovery/scenarios.py --study two_directions \\
        --reps 100 --workers 16 --out DIR
    python paper_figures/simulation_recovery/scenarios.py --list

Each dataset writes one JSON file to ``DIR/<study>``, so a run can be split
across machines (``--start``) and resumed. The fits are not saved.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

SCRIPTS = Path(__file__).resolve().parents[1]
for folder in (SCRIPTS.parent / "notebooks", SCRIPTS):  # notebooks/ holds locust_marching
    if str(folder) not in sys.path:
        sys.path.insert(0, str(folder))

from unwrap.link.numpy import inverse_softplus, softplus  # noqa: E402

from simulation_recovery.fit import gates, sample_nutpie, summarise  # noqa: E402

SEED = 20261225
#: Draws per chain, by default, and the mass matrix. The other settings are
#: ``fit.SAMPLER``. The population direction and the individuals' offsets are
#: correlated in the posterior: on one dataset each of three studies, the low-rank
#: matrix raised the lowest bulk ESS from 368-537 to 573-1160 in the same time.
DRAWS, ADAPTATION = 1500, "low_rank"
#: Draws, over all chains, for leave-one-individual-out and for the PSIS-LOO of
#: every heading. On one dataset each, 1,000 draws gave ELPD differences within
#: 0.5 of those from all 6,000, whose standard errors were 0.9 and 3.5.
GROUP_LOO_DRAWS, STEP_LOO_DRAWS = 2000, 1000


# ----------------------------------------------------------------------
# Simulated headings
# ----------------------------------------------------------------------
def vonmises_quantile(p, kappa, n_grid=721):
    """Quantiles in [-pi, pi] of von Mises distributions around zero, one
    concentration for each probability."""
    p, kappa = np.broadcast_arrays(np.asarray(p, float), np.asarray(kappa, float))
    grid = np.linspace(-np.pi, np.pi, n_grid)
    density = np.exp(kappa.reshape(-1, 1) * (np.cos(grid) - 1.0))
    cdf = np.zeros_like(density)
    cdf[:, 1:] = np.cumsum((density[:, 1:] + density[:, :-1]) / 2, axis=1)
    cdf /= cdf[:, -1:]
    out = [np.interp(q, c, grid) for q, c in zip(p.ravel(), cdf)]
    return np.reshape(out, p.shape)


def autoregressive(n_series, n_steps, rho, rng):
    """Standard normal series with correlation ``rho`` between successive steps."""
    z = rng.normal(size=(n_series, n_steps))
    for t in range(1, n_steps):
        z[:, t] = rho * z[:, t - 1] + np.sqrt(1 - rho ** 2) * z[:, t]
    return z


def correlated_headings(mu, kappa, rho, rng):
    """von Mises headings, ``(individuals, steps)``, whose successive deviations
    from ``mu`` are correlated: the deviations are the von Mises quantiles of
    an autoregressive normal series with correlation ``rho``."""
    from scipy.stats import norm

    p = norm.cdf(autoregressive(*np.shape(kappa), rho, rng))
    return mu + vonmises_quantile(p, kappa)


def wandering_headings(mu, kappa, speed, damping, n_steps, rng, substeps=8):
    """von Mises headings, ``(individuals, n_steps)``, of individuals that turn smoothly and
    drift around their mean direction ``mu``: a Langevin process, whose turning rate
    persists for a while and is pulled back towards ``mu``. Its stationary distribution is
    exactly ``vonMises(mu, kappa)``, and headings can turn full circles.

    ``speed`` sets how fast headings change, in radians per step, and ``damping`` how fast
    the turning rate is forgotten, per step: small values give curved paths. ``speed`` is
    multiplied by the circular standard deviation of the headings, so that the residual
    autocorrelation hardly depends on ``kappa``. All arguments have one value per individual."""
    from unwrap.vonmises import resultant_length_from_concentration

    dt = 1 / substeps
    turning_sd = speed * np.sqrt(1 - resultant_length_from_concentration(kappa) ** 2)
    pull = turning_sd ** 2 * kappa * dt / 2
    kept = np.exp(-damping * dt)
    noise = turning_sd * np.sqrt(1 - kept ** 2)
    deviation = rng.vonmises(0, kappa)
    turning = turning_sd * rng.normal(size=len(kappa))
    out = np.empty((len(kappa), n_steps))
    out[:, 0] = deviation
    for t in range(1, n_steps):
        for _ in range(substeps):
            turning = turning - pull * np.sin(deviation)
            deviation = deviation + turning * dt / 2
            turning = kept * turning + noise * rng.normal(size=len(kappa))
            deviation = deviation + turning * dt / 2
            turning = turning - pull * np.sin(deviation)
        out[:, t] = deviation
    return wrap(np.asarray(mu)[:, None] + out)


def wrap(y):
    from unwrap.circular import wrap_pi

    return wrap_pi(np.asarray(y, float))


def long_table(y, **columns):
    """One row per heading of ``y``, ``(individuals, steps)``."""
    n_ind, n_steps = y.shape
    ind = np.repeat(np.arange(n_ind), n_steps)
    table = {"y": wrap(y).ravel(), "ind": pd.Categorical([f"i{j:03d}" for j in ind]),
             "step": np.tile(np.arange(n_steps), n_ind)}
    table |= {k: np.broadcast_to(v, y.shape).ravel() for k, v in columns.items()}
    return pd.DataFrame(table)


# ----------------------------------------------------------------------
# Shared parts of the fits
# ----------------------------------------------------------------------
def direction_offsets(median=30.0, sd=0.5):
    """Prior of the individuals' direction offsets, as in the beetle and bat models."""
    import bambi as bmb

    return bmb.Prior("VonMises", mu=0.0,
                     kappa=bmb.Prior("LogNormal", mu=np.log(median), sigma=sd))


def normal_offsets(sd=1.0):
    import bambi as bmb

    return bmb.Prior("Normal", mu=0.0, sigma=bmb.Prior("HalfNormal", sigma=sd),
                     noncentered=True)


def concentration_priors(*slopes):
    import bambi as bmb

    return {"Intercept": bmb.Prior("Normal", mu=inverse_softplus(3.0), sigma=1.5),
            "1|ind": normal_offsets(),
            **{s: bmb.Prior("Normal", mu=0.0, sigma=1.0) for s in slopes}}


def build(formulas, df, priors, family="vonmises"):
    """A built Bambi model with a softplus link on every concentration."""
    import bambi as bmb
    from unwrap.link.bambi import LINKS

    links = {} if family != "vonmises" else {
        "link": {"mu": "identity", "kappa": LINKS["softplus"]}}
    model = bmb.Model(bmb.Formula(*formulas), df, family=family, priors=priors,
                      center_predictors=False, categorical="ind",
                      noncentered=False,  # Bambi has no non-centred von Mises prior
                      **links)
    model.build()
    return model


def fit(model, seed, angles, transform=None, adaptation=ADAPTATION):
    """Sample a model. Returns the fit and its convergence check. ``angles``
    names the directions, of which a candidate may lack some, ``transform``
    is applied to the fit before the check, and ``adaptation`` is the mass matrix."""
    t0 = time.time()
    pm_model = model.backend.model if hasattr(model, "backend") else model
    idata = sample_nutpie(pm_model, seed, adaptation=adaptation,
                          draws=int(os.environ.get("SIM_DRAWS", DRAWS)))
    if transform is not None:
        idata = transform(idata)
    check = gates(idata, circular=[a for a in angles if a in idata.posterior])
    check["seconds"] = time.time() - t0
    return idata, check


def thin(idata, n_draws):
    """About ``n_draws`` evenly spaced draws of a fit."""
    sizes = idata.posterior.sizes
    every = max(1, sizes["chain"] * sizes["draw"] // n_draws)
    return idata.isel(draw=slice(None, None, every))


def step_loo(model, idata):
    """PSIS-LOO of every heading."""
    from unwrap.loo import loo_pointwise

    idata = thin(idata, STEP_LOO_DRAWS)
    with_ll = model.compute_log_likelihood(idata, inplace=False)
    return loo_pointwise(with_ll)[2]


def group_loo(model, idata, df, direction="1|ind_kappa"):
    """Leave-one-individual-out, with the individual's offsets integrated out."""
    from unwrap.loo import loo_group_marginal

    idata = thin(idata, GROUP_LOO_DRAWS)
    pred = model.predict(idata, kind="response_params", include_group_specific=False,
                         inplace=False)
    return loo_group_marginal(idata, df["ind"].astype(str).to_numpy(),
                              mu=pred.posterior["mu"], kappa=pred.posterior["kappa"],
                              y=df["y"].to_numpy(), direction_kappa=direction,
                              concentration_sigma="kappa_1|ind_sigma")


def compare(scores, ind=None):
    """ELPD of every candidate against the best, by individual if ``ind`` gives
    the individual of every score."""
    from unwrap.loo import compare_elpd

    out = {"by_score": compare_elpd(scores).to_dict(orient="records")}
    if ind is not None:
        out["by_individual"] = compare_elpd(scores, group=np.asarray(ind)).to_dict(orient="records")
    return out


def score_parameters(posterior, truth, angles=()):
    """:func:`summarise` for every parameter in ``truth``, with the posterior SD."""
    from unwrap.circular import wrap_pi

    out = {}
    for name, true in truth.items():
        if name not in posterior:
            continue
        draws = np.asarray(posterior[name], float).ravel()
        out[name] = summarise(draws, true, angular=name in angles)
        spread = wrap_pi(draws - out[name]["mean"]) if name in angles else draws
        out[name]["sd"] = float(np.std(spread))
    return out


def residual_correlation(df, model, idata):
    """Correlation of successive residual heading vectors, as in the paper."""
    from unwrap.autocorrelation import Steps, expected_vector, residual_autocorrelation

    pred = model.predict(thin(idata, 200), kind="response_params", inplace=False).posterior
    mu, kappa = (pred[p].stack(s=("chain", "draw")).transpose("s", ...).to_numpy()
                 for p in ("mu", "kappa"))
    table = residual_autocorrelation(df["y"].to_numpy(), expected_vector(mu, kappa),
                                     Steps(df["ind"].astype(str).to_numpy()), lags=range(1, 11))
    return json.loads(pd.DataFrame(table).to_json(orient="records"))


# ----------------------------------------------------------------------
# Individual mean directions
# ----------------------------------------------------------------------
COVARIATE = {"mu": 2.8, "kappa_intercept": float(np.log(2.0)), "kappa_slope": 0.4, "sigma": 0.5,
             "agreement_intercept": 1.5, "agreement_slope": 1.5}
COVARIATE_STEPS = 30
#: Which of the two concentrations depend on the covariate.
COVARIATE_MODELS = {"neither": (False, False), "concentration": (True, False),
                    "agreement": (False, True), "both": (True, True)}
SHARED_DIRECTION = "shared direction"


def simulate_individual_directions(cell, rng):
    on_kappa, on_agreement = COVARIATE_MODELS[cell["truth"]]
    truth = dict(COVARIATE)
    truth["kappa_slope"] *= on_kappa
    truth["agreement_slope"] *= on_agreement
    x = np.repeat(np.linspace(-1, 1, 5), cell["n_ind"] // 5)
    kappa = np.exp(truth["kappa_intercept"] + truth["kappa_slope"] * x
                   + truth["sigma"] * rng.normal(size=x.size))
    agreement = softplus(truth["agreement_intercept"] + truth["agreement_slope"] * x)
    direction = rng.vonmises(truth["mu"], agreement)
    y = rng.vonmises(direction[:, None], kappa[:, None], (x.size, COVARIATE_STEPS))
    return long_table(y, x=x[:, None]), truth


def individual_directions_model(df, on_kappa, on_agreement, individual_directions=True):
    """The locust order-density model with one covariate. The individual
    directions are integrated out, as in
    ``locust_marching.models.direction_agreement_model``."""
    import pymc as pm
    import pytensor.tensor as pt
    from unwrap.distributions import log_i0

    by = df.groupby("ind", observed=True)
    x, n = by["x"].first().to_numpy(), by.size().to_numpy()
    C = np.cos(df["y"]).groupby(df["ind"], observed=True).sum().to_numpy()
    S = np.sin(df["y"]).groupby(df["ind"], observed=True).sum().to_numpy()
    with pm.Model() as model:
        mu = pm.VonMises("mu", 0.0, 1e-6)
        eta = pm.Normal("kappa_intercept", np.log(2.0), 0.5)
        if on_kappa:
            eta = eta + pm.Normal("kappa_slope", 0.0, 1.0) * x
        sigma = pm.HalfNormal("sigma", 1.0)
        kappa = pt.exp(eta + sigma * pm.Normal("z", 0.0, 1.0, shape=x.size))
        norm = n * (log_i0(kappa) + np.log(2 * np.pi))
        if individual_directions:
            eta_mu = pm.Normal("agreement_intercept", inverse_softplus(2.0), 1.0)
            if on_agreement:
                eta_mu = eta_mu + pm.Normal("agreement_slope", 0.0, 2.0) * x
            agreement = pt.softplus(eta_mu) * pt.ones(x.size)
            length = pt.sqrt((kappa * C + agreement * pt.cos(mu)) ** 2
                             + (kappa * S + agreement * pt.sin(mu)) ** 2 + 1e-12)
            pm.Potential("headings", log_i0(length) - log_i0(agreement) - norm)
        else:
            pm.Potential("headings", kappa * (C * pt.cos(mu) + S * pt.sin(mu)) - norm)
    return model


def individual_directions_group_loo(idata, df, individual_directions):
    """Leave-one-individual-out. The agreement differs between levels of ``x``,
    so the individuals of each level are integrated separately."""
    from unwrap.loo import group_marginal_log_likelihood, psis_group_loo

    post = thin(idata, GROUP_LOO_DRAWS).posterior
    shape = (post.sizes["chain"], post.sizes["draw"])

    def value(name):
        return post[name].to_numpy().ravel() if name in post else 0.0

    parts, labels = [], []
    for x, level in df.groupby("x"):
        eta = value("kappa_intercept") + value("kappa_slope") * x
        agreement = softplus(value("agreement_intercept") + value("agreement_slope") * x)
        ll, ids = group_marginal_log_likelihood(
            level["y"].to_numpy(), level["ind"].astype(str).to_numpy(), value("mu")[:, None],
            eta[:, None], direction_kappa=agreement if individual_directions else None,
            concentration_sigma=value("sigma"), kappa_link="exp")
        parts.append(ll)
        labels.append(ids)
    ll, labels = np.concatenate(parts, axis=1), np.concatenate(labels)
    order = np.argsort(labels)
    return psis_group_loo(ll[:, order].reshape(*shape, -1), labels[order])


def run_individual_directions(cell, seeds):
    df, truth = simulate_individual_directions(cell, np.random.default_rng(seeds[0]))
    candidates = {**{name: (*terms, True) for name, terms in COVARIATE_MODELS.items()},
                  SHARED_DIRECTION: (True, False, False)}
    fits, params, scores = {}, {}, {}
    for seed, (name, terms) in zip(seeds[1:], candidates.items()):
        idata, fits[name] = fit(individual_directions_model(df, *terms), seed, ("mu",))
        scores[name] = individual_directions_group_loo(idata, df, terms[2])
        if name in ("both", SHARED_DIRECTION):
            params[name] = score_parameters(idata.posterior, truth, ("mu",))
    return {"truth": truth, "fits": fits, "params": params, "loo": {"group": compare(scores)}}


# ----------------------------------------------------------------------
# Few individuals
# ----------------------------------------------------------------------
FEW = {"Intercept": 2.8, "treated": 0.7, "kappa_Intercept": float(inverse_softplus(2.0)),
       "kappa_treated": 1.0, "kappa_1|ind_sigma": 0.5}
FEW_STEPS = 20              # headings per individual and condition
#: Median and log-scale SD of the prior on the agreement between individuals.
AGREEMENT_PRIORS = {"narrow": (30.0, 0.5), "wide": (10.0, 1.0)}


def simulate_few_individuals(cell, rng):
    truth = {**FEW, "1|ind_kappa": cell["agreement"]}
    if not cell["effect"]:
        truth["treated"] = truth["kappa_treated"] = 0.0
    n = cell["n_ind"]
    treated = np.repeat([0.0, 1.0], FEW_STEPS)
    direction = rng.vonmises(0.0, cell["agreement"], n)[:, None]
    offset = truth["kappa_1|ind_sigma"] * rng.normal(size=(n, 1))
    mu = truth["Intercept"] + truth["treated"] * treated + direction
    kappa = softplus(truth["kappa_Intercept"] + truth["kappa_treated"] * treated + offset)
    return long_table(rng.vonmises(mu, kappa), treated=treated[None]), truth


def few_individuals_model(df, treated, agreement_prior):
    import bambi as bmb
    from unwrap.prior import CircularUniformPrior

    rhs = "1 + treated + (1 | ind)" if treated else "1 + (1 | ind)"
    slopes = ("treated",) if treated else ()
    priors = {"Intercept": CircularUniformPrior(), "1|ind": direction_offsets(*agreement_prior),
              **{s: bmb.Prior("VonMises", mu=0.0, kappa=2.0) for s in slopes},
              "kappa": concentration_priors(*slopes)}
    return build((f"y ~ {rhs}", f"kappa ~ {rhs}"), df, priors)


def run_few_individuals(cell, seeds):
    df, truth = simulate_few_individuals(cell, np.random.default_rng(seeds[0]))
    angles = ("Intercept", "treated", "1|ind")
    fits, params, loo = {}, {}, {}
    k = 1
    for prior_name, prior in AGREEMENT_PRIORS.items():
        scores = {}
        for name, treated in (("treatment", True), ("no treatment", False)):
            key = f"{name}, {prior_name}"
            model = few_individuals_model(df, treated, prior)
            idata, fits[key] = fit(model, seeds[k], angles)
            k += 1
            scores[name] = group_loo(model, idata, df)
            if treated:
                params[prior_name] = score_parameters(idata.posterior, truth, angles)
        loo[prior_name] = compare(scores)
    return {"truth": truth, "fits": fits, "params": params, "loo": loo}


# ----------------------------------------------------------------------
# One direction, for the comparisons with a mixture
# ----------------------------------------------------------------------
MIX_IND, MIX_STEPS = 30, 40
AGREEMENT, SPREAD, WEIGHT_SPREAD = 30.0, 0.5, 0.8


def one_direction_model(df):
    from unwrap.prior import CircularUniformPrior

    return build(("y ~ 1 + (1 | ind)", "kappa ~ 1 + (1 | ind)"), df,
                 {"Intercept": CircularUniformPrior(), "1|ind": direction_offsets(),
                  "kappa": concentration_priors()})


def simulate_one_direction(cell, rng, mu=0.0):
    agreement, spread = cell.get("agreement", AGREEMENT), cell.get("spread", SPREAD)
    n_ind, n_steps = cell.get("n_ind", MIX_IND), cell.get("n_steps", MIX_STEPS)
    truth = {"Intercept": mu, "kappa_Intercept": float(inverse_softplus(cell["kappa"])),
             "1|ind_kappa": agreement, "kappa_1|ind_sigma": spread}
    direction = mu + rng.vonmises(0.0, agreement, (n_ind, 1))
    kappa = softplus(truth["kappa_Intercept"] + spread * rng.normal(size=(n_ind, 1)))
    kappa = np.broadcast_to(kappa, (n_ind, n_steps))
    return long_table(correlated_headings(direction, kappa, cell["rho"], rng)), truth


def run_mixture(df, truth, single, mixture_name, mixture, seeds, angles, transform=None):
    """Fit one von Mises per individual and a mixture, and compare them by the
    PSIS-LOO of every heading, as the bat and locust studies do."""
    fits, params, scores, residual = {}, {}, {}, None
    model = one_direction_model(df)
    idata, fits["one direction"] = fit(model, seeds[1], ("Intercept", "1|ind"))
    scores["one direction"] = step_loo(model, idata)
    if single:
        params["one direction"] = score_parameters(idata.posterior, truth, ("Intercept",))
        residual = residual_correlation(df, model, idata)
    model = mixture(df)
    idata, fits[mixture_name] = fit(model, seeds[2], angles, transform)
    scores[mixture_name] = step_loo(model, idata)
    if not single:
        params[mixture_name] = score_parameters(idata.posterior, truth, angles)
    return {"truth": truth, "fits": fits, "params": params,
            "loo": {"step": compare(scores, df["ind"].astype(str))},
            "residual_autocorrelation": residual}


# ----------------------------------------------------------------------
# Two directions
# ----------------------------------------------------------------------
TWO_KAPPA = 3.0


def logit(p):
    return float(np.log(p / (1 - p)))


def simulate_two_directions(cell, rng):
    half = np.radians(cell["separation"]) / 2
    eta = float(inverse_softplus(TWO_KAPPA))
    truth = {"Intercept": -half, "mu2_Intercept": half, "kappa1_Intercept": eta,
             "kappa2_Intercept": eta, "w_Intercept": logit(cell["weight"]),
             "1|ind_kappa": AGREEMENT, "mu2_1|ind_kappa": AGREEMENT,
             "kappa1_1|ind_sigma": SPREAD, "kappa2_1|ind_sigma": SPREAD,
             "w_1|ind_sigma": WEIGHT_SPREAD}
    mu = np.array([-half, half]) + rng.vonmises(0.0, AGREEMENT, (MIX_IND, 2))
    kappa = softplus(eta + SPREAD * rng.normal(size=(MIX_IND, 2)))
    w = 1 / (1 + np.exp(-(truth["w_Intercept"] + WEIGHT_SPREAD * rng.normal(size=(MIX_IND, 1)))))
    second = (rng.random((MIX_IND, MIX_STEPS)) >= w).astype(int)
    rows = np.arange(MIX_IND)[:, None]
    return long_table(rng.vonmises(mu[rows, second], kappa[rows, second])), truth


def two_directions_model(df):
    import bambi as bmb
    from unwrap.families import VonMisesMixture
    from unwrap.prior import CircularUniformPrior

    rhs = "1 + (1 | ind)"
    return build(
        (f"y ~ {rhs}", f"mu2 ~ {rhs}", f"kappa1 ~ {rhs}", f"kappa2 ~ {rhs}", f"w ~ {rhs}"), df,
        {"Intercept": CircularUniformPrior(), "1|ind": direction_offsets(),
         "mu2": {"Intercept": CircularUniformPrior(), "1|ind": direction_offsets()},
         "kappa1": concentration_priors(), "kappa2": concentration_priors(),
         "w": {"Intercept": bmb.Prior("Normal", mu=0.0, sigma=1.5), "1|ind": normal_offsets()}},
        family=VonMisesMixture())


def run_two_directions(cell, seeds):
    from unwrap.mixture import sort_vonmises_mixture

    rng = np.random.default_rng(seeds[0])
    single = cell["truth"] == "one direction"
    df, truth = (simulate_one_direction if single else simulate_two_directions)(cell, rng)
    return run_mixture(df, truth, single, "two directions", two_directions_model, seeds,
                       ("Intercept", "mu2_Intercept", "1|ind", "mu2_1|ind"), sort_vonmises_mixture)


# ----------------------------------------------------------------------
# Partly directed headings
# ----------------------------------------------------------------------
PART_MU = -2.5


def simulate_part_directed(cell, rng):
    eta = float(inverse_softplus(cell["kappa"]))
    truth = {"Intercept": PART_MU, "kappa_Intercept": eta, "w_Intercept": logit(cell["weight"]),
             "1|ind_kappa": AGREEMENT, "kappa_1|ind_sigma": SPREAD, "w_1|ind_sigma": WEIGHT_SPREAD}
    mu = PART_MU + rng.vonmises(0.0, AGREEMENT, (MIX_IND, 1))
    kappa = softplus(eta + SPREAD * rng.normal(size=(MIX_IND, 1)))
    w = 1 / (1 + np.exp(-(truth["w_Intercept"] + WEIGHT_SPREAD * rng.normal(size=(MIX_IND, 1)))))
    shape = (MIX_IND, MIX_STEPS)
    y = np.where(rng.random(shape) < w, rng.vonmises(mu, kappa, shape),
                 rng.uniform(-np.pi, np.pi, shape))
    return long_table(y), truth


def part_directed_model(df):
    import bambi as bmb
    from unwrap.families import VonMisesUniform
    from unwrap.prior import CircularUniformPrior

    rhs = "1 + (1 | ind)"
    return build((f"y ~ {rhs}", f"kappa ~ {rhs}", f"w ~ {rhs}"), df,
                 {"Intercept": CircularUniformPrior(), "1|ind": direction_offsets(),
                  "kappa": concentration_priors(),
                  "w": {"Intercept": bmb.Prior("Normal", mu=0.0, sigma=1.5),
                        "1|ind": normal_offsets()}},
                 family=VonMisesUniform())


def run_part_directed(cell, seeds):
    rng = np.random.default_rng(seeds[0])
    single = cell["truth"] == "one direction"
    df, truth = (simulate_one_direction(cell, rng, PART_MU) if single
                 else simulate_part_directed(cell, rng))
    return run_mixture(df, truth, single, "part directed", part_directed_model, seeds,
                       ("Intercept", "1|ind"))


# ----------------------------------------------------------------------
# Correlated steps
# ----------------------------------------------------------------------
#: ``x`` changes from step to step and ``treated`` between individuals.
CORRELATED = {"Intercept": 2.8, "x": 0.15, "treated": 0.3, "kappa_Intercept":
              float(inverse_softplus(2.0)), "kappa_x": 0.4, "kappa_treated": 0.8,
              "1|ind_kappa": AGREEMENT, "kappa_1|ind_sigma": SPREAD}
CORRELATED_IND, CORRELATED_STEPS = 20, 100
THINNING = (1, 2, 4)


def simulate_correlated_steps(cell, rng):
    truth = dict(CORRELATED)
    if not cell["effect"]:
        truth["x"] = truth["kappa_x"] = 0.0
    shape = (CORRELATED_IND, CORRELATED_STEPS)
    x = autoregressive(*shape, cell["rho"], rng)
    treated = (np.arange(CORRELATED_IND) % 2)[:, None]
    direction = rng.vonmises(0.0, AGREEMENT, (CORRELATED_IND, 1))
    mu = truth["Intercept"] + truth["x"] * x + truth["treated"] * treated + direction
    kappa = softplus(truth["kappa_Intercept"] + truth["kappa_x"] * x
                     + truth["kappa_treated"] * treated
                     + SPREAD * rng.normal(size=(CORRELATED_IND, 1)))
    return long_table(correlated_headings(mu, kappa, cell["rho"], rng), x=x, treated=treated), truth


def correlated_steps_model(df, with_x):
    import bambi as bmb
    from unwrap.prior import CircularUniformPrior

    slopes = ("x", "treated") if with_x else ("treated",)
    rhs = " + ".join(("1", *slopes, "(1 | ind)"))
    priors = {"Intercept": CircularUniformPrior(), "1|ind": direction_offsets(),
              "treated": bmb.Prior("VonMises", mu=0.0, kappa=2.0),
              "kappa": concentration_priors(*slopes)}
    if with_x:
        priors["x"] = bmb.Prior("Normal", mu=0.0, sigma=0.5)
    return build((f"y ~ {rhs}", f"kappa ~ {rhs}"), df, priors)


def run_correlated_steps(cell, seeds):
    data, truth = simulate_correlated_steps(cell, np.random.default_rng(seeds[0]))
    angles = ("Intercept", "treated", "1|ind")
    fits, params, loo = {}, {}, {}
    residual = None
    for j, every in enumerate(THINNING):
        df = data[data["step"] % every == 0].reset_index(drop=True)
        group, step = {}, {}
        for i, (name, with_x) in enumerate((("x", True), ("no x", False))):
            model = correlated_steps_model(df, with_x)
            key = f"{name}, every {every}"
            idata, fits[key] = fit(model, seeds[1 + 2 * j + i], angles)
            group[name] = group_loo(model, idata, df)
            step[name] = step_loo(model, idata)
            if with_x:
                params[f"every {every}"] = score_parameters(idata.posterior, truth, angles)
                if every == 1:
                    residual = residual_correlation(df, model, idata)
        loo[f"group, every {every}"] = compare(group)
        loo[f"step, every {every}"] = compare(step, df["ind"].astype(str))
    return {"truth": truth, "fits": fits, "params": params, "loo": loo,
            "residual_autocorrelation": residual}


# ----------------------------------------------------------------------
# The locust order-density design
# ----------------------------------------------------------------------
#: Density, order (both rescaled to -1 to 1) and number of headings of each locust.
LOCUST_DESIGN = Path(__file__).with_name("locust_design.csv")
#: The true values. The slopes are those of density, order and their interaction. The
#: population direction and the values of κ_μ are posterior means of
#: ``locust_marching.models.direction_agreement_model``. Those of κ are not: a short walk with
#: correlated steps looks more concentrated than the locust is, so with the posterior means
#: the simulated locusts look more concentrated than the real ones (observed mean resultant
#: length at the lowest order: 0.51, against 0.43 in the data). With these values it matches the
#: data at every order and every density (``locust_steps.py fit``).
LOCUST_TRUTH = {"mu": 0.06, "kappa_intercept": 0.26, "kappa_slope": (0.28, 1.02, 0.48),
                "sigma": 0.46, "kmu_intercept": 2.38, "kmu_slope": (1.16, 3.03, 1.21)}
#: Change of the mean resultant length from the lowest to the highest order that the model
#: estimates from the locust data (posterior means).
LOCUST_ESTIMATES = {"within": 0.56, "between": 0.76}
SLOPE_NAMES = ("density", "order", "interaction")
#: How the simulated locusts turn (:func:`wandering_headings`): intercept and effects of
#: density and order on the logs of the speed and the damping, and the SD of the log speed
#: between locusts. With these values the residual autocorrelation 1 to 3 steps apart, its
#: SD between locusts and the turning-angle correlation are close to those of the data at
#: every order and every density (``locust_steps.py fit``).
LOCUST_TURNS = {"speed": (0.69, 0.25, 0.16), "damping": (1.81, 0.41, 0.33), "sd": 0.23}
#: Steps of the simulated locusts: independent, or correlated like those of the data.
LOCUST_STEPS = ["independent", "like the locusts"]


def simulate_locust_directions(cell, rng, turns=LOCUST_TURNS, true_values=LOCUST_TRUTH):
    """A table with the columns of the locust study, and the true parameters. ``turns`` says
    how locusts with correlated steps turn (:data:`LOCUST_TURNS`), and ``true_values`` gives
    the parameters when density and order affect both concentrations."""
    from locust_marching.models import animal_predictors

    on_kappa, on_agreement = COVARIATE_MODELS[cell["truth"]]
    truth = {**true_values, "kappa_slope": np.array(true_values["kappa_slope"]) * on_kappa,
             "kmu_slope": np.array(true_values["kmu_slope"]) * on_agreement}
    design = pd.read_csv(LOCUST_DESIGN)
    design["animal_id"] = pd.Categorical(np.arange(len(design)))
    df = design.loc[design.index.repeat(design["steps"])].reset_index(drop=True)
    x = animal_predictors(df).to_numpy()
    agreement = softplus(truth["kmu_intercept"] + x @ truth["kmu_slope"])
    kappa = np.exp(truth["kappa_intercept"] + x @ truth["kappa_slope"]
                   + truth["sigma"] * rng.normal(size=len(design)))
    direction = rng.vonmises(truth["mu"], agreement)
    if cell["steps"] == "independent":
        y = [correlated_headings(d, np.full((1, n), k), 0.0, rng)[0]
             for d, k, n in zip(direction, kappa, design["steps"])]
        df["y"] = wrap(np.concatenate(y))
    else:
        predictors = np.column_stack([np.ones(len(design)), design["t_density"], design["t_order"]])
        speed, damping = (np.exp(predictors @ turns[name]) for name in ("speed", "damping"))
        speed = speed * np.exp(turns["sd"] * rng.normal(size=len(design)))
        y = wandering_headings(direction, kappa, speed, damping, design["steps"].max(), rng)
        df["y"] = y[np.arange(y.shape[1]) < design["steps"].to_numpy()[:, None]]
    return df.assign(density=df["t_density"], order=df["t_order"]), truth


def locust_quantities(posterior, df):
    """The parameters by name, and the mean resultant length of the headings of a
    typical locust (``within``) and of the locusts' mean directions (``between``) at the
    lowest and highest order and the mean density, with their difference.
    ``posterior`` maps the names of :data:`LOCUST_TRUTH` to draws, slopes in the last axis."""
    from unwrap.vonmises import resultant_length_from_concentration

    out = {name: posterior[name] for name in ("mu", "sigma")}
    density = df["t_density"].mean()
    centre = np.array([density, df["t_order"].mean(), (df["t_density"] * df["t_order"]).mean()])
    for part, name, inverse_link in (("within", "kappa", np.exp), ("between", "kmu", softplus)):
        intercept, slope = posterior[f"{name}_intercept"], posterior[f"{name}_slope"]
        out[f"{name}_intercept"] = intercept
        out |= {f"{name}_{s}": slope[..., i] for i, s in enumerate(SLOPE_NAMES)}
        low, high = (resultant_length_from_concentration(inverse_link(
            intercept + slope @ (np.array([density, order, density * order]) - centre)))
            for order in (-1, 1))
        out |= {f"{part}_low": low, f"{part}_high": high, f"{part}_change": high - low}
    return out


def run_locust_directions(cell, seeds):
    """The model of the study, sampled with centred offsets: with a median of 34 headings
    per locust they are well known. On one dataset with a median of 40, 300 draws of one chain gave a lowest
    bulk ESS of 123 in 15 s, against 22 in 55 s with the parameterization of the study."""
    from locust_marching.direction_agreement import fitted_animals
    from locust_marching.models import direction_agreement_model
    from unwrap.autocorrelation import Steps, expected_vector, residual_autocorrelation

    df, truth = simulate_locust_directions(cell, np.random.default_rng(seeds[0]))
    idata, check = fit(direction_agreement_model(df, centred=True), seeds[1], ("mu",),
                       adaptation="diag")
    names = list(LOCUST_TRUTH)
    draws = {n: idata.posterior[n].stack(s=("chain", "draw")).transpose("s", ...).to_numpy()
             for n in names}
    true = {k: float(v) for k, v in locust_quantities(truth, df).items()}
    params = score_parameters(locust_quantities(draws, df), true, ("mu",))
    _, direction, kappa = fitted_animals(idata, df)
    keep = np.linspace(0, len(direction) - 1, 200).astype(int)
    expected = expected_vector(direction[keep], kappa[keep])[:, df["animal_id"].cat.codes]
    residual = residual_autocorrelation(df["y"].to_numpy(), expected,
                                        Steps(df["animal_id"].astype(str).to_numpy()), lags=range(1, 4))
    return {"truth": true, "fits": {"both": check}, "params": {"both": params}, "loo": {},
            "residual_autocorrelation": json.loads(pd.DataFrame(residual).to_json(orient="records"))}


# ----------------------------------------------------------------------
# The design
# ----------------------------------------------------------------------
#: Correlation of the normal series behind the simulated headings. In headings
#: with a concentration of 2 to 3, the correlation of successive residual
#: vectors is about 0.4, 0.6, 0.75 and 0.87 for 0.5, 0.7, 0.8 and 0.9. At the
#: step lengths of the examples it is 0.42 (zebras), 0.51 and 0.63 (locusts, order
#: and density and decision) and 0.75 (bats).
CORRELATIONS = [0.0, 0.5, 0.7, 0.8, 0.9]
#: One direction, with about the number of animals and steps, the differences between
#: animals and the correlation of the locust decision and the bat data.
LOCUST_LIKE = {"truth": "one direction", "kappa": 1.5, "rho": 0.7, "agreement": 2.0,
               "spread": 1.5, "n_ind": 51, "n_steps": 47}
BAT_LIKE = {"truth": "one direction", "kappa": 2.0, "rho": 0.8, "agreement": 6.0,
            "spread": 1.5, "n_ind": 67, "n_steps": 203}
#: The correlation measured in these datasets, around each animal's mean, is
#: 0.50 and 0.67, below the 0.63 and 0.75 of the data. With these values it is
#: 0.64 and 0.76.
LOCUST_CORRELATION, BAT_CORRELATION = 0.82, 0.86


def cells(**factors):
    """Every combination of the factors, as dictionaries."""
    names, out = list(factors), [{}]
    for name in names:
        out = [{**c, name: v} for c in out for v in factors[name]]
    return out


STUDIES = {
    "individual_directions": (run_individual_directions,
                              cells(truth=list(COVARIATE_MODELS), n_ind=[20, 60])),
    "few_individuals": (run_few_individuals,
                        cells(n_ind=[5, 10, 20, 40], agreement=[3.0, 30.0], effect=[True, False])),
    "two_directions": (run_two_directions,
                       cells(truth=["two directions"], separation=[60, 90, 120, 180],
                             weight=[0.5, 0.8])
                       + cells(truth=["one direction"], kappa=[TWO_KAPPA], rho=CORRELATIONS)
                       + [LOCUST_LIKE, {**LOCUST_LIKE, "rho": LOCUST_CORRELATION}]),
    "part_directed": (run_part_directed,
                      cells(truth=["part directed"], kappa=[1.0, 2.0, 4.0], weight=[0.3, 0.6, 0.9])
                      + cells(truth=["one direction"], kappa=[2.0], rho=CORRELATIONS)
                      + [BAT_LIKE, {**BAT_LIKE, "rho": BAT_CORRELATION}]),
    "correlated_steps": (run_correlated_steps, cells(rho=CORRELATIONS, effect=[True, False])),
    "locust_directions": (run_locust_directions,
                          cells(truth=list(COVARIATE_MODELS), steps=LOCUST_STEPS)),
}


def run_one(task):
    """Simulate, fit and score one dataset, and write its JSON file."""
    study, c, rep, out, attempt = task
    path = Path(out) / study / f"{study}_{c:02d}_{rep:03d}.json"
    if path.exists():
        return None
    run, design = STUDIES[study]
    entropy = [SEED, list(STUDIES).index(study), c, rep]
    seeds = [int(s) for s in np.random.SeedSequence(entropy).generate_state(10) % 2 ** 31]
    if attempt:  # the same data, with new seeds for the fits
        new = np.random.SeedSequence(entropy + [attempt]).generate_state(9) % 2 ** 31
        seeds[1:] = [int(s) for s in new]
    t0 = time.time()
    try:
        result = run(design[c], seeds)
    except Exception:
        error = path.with_suffix(".error")
        error.write_text(traceback.format_exc())
        return f"{path.stem}: ERROR, see {error}"
    result = {"study": study, "cell": design[c], "cell_index": c, "rep": rep,
              "attempt": attempt,
              "seconds": time.time() - t0,
              "draws": int(os.environ.get("SIM_DRAWS", DRAWS)), **result}
    partial = path.with_suffix(".partial")
    partial.write_text(json.dumps(result, default=float))
    partial.rename(path)
    return f"{path.stem}: {result['seconds']:.0f} s"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--study", choices=list(STUDIES), action="append",
                    help="only this study (may be repeated)")
    ap.add_argument("--cell", type=int, action="append", help="only this cell of the study")
    ap.add_argument("--reps", type=int, default=100)
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--workers", type=int, default=1, help="datasets fitted at a time")
    ap.add_argument("--draws", type=int, default=DRAWS, help="draws per chain")
    ap.add_argument("--out", type=Path)
    ap.add_argument("--refit", type=Path,
                    help="CSV of the datasets (study, cell, rep) to fit again with new seeds")
    ap.add_argument("--attempt", type=int, default=0,
                    help="1, 2, ... choose the new seeds of a refit; the data stay the same")
    ap.add_argument("--list", action="store_true", help="print the design and stop")
    a = ap.parse_args()
    if a.list:
        for study, (_, design) in STUDIES.items():
            print(study)
            for c, cell in enumerate(design):
                print(f"  {c:2d}  " + ", ".join(f"{k}={v}" for k, v in cell.items()))
        return
    if a.out is None:
        ap.error("--out is required")
    if (a.refit is None) != (a.attempt == 0):
        ap.error("--refit and --attempt go together")
    datasets = []
    if a.refit is not None:
        with a.refit.open() as f:
            datasets = [(d["study"], int(d["cell"]), int(d["rep"])) for d in csv.DictReader(f)]
    else:
        for study in a.study or STUDIES:
            n_cells = len(STUDIES[study][1])
            datasets += [(study, c, rep) for rep in range(a.start, a.start + a.reps)
                         for c in (a.cell or range(n_cells))]
    for study in {d[0] for d in datasets}:
        (a.out / study).mkdir(parents=True, exist_ok=True)
    tasks = [(*d, str(a.out), a.attempt) for d in datasets]
    # One thread per dataset: the four chains of a fit run one after the other.
    from multiprocessing import get_context

    os.environ.update({v: "1" for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                                        "MKL_NUM_THREADS", "NUMBA_NUM_THREADS", "SIM_CORES")})
    os.environ["SIM_DRAWS"] = str(a.draws)
    # A worker's memory grows by about 80 MB per dataset, so it is replaced after 20.
    # Not a ProcessPoolExecutor: with ``max_tasks_per_child`` it can hang when all
    # workers reach the limit together.
    with get_context("spawn").Pool(a.workers, maxtasksperchild=20) as pool:
        for message in pool.imap(run_one, tasks):
            if message:
                print(message, flush=True)


if __name__ == "__main__":
    main()
