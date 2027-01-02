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

The models (:data:`MODELS`) add one idea at a time:

* ``consensus``: the model above (3 in the study's sequence, after the two Bambi models);
* ``neighbors``: one cosine per neighbor, ``kappa_nbr mean_j cos(y[t] - neighbor_j[t])``, so
  neighbors that face different ways count less. The mean of their vectors is the neighbor
  direction times the neighbor alignment R, so this is ``consensus`` with ``kappa_nbr R``;
* ``predictors``: following also depends on the zebra's speed, the neighbors' speed and
  their distance, and persistence on the zebra's speed, each with an approach interaction.
  With a course, its strength depends on the zebra's speed too.

``_course`` adds the shared course, and ``_slopes`` a slope per zebra for every predictor.

Fits (:data:`FITS`), all to the same steps as ``previous_heading.py``, with the neighbors
during the step (``same``), in the last half second before it (``just_before``) or during
the previous step (``before``).

Answer: with the neighbors during the step or in the half second before it, zebras follow
their neighbors more closely after the approach in every model. In ``predictors_course``
the change in log following is 1.47 [1.29, 1.63] and 1.25 [0.99, 1.52]. With the neighbors
of the previous step it is not clear: 0.44 [-0.12, 1.06]. Most of the increase goes with the
zebras' speed. ``same_predictors_course`` predicts a held-out zebra better than the study's
full model by 1,212 ELPD (SE 129, 58 of 59 zebras), and the total effect of the approach is
nearly the same (+0.89 [0.65, 1.10] and +0.93 [0.68, 1.16]).

Recovery: a model without the shared course finds an increase in following in 5 of 5 data
sets that have none, only a course that the zebras of a flight share. The model with it
finds none. 8 of the 40 fits to simulated data failed a convergence gate (at most 6
divergences, R-hat 1.021), and the pattern is the same without them.

The fits to the observed steps have 4 x 2,000 draws, tune 2,000, target_accept 0.95 and seed
42: 0 divergences, max R-hat 1.0053, min bulk ESS 678 over all 30.

Stages::

    python notebooks/zebra_group_escape/checks/consensus.py recover --out DIR --scenario both --seed 1
    python notebooks/zebra_group_escape/checks/consensus.py fit --out DIR --name same_consensus
    python notebooks/zebra_group_escape/checks/consensus.py summarize --out DIR --name same_consensus
    python notebooks/zebra_group_escape/checks/consensus.py collect --out DIR [--results DIR]

``recover`` simulates headings from known coefficients (:data:`SCENARIOS`) along the
observed neighbor directions, and fits the models with and without the shared course.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import dataclass
from functools import partial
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


@dataclass(frozen=True)
class Spec:
    """What a consensus model has: the predictors of each part, whether each neighbor counts
    on its own, the shared course and a slope per zebra for the predictors."""
    nbr: tuple = ()
    own: tuple = ()
    each_neighbor: bool = False
    course: bool = False
    course_speed: bool = False
    slopes: bool = False

    def coefficients(self):
        """``[(part, term)]`` of the log concentrations, in a fixed order."""
        return [(part, term) for part in PARTS for t in [getattr(self, part)]
                for term in ("Intercept", "Approach", *t, *(f"Approach:{x}" for x in t))]

    def varies(self, term):
        """Whether a coefficient differs between zebras."""
        return term in ("Intercept", "Approach") or (self.slopes and ":" not in term)


NEIGHBOR_TERMS = ("SpeedZ", "NeighborSpeedZ", "DistanceZ")
MODELS = {"consensus": Spec(), "consensus_course": Spec(course=True),
          "neighbors": Spec(each_neighbor=True), "neighbors_course": Spec(each_neighbor=True, course=True),
          "predictors": Spec(NEIGHBOR_TERMS, ("SpeedZ",), True),
          "predictors_course": Spec(NEIGHBOR_TERMS, ("SpeedZ",), True, True, True),
          "predictors_course_slopes": Spec(NEIGHBOR_TERMS, ("SpeedZ",), True, True, True, True)}
#: name -> (steps of ``previous_heading.VERSIONS``, model)
FITS = {f"{timing}_{model}": (timing, model)
        for model in ("approach_only", *MODELS) for timing in ("same", "just_before", "before")}
#: The two log concentrations.
PARTS = {"nbr": "following", "own": "persistence"}
#: The coefficients of ``consensus``.
COEFFICIENTS = tuple(f"{part}_{term}" for part in PARTS for term in ("Intercept", "Approach"))
#: Prior SD of each coefficient and scale of its differences between zebras, those of the
#: study's intercept and approach effect.
PRIORS = {"Intercept": (np.log(2.0), 1.0, 2.0), "Approach": (0.0, 2.0, 1.0),
          "slope": (0.0, 1.0, 1.0)}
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


def column(df, term):
    """The values of a term (``"Intercept"``, a column, or an interaction) at each step."""
    out = np.ones(len(df))
    for name in () if term == "Intercept" else term.split(":"):
        out = out * df[name].to_numpy(float)
    return out


def neighbor_vector(df, spec):
    """The neighbor direction as a complex number, times the alignment if each neighbor counts."""
    return unit(df["GroupHeading"]) * (df["GroupAlignment"].to_numpy(float) if spec.each_neighbor else 1.0)


def build_model(df, spec=Spec()):
    """The consensus model ``spec`` on ``df``."""
    import pymc as pm
    import pytensor.tensor as pt

    zebra, tracks = pd.factorize(df["Track"].astype(str), sort=True)
    target = {"nbr": neighbor_vector(df, spec), "own": unit(df["PreviousHeading"])}
    coords = {"zebra": tracks}
    if spec.course:
        code, labels = course_code(df)
        coords.update(course=labels, axis=["cos", "sin"])
    with pm.Model(coords=coords) as model:
        eta = dict.fromkeys(PARTS, 0.0)
        for part, term in spec.coefficients():
            name = f"{part}_{term}"
            center, sd, between = PRIORS.get(term, PRIORS["slope"])
            value = pm.Normal(name, center, sd)
            if spec.varies(term):
                sigma = pm.HalfNormal(f"{name}_sd", between)
                z = pm.Normal(f"{name}_z", 0, 1, dims="zebra")
                value = pm.Deterministic(f"{name}_zebra", value + sigma * z, dims="zebra")[zebra]
            eta[part] = eta[part] + value * column(df, term)
        C = sum(pt.exp(eta[part]) * u.real for part, u in target.items())
        S = sum(pt.exp(eta[part]) * u.imag for part, u in target.items())
        if spec.course:
            c = pm.Normal("course_vector", 0, COURSE_SD, dims=("course", "axis"))
            size = pt.exp(pm.Normal("course_SpeedZ", 0, 1) * df["SpeedZ"].to_numpy(float)) if spec.course_speed else 1.0
            C, S = C + c[code, 0] * size, S + c[code, 1] * size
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


def zebra_coefficients(idata, spec):
    """``(draws, zebras, coefficients)`` of every zebra, and the zebras."""
    tracks = [str(t) for t in idata.posterior["zebra"].to_numpy()]
    b = [draws_of(idata, f"{p}_{t}_zebra") if spec.varies(t) else
         np.repeat(draws_of(idata, f"{p}_{t}")[:, None], len(tracks), 1) for p, t in spec.coefficients()]
    return np.stack(b, -1), tracks


def log_concentrations(b, df, spec):
    """``{part: log concentration}`` of each step, for ``b`` of ``(..., steps or 1, coefficients)``."""
    eta = dict.fromkeys(PARTS, 0.0)
    for k, (part, term) in enumerate(spec.coefficients()):
        eta[part] = eta[part] + b[..., k] * column(df, term)
    return eta


def resultant(b, df, spec=Spec(), course=0.0):
    """The vector V of each step as a complex number."""
    eta = log_concentrations(b, df, spec)
    return (np.exp(eta["nbr"]) * neighbor_vector(df, spec)
            + np.exp(eta["own"]) * unit(df["PreviousHeading"]) + course)


def course_of(idata, df, draws):
    """The shared course of each step, ``(draws, steps)``, or 0 without one."""
    if "course_vector" not in idata.posterior:
        return 0.0
    labels = [str(v) for v in idata.posterior["course"].to_numpy()]
    code, names = course_code(df)
    j = np.array([labels.index(n) for n in names])[code]
    c = draws_of(idata, "course_vector")[draws]
    c = c[:, j, 0] + 1j * c[:, j, 1]
    if "course_SpeedZ" in idata.posterior:
        c = c * np.exp(draws_of(idata, "course_SpeedZ")[draws][:, None] * df["SpeedZ"].to_numpy(float))
    return c


def step_parameters(idata, df, draws, spec):
    """``(draws, steps)`` mean direction and concentration of every step."""
    b, tracks = zebra_coefficients(idata, spec)
    j = np.array([tracks.index(t) for t in df["Track"].astype(str)])
    V = resultant(b[draws][:, j], df, spec, course_of(idata, df, draws))
    return np.angle(V), np.abs(V)


def population(idata, draws, spec):
    """``(draws, coefficients)`` means and SDs between zebras (0 for a shared coefficient)."""
    names = spec.coefficients()
    mean = np.stack([draws_of(idata, f"{p}_{t}")[draws] for p, t in names], -1)
    sd = np.stack([draws_of(idata, f"{p}_{t}_sd")[draws] if spec.varies(t) else np.zeros(len(mean))
                   for p, t in names], -1)
    return mean, sd


def population_coefficients(idata, draws, n, rng, spec):
    """Coefficients of ``n`` zebras drawn from the population for each draw."""
    mean, sd = population(idata, draws, spec)
    return mean[:, None] + sd[:, None] * rng.standard_normal((len(mean), n, mean.shape[1]))


def new_zebra_parameters(idata, df, draws, seed, spec):
    """:func:`step_parameters` for zebras drawn from the population."""
    zebra, tracks = pd.factorize(df["Track"].astype(str))
    b = population_coefficients(idata, draws, len(tracks), np.random.default_rng(seed), spec)
    V = resultant(b[:, zebra], df, spec, course_of(idata, df, draws))
    return np.angle(V), np.abs(V)


def summary_rows(draws, prob=SUMMARY_HDI_PROB):
    """Mean, HDI and probability of a positive value of each entry of ``{quantity: draws}``."""
    return pd.DataFrame([{"quantity": name, "mean": float(v.mean()),
                          **dict(zip(("lo", "hi"), linear_hdi(v, prob))),
                          "probability_above_0": float((v > 0).mean())} for name, v in draws.items()])


def coefficient_table(idata, spec=Spec()):
    """The population coefficients (log scale) and their SDs between zebras, and the length
    of the shared courses (at the average speed)."""
    d = {f"{p}_{t}": draws_of(idata, f"{p}_{t}") for p, t in spec.coefficients()}
    d.update({f"{p}_{t}_sd": draws_of(idata, f"{p}_{t}_sd") for p, t in spec.coefficients() if spec.varies(t)})
    if spec.course:
        c = draws_of(idata, "course_vector")
        for k, label in enumerate(idata.posterior["course"].to_numpy()):
            d[f"course length, {label}"] = np.hypot(c[:, k, 0], c[:, k, 1])
        if spec.course_speed:
            d["course_SpeedZ"] = draws_of(idata, "course_SpeedZ")
    return summary_rows(d)


def mediators_of(spec):
    """The factors of the approach effect besides the approach itself, and their columns."""
    out = {}
    if spec.nbr:
        out.update({"Speed": ["SpeedZ", "NeighborSpeedZ"], "Neighbor distance": ["DistanceZ"]})
    if spec.each_neighbor:
        out["Neighbor alignment"] = ["GroupAlignment"]
    out[OWN] = ["OwnRel"]
    if spec.course:
        out[COURSE] = ["course_step"]
    return out


OWN, COURSE = "Own previous heading", "Shared course"


def approach_effect(idata, df, spec=Spec(), *, n_draws=400, n_pairs=800, n_individuals=8,
                    prob=SUMMARY_HDI_PROB, seed=0):
    """The approach effect on the density at the neighbor direction, and its split.

    The split is that of the study (:func:`unwrap.mediation.split_effect`) for zebras
    drawn from the population. ``Direct`` is the change in both concentrations that the
    predictors do not explain. The approach also changes where a zebra was heading before the step
    and the course that its flight shares, and neither is following, so both are factors.
    ``Without own heading and course`` is the effect with both as before the approach."""
    from unwrap.mediation import split_effect
    from zebra_group_escape.step_terms import window_density

    rng = np.random.default_rng(seed)
    total = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    draws = rng.choice(total, min(n_draws, total), replace=False)
    b = population_coefficients(idata, draws, n_individuals, rng, spec)[:, :, None]
    # every step's course relative to its neighbor direction; course_step is its row
    steps = df.reset_index(drop=True).assign(course_step=np.arange(len(df)))
    course = course_of(idata, df, draws) * unit(-df["GroupHeading"]) if spec.course else None

    def response(table):
        table = table.assign(GroupHeading=0.0, PreviousHeading=table["OwnRel"])
        c = course[:, None, table["course_step"].to_numpy(int)] if spec.course else 0.0
        V = resultant(b, table, spec, c)
        return window_density(np.angle(V), np.abs(V)).mean((1, 2))

    mediators = mediators_of(spec)
    columns = [c for cs in mediators.values() for c in cs]
    split = split_effect(response, steps[["Approach", *columns]], "Approach", mediators, n_pairs=n_pairs, seed=rng)
    everything = frozenset(split.contributions)
    rows = {**split.contributions, "Total": split.total, "Before the approach": split.control,
            "After the approach": split.treated,
            "Without own heading": split.responses[everything - {OWN}] - split.control,
            "Without own heading and course": split.responses[everything - {OWN, COURSE}] - split.control}
    return summary_rows(rows, prob)


def weight_effect(idata, df, spec=Spec(), *, n_draws=1000, n_pairs=800, prob=SUMMARY_HDI_PROB, seed=0):
    """The approach effect on each concentration, on the log scale, and its split.

    For the average zebra and the predictors of the steps of each period. ``kappa before``
    and ``kappa after`` are the geometric means over those steps."""
    from unwrap.mediation import split_effect

    total = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    draws = np.linspace(0, total - 1, min(n_draws, total)).astype(int)
    b, tables = population(idata, draws, spec)[0][:, None], []
    for part, name in PARTS.items():
        terms = getattr(spec, part)
        mediators = {k: [c for c in v if c in terms] for k, v in mediators_of(spec).items()}
        mediators = {k: v for k, v in mediators.items() if v}

        def response(table, part=part):
            full = table.reindex(columns=["Approach", *NEIGHBOR_TERMS], fill_value=0.0)
            return np.broadcast_to(log_concentrations(b, full, spec)[part], (len(b), len(table))).mean(-1)

        if mediators:
            split = split_effect(response, df[["Approach", *terms]], "Approach", mediators,
                                 n_pairs=n_pairs, seed=seed)
            parts, before, after = split.contributions, split.control, split.treated
        else:
            before, after = (response(pd.DataFrame({"Approach": [a]})) for a in (0.0, 1.0))
            parts = {"Direct": after - before}
        rows = {**parts, "Total": after - before, "kappa before": np.exp(before), "kappa after": np.exp(after)}
        tables.append(summary_rows(rows, prob).assign(part=name))
    return pd.concat(tables, ignore_index=True)


def held_out_log_lik(idata, df, draws, spec=Spec(), n_points=1024, seed=1):
    """Log likelihood of each zebra's headings as a zebra that was left out, (draws, zebras).

    The offsets of the coefficients that differ between zebras, standardized by their SDs,
    are integrated out by importance sampling in every posterior draw. Fisher scoring finds
    the mode of their posterior given the draw, and the points are quasi-random, from a
    multivariate Student t around the mode. Points shared by all draws would miss the draws
    with a small SD. Runs in JAX (double precision)."""
    import jax
    import jax.numpy as jnp
    from jax.scipy.special import i0e, i1e
    from scipy.special import gammaln
    from scipy.stats import chi2, norm, qmc
    from unwrap.integrals.adaptive.jax import enable_x64

    b, tracks = zebra_coefficients(idata, spec)
    mean, sd = population(idata, draws, spec)
    vary = np.flatnonzero([spec.varies(t) for _, t in spec.coefficients()])
    is_nbr = np.array([p == "nbr" for p, _ in spec.coefficients()])
    course = np.broadcast_to(course_of(idata, df, draws), (len(mean), len(df)))
    zebra, d, dof, wide = df["Track"].astype(str).to_numpy(), vary.size, 5, 1.3
    u = np.clip(qmc.Sobol(d + 1, seed=seed).random(n_points), 1e-10, 1 - 1e-10)
    t = norm.ppf(u[:, :d]) / np.sqrt(chi2.ppf(u[:, d:], dof) / dof)
    log_t = (gammaln((dof + d) / 2) - gammaln(dof / 2) - 0.5 * d * np.log(dof * np.pi)
             - 0.5 * (dof + d) * np.log1p((t**2).sum(-1) / dof))

    @jax.jit
    def zebra_log_lik(X, nbr, own, y, mean, sd, course, start):
        def one(args):
            m, s, c, z = args
            design = X[:, vary] * s[vary]

            def parts(z):  # the two terms of V: (..., steps)
                eta = (X * is_nbr) @ m + z @ (design * is_nbr[vary]).T, (X * ~is_nbr) @ m + z @ (design * ~is_nbr[vary]).T
                return jnp.exp(eta[0]) * nbr, jnp.exp(eta[1]) * own

            def log_post(z):
                V = sum(parts(z)) + c
                k = jnp.abs(V)
                return ((V * jnp.exp(-1j * y)).real - k - jnp.log(2 * jnp.pi * i0e(k))).sum(-1) - 0.5 * (z**2).sum(-1)

            def scoring(z):
                """Gradient of ``log_post`` and its expected curvature (positive definite)."""
                n, o = parts(z)
                V = n + o + c
                k = jnp.maximum(jnp.abs(V), 1e-9)
                J = n[:, None] * design * is_nbr[vary] + o[:, None] * design * ~is_nbr[vary]
                R, e = i1e(k) / i0e(k), V / k
                grad = (J * jnp.conj(jnp.exp(1j * y) - R * e)[:, None]).real.sum(0) - z
                along, across = (J * jnp.conj(e)[:, None]).real, (J * jnp.conj(e)[:, None]).imag
                H = (along.T * (1 - R / k - R**2)) @ along + (across.T * (R / k)) @ across + jnp.eye(d)
                return grad, H

            def step(z, _):
                grad, H = scoring(z)
                move = jnp.linalg.solve(H, grad)
                tries = z + jnp.array([1.0, 0.5, 0.2, 0.05, 0.0])[:, None] * move
                return tries[jnp.nanargmax(log_post(tries))], None

            z, _ = jax.lax.scan(step, z, None, length=20)
            # points z + t L', with L L' = wide * inverse curvature
            A = jnp.linalg.cholesky(scoring(z)[1])
            points = z + jnp.sqrt(wide) * jax.scipy.linalg.solve_triangular(A.T, t.T, lower=False).T
            log_q = log_t + jnp.log(jnp.diag(A)).sum() - 0.5 * d * jnp.log(wide)
            log_w = log_post(points) - 0.5 * d * jnp.log(2 * jnp.pi) - log_q
            total = jax.scipy.special.logsumexp(log_w)
            size = jnp.exp(2 * total - jax.scipy.special.logsumexp(2 * log_w)) / n_points
            return total - jnp.log(n_points), size
        return jax.lax.map(one, (mean, sd, course, start))

    X = np.column_stack([column(df, t) for _, t in spec.coefficients()])
    nbr, own = neighbor_vector(df, spec), unit(df["PreviousHeading"])
    y, out, size = df["Heading"].to_numpy(float), *np.empty((2, len(mean), len(tracks)))
    with enable_x64(True):
        for i, track in enumerate(tracks):
            r = np.flatnonzero(zebra == track)
            start = (b[draws, i][:, vary] - mean[:, vary]) / sd[:, vary]
            out[:, i], size[:, i] = zebra_log_lik(X[r], nbr[r], own[r], y[r], mean, sd, course[:, r], start)
    print(f"importance sampling: effective share of the points, lowest {size.min():.2f}, median {np.median(size):.2f}")
    return out, tracks


def group_loo(idata, df, spec=Spec(), n_points=1024, n_draws=1000):
    """Leave-one-zebra-out ELPD and Pareto k of every zebra."""
    from unwrap.loo import psis_group_loo

    chains, n = (idata.posterior.sizes[k] for k in ("chain", "draw"))
    kept = np.arange(0, n, max(1, n * chains // n_draws))
    draws = (np.arange(chains)[:, None] * n + kept).ravel()
    log_lik, tracks = held_out_log_lik(idata, df, draws, spec, n_points)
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
        idata = sample(build_model(simulated, Spec(course=course)), random_seed=seed,
                       **{**RECOVERY_SAMPLING, **(sampling or {})})
        table = coefficient_table(idata, Spec(course=course)).set_index("quantity").loc[list(COEFFICIENTS)].reset_index()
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
        idata = sample(build_model(df, MODELS[kind]), **settings)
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
        spec = MODELS[kind]
        tables = {"parameters": coefficient_table(idata, spec), "weights": weight_effect(idata, df, spec),
                  "effect": approach_effect(idata, df, spec),
                  "correlation": previous_heading.left_over_correlation(
                      idata, df, parameters_of=partial(step_parameters, spec=spec)),
                  "checks": previous_heading.predictive_checks(
                      idata, df, parameters_of=partial(new_zebra_parameters, spec=spec))}
        loio = None
    for key, table in tables.items():
        table.to_csv(out / f"{key}_{name}.csv", index=False)
        print(f"\n{name}: {key}\n{table.round(3).to_string()}")
    if loio is None:
        score(out, name, df)
    else:
        loio.to_csv(out / f"loio_{name}.csv")


def score(out, name, df):
    """Write the leave-one-zebra-out scores of a consensus fit."""
    loio = group_loo(previous_heading.load_fit(out, name), df, MODELS[FITS[name][1]])
    loio.to_csv(Path(out) / f"loio_{name}.csv")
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


#: Summaries of the fits, each one file per fit in a working folder and one table in the results.
SUMMARIES = ("parameters", "weights", "effect", "disagreement", "correlation", "checks", "loio")


def merge(out, results):
    """Put the files of the working folder ``out`` into one table per summary in ``results``,
    with the fit in the first column. The rows are copied as text, so no digit changes."""
    out, results = Path(out), Path(results)
    results.mkdir(parents=True, exist_ok=True)
    names = (*previous_heading.VERSIONS, *FITS)
    for summary in SUMMARIES:
        tables = [(n, pd.read_csv(out / f"{summary}_{n}.csv", dtype=str, keep_default_na=False))
                  for n in names if (out / f"{summary}_{n}.csv").exists()]
        for n, table in tables:
            table.rename(columns={"parameter": "quantity", "factor": "quantity"}, inplace=True)
            table.insert(0, "fit", n)
        pd.concat([t for _, t in tables]).to_csv(results / f"{summary}.csv", index=False)
    gates = [{"fit": n, **json.loads((out / f"gate_{n}.json").read_text())}
             for n in names if (out / f"gate_{n}.json").exists()]
    pd.DataFrame(gates).drop(columns=["name", "version"], errors="ignore").to_csv(results / "gates.csv", index=False)
    for name in ("comparison_all.csv", "recovery.csv", "recovery_summary.csv"):
        (results / name.replace("_all", "")).write_bytes((out / name).read_bytes())


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("stage", choices=("recover", "fit", "summarize", "score", "collect"))
    p.add_argument("--out", required=True)
    p.add_argument("--results", default=None, help="with collect: folder for the merged tables")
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
        if a.results:
            merge(a.out, a.results)
        return
    df = step_table("same" if a.stage == "recover" else FITS[a.name][0], data_root=a.data_root)
    if a.stage == "recover":
        recover(a.out, df, a.scenario, a.seed, short)
    elif a.stage == "fit":
        fit(a.out, a.name, df, short)
    elif a.stage == "score":
        score(a.out, a.name, df)
    else:
        summarize(a.out, a.name, df)


if __name__ == "__main__":
    main()
