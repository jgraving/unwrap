"""The models of the zebras' headings: what does the heading of each step depend on?

Up to three directions attract the heading of a step: the direction of the neighbors, the
zebra's own heading on its previous step, and the group mean direction, which the model
estimates for each flight before and after the approach. Each has a concentration::

    log p(Heading) = kappa_neighbor * cos(Heading - NeighborDirection)
                   + kappa_previous * cos(Heading - PreviousHeading)
                   + kappa_group * cos(Heading - group mean direction) + constant

A sum of cosines is one cosine, so the heading is von Mises. Its mean direction and its
concentration are the direction and the length of the sum of three vectors, one for each
direction, whose lengths are the three concentrations. When the directions disagree, the sum
is shorter and the heading varies more. This is the consensus model of Rivest et al. (2016,
JRSS C) and the directional part of the random walk of Nicosia et al. (2017, CSDA).

A :class:`HeadingModel` has one formula for each concentration. :data:`MODELS` are the models
that the study compares, from simple to complex. The simplest, ``Approach only``, is the
marginal von Mises model of :mod:`before_after`: each zebra has its own mean direction around
the group mean direction. In the others, the previous heading and then the neighbor direction
replace the zebra's own mean direction. All are sampled with 4 x 2,000 draws, tune 2,000,
target_accept 0.95 and seed 42::

    python notebooks/zebra_group_escape/consensus.py --out DIR [--only NAME ...]
"""
from __future__ import annotations

import argparse
import re
import sys
from dataclasses import dataclass, replace
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from formulae import design_matrices

from unwrap import pinned

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from zebra_group_escape import before_after, data
from zebra_group_escape.before_after import SAMPLING  # the settings of every fit

SEED = 42

#: The concentrations that have coefficients, and the priors of the coefficients on the log
#: scale: mean, SD, and the scale of the differences between individuals.
CONCENTRATIONS = ("kappa_neighbor", "kappa_previous")
PRIORS = {"Intercept": (np.log(2.0), 1.0, 2.0), "Approach": (0.0, 2.0, 1.0), "slope": (0.0, 1.0, 1.0)}
#: Prior SD of the two components of the group vector, and of its slope for speed.
GROUP_VECTOR_SD, GROUP_SLOPE_SD = 3.0, 1.0
#: The predictors: the approach (0 before, 1 after), and the standardized logarithms of the
#: speed of the focal individual, the speed of its neighbors and their distance, and the
#: standardized alignment of the neighbors (:func:`data.alignment_predictor`).
PREDICTORS = ("Approach", "FocalSpeed", "NeighborAlignment", "NeighborSpeed", "NeighborDistance")


@dataclass(frozen=True)
class HeadingModel:
    """What the heading of a step depends on: one formula for each log concentration.

    ``None`` leaves a direction out. ``(Approach | Individual)`` means that the intercept and the
    change with the approach differ between individuals. ``Flight:Approach`` is one value for each
    flight before and after the approach."""
    kappa_neighbor: str | None = None
    kappa_previous: str | None = None
    kappa_group: str | None = "Flight:Approach"

    def terms(self, name):
        """The terms of ``kappa_neighbor`` or ``kappa_previous``, and those that differ
        between individuals."""
        formula = getattr(self, name)
        return ([], []) if formula is None else terms_of(formula)

    def coefficients(self):
        """``[(concentration, term)]`` of ``kappa_neighbor`` and ``kappa_previous``."""
        return [(name, term) for name in CONCENTRATIONS for term in self.terms(name)[0]]

    def differs(self, name, term):
        """Whether a coefficient differs between individuals."""
        return term in self.terms(name)[1]

    def predictors(self, name):
        """The predictors of a concentration besides the approach."""
        return [t for t in self.terms(name)[0] if t not in ("Intercept", "Approach") and ":" not in t]

    @property
    def group_speed(self):
        """Whether ``kappa_group`` depends on the speed of the focal individual."""
        return self.kappa_group is not None and "FocalSpeed" in self.kappa_group

    def prior(self, term):
        """Prior mean and SD of a coefficient, and the scale of its differences between individuals."""
        return PRIORS.get(term, PRIORS["slope"])

    def concentration(self, eta, lib=np):
        """A concentration from its linear predictor, in NumPy, JAX or PyTensor (``lib``)."""
        return lib.exp(eta)

    def concentration_slope(self, eta, lib=np):
        """Derivative of :meth:`concentration`."""
        return lib.exp(eta)


@lru_cache
def terms_of(formula):
    """``(terms, terms that differ between individuals)`` of a formula."""
    names = sorted(set(re.findall(r"[A-Za-z]+", formula)) - {"Individual"})
    example = pd.DataFrame({v: np.arange(4.0) ** (i + 1) for i, v in enumerate(names)})
    design = design_matrices(formula, example.assign(Individual=list("aabb")))
    between = [name.split("|")[0] for name in design.group.terms] if design.group else []
    return list(design.common.as_dataframe().columns), ["Intercept" if t == "1" else t for t in between]


#: The full model.
FULL_MODEL = HeadingModel(
    kappa_neighbor="Approach * (FocalSpeed + NeighborAlignment + NeighborSpeed + NeighborDistance)"
                   " + (Approach | Individual)",
    kappa_previous="Approach * FocalSpeed + (Approach | Individual)",
    kappa_group="Flight:Approach + FocalSpeed")

#: The models of the study, from simple to complex. Each adds one feature to the one before it.
MODELS = {
    "Approach only": None,  # the marginal von Mises model of before_after.py
    "+ previous heading": HeadingModel(
        kappa_previous="Approach + (Approach | Individual)",
        kappa_group="Flight:Approach"),
    "+ focal speed": HeadingModel(
        kappa_previous="Approach * FocalSpeed + (Approach | Individual)",
        kappa_group="Flight:Approach + FocalSpeed"),
    "+ neighbor direction": HeadingModel(
        kappa_neighbor="Approach * FocalSpeed + (Approach | Individual)",
        kappa_previous="Approach * FocalSpeed + (Approach | Individual)",
        kappa_group="Flight:Approach + FocalSpeed"),
    "+ neighbor alignment": HeadingModel(
        kappa_neighbor="Approach * (FocalSpeed + NeighborAlignment) + (Approach | Individual)",
        kappa_previous="Approach * FocalSpeed + (Approach | Individual)",
        kappa_group="Flight:Approach + FocalSpeed"),
    "+ neighbor speed": HeadingModel(
        kappa_neighbor="Approach * (FocalSpeed + NeighborAlignment + NeighborSpeed) + (Approach | Individual)",
        kappa_previous="Approach * FocalSpeed + (Approach | Individual)",
        kappa_group="Flight:Approach + FocalSpeed"),
    "+ neighbor distance": FULL_MODEL}
#: The name of the full model in the comparison.
FULL = "+ neighbor distance"

#: The full model without one feature, in every concentration that the feature enters. The
#: alignment, speed and distance of the neighbors act through the neighbor direction, so they
#: are left out with it.
WITHOUT = {
    "Without previous heading": replace(FULL_MODEL, kappa_previous=None),
    "Without focal speed": HeadingModel(
        kappa_neighbor="Approach * (NeighborAlignment + NeighborSpeed + NeighborDistance)"
                       " + (Approach | Individual)",
        kappa_previous="Approach + (Approach | Individual)",
        kappa_group="Flight:Approach"),
    "Without neighbor direction": MODELS["+ focal speed"],
    "Without neighbor alignment": replace(
        FULL_MODEL, kappa_neighbor="Approach * (FocalSpeed + NeighborSpeed + NeighborDistance)"
                                   " + (Approach | Individual)"),
    "Without neighbor speed": replace(
        FULL_MODEL, kappa_neighbor="Approach * (FocalSpeed + NeighborAlignment + NeighborDistance)"
                                   " + (Approach | Individual)"),
    "Without neighbor distance": MODELS["+ neighbor speed"],
    "Without group mean direction": replace(FULL_MODEL, kappa_group=None)}


def unit(angle):
    """A direction as a complex number of length 1."""
    return np.exp(1j * np.asarray(angle, float))


def flight_approach(df):
    """The flight of each step, before or after the approach, as a number, and the labels."""
    return pd.factorize(df["Flight"].astype(str) + ", " + df["Approach"].astype(str), sort=True)


def column(df, term):
    """The values of a term (``"Intercept"``, a column, or an interaction) at each step."""
    out = np.ones(len(df))
    for name in () if term == "Intercept" else term.split(":"):
        out = out * df[name].to_numpy(float)
    return out


def build_model(df, model=FULL_MODEL):
    """The PyMC model of the headings of the steps ``df``."""
    import pymc as pm
    import pytensor.tensor as pt

    individual, individuals = pd.factorize(df["Individual"].astype(str), sort=True)
    group, groups = flight_approach(df)

    def concentration(name):
        """``kappa_neighbor`` or ``kappa_previous`` at every step, from its formula."""
        terms, differ_between_individuals = model.terms(name)
        eta = 0.0
        for term in terms:
            mean, sd, sd_between = model.prior(term)
            coefficient = pm.Normal(f"{name}_{term}", mean, sd)
            if term in differ_between_individuals:
                between = pm.HalfNormal(f"{name}_{term}_sd", sd_between)
                z = pm.Normal(f"{name}_{term}_z", 0, 1, dims="individual")
                coefficient = pm.Deterministic(f"{name}_{term}_individual", coefficient + between * z,
                                               dims="individual")[individual]
            eta = eta + coefficient * column(df, term)
        return model.concentration(eta, pt)

    with pm.Model(coords={"individual": individuals, "flight_approach": groups,
                          "component": ["cos", "sin"]}) as pymc_model:
        # Each direction is a vector with the length of its concentration. V is their sum.
        V_cos = V_sin = 0.0

        if model.kappa_neighbor is not None:
            kappa_neighbor = concentration("kappa_neighbor")
            direction = df["NeighborDirection"].to_numpy(float)
            V_cos = V_cos + kappa_neighbor * np.cos(direction)
            V_sin = V_sin + kappa_neighbor * np.sin(direction)

        if model.kappa_previous is not None:
            kappa_previous = concentration("kappa_previous")
            direction = df["PreviousHeading"].to_numpy(float)
            V_cos = V_cos + kappa_previous * np.cos(direction)
            V_sin = V_sin + kappa_previous * np.sin(direction)

        if model.kappa_group is not None:
            # The direction of this vector is the group mean direction, and its length is
            # kappa_group at the average speed. Both are estimated.
            group_vector = pm.Normal("group_vector", 0, GROUP_VECTOR_SD,
                                     dims=("flight_approach", "component"))[group]
            if model.group_speed:
                slope = pm.Normal("kappa_group_FocalSpeed", 0, GROUP_SLOPE_SD)
                group_vector = group_vector * pt.exp(slope * df["FocalSpeed"].to_numpy(float))[:, None]
            V_cos, V_sin = V_cos + group_vector[:, 0], V_sin + group_vector[:, 1]

        # The mean direction of the heading is the direction of V, and its concentration the length.
        pm.VonMises("Heading", mu=pt.arctan2(V_sin, V_cos), kappa=pt.sqrt(V_cos**2 + V_sin**2 + 1e-12),
                    observed=df["Heading"].to_numpy(float))
    return pymc_model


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


def individual_coefficients(idata, model):
    """``(draws, individuals, coefficients)``, and the individuals."""
    individuals = [str(t) for t in idata.posterior["individual"].to_numpy()]
    b = [draws_of(idata, f"{name}_{term}_individual") if model.differs(name, term) else
         np.repeat(draws_of(idata, f"{name}_{term}")[:, None], len(individuals), 1)
         for name, term in model.coefficients()]
    return np.stack(b, -1), individuals


def linear_predictors(b, df, model):
    """``{concentration: linear predictor}`` of each step, for ``b`` of ``(..., steps or 1,
    coefficients)``."""
    eta = dict.fromkeys(CONCENTRATIONS, 0.0)
    for k, (name, term) in enumerate(model.coefficients()):
        eta[name] = eta[name] + b[..., k] * column(df, term)
    return eta


def neighbor_vector(df, model):
    """The neighbor direction as a complex number (0 in a model without it)."""
    return unit(df["NeighborDirection"]) * (model.kappa_neighbor is not None)


def previous_vector(df, model):
    """The previous heading as a complex number (0 in a model without it)."""
    return unit(df["PreviousHeading"]) * (model.kappa_previous is not None)


def sum_of_vectors(b, df, model=FULL_MODEL, group_vector=0.0):
    """The vector V of each step as a complex number: its angle is the mean direction of the
    heading, and its length the concentration."""
    eta = linear_predictors(b, df, model)
    return (model.concentration(eta["kappa_neighbor"]) * neighbor_vector(df, model)
            + model.concentration(eta["kappa_previous"]) * previous_vector(df, model) + group_vector)


def group_vector_of(idata, df, draws):
    """The vector of the group mean direction with the length ``kappa_group`` at every step,
    as a complex number, ``(draws, steps)`` (0 in a model without it)."""
    if "group_vector" not in idata.posterior:
        return 0.0
    labels = [str(v) for v in idata.posterior["flight_approach"].to_numpy()]
    code, names = flight_approach(df)
    at = np.array([labels.index(n) for n in names])[code]
    v = draws_of(idata, "group_vector")[draws]
    v = v[:, at, 0] + 1j * v[:, at, 1]
    if "kappa_group_FocalSpeed" in idata.posterior:
        v = v * np.exp(draws_of(idata, "kappa_group_FocalSpeed")[draws][:, None] * df["FocalSpeed"].to_numpy(float))
    return v


def step_parameters(idata, df, draws, model):
    """``(draws, steps)`` mean direction and concentration of every step."""
    b, individuals = individual_coefficients(idata, model)
    at = np.array([individuals.index(t) for t in df["Individual"].astype(str)])
    V = sum_of_vectors(b[draws][:, at], df, model, group_vector_of(idata, df, draws))
    return np.angle(V), np.abs(V)


def population(idata, draws, model):
    """``(draws, coefficients)`` means and SDs between individuals (0 for a shared coefficient)."""
    names = model.coefficients()
    mean = np.stack([draws_of(idata, f"{name}_{term}")[draws] for name, term in names], -1)
    sd = np.stack([draws_of(idata, f"{name}_{term}_sd")[draws] if model.differs(name, term)
                   else np.zeros(len(mean)) for name, term in names], -1)
    return mean, sd


def population_coefficients(idata, draws, n, rng, model):
    """Coefficients of ``n`` individuals drawn from the population for each draw."""
    mean, sd = population(idata, draws, model)
    return mean[:, None] + sd[:, None] * rng.standard_normal((len(mean), n, mean.shape[1]))


def new_individual_parameters(idata, df, draws, seed, model):
    """:func:`step_parameters` for individuals drawn from the population."""
    at, individuals = pd.factorize(df["Individual"].astype(str))
    b = population_coefficients(idata, draws, len(individuals), np.random.default_rng(seed), model)
    V = sum_of_vectors(b[:, at], df, model, group_vector_of(idata, df, draws))
    return np.angle(V), np.abs(V)


def held_out_log_lik(idata, df, draws, model=FULL_MODEL, n_points=1024, seed=1):
    """Log likelihood of the headings of each individual that was left out, (draws, individuals).

    The offsets of the coefficients that differ between individuals, standardized by their SDs,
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

    b, individuals = individual_coefficients(idata, model)
    mean, sd = population(idata, draws, model)
    vary = np.flatnonzero([model.differs(*c) for c in model.coefficients()])
    is_neighbor = np.array([name == "kappa_neighbor" for name, _ in model.coefficients()])
    group = np.broadcast_to(group_vector_of(idata, df, draws), (len(mean), len(df)))
    individual, d, dof, wide = df["Individual"].astype(str).to_numpy(), vary.size, 5, 1.3
    u = np.clip(qmc.Sobol(d + 1, seed=seed).random(n_points), 1e-10, 1 - 1e-10)
    t = norm.ppf(u[:, :d]) / np.sqrt(chi2.ppf(u[:, d:], dof) / dof)
    log_t = (gammaln((dof + d) / 2) - gammaln(dof / 2) - 0.5 * d * np.log(dof * np.pi)
             - 0.5 * (dof + d) * np.log1p((t**2).sum(-1) / dof))

    @jax.jit
    def individual_log_lik(X, neighbor, previous, y, mean, sd, group, start):
        def one(args):
            m, s, g, z = args
            design = X[:, vary] * s[vary]

            def vectors(z, value=model.concentration):  # the two vectors with coefficients: (..., steps)
                eta = (X * is_neighbor) @ m + z @ (design * is_neighbor[vary]).T, (X * ~is_neighbor) @ m + z @ (design * ~is_neighbor[vary]).T
                return value(eta[0], jnp) * neighbor, value(eta[1], jnp) * previous

            def log_post(z):
                V = sum(vectors(z)) + g
                k = jnp.abs(V)
                return ((V * jnp.exp(-1j * y)).real - k - jnp.log(2 * jnp.pi * i0e(k))).sum(-1) - 0.5 * (z**2).sum(-1)

            def scoring(z):
                """Gradient of ``log_post`` and its expected curvature (positive definite)."""
                n, p = vectors(z)
                V = n + p + g
                k = jnp.maximum(jnp.abs(V), 1e-9)
                dn, dp = vectors(z, model.concentration_slope)
                J = dn[:, None] * design * is_neighbor[vary] + dp[:, None] * design * ~is_neighbor[vary]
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
        return jax.lax.map(one, (mean, sd, group, start))

    X = np.column_stack([column(df, t) for _, t in model.coefficients()])
    neighbor, previous = neighbor_vector(df, model), previous_vector(df, model)
    y, out, size = df["Heading"].to_numpy(float), *np.empty((2, len(mean), len(individuals)))
    with enable_x64(True):
        for i, name in enumerate(individuals):
            r = np.flatnonzero(individual == name)
            start = (b[draws, i][:, vary] - mean[:, vary]) / sd[:, vary]
            out[:, i], size[:, i] = individual_log_lik(
                X[r], neighbor[r], previous[r], y[r], mean, sd, group[:, r], start)
    print(f"importance sampling: effective share of the points, lowest {size.min():.2f}, median {np.median(size):.2f}")
    return out, individuals


def group_loo(idata, df, model=FULL_MODEL, n_points=1024, n_draws=1000):
    """Leave-one-individual-out ELPD and Pareto k of every individual."""
    from unwrap.loo import psis_group_loo

    chains, n = (idata.posterior.sizes[k] for k in ("chain", "draw"))
    kept = np.arange(0, n, max(1, n * chains // n_draws))
    draws = (np.arange(chains)[:, None] * n + kept).ravel()
    log_lik, individuals = held_out_log_lik(idata, df, draws, model, n_points)
    res = psis_group_loo(log_lik.reshape(chains, kept.size, -1), individuals)
    return pd.DataFrame({"elpd_i": np.asarray(res.elpd_i, float), "pareto_k": np.asarray(res.pareto_k, float)},
                        index=pd.Index(np.asarray(res.groups).astype(str), name="Individual"))


# --- the study's fits ------------------------------------------------------

#: The file of the fit of each model, ``fit_cache/zebra_consensus_<file>.nc`` in unwrap-fits.
FIT_FILES = {"Approach only": "same_marginal",
             "+ previous heading": "same_persistence_course",
             "+ focal speed": "same_persistence_speed_course",
             "+ neighbor direction": "same_following_speed_course",
             "+ neighbor alignment": "same_with_alignment",
             "+ neighbor speed": "same_with_neighbor_speed",
             "+ neighbor distance": "same_full"}
#: unwrap-fits commit of the fits, and the SHA-256 of each file.
PIN_REVISION = "433675108bb98749aa2504fee2a44df544ebcc19"
PIN_SHA256 = {
    "fit_cache/zebra_consensus_same_marginal.nc":
        "9d0f93bf5506800d5cb133090b0141df2936325f8f497d68544324e428c2289b",
    "fit_cache/zebra_consensus_same_persistence_course.nc":
        "f42af508a99f94dcc3a1d19c6cff44d570cb4300dd6edf280af3824fc9c984bc",
    "fit_cache/zebra_consensus_same_persistence_speed_course.nc":
        "954ea4c3934356fd1d9a45913410492277011dc2086fb6f76e9c4922852169fd",
    "fit_cache/zebra_consensus_same_following_speed_course.nc":
        "7bad12dec9a97b1644c14a91176d74c5af4219b50c2f57a64338f9cb3d22dcce",
    "fit_cache/zebra_consensus_same_with_alignment.nc":
        "bd7993fda7a8dba058f10202508da6e73add0255711e867557e5233f821ce970",
    "fit_cache/zebra_consensus_same_with_neighbor_speed.nc":
        "84ca130cb02583c7c6e78524c45dd2337a090f89a1a44263b93c0f1380c628a7",
    "fit_cache/zebra_consensus_same_full.nc":
        "a43044525b8068348bd94406a3c0bb44ae90869f00f939ff164e57c3c430a86d",
}
PIN_CACHE = Path.home() / ".cache" / "unwrap-fits" / PIN_REVISION
#: Names in the files of the fits that differ from those in the code.
SAVED_NAMES = {"nbr_": "kappa_neighbor_", "own_": "kappa_previous_", "course_vector": "group_vector",
               "course_SpeedZ": "kappa_group_FocalSpeed"}


def with_code_names(idata):
    """A fit with the names of :func:`build_model` instead of those in its file."""
    def new_name(name):
        for saved, new in SAVED_NAMES.items():
            if name.startswith(saved):
                name = new + name.removeprefix(saved)
        name = re.sub(r"(?<![A-Za-z])SpeedZ", "FocalSpeed", name)
        name = name.replace("NeighborSpeedZ", "NeighborSpeed").replace("DistanceZ", "NeighborDistance")
        name = name.replace("AlignmentZ", "NeighborAlignment")
        return re.sub("_zebra$", "_individual", name)

    out = {}
    for group in idata.children:
        ds = idata[group].to_dataset()
        ds = ds.rename({v: new_name(str(v)) for v in ds.data_vars if new_name(str(v)) != v})
        ds = ds.rename({old: new for old, new in (("zebra", "individual"), ("course", "flight_approach"),
                                                  ("axis", "component")) if old in ds.dims})
        if "flight_approach" in ds.coords:
            labels = [str(v).replace(", before", ", 0").replace(", after", ", 1") for v in ds["flight_approach"].to_numpy()]
            ds = ds.assign_coords(flight_approach=labels)
        out[group] = ds
    return type(idata).from_dict(out)


def same_density(model, expected, seed=0):
    """Whether two PyMC models have the same free parameters and the same log posterior
    density at a random point."""
    names = [sorted(v.name for v in m.value_vars) for m in (model, expected)]
    if names[0] != names[1]:
        return False
    rng = np.random.default_rng(seed)
    point = {k: np.asarray(v) + rng.normal(0, 0.1, np.shape(v)) for k, v in expected.initial_point().items()}
    return bool(np.isclose(model.compile_logp()(point), expected.compile_logp()(point), rtol=1e-9))


def fetch_fits(root=None, download=True):
    """The folder that holds the pinned fits, each checked against its SHA-256."""
    root = Path(root) if root is not None else pinned.find_root(
        PIN_SHA256, PIN_REVISION, PIN_CACHE, repo=pinned.FITS_REPO)
    return pinned.fetch(root, PIN_SHA256, PIN_REVISION, download=download, repo=pinned.FITS_REPO)


def read_fit(name, folder):
    """The fit of the model ``name`` from its file in ``folder``, with the names of the code."""
    import arviz as az

    idata = az.from_netcdf(Path(folder) / f"zebra_consensus_{FIT_FILES[name]}.nc")
    return before_after.with_code_names(idata) if MODELS[name] is None else with_code_names(idata)


def load_fit(name, df_steps, model=None, root=None):
    """The pinned fit of the model ``name`` of :data:`MODELS`; never refits.

    The step table ``df_steps`` (:func:`data.build_step_table`) is checked against the one
    that the fits were sampled on, and ``model``, if given, against the model of the fit."""
    if model is not None:
        df = data.with_previous_heading(df_steps)
        if MODELS[name] is None:
            pinned.check_same_model(model, marginal_model(df), name)
        elif not same_density(model, build_model(df, MODELS[name])):
            raise ValueError(f"the model is not the one of the pinned fit {name!r}")
    root = fetch_fits(root)
    data.check_step_table(df_steps, root, name)
    return read_fit(name, Path(root) / "fit_cache")


def load_fits(df_steps, fitted=None, root=None):
    """``{name: fit}`` of every model in :data:`MODELS`. ``fitted`` holds fits that are
    already loaded."""
    fitted = dict(fitted or {})
    return {name: fitted[name] if name in fitted else load_fit(name, df_steps, root=root)
            for name in MODELS}


def model_table():
    """What each model in :data:`MODELS` adds to the one before it."""
    rows = {"Approach only": ("nothing: each individual has its own mean direction, around the group mean direction",
                                "How much do the headings agree before and after the approach?"),
            "+ previous heading": ("the previous heading (instead of the individual's own mean direction)",
                                   "Do zebras keep to the direction of their last step?"),
            "+ focal speed": ("the focal speed", "Do faster zebras keep more closely to a direction?"),
            "+ neighbor direction": ("the neighbor direction, with the focal speed as a predictor of its concentration",
                                     "Do zebras also follow their neighbors?"),
            "+ neighbor alignment": ("the alignment of the neighbors, from the angular spread of their headings",
                                "Do zebras follow aligned neighbors more closely?"),
            "+ neighbor speed": ("the neighbor speed", "Do zebras follow faster neighbors more closely?"),
            "+ neighbor distance": ("the neighbor distance",
                                    "Do zebras follow closer neighbors more closely?")}
    return pd.DataFrame([{"model": m, "adds": a, "question": q} for m, (a, q) in rows.items()])


def marginal_model(df):
    """The baseline: the by-flight model of :mod:`before_after` on the steps ``df``."""
    return before_after.build_model(before_after.individual_table(df), by_flight=True)


def marginal_gate(idata):
    """:func:`before_after.sampling_checks` with the names of :func:`gate`."""
    from unwrap.diagnostics import check_convergence

    check = check_convergence(idata, ["Flight:C(Approach)"], min_ess_tail=0, var_names=[
        v for v in idata.posterior.data_vars if v not in ("mu", "kappa", "kappa_mu")])
    return {"divergences": check.divergences, "flagged": len(check.failed),
            "max_r_hat": check.max_rhat, "min_ess_bulk": check.min_ess_bulk}


def gate_table(fits):
    """Divergences, flagged estimates, and the worst R-hat and bulk ESS of every fit."""
    rows = [{"model": name, **(marginal_gate(idata) if MODELS[name] is None else gate(idata))}
            for name, idata in fits.items()]
    return pd.DataFrame(rows).rename(columns={"flagged": "flagged parameters", "max_r_hat": "max r_hat",
                                              "min_ess_bulk": "min ess_bulk"})


def group_loo_comparison(fits, df):
    """Leave-one-individual-out table of the fits, best first. ``attrs`` has the ELPD
    (``elpd_i``) and the Pareto k of every individual. Needs JAX."""
    from unwrap.loo import compare_elpd

    scores = {}
    for name, idata in fits.items():
        model = MODELS[name]
        if model is None:
            scores[name] = before_after.group_loo(idata, df)
        else:
            scores[name] = group_loo(idata, df, model)
    table = compare_elpd({n: s["elpd_i"] for n, s in scores.items()}).drop(columns=["n", "n_better"], errors="ignore")
    k = {n: s["pareto_k"] for n, s in scores.items()}
    table["pareto_k_max"] = [float(k[m].max()) for m in table["model"]]
    table["n_k_over_0.7"] = [int((k[m] > 0.7).sum()) for m in table["model"]]
    table["individuals_k_over_0.7"] = [", ".join(k[m].index[k[m] > 0.7]) for m in table["model"]]
    table = table.sort_values("delta_elpd", ascending=False).reset_index(drop=True)
    table.attrs.update(elpd_i={n: s["elpd_i"] for n, s in scores.items()}, pareto_k=k)
    return table


def group_loo_steps(table, models=None, exclude=()):
    """The gain in ELPD from each model to the next, its standard error (from the paired
    differences between individuals), and the number of individuals that the next model predicts
    better.

    ``table`` is that of :func:`group_loo_comparison`. ``exclude`` leaves individuals out of the
    sums, such as those with a high Pareto k."""
    from unwrap.loo import compare_elpd

    models = list(MODELS) if models is None else list(models)
    scores = {m: table.attrs["elpd_i"][m].drop(index=list(exclude), errors="ignore") for m in models}
    steps = compare_elpd(scores, reference="previous").iloc[1:]
    return pd.DataFrame({
        "step": [f"{simple} -> {complex_}" for simple, complex_ in zip(models, models[1:])],
        "delta_elpd": steps["delta_elpd"].to_numpy(), "se": steps["se_delta"].to_numpy(),
        "individuals_better": steps["n_better"].to_numpy(), "individuals": steps["n"].to_numpy()})


def pareto_k_table(table, models=None, threshold=0.7):
    """The highest Pareto k of each model and the individuals above ``threshold``, and the sorted
    individuals above it in any model. ``table`` is that of :func:`group_loo_comparison`."""
    k = table.attrs["pareto_k"]
    models = list(MODELS) if models is None else list(models)
    above = {m: k[m].index[k[m] > threshold] for m in models}
    return (pd.DataFrame([{"model": m, "max k": float(k[m].max()),
                           f"individuals with k > {threshold}": ", ".join(above[m])} for m in models]),
            sorted({individual for names in above.values() for individual in names}))


def main(argv=None):
    """Sample the models of :data:`MODELS` and save the fits and their checks."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--data-root")
    parser.add_argument("--only", nargs="+", default=list(MODELS), choices=list(MODELS))
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    df = data.with_previous_heading(data.build_step_table(data_root=args.data_root))
    settings = {**SAMPLING, "random_seed": SEED}
    for name in args.only:
        if MODELS[name] is None:
            idata = marginal_model(df).fit(progressbar=False, cores=settings["chains"], **settings)
            checks = marginal_gate(idata)
        else:
            idata = sample(build_model(df, MODELS[name]), **settings)
            checks = gate(idata)
        idata.to_netcdf(args.out / f"zebra_consensus_{FIT_FILES[name]}.nc")
        print(name, len(df), "steps", checks, flush=True)


if __name__ == "__main__":
    main()
