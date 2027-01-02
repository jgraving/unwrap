"""Following the neighbors and persistence: the models of the zebras' headings.

The log density of the heading ``y[t]`` of a step has one term for the direction of the
neighbors and one for the zebra's own heading on its previous step::

    log p(y[t]) = kappa_nbr cos(y[t] - neighbors[t]) + kappa_own cos(y[t] - y[t-1]) + const

The sum of the two cosines is one cosine, so the heading is von Mises. Its mean direction
and its concentration are the direction and the length of

    V[t] = kappa_nbr (cos, sin)(neighbors[t]) + kappa_own (cos, sin)(y[t-1]),

so the concentration is lower when the two directions disagree. This is the consensus
error model of Rivest et al. (2016, JRSS C) and the directional part of the random walk
of Nicosia et al. (2017, CSDA, eq. 5), with one target. ``kappa_nbr`` is called following
and ``kappa_own`` persistence. Both are log-linear in the approach, with an intercept and
an approach effect for each zebra. As ``kappa_own`` goes to 0 the model becomes "Approach
only" of :mod:`models`, without the shifts of the mean direction from the neighbors'.

Zebras of a flight that all move in one direction look as if they follow each other.
``course=True`` adds a third term, the group direction: a fixed vector for each flight and
period, whose length says how closely all its zebras keep to that direction.

The models (:data:`MODELS`) add one idea at a time:

* ``following``: the model above without the previous heading (``kappa_own`` = 0), and
  ``persistence``: without the neighbor direction (``kappa_nbr`` = 0);
* ``consensus``: the model above;
* ``neighbors``: one cosine per neighbor, ``kappa_nbr mean_j cos(y[t] - neighbor_j[t])``, so
  neighbors that face different ways count less. The mean of their vectors is the neighbor
  direction times the neighbor alignment R, so this is ``consensus`` with ``kappa_nbr R``;
* ``predictors``: following also depends on the zebra's speed, the neighbors' speed and
  their distance, and persistence on the zebra's speed, each with an approach interaction.
  With a group direction, its strength depends on the zebra's speed too;
* ``speed`` and ``neighbor_speed``: ``predictors`` with the first one or two of them;
* ``full``: the full model of the study. The neighbor alignment is a predictor of following,
  as the angular spread of the neighbors' headings, instead of multiplying it by R.
  ``with_alignment`` and ``with_neighbor_speed`` are the steps before it;
* ``persistence_speed`` and ``following_speed``: ``speed`` without the neighbor direction, and
  without the neighbor alignment.

``_course`` adds the group direction, and ``_slopes`` a slope per zebra for every predictor.

The study reports the fits in :data:`STUDY_FITS`, which all have the group direction. The
first has no predictors: it is the marginal von Mises model of :mod:`before_after`, in which
each zebra has its own mean direction around the group direction. In the others, the previous
heading and then the neighbor direction replace the zebra's own mean direction. All are sampled
with 4 x 2,000 draws, tune 2,000, target_accept 0.95 and seed 42. ``checks/consensus.py`` fits every model, also with
the neighbors before the step, and recovers known coefficients from simulated headings.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from unwrap import pinned
from unwrap.link.numpy import inverse_softplus

from . import before_after, data, fit

SEED = 42


@dataclass(frozen=True)
class Spec:
    """What a consensus model has: the predictors of each part, whether each neighbor counts
    on its own, the group direction and a slope per zebra for the predictors."""
    nbr: tuple | None = ()   # None: without the neighbor direction
    own: tuple | None = ()   # None: without the previous heading
    each_neighbor: bool = False
    course: bool = False
    course_speed: bool = False
    slopes: bool = False
    link: str = "log"   # of both concentrations; "softplus" only in checks/full_model.py

    def coefficients(self):
        """``[(part, term)]`` of the log concentrations, in a fixed order."""
        return [(part, term) for part in PARTS for t in [getattr(self, part)] if t is not None
                for term in ("Intercept", "Approach", *t, *(f"Approach:{x}" for x in t))]

    def varies(self, term):
        """Whether a coefficient differs between zebras."""
        return term in ("Intercept", "Approach") or (self.slopes and ":" not in term)

    def prior(self, term):
        """Prior mean and SD of a coefficient, and the scale of its differences between zebras.

        With softplus, the intercept is also centered where the concentration is 2, and every
        scale is :data:`SOFTPLUS_SCALE` times as wide, for a similar spread of concentrations."""
        mean, sd, between = PRIORS.get(term, PRIORS["slope"])
        if self.link == "log":
            return mean, sd, between
        mean = inverse_softplus(2.0) if term == "Intercept" else mean
        return mean, sd * SOFTPLUS_SCALE, between * SOFTPLUS_SCALE

    def concentration(self, eta, lib=np):
        """Concentration from its linear predictor, in NumPy, JAX or PyTensor (``lib``)."""
        return lib.exp(eta) if self.link == "log" else lib.maximum(eta, 0) + lib.log1p(lib.exp(-abs(eta)))

    def slope(self, eta, lib=np):
        """Derivative of :meth:`concentration`."""
        return lib.exp(eta) if self.link == "log" else 1 / (1 + lib.exp(-eta))


NEIGHBOR_TERMS = ("SpeedZ", "NeighborSpeedZ", "DistanceZ")
#: The predictors of the concentration around the neighbor direction in the full model.
#: ``AlignmentZ`` is the angular spread of the neighbors' headings with its sign reversed
#: (:func:`data.alignment_predictor`), standardized.
FULL_TERMS = (*NEIGHBOR_TERMS, "AlignmentZ")


MODELS = {"following_course": Spec(own=None, course=True),
          "persistence_course": Spec(nbr=None, course=True),
          "persistence_speed_course": Spec(None, ("SpeedZ",), False, True, True),
          "following_speed_course": Spec(("SpeedZ",), ("SpeedZ",), False, True, True),
          "consensus": Spec(), "consensus_course": Spec(course=True),
          "neighbors": Spec(each_neighbor=True), "neighbors_course": Spec(each_neighbor=True, course=True),
          "speed_course": Spec(("SpeedZ",), ("SpeedZ",), True, True, True),
          "neighbor_speed_course": Spec(("SpeedZ", "NeighborSpeedZ"), ("SpeedZ",), True, True, True),
          "predictors": Spec(NEIGHBOR_TERMS, ("SpeedZ",), True),
          "predictors_course": Spec(NEIGHBOR_TERMS, ("SpeedZ",), True, True, True),
          "predictors_course_slopes": Spec(NEIGHBOR_TERMS, ("SpeedZ",), True, True, True, True),
          # the study's models with the neighbor alignment as a predictor: its angular spread
          "with_alignment": Spec(("SpeedZ", "AlignmentZ"), ("SpeedZ",), False, True, True),
          "with_neighbor_speed": Spec(("SpeedZ", "NeighborSpeedZ", "AlignmentZ"), ("SpeedZ",), False, True, True),
          "full": Spec(FULL_TERMS, ("SpeedZ",), False, True, True),
          # the full model without one feature, in every part that it enters
          "full_without_group_mean_direction": Spec(FULL_TERMS, ("SpeedZ",)),
          "full_without_previous_heading": Spec(FULL_TERMS, None, False, True, True),
          "full_without_focal_speed": Spec(("NeighborSpeedZ", "DistanceZ", "AlignmentZ"), (), False, True, False),
          "without_alignment": Spec(NEIGHBOR_TERMS, ("SpeedZ",), False, True, True),
          "full_without_neighbor_speed": Spec(("SpeedZ", "DistanceZ", "AlignmentZ"), ("SpeedZ",), False, True, True)}


#: The two log concentrations.
PARTS = {"nbr": "following", "own": "persistence"}


#: Prior SD of each coefficient and scale of its differences between zebras, those of the
#: study's intercept and approach effect.
PRIORS = {"Intercept": (np.log(2.0), 1.0, 2.0), "Approach": (0.0, 2.0, 1.0),
          "slope": (0.0, 1.0, 1.0)}


#: Scale of the priors with a softplus link relative to those with a log link.
SOFTPLUS_SCALE = 5.0


#: Prior SD of each component of the group direction.
COURSE_SD = 3.0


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
    """The neighbor direction as a complex number, times the alignment if each neighbor counts
    (0 in a model without it)."""
    if spec.nbr is None:
        return np.zeros(len(df), complex)
    return unit(df["GroupHeading"]) * (df["GroupAlignment"].to_numpy(float) if spec.each_neighbor else 1.0)


def previous_vector(df, spec):
    """The previous heading as a complex number, or 0 in a model without it."""
    return unit(df["PreviousHeading"]) * (spec.own is not None)


def build_model(df, spec=Spec()):
    """The consensus model ``spec`` on ``df``."""
    import pymc as pm
    import pytensor.tensor as pt

    zebra, tracks = pd.factorize(df["Track"].astype(str), sort=True)
    target = {"nbr": neighbor_vector(df, spec), "own": previous_vector(df, spec)}
    coords = {"zebra": tracks}
    if spec.course:
        code, labels = course_code(df)
        coords.update(course=labels, axis=["cos", "sin"])
    with pm.Model(coords=coords) as model:
        eta = dict.fromkeys(PARTS, 0.0)
        for part, term in spec.coefficients():
            name = f"{part}_{term}"
            center, sd, between = spec.prior(term)
            value = pm.Normal(name, center, sd)
            if spec.varies(term):
                sigma = pm.HalfNormal(f"{name}_sd", between)
                z = pm.Normal(f"{name}_z", 0, 1, dims="zebra")
                value = pm.Deterministic(f"{name}_zebra", value + sigma * z, dims="zebra")[zebra]
            eta[part] = eta[part] + value * column(df, term)
        C = sum(spec.concentration(eta[part], pt) * u.real for part, u in target.items())
        S = sum(spec.concentration(eta[part], pt) * u.imag for part, u in target.items())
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
    return (spec.concentration(eta["nbr"]) * neighbor_vector(df, spec)
            + spec.concentration(eta["own"]) * previous_vector(df, spec) + course)


def course_of(idata, df, draws):
    """The group direction of each step, ``(draws, steps)``, or 0 without one."""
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

            def parts(z, value=spec.concentration):  # the two terms of V: (..., steps)
                eta = (X * is_nbr) @ m + z @ (design * is_nbr[vary]).T, (X * ~is_nbr) @ m + z @ (design * ~is_nbr[vary]).T
                return value(eta[0], jnp) * nbr, value(eta[1], jnp) * own

            def log_post(z):
                V = sum(parts(z)) + c
                k = jnp.abs(V)
                return ((V * jnp.exp(-1j * y)).real - k - jnp.log(2 * jnp.pi * i0e(k))).sum(-1) - 0.5 * (z**2).sum(-1)

            def scoring(z):
                """Gradient of ``log_post`` and its expected curvature (positive definite)."""
                n, o = parts(z)
                V = n + o + c
                k = jnp.maximum(jnp.abs(V), 1e-9)
                dn, do = parts(z, spec.slope)
                J = dn[:, None] * design * is_nbr[vary] + do[:, None] * design * ~is_nbr[vary]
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
    nbr, own = neighbor_vector(df, spec), previous_vector(df, spec)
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


# --- the study's fits ------------------------------------------------------

#: The models of the headings of a step, from simple to complex: the name of the fit and
#: its ``Spec`` (None for the marginal model of :mod:`before_after`).
STUDY_FITS = {"Approach only": ("same_marginal", None),
              "+ previous heading": ("same_persistence_course", MODELS["persistence_course"]),
              "+ focal speed": ("same_persistence_speed_course", MODELS["persistence_speed_course"]),
              "+ neighbor direction": ("same_following_speed_course", MODELS["following_speed_course"]),
              "+ neighbor alignment": ("same_with_alignment", MODELS["with_alignment"]),
              "+ neighbor speed": ("same_with_neighbor_speed", MODELS["with_neighbor_speed"]),
              "+ neighbor distance": ("same_full", MODELS["full"])}
#: The full model without one feature: the name of each fit. Without the neighbor direction,
#: its alignment, speed and distance are gone too, so that model is "+ focal speed".
DROP_ONE_FITS = {"previous heading": "same_full_without_previous_heading",
                 "focal speed": "same_full_without_focal_speed",
                 "neighbor direction": "same_persistence_speed_course",
                 "neighbor alignment": "same_without_alignment",
                 "neighbor speed": "same_full_without_neighbor_speed",
                 "neighbor distance": "same_with_neighbor_speed",
                 "group mean direction": "same_full_without_group_mean_direction"}
#: The model whose results the study reports.
FULL = "+ neighbor distance"
#: The full model.
SPEC = STUDY_FITS[FULL][1]
#: unwrap-fits commit of the fits, and the SHA-256 of each file.
PIN_REVISION = "a06a14e755c1a2771b73571d14b4486dadbee30a"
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
        "PENDING",
    "fit_cache/zebra_consensus_same_with_neighbor_speed.nc":
        "PENDING",
    "fit_cache/zebra_consensus_same_full.nc":
        "PENDING",
}
PIN_CACHE = Path.home() / ".cache" / "unwrap-fits" / PIN_REVISION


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


def load_fit(name, df_steps, model=None, root=None):
    """The pinned fit ``name`` of :data:`STUDY_FITS`; never refits.

    The step table ``df_steps`` (:func:`data.build_step_table`) is checked against the one
    that the fits were sampled on, and ``model``, if given, against the model of the fit."""
    import arviz as az

    file, spec = STUDY_FITS[name]
    if model is not None:
        df = data.with_previous_heading(df_steps)
        if spec is None:
            pinned.check_same_model(model, marginal_model(df), name)
        elif not same_density(model, build_model(df, spec)):
            raise ValueError(f"the model is not the one of the pinned fit {name!r}")
    root = fetch_fits(root)
    pinned.check_table(root, df_steps, fit.STEP_TABLE_SHA256, rows_hashes=fit.PIN_ROWS_SHA256,
                       revision=fit.ROWS_REVISION, download=True, label=name, repo=pinned.FITS_REPO)
    return az.from_netcdf(Path(root) / "fit_cache" / f"zebra_consensus_{file}.nc")


def load_fits(df_steps, fitted=None, root=None):
    """``{name: fit}`` of every model in :data:`STUDY_FITS`. ``fitted`` holds fits that are
    already loaded."""
    fitted = dict(fitted or {})
    return {name: fitted[name] if name in fitted else load_fit(name, df_steps, root=root)
            for name in STUDY_FITS}


def model_table():
    """What each model in :data:`STUDY_FITS` adds to the one before it."""
    rows = {"Approach only": ("nothing: each zebra moves in its own direction, around the mean direction of its group",
                                "How much do the headings of a flight and period agree?"),
            "+ previous heading": ("the zebra's previous heading (instead of its own mean direction)",
                                   "Do zebras keep to the direction of their last step?"),
            "+ focal speed": ("the zebra's speed", "Do faster zebras keep more closely to a direction?"),
            "+ neighbor direction": ("the neighbor direction, with the zebra's speed as a predictor of following",
                                     "Do zebras also follow their neighbors?"),
            "+ neighbor alignment": ("the neighbor alignment (angular spread of the neighbors' headings) on following",
                                "Do neighbors that face different ways count less?"),
            "+ neighbor speed": ("the neighbors' speed", "Do zebras follow faster neighbors more closely?"),
            "+ neighbor distance": ("the distance to the neighbors",
                                    "Do zebras follow closer neighbors more closely?")}
    return pd.DataFrame([{"model": m, "adds": a, "question": q} for m, (a, q) in rows.items()])


def marginal_model(df):
    """The baseline: the by-flight model of :mod:`before_after` on the steps ``df``."""
    return before_after.build_model(before_after.individual_table(df), by_flight=True)


def marginal_gate(idata):
    """:func:`before_after.sampling_checks` with the names of :func:`gate`."""
    from unwrap.diagnostics import check_convergence

    check = check_convergence(idata, ["Observation:Condition"], min_ess_tail=0, var_names=[
        v for v in idata.posterior.data_vars if v not in ("mu", "kappa", "kappa_mu")])
    return {"divergences": check.divergences, "flagged": len(check.failed),
            "max_r_hat": check.max_rhat, "min_ess_bulk": check.min_ess_bulk}


def gate_table(fits):
    """Divergences, flagged estimates, and the worst R-hat and bulk ESS of every fit."""
    rows = [{"model": name, **(marginal_gate(idata) if STUDY_FITS[name][1] is None else gate(idata))}
            for name, idata in fits.items()]
    return pd.DataFrame(rows).rename(columns={"flagged": "flagged parameters", "max_r_hat": "max r_hat",
                                              "min_ess_bulk": "min ess_bulk"})


def group_loo_comparison(fits, df):
    """Leave-one-zebra-out table of the fits, in the format of
    :func:`model_comparison.group_loo_comparison`. Needs JAX."""
    from unwrap.loo import compare_elpd

    scores = {}
    for name, idata in fits.items():
        spec = STUDY_FITS[name][1]
        if spec is None:
            scores[name] = before_after.group_loo(idata, df)
        else:
            scores[name] = group_loo(idata, df, spec)
    table = compare_elpd({n: s["elpd_i"] for n, s in scores.items()}).drop(columns=["n", "n_better"], errors="ignore")
    k = {n: s["pareto_k"] for n, s in scores.items()}
    table["elpd_loio"], table["se_delta_track"] = table["elpd"], table["se_delta"]
    table["pareto_k_max"] = [float(k[m].max()) for m in table["model"]]
    table["n_k_over_0.7"] = [int((k[m] > 0.7).sum()) for m in table["model"]]
    table["zebras_k_over_0.7"] = [", ".join(k[m].index[k[m] > 0.7]) for m in table["model"]]
    table["mu"] = "GroupHeading"   # one color in result_plots.plot_loo_comparison
    table = table.sort_values("delta_elpd", ascending=False).reset_index(drop=True)
    table.attrs.update(elpd_i={n: s["elpd_i"] for n, s in scores.items()}, pareto_k=k)
    return table
