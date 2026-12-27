"""Posterior predictive checks of the bat homing mixture: the density of the
observed bearings beside the densities of bearings simulated from the model, for
new bats in each treatment and for each observed bat. Re-exported by
:mod:`bat_homing.posthoc`.
"""
from __future__ import annotations

from typing import Dict

import numpy as np
from scipy.special import expit

from unwrap.circular import wrap_pi
from unwrap.intervals import linear_hdi
from unwrap.link import softplus
from unwrap.posterior import stack_draws
from unwrap.vonmises import vonmises_pdf

from .numerics import KAPPA_UNIFORM, mixture_draws, mixture_terms, treat_levels_and_labels

N_DRAWS = 2000               #: Posterior draws with one simulated dataset each.
N_ANGLES = 181               #: Angles at which the densities are evaluated.
SEED = 123                   #: Seed of the posterior draws and the simulated bearings.
HDI_PROB = 0.90              #: Probability of the pointwise intervals.
KAPPA_KDE_POPULATION = 30.0  #: Concentration of the kernel for a treatment.
KAPPA_KDE_INDIVIDUAL = 15.0  #: Concentration of the kernel for one bat.


def directed_component_contrasts(posterior, prob: float = 0.90) -> Dict[str, dict]:
    """Treatment-minus-control contrasts in the vMU's von Mises component.

    Its concentration ``kappa_t = softplus(eta_kappa0 +
    kappa_treat[t])`` and its mixture weight ``omega_t =
    expit(logit_p0 + beta_treat[t])``, with individual offsets set to zero,
    are differenced against the reference (control) treatment within each
    posterior draw. Returns, for ``"kappa"`` and ``"omega"``, the reference
    level and each non-reference treatment's contrast as
    ``(mean, hdi_low, hdi_high)`` at ``prob``; treatments are numbered
    from 2 in the fit's order (the reference is 1).
    """
    params = mixture_draws(posterior)
    levels = {"kappa": softplus(params.eta_kappa), "omega": expit(params.logit_p)}
    out = {}
    for name, draws in levels.items():
        ref = draws[:, 0]
        out[name] = {"reference": (float(ref.mean()), *linear_hdi(ref, prob=prob)),
                     "contrasts": {}}
        for j in range(1, draws.shape[1]):
            d = draws[:, j] - ref
            out[name]["contrasts"][j + 1] = (float(d.mean()), *linear_hdi(d, prob=prob))
    return out


def numbered_individuals(df):
    """The bats in the order of the fits, and for each of them its row numbers in
    ``df`` and the position of its treatment."""
    levels, _ = treat_levels_and_labels(df)
    tags = np.unique(df["tag"].to_numpy())
    steps = [np.flatnonzero(df["tag"].to_numpy() == tag) for tag in tags]
    treatment = np.array([levels.index(df["treatment"].iloc[rows[0]]) for rows in steps])
    return tags, steps, treatment


def observed_individuals(idata, treatment, n_draws=N_DRAWS, seed=SEED):
    """Mean direction, concentration and mixture weight of the observed bats, in arrays
    (draws, bats). ``treatment`` is the position of each bat's treatment."""
    params = mixture_draws(idata.posterior, max_draws=n_draws, seed=seed, individuals=True)
    mu, eta_kappa, logit_p = params.of_individual(treatment, np.arange(len(treatment)))
    return mu, softplus(eta_kappa), expit(logit_p)


def new_individuals(idata, treatment, n_draws=N_DRAWS, seed=SEED):
    """:func:`observed_individuals` for as many new bats, whose individual-level effects
    are drawn from the fitted distributions of the bats."""
    params = mixture_draws(idata.posterior, max_draws=n_draws, seed=seed)
    rng = np.random.default_rng(seed)
    spread = {name: stack_draws(idata.posterior[term.spread], params.index).reshape(-1, 1)
              for name, term in mixture_terms(idata.posterior).items()}
    shape = (len(params.mu), len(treatment))
    mu = params.mu[:, treatment] + rng.vonmises(0.0, spread["mu"], shape)
    eta_kappa = params.eta_kappa[:, treatment] + spread["eta_kappa"] * rng.normal(size=shape)
    logit_p = params.logit_p[:, treatment] + spread["logit_p"] * rng.normal(size=shape)
    return wrap_pi(mu), softplus(eta_kappa), expit(logit_p)


def simulate_bearings(mu, kappa, weight, n, rng):
    """``n`` bearings of one bat per posterior draw, in an array (draws, n): from the von
    Mises component with probability ``weight``, otherwise from the uniform one."""
    shape = (len(mu), n)
    directed = rng.random(shape) < weight[:, None]
    return np.where(directed, rng.vonmises(mu[:, None], kappa[:, None], shape),
                    rng.vonmises(0.0, KAPPA_UNIFORM, shape))


def binned_kde(bearings, angles, kappa):
    """Von Mises kernel density at ``angles`` of each row of ``bearings``, counted in 1°
    bins first. The kernels are more than 10° wide, so the bins do not change the result
    visibly, and one matrix product gives the densities of all rows."""
    edges = np.radians(np.arange(-180, 181))
    kernel = vonmises_pdf(np.radians(np.arange(-179.5, 180))[:, None], angles, kappa)
    counts = np.array([np.histogram(wrap_pi(row), edges)[0] for row in np.atleast_2d(bearings)])
    return counts @ kernel / np.shape(bearings)[-1]


def bearing_densities(idata, df, individuals, kappa, seed=SEED):
    """Kernel density of each bat's bearings: ``observed`` (bats, angles) and
    ``simulated`` (bats, draws, angles), with as many bearings as observed.

    ``individuals`` is :func:`new_individuals` or :func:`observed_individuals`, and
    ``kappa`` the concentration of the von Mises kernel."""
    tags, steps, treatment = numbered_individuals(df)
    bearings = df["HeadingRadians"].to_numpy(float)
    angles = np.linspace(-np.pi, np.pi, N_ANGLES)
    parameters = individuals(idata, treatment)
    rng = np.random.default_rng(seed)
    observed = np.array([binned_kde(bearings[rows], angles, kappa)[0] for rows in steps])
    simulated = np.array([
        binned_kde(simulate_bearings(*(values[:, i] for values in parameters), len(rows), rng),
                   angles, kappa)
        for i, rows in enumerate(steps)])
    return {"angles": angles, "tag": tags, "treatment": treatment,
            "observed": observed, "simulated": simulated}


def compare(observed, simulated):
    """The observed density with the median and pointwise HDI of the simulated ones."""
    lower, upper = linear_hdi(simulated, HDI_PROB, axis=0)
    return {"observed": observed, "median": np.median(simulated, axis=0),
            "lower": lower, "upper": upper,
            "inside": float(np.mean((observed >= lower) & (observed <= upper)))}


def population_ppc(idata, df):
    """Density of the bearings in each treatment, observed and simulated for new bats.

    Every bat has the same weight in the density. Returns the grid ``angles`` and
    ``treatments``, one dict per treatment with its ``label``, the ``observed`` density,
    the ``median``, ``lower`` and ``upper`` bound (90% HDI) of the simulated ones, and
    ``inside``, the share of the angles at which the observed density is in the interval."""
    result = bearing_densities(idata, df, new_individuals, KAPPA_KDE_POPULATION)
    treatments = []
    for t, label in enumerate(treat_levels_and_labels(df)[1]):
        here = result["treatment"] == t
        treatments.append({"label": label, "n": int(here.sum()),
                           **compare(result["observed"][here].mean(axis=0),
                                     result["simulated"][here].mean(axis=0))})
    return {"angles": result["angles"], "treatments": treatments}


def individual_ppc(idata, df):
    """Density of each bat's bearings, observed and simulated for the same bat.

    Returns the grid ``angles`` and ``individuals``, one dict per bat with its ``tag``,
    the position of its ``treatment`` and the keys of :func:`population_ppc`."""
    result = bearing_densities(idata, df, observed_individuals, KAPPA_KDE_INDIVIDUAL)
    individuals = [{"tag": tag, "treatment": int(treatment), **compare(observed, simulated)}
                   for tag, treatment, observed, simulated in zip(
                       result["tag"], result["treatment"], result["observed"],
                       result["simulated"])]
    return {"angles": result["angles"], "individuals": individuals}
