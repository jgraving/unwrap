"""The simulated experiment and multilevel von Mises fits behind the workflow figure.

Six control and six treatment individuals each give 18 headings. The model
is ``heading ~ condition + (1|id)`` and ``kappa ~ condition + (1|id)`` with
an identity link for the direction and a softplus link for the
concentration. A small NumPy Metropolis-within-Gibbs sampler fits it in a
few seconds, so the figure needs no saved fit.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import warnings

import numpy as np
from scipy.special import ive, logsumexp
from scipy.stats import vonmises

from unwrap.link.numpy import inverse_softplus, softplus

DATA_SEED = 142
FIT_SEED = 1
PER_CONDITION = 6
HEADINGS = 18
CONDITION = np.repeat([0, 1], PER_CONDITION)
INDIVIDUALS = 2 * PER_CONDITION
# Simulated truth: control, treatment.
TRUE_DIRECTION = np.deg2rad([0.0, 80.0])
TRUE_KAPPA = np.array([8.0, 3.0])
TRUE_DIRECTION_SD = np.deg2rad(15.0)        # 1.5 times as wide in treatment
TRUE_ETA_SD = 1.5
# Population priors on the linear predictors, and half-normal(1) on both
# between-individual standard deviations.
DIRECTION_PRIOR = (0.0, 20.0)
ETA_PRIOR = (2.0, 2.0)
SD_PRIOR = 1.0
# Chains start a full turn apart and stay there, so a standard R-hat on the
# raw direction fails although the chains agree on the circle.
START_TURNS = (-1, 0, 1)
WARMUP = 3000
DRAWS = 3000
THIN = 3
# (direction, concentration) step sizes of the three moves per iteration.
STEPS = ((0.3, 0.0), (0.0, 1.2), (0.12, 0.5))
RHAT_PASS = 1.01
ESS_PASS = 400
#: Candidate models: does the condition change the direction, the concentration?
MODELS = {
    "both": (True, True),
    "direction": (True, False),
    "none": (False, False),
}


@dataclass(frozen=True)
class Fit:
    """Posterior draws, all shaped (chain, draw, ...).

    ``mu`` and ``eta`` are the population predictors per condition, and
    ``phi`` and ``eta_individual`` the same for each individual.
    """

    mu: np.ndarray
    eta: np.ndarray
    direction_sd: np.ndarray
    eta_sd: np.ndarray
    phi: np.ndarray
    eta_individual: np.ndarray

    def flat(self, name):
        draws = getattr(self, name)
        return draws.reshape(-1, *draws.shape[2:])


@lru_cache(maxsize=1)
def simulate():
    """Headings in radians, shape (individual, heading)."""
    rng = np.random.default_rng(DATA_SEED)
    mu = TRUE_DIRECTION[CONDITION] + rng.normal(
        0, TRUE_DIRECTION_SD, INDIVIDUALS) * np.where(CONDITION, 1.5, 1)
    kappa = softplus(inverse_softplus(TRUE_KAPPA)[CONDITION]
                     + rng.normal(0, TRUE_ETA_SD, INDIVIDUALS))
    y = np.array([vonmises.rvs(k, loc=m, size=HEADINGS, random_state=rng)
                  for m, k in zip(mu, kappa)])
    y = np.angle(np.exp(1j * y))
    y.setflags(write=False)
    return y


@lru_cache(maxsize=None)
def fit(name="both", leave_out=None) -> Fit:
    """Sample one of ``MODELS``; every chain is updated at once.

    ``leave_out`` drops one individual's headings, so that individual is
    drawn from the population distribution instead of being fitted.
    """
    y = simulate()
    by_condition = [CONDITION if varies else np.zeros_like(CONDITION)
                    for varies in MODELS[name]]
    cos_sum, sin_sum = np.cos(y).sum(1), np.sin(y).sum(1)
    n_headings = np.full(INDIVIDUALS, HEADINGS)
    if leave_out is not None:
        for total in (cos_sum, sin_sum, n_headings):
            total[leave_out] = 0
    chains = len(START_TURNS)
    rng = np.random.default_rng([FIT_SEED, list(MODELS).index(name)])
    start = 2 * np.pi * np.array(START_TURNS, float)[:, None]
    phi = start + rng.normal(0, 0.3, (chains, INDIVIDUALS))
    eta = np.full((chains, INDIVIDUALS), 2.0)
    centre = [np.repeat(start, 2, axis=1), np.full((chains, 2), 2.0)]
    sd = [np.full((chains, 1), 0.5), np.full((chains, 1), 0.5)]

    def log_likelihood(phi, eta):
        kappa = softplus(eta)
        return (kappa * (cos_sum * np.cos(phi) + sin_sum * np.sin(phi))
                - n_headings * (np.log(ive(0, kappa)) + kappa))

    def log_sd_density(s, residual):
        # Normal residuals, a half-normal prior, and the log-scale Jacobian.
        return (-INDIVIDUALS * np.log(s)
                - (residual ** 2).sum(1, keepdims=True) / (2 * s ** 2)
                - s ** 2 / (2 * SD_PRIOR ** 2) + np.log(s))

    current = log_likelihood(phi, eta)
    kept = []
    for step in range(WARMUP + DRAWS * THIN):
        expected = [centre[k][:, by_condition[k]] for k in (0, 1)]
        for phi_step, eta_step in STEPS:
            phi_new = phi + phi_step * rng.standard_normal(phi.shape)
            eta_new = eta + eta_step * rng.standard_normal(eta.shape)
            proposed = log_likelihood(phi_new, eta_new)
            log_ratio = (
                proposed - current
                - ((phi_new - expected[0]) ** 2 - (phi - expected[0]) ** 2)
                / (2 * sd[0] ** 2)
                - ((eta_new - expected[1]) ** 2 - (eta - expected[1]) ** 2)
                / (2 * sd[1] ** 2))
            accept = np.log(rng.random(phi.shape)) < log_ratio
            phi = np.where(accept, phi_new, phi)
            eta = np.where(accept, eta_new, eta)
            current = np.where(accept, proposed, current)
        for k, (values, prior) in enumerate(
                ((phi, DIRECTION_PRIOR), (eta, ETA_PRIOR))):
            for level in np.unique(by_condition[k]):
                members = by_condition[k] == level
                precision = members.sum() / sd[k][:, 0] ** 2 + 1 / prior[1] ** 2
                mean = (values[:, members].sum(1) / sd[k][:, 0] ** 2
                        + prior[0] / prior[1] ** 2) / precision
                centre[k][:, level] = rng.normal(mean, precision ** -0.5)
            residual = values - centre[k][:, by_condition[k]]
            for _ in range(2):
                new = sd[k] * np.exp(0.4 * rng.standard_normal(sd[k].shape))
                accept = np.log(rng.random(new.shape)) < (
                    log_sd_density(new, residual) - log_sd_density(sd[k], residual))
                sd[k] = np.where(accept, new, sd[k])
        if step >= WARMUP and (step - WARMUP) % THIN == 0:
            kept.append(np.concatenate([
                centre[0][:, [0, by_condition[0].max()]],
                centre[1][:, [0, by_condition[1].max()]],
                sd[0], sd[1], phi, eta], axis=1))
    draws = np.stack(kept, axis=1)
    draws.setflags(write=False)
    return Fit(mu=draws[..., :2], eta=draws[..., 2:4], direction_sd=draws[..., 4],
               eta_sd=draws[..., 5], phi=draws[..., 6:6 + INDIVIDUALS],
               eta_individual=draws[..., 6 + INDIVIDUALS:])


def diagnostics(name="both") -> dict:
    """R-hat and the lowest bulk or tail ESS over the identifiable quantities."""
    import arviz as az
    from unwrap.diagnostics import circular_rhat

    result = fit(name)
    linear = [result.eta[..., j] for j in (0, 1)] + [
        result.direction_sd, result.eta_sd] + [
        result.eta_individual[..., j] for j in range(INDIVIDUALS)]
    angles = [result.mu[..., j] for j in (0, 1)] + [
        result.phi[..., j] for j in range(INDIVIDUALS)]
    smooth = linear + [f(a) for a in angles for f in (np.sin, np.cos)]
    return {
        "direction_rhat_linear": float(az.rhat(np.array(result.mu[..., 0]))),
        "direction_rhat_circular": float(circular_rhat(result.mu[..., 0])),
        "max_rhat": max([float(az.rhat(np.array(q))) for q in linear]
                        + [float(circular_rhat(a)) for a in angles]),
        "min_ess": min(float(az.ess(np.array(q), **kind)) for q in smooth
                       for kind in ({"method": "bulk"},
                                    {"method": "tail", "prob": 0.9})),
    }


def _leave_one_out(name, leave_out=None):
    """PSIS leave-one-individual-out scores, each individual scored as new."""
    import arviz as az
    from unwrap.inference import loo_group_marginal

    result = fit(name, leave_out)
    keep = slice(None, None, 3)
    condition = np.repeat(CONDITION, HEADINGS)
    idata = az.from_dict({"posterior": {
        "direction_sd": np.array(result.direction_sd[:, keep]),
        "eta_sd": np.array(result.eta_sd[:, keep])}})
    with warnings.catch_warnings():
        # High Pareto k is handled by the refits in model_comparison.
        warnings.filterwarnings("ignore", message="Estimated shape parameter")
        return loo_group_marginal(
            idata, np.repeat(np.arange(INDIVIDUALS), HEADINGS), y=simulate().ravel(),
            mu=result.mu[:, keep][..., condition], eta=result.eta[:, keep][..., condition],
            direction_sigma="direction_sd", concentration_sigma="eta_sd")


@lru_cache(maxsize=1)
def model_comparison() -> dict:
    """Leave-one-individual-out ELPD of each model, relative to the best.

    PSIS scores every individual from one fit. Individuals whose Pareto k
    is above 0.7 are scored exactly instead, from a refit without them.
    """
    from unwrap.inference import elpd_diff_from_pointwise

    scores, refits = {}, {}
    for name in MODELS:
        loo = _leave_one_out(name)
        scores[name] = loo.elpd_i.copy()
        refits[name] = [int(j) for j in loo.needs_refit]
        for j in refits[name]:
            log_lik = np.asarray(_leave_one_out(name, j).log_lik)[..., j].ravel()
            scores[name][j] = logsumexp(log_lik) - np.log(log_lik.size)
    best = max(scores, key=lambda name: scores[name].sum())
    table = {}
    for name in MODELS:
        difference, se = elpd_diff_from_pointwise(scores[name], scores[best])
        table[name] = {"elpd_difference": float(difference),
                       "se": 0.0 if name == best else float(se),
                       "refitted_individuals": refits[name]}
    return table


@lru_cache(maxsize=1)
def replicated_mean_vectors(n=12000, seed=11):
    """Mean vectors of replicated experiments on new individuals.

    Returns, per condition, the mean vector over all headings (population)
    and the mean vector of each individual, as complex numbers.
    """
    result = fit()
    rng = np.random.default_rng(seed)
    mu, eta = result.flat("mu"), result.flat("eta")
    pick = rng.choice(len(mu), n)
    size = (n, PER_CONDITION)
    population, individual = [], []
    for c in (0, 1):
        direction = mu[pick, c, None] + (
            result.flat("direction_sd")[pick, None] * rng.normal(size=size))
        kappa = softplus(eta[pick, c, None] + (
            result.flat("eta_sd")[pick, None] * rng.normal(size=size)))
        vectors = np.exp(1j * rng.vonmises(
            np.angle(np.exp(1j * direction))[..., None],
            np.maximum(kappa, 1e-6)[..., None], (*size, HEADINGS))).mean(-1)
        population.append(vectors.mean(1))
        individual.append(vectors.ravel()[::6])
    return population, individual
