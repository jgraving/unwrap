"""The study's bat mixture, and the hidden Markov model (HMM) that contains it.

Each step is directed (von Mises around the bat's mean direction) or undirected
(uniform). In the mixture the steps are independent. In the HMM a step keeps the
component of the previous one with the probability ``rho`` (the persistence, ψ in the
paper), and otherwise draws a new one, directed with the probability ``w``
(:mod:`unwrap.hmm`). With ``rho = 0`` the HMM is the mixture.

The priors of ``mu``, ``kappa`` and ``w`` are those of ``bat_homing.models.vmu_model``.
``rho`` has the same structure: a population value, treatment effects and offsets of
each individual on the logit scale.
"""
from __future__ import annotations

import jax
import jax.numpy as jnp
import numpy as np
import numpyro
import numpyro.distributions as dist

from unwrap import hmm

from bat_homing.checks.hmm.steps import CODINGS

jax.config.update("jax_enable_x64", True)

LOG_2PI = float(np.log(2 * np.pi))
SOFTPLUS_INVERSE_5 = float(np.log(np.expm1(5.0)))
LOGIT_08 = float(np.log(0.8 / 0.2))
#: SD of the prior on the population logit of ``rho`` (centred on 0): nearly flat
#: for ``rho`` between 0 and 1.
RHO_PRIOR_SD = 1.5

#: The parameters of each model, and the angles among them.
POPULATION = {"mu": ("mu0", "mu_treat", "mu_tag_kappa"),
              "kappa": ("eta_kappa0", "kappa_treat", "sigma_kappa_tag"),
              "w": ("logit_p0", "beta_treat", "sigma_p_tag"),
              "rho": ("logit_rho0", "rho_treat", "sigma_rho_tag")}
OFFSETS = {"mu": "mu_tag", "kappa": "eta_kappa_tag", "w": "logit_p_tag", "rho": "logit_rho_tag"}
ANGLES = ("mu0", "mu_treat", "mu_tag")


def log_i0(kappa):
    return jnp.log(jax.scipy.special.i0e(kappa)) + kappa


def log_likelihood(design, mu, kappa, w, rho=None):
    """The log-likelihood of all steps, from one value of each parameter per individual.
    Without ``rho`` the steps are independent."""
    mu, kappa, w = (p[design.individual] for p in (mu, kappa, w))
    if rho is None:
        ratio = jnp.exp(kappa * jnp.cos(design.y - mu) - log_i0(kappa))
        return jnp.log(w * ratio + 1 - w).sum() - len(design.y) * LOG_2PI
    return hmm.log_likelihood(design.y, mu, kappa, w, rho[design.individual], design.sequences)


def von_mises(name, kappa, shape=()):
    """An angle with a von Mises(0, ``kappa``) prior, sampled on the real line
    without a boundary, as PyMC does it."""
    angle = numpyro.sample(name, dist.ImproperUniform(dist.constraints.real, shape, ()))
    numpyro.factor(f"{name}_prior", jnp.sum(kappa * jnp.cos(angle) - log_i0(kappa) - LOG_2PI))
    return angle


def model(design, coding="full", markov=True):
    level = np.asarray(CODINGS[coding])[design.treatment]
    n_effects, n_individuals = max(CODINGS[coding]), design.n_individuals

    def effect(name, prior):
        """The effect of each bat's treatment, zero for the control."""
        if n_effects == 0:
            return 0.0
        return jnp.concatenate([jnp.zeros(1), prior(name)])[level]

    def normal_effect(name):
        return numpyro.sample(name, dist.Normal(0, 1).expand([n_effects]).to_event(1))

    def predictor(key, mean, sd):
        """The predictor of each bat, with normal offsets of the individuals."""
        intercept, treatment, spread = POPULATION[key]
        population = numpyro.sample(intercept, dist.Normal(mean, sd)) + effect(treatment, normal_effect)
        sigma = numpyro.sample(spread, dist.HalfNormal(1.0))
        offset = numpyro.sample(OFFSETS[key], dist.Normal(0, 1).expand([n_individuals]).to_event(1))
        return population + sigma * offset

    mu = von_mises("mu0", 1.0) + effect("mu_treat", lambda name: von_mises(name, 2.0, (n_effects,)))
    mu_kappa = numpyro.sample("mu_tag_kappa", dist.LogNormal(np.log(30.0), 0.5))
    mu = mu + von_mises("mu_tag", mu_kappa, (n_individuals,))
    kappa = jax.nn.softplus(predictor("kappa", SOFTPLUS_INVERSE_5, 1.0))
    w = jax.nn.sigmoid(predictor("w", LOGIT_08, 1.0))
    rho = jax.nn.sigmoid(predictor("rho", 0.0, RHO_PRIOR_SD)) if markov else None
    numpyro.factor("headings", log_likelihood(design, mu, kappa, w, rho))


def individual_parameters(draws, design, coding="full", markov=True):
    """Each bat's ``mu``, ``eta_kappa``, ``logit_w`` (and ``logit_rho``) in every
    draw, ``(draws, bats)``, from draws of :func:`model` or of the published fit
    stacked over chains."""
    level = np.asarray(CODINGS[coding])[design.treatment]
    out = {}
    for key, name in (("mu", "mu"), ("kappa", "eta_kappa"), ("w", "logit_w"), ("rho", "logit_rho")):
        if key == "rho" and not markov:
            continue
        intercept, treatment, spread = POPULATION[key]
        value = population_predictor(draws, key, coding)[:, level]
        scale = 1.0 if key == "mu" else draws[spread][:, None]
        out[name] = value + scale * draws[OFFSETS[key]]
    return out


def population_predictor(draws, key, coding="full"):
    """The predictor of ``mu``, ``kappa``, ``w`` or ``rho`` in each group, for a bat
    with offsets of zero, ``(draws, levels)``."""
    intercept, treatment, _ = POPULATION[key]
    value = np.asarray(draws[intercept])[:, None]
    if max(CODINGS[coding]):
        value = value + np.concatenate([np.zeros_like(value), draws[treatment]], axis=1)
    return value


def simulate(design, mu, kappa, w, rho, rng):
    """Headings of every step from known parameters of each individual (``rho`` may be 0),
    and whether each step is directed."""
    at_steps = (np.asarray(p)[design.individual] for p in (mu, kappa, w, rho))
    return hmm.simulate_switching(design.sequence, *at_steps, rng)
