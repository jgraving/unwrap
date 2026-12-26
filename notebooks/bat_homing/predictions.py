"""What each model of the bat homing notebook says about the four treatments:
the table of its population parameters, its posterior predictive density for a
new bat and its convergence checks. Every function takes the Bambi fit of any
of the four models. Re-exported by :mod:`bat_homing.posthoc`.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
from scipy.stats import norm, vonmises

from unwrap.diagnostics import circular_summary
from unwrap.intervals import circ_hdi_centered, linear_hdi_mean
from unwrap.link import inverse_logit, softplus

from .numerics import stack_draws

#: The treatments in the order of the fits.
TREATMENTS = ("Control", "Eye cover", "+ Magnet", "+ Anosmia")


@dataclass(frozen=True)
class PopulationDraws:
    """Posterior draws of the population parameters of one model. ``mu``,
    ``eta_kappa`` and ``logit_w`` are ``(S, 4)``, one column per treatment and
    before the inverse links. ``logit_w`` is None without a uniform component."""

    mu: np.ndarray
    eta_kappa: np.ndarray
    logit_w: Optional[np.ndarray]
    #: SD (von Mises model) or concentration (mixture) of the bats' mean directions
    direction_sd: Optional[np.ndarray]
    direction_kappa: Optional[np.ndarray]
    #: SDs of the bats' offsets, before the inverse links
    kappa_sd: np.ndarray
    w_sd: Optional[np.ndarray]
    #: names in the code
    effect: Optional[str]


def population_draws(post, max_draws=None):
    """Read :class:`PopulationDraws` from the posterior of one of the four models.
    An effect that treatments share is repeated in their columns, and an effect
    that the model leaves out is zero."""
    S = post.sizes["chain"] * post.sizes["draw"]
    index = None
    if max_draws is not None and S > max_draws:
        index = np.linspace(0, S - 1, max_draws).round().astype(int)

    def read(name):
        values = stack_draws(post[name], index)
        return values.reshape(len(values), -1)

    effect = next((name for name in ("treatment", "eyes") if name in post), None)

    def by_treatment(prefix):
        draws = np.repeat(read(f"{prefix}Intercept"), len(TREATMENTS), axis=1)
        if effect is not None:  # a single effect is the same in the three columns
            draws[:, 1:] += read(f"{prefix}{effect}")
        return draws

    mixture = "w_Intercept" in post
    return PopulationDraws(
        mu=by_treatment(""), eta_kappa=by_treatment("kappa_"),
        logit_w=by_treatment("w_") if mixture else None,
        direction_sd=None if mixture else read("1|tag_sigma")[:, 0],
        direction_kappa=read("1|tag_kappa")[:, 0] if mixture else None,
        kappa_sd=read("kappa_1|tag_sigma")[:, 0],
        w_sd=read("w_1|tag_sigma")[:, 0] if mixture else None, effect=effect)


def population_table(idata, hdi_prob=0.90):
    """The population parameters of a model, one row each, as the posterior mean
    and 90% HDI: the parameters of a typical bat (its own offsets at zero) under
    each treatment, and the parameters for the differences between bats, which
    all treatments share. The direction and its SD are in degrees."""
    draws = population_draws(idata.posterior)

    def interval(values, digits=1, unit=""):
        mean, low, high = values
        return f"{mean:.{digits}f}{unit} ({low:.{digits}f} to {high:.{digits}f})"

    def linear(values, digits=1):
        return interval(linear_hdi_mean(values, hdi_prob=hdi_prob), digits)

    def degrees(values):
        mean, low, high = np.rad2deg(circ_hdi_centered(values, hdi_prob))
        return interval((mean, mean + (low - mean + 180) % 360 - 180,
                         mean + (high - mean + 180) % 360 - 180), 0)

    def names(prefix):
        return " + ".join([f"{prefix}Intercept", *([f"{prefix}{draws.effect}"] if draws.effect else [])])

    rows = {"Direction relative to the goal, μ (°)":
            ([degrees(c) for c in draws.mu.T], names("")),
            "Concentration within a bat, κ":
            ([linear(softplus(c)) for c in draws.eta_kappa.T], names("kappa_"))}
    if draws.logit_w is not None:
        rows["Share of directed bearings, ω"] = (
            [linear(inverse_logit(c), 2) for c in draws.logit_w.T], names("w_"))
    shared = {}
    if draws.direction_sd is not None:
        shared["Between bats: SD of the mean directions (°)"] = (
            linear(np.rad2deg(draws.direction_sd), 0), "1|tag_sigma")
    else:
        shared["Between bats: concentration of the mean directions, κ_μ"] = (
            linear(draws.direction_kappa), "1|tag_kappa")
    shared["Between bats: SD of κ, before softplus"] = (linear(draws.kappa_sd), "kappa_1|tag_sigma")
    if draws.w_sd is not None:
        shared["Between bats: SD of ω, on the logit scale"] = (linear(draws.w_sd), "w_1|tag_sigma")
    table = [[label, *values, "", name] for label, (values, name) in rows.items()]
    table += [[label, *[""] * len(TREATMENTS), value, name] for label, (value, name) in shared.items()]
    columns = ["Parameter", *TREATMENTS, "All treatments", "Name in the code"]
    return pd.DataFrame(table, columns=columns).set_index("Parameter")


def new_individual_density(post, theta, *, n_draws=1000, n_individuals=200, seed=123):
    """The posterior predictive density of a new bat at the angles ``theta``.

    Returns two arrays ``(4, n_draws, len(theta))``: the density of its
    bearings, and the density of its mean direction. In each posterior draw, the
    first is the average over ``n_individuals`` simulated bats, whose
    directions, concentrations and shares of directed bearings are drawn from
    the fitted differences between bats."""
    rng = np.random.default_rng(seed)
    draws = population_draws(post, n_draws)
    S = len(draws.mu)
    shape = (S, n_individuals)
    if draws.direction_kappa is not None:
        offset = vonmises.rvs(draws.direction_kappa[:, None], size=shape, random_state=rng)
    else:
        offset = rng.standard_normal(shape) * draws.direction_sd[:, None]
    z_kappa = rng.standard_normal(shape) * draws.kappa_sd[:, None]
    z_w = rng.standard_normal(shape) * draws.w_sd[:, None] if draws.w_sd is not None else None

    bearings = np.empty((len(TREATMENTS), S, len(theta)))
    directions = np.empty_like(bearings)
    for t in range(len(TREATMENTS)):
        mu = draws.mu[:, t, None]
        kappa = softplus(draws.eta_kappa[:, t, None] + z_kappa)
        w = 1.0 if z_w is None else inverse_logit(draws.logit_w[:, t, None] + z_w)
        for j, angle in enumerate(theta):
            directed = vonmises.pdf(angle, kappa, loc=mu + offset)
            bearings[t, :, j] = (w * directed + (1 - w) / (2 * np.pi)).mean(axis=1)
        away = np.asarray(theta)[None, :] - mu
        if draws.direction_kappa is not None:
            directions[t] = vonmises.pdf(away, draws.direction_kappa[:, None])
        else:  # a Normal distribution wrapped around the circle
            directions[t] = sum(norm.pdf(away + 2 * np.pi * turn, scale=draws.direction_sd[:, None])
                                for turn in range(-2, 3))
    return bearings, directions


def individual_density(post, df_track, theta, *, n_draws=500):
    """The density of the bearings of each observed bat at the angles ``theta``,
    from its own direction, concentration and share of directed bearings.
    Returns ``{tag: (n_draws, len(theta))}``."""
    draws = population_draws(post, n_draws)
    S = post.sizes["chain"] * post.sizes["draw"]
    index = np.linspace(0, S - 1, len(draws.mu)).round().astype(int) if len(draws.mu) < S else None
    offsets = {prefix: stack_draws(post[f"{prefix}1|tag"], index)
               for prefix in ("", "kappa_", "w_") if f"{prefix}1|tag" in post}
    levels = list(df_track["treatment"].cat.categories)
    treatment = df_track.drop_duplicates("tag").set_index("tag")["treatment"]
    tags = {str(tag): tag for tag in treatment.index}  # Bambi's coordinates are strings
    tags = [tags[str(tag)] for tag in post["1|tag"].coords[post["1|tag"].dims[-1]].values]
    out = {}
    for i, tag in enumerate(tags):
        t = levels.index(treatment[tag])
        directed = vonmises.pdf(np.asarray(theta)[None, :],
                                softplus(draws.eta_kappa[:, t] + offsets["kappa_"][:, i])[:, None],
                                loc=(draws.mu[:, t] + offsets[""][:, i])[:, None])
        w = 1.0 if draws.logit_w is None else inverse_logit(
            draws.logit_w[:, t] + offsets["w_"][:, i])[:, None]
        out[tag] = w * directed + (1 - w) / (2 * np.pi)
    return out


def observed_density(df_track, edges):
    """The observed density of bearings in the bins between ``edges``, averaged
    over the bats of each treatment, so that every bat counts equally.
    Shape (4, number of bins)."""
    out = []
    for _, treated in df_track.groupby("treatment", observed=True):
        out.append(np.mean([np.histogram(bat["HeadingRadians"], edges, density=True)[0]
                            for _, bat in treated.groupby("tag", observed=True)], axis=0))
    return np.array(out)


def sampling_checks(idata):
    """The convergence checks of a fit in one row: divergences, the highest
    R-hat and the lowest bulk and tail ESS over every parameter (circular for
    the directions)."""
    post = idata.posterior
    terms = ("Intercept", "treatment", "eyes", "1|tag", "1|tag_kappa", "1|tag_sigma")
    names = [name for prefix in ("", "kappa_", "w_") for term in terms
             if (name := f"{prefix}{term}") in post]
    angles = [name for name in ("Intercept", "treatment", "eyes", "1|tag") if name in post]
    checks = circular_summary(idata, var_names=names, circ_var_names=angles)
    divergences = (int(idata.sample_stats.diverging.sum()) if "sample_stats" in idata.children
                   else post.attrs["divergences"])
    return pd.Series({"divergences": divergences,
                      "highest R-hat": f"{checks['r_hat'].max():.3f}",
                      "lowest bulk ESS": int(checks["ess_bulk"].min()),
                      "lowest tail ESS": int(checks["ess_tail"].min())}, dtype=object)
