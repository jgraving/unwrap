"""What each model of the bat homing notebook says about the four treatments:
the table of its population parameters, its population-level posterior predictive
density and its convergence checks. Every function takes the Bambi fit of any
of the four models. Re-exported by :mod:`bat_homing.posthoc`.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
from scipy.special import ive
from scipy.stats import vonmises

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
    each treatment, and the parameters for the differences between individuals, which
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

    rows = {"Mean direction relative to the goal, μ (°)":
            ([degrees(c) for c in draws.mu.T], names("")),
            "Within-individual concentration, κ":
            ([linear(softplus(c)) for c in draws.eta_kappa.T], names("kappa_"))}
    if draws.logit_w is not None:
        rows["Mixture weight, p(directed), ω"] = (
            [linear(inverse_logit(c), 2) for c in draws.logit_w.T], names("w_"))
    shared = {}
    if draws.direction_sd is not None:
        shared["Between individuals: SD of the mean directions (°)"] = (
            linear(np.rad2deg(draws.direction_sd), 0), "1|tag_sigma")
    else:
        shared["Between-individual concentration, κ_μ"] = (
            linear(draws.direction_kappa), "1|tag_kappa")
    shared["Between individuals: SD of κ, before softplus"] = (linear(draws.kappa_sd), "kappa_1|tag_sigma")
    if draws.w_sd is not None:
        shared["Between individuals: SD of ω, on the logit scale"] = (linear(draws.w_sd), "w_1|tag_sigma")
    table = [[label, *values, "", name] for label, (values, name) in rows.items()]
    table += [[label, *[""] * len(TREATMENTS), value, name] for label, (value, name) in shared.items()]
    columns = ["Parameter", *TREATMENTS, "All treatments", "Name in the code"]
    return pd.DataFrame(table, columns=columns).set_index("Parameter")


#: Harmonics of the Fourier series of the predicted densities.
HARMONICS = np.arange(1, 41)


def von_mises_harmonics(kappa):
    """Fourier coefficients of a von Mises density, for each value of ``kappa``:
    an array with one more axis, over ``HARMONICS``."""
    kappa = np.asarray(kappa, dtype=float)[..., None]
    return ive(HARMONICS, kappa) / ive(0, kappa)


def fourier_density(mu, coefficients, theta):
    """The densities (draws, angles) at ``theta`` with the Fourier ``coefficients``
    (draws, harmonics) around the directions ``mu``."""
    turn = np.exp(1j * HARMONICS * np.asarray(mu)[:, None])
    wave = np.exp(-1j * np.outer(HARMONICS, theta))
    return (1 + 2 * ((coefficients * turn) @ wave).real) / (2 * np.pi)


def new_individual_density(post, theta, *, n_draws=None, n_nodes=20, kernel=None):
    """The population-level posterior predictive density at the angles ``theta``.

    Returns two arrays ``(4, n_draws, len(theta))``: the density of the
    bearings, and the density of the mean directions. In each posterior draw, the
    first is the average over the fitted population of bats, who differ in
    direction, concentration and mixture weight. It is calculated without
    simulation: as a Fourier series over the angle, in which the average over the
    directions is a product, and with Gauss-Hermite quadrature (``n_nodes``) over
    the concentrations and weights. All draws are used unless ``n_draws`` is set.

    With ``kernel``, the concentration of a von Mises kernel, the density of the
    bearings is smoothed with it, for a comparison with a kernel density of the data."""
    draws = population_draws(post, n_draws)
    z, node_weight = np.polynomial.hermite_e.hermegauss(n_nodes)
    node_weight = node_weight / node_weight.sum()
    smoothing = 1.0 if kernel is None else von_mises_harmonics(kernel)
    if draws.direction_kappa is not None:
        spread = von_mises_harmonics(draws.direction_kappa)
    else:  # a Normal distribution wrapped around the circle
        spread = np.exp(-0.5 * (HARMONICS * draws.direction_sd[:, None]) ** 2)
    bearings, directions = [], []
    for t in range(len(TREATMENTS)):
        mu = draws.mu[:, t]
        kappa = softplus(draws.eta_kappa[:, t, None] + draws.kappa_sd[:, None] * z)
        coefficients = np.einsum("k,skm->sm", node_weight, von_mises_harmonics(kappa))
        if draws.logit_w is not None:
            w = inverse_logit(draws.logit_w[:, t, None] + draws.w_sd[:, None] * z)
            coefficients = coefficients * (w @ node_weight)[:, None]
        bearings.append(fourier_density(mu, coefficients * spread * smoothing, theta))
        directions.append(fourier_density(mu, spread, theta))
    return np.array(bearings), np.array(directions)


def individual_density(post, df_track, theta, *, n_draws=4000, kernel=None):
    """The density of the bearings of each observed bat at the angles ``theta``,
    from its own direction, concentration and mixture weight, smoothed with a von
    Mises ``kernel`` as in :func:`new_individual_density`, or with the concentration
    that the function ``kernel`` gives for the number of bearings of the bat.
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
    n = df_track["tag"].value_counts()
    out = {}
    for i, tag in enumerate(tags):
        t = levels.index(treatment[tag])
        mu = draws.mu[:, t] + offsets[""][:, i]
        kappa = softplus(draws.eta_kappa[:, t] + offsets["kappa_"][:, i])
        if kernel is None:
            directed = vonmises.pdf(np.asarray(theta)[None, :], kappa[:, None], loc=mu[:, None])
        else:
            width = kernel(n[tag]) if callable(kernel) else kernel
            directed = fourier_density(
                mu, von_mises_harmonics(kappa) * von_mises_harmonics(width), theta)
        w = 1.0 if draws.logit_w is None else inverse_logit(
            draws.logit_w[:, t] + offsets["w_"][:, i])[:, None]
        out[tag] = w * directed + (1 - w) / (2 * np.pi)
    return out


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
