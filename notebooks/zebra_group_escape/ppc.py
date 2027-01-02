"""Posterior predictive checks: the observed statistics beside simulated ones."""
from types import SimpleNamespace

import numpy as np
import pandas as pd

from unwrap.circular import circular_mean
from unwrap.predictive import predictive_check, quantile_bins

from .models import kappa_from_eta
from .step_terms import (
    SUMMARY_HDI_PROB, flat_draws, observation_terms, step_kappa_eta, group_draws,
)


def new_individuals(idata, seed):
    """A copy of ``idata`` in which every zebra is a new one from the population.

    In each posterior draw, the zebras' offsets in direction and concentration and
    their slopes are replaced with draws from the distribution of the zebras."""
    rng = np.random.default_rng(seed)
    posterior = idata.posterior.dataset if hasattr(idata.posterior, "dataset") else idata.posterior
    new = {}
    for name in posterior.data_vars:
        if not str(name).endswith("|Track"):
            continue
        shape = posterior[name].shape
        if f"{name}_kappa" in posterior:
            values = rng.vonmises(0.0, posterior[f"{name}_kappa"].to_numpy()[..., None], shape)
        else:
            values = rng.normal(0.0, posterior[f"{name}_sigma"].to_numpy()[..., None], shape)
        new[name] = (posterior[name].dims, values)
    return SimpleNamespace(posterior=posterior.assign(new))


def simulate_rel_heading(idata, df, n_draws, rng):
    """``(n_draws, n_steps)`` posterior predictive headings relative to the neighbor direction.

    Each replicate simulates a travel direction for every observed step from
    the full "× alignment" model (the step's neighbor direction and
    alignment, the approach, and the zebra's direction and concentration
    offsets, and the step's speed) for one posterior draw.
    """
    b0 = flat_draws(idata, "Intercept"); b1 = flat_draws(idata, "Approach")
    b_i, tracks = group_draws(idata, "1|Track")
    j = np.array([tracks.index(t) for t in df["Track"].astype(str)])
    x = df["Approach"].to_numpy(float)
    g = df["GroupHeading"].to_numpy(float)
    draws = rng.choice(b0.size, size=min(n_draws, b0.size), replace=False)
    mu_obs, _ = observation_terms(idata.posterior, df, x, draws=draws)
    out = np.empty((draws.size, len(df)))
    for c in range(0, draws.size, 50):
        dc = draws[c:c + 50]
        kappa_c = kappa_from_eta(step_kappa_eta(idata, df, dc))
        for k, s in enumerate(dc):
            d = c + k
            mo = mu_obs if np.isscalar(mu_obs) else mu_obs[d]
            mu = g + b0[s] + x * b1[s] + b_i[s, j] + mo
            out[d] = rng.vonmises(mu, kappa_c[k]) - g
    return out


def simulate_headings(idata, df, n_draws, rng, spec=None, new_seed=None):
    """``(n_draws, n_steps)`` simulated headings relative to the neighbor direction.

    With ``spec`` the fit is a model of :mod:`consensus`, otherwise one of :mod:`models`.
    Each step is simulated from its own predictors, including the observed previous heading.
    With ``new_seed`` the zebras are new ones from the population."""
    if spec is None:
        return simulate_rel_heading(idata if new_seed is None else new_individuals(idata, new_seed),
                                    df, n_draws, rng)
    from . import consensus

    total = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    draws = rng.choice(total, size=min(n_draws, total), replace=False)
    mu, kappa = (consensus.step_parameters(idata, df, draws, spec) if new_seed is None
                 else consensus.new_zebra_parameters(idata, df, draws, new_seed, spec))
    return rng.vonmises(mu, kappa) - df["GroupHeading"].to_numpy(float)


#: Labels of the two periods (the ``Approach`` indicator).
PERIODS = {0: "pre-approach", 1: "post-approach"}


def circular_sd(headings, axis):
    """The circular standard deviation in degrees, ``sqrt(-2 ln R)``.

    R is the mean resultant length. It is bounded at 1, and for most zebras after the
    approach it is so close to 1 that differences are hard to see. The circular standard
    deviation has no such bound."""
    R = np.hypot(np.cos(headings).mean(axis), np.sin(headings).mean(axis))
    return np.rad2deg(np.sqrt(-2 * np.log(np.clip(R, 1e-12, 1.0))))


def run_checks(idata, df, key, statistic, *, n_draws, n_bins, hdi_prob, seed, spec=None):
    """The population and the individual :func:`unwrap.predictive.predictive_check`.

    Population: ``n_bins`` quantile bins of ``key`` before and after the approach,
    with headings simulated for zebras drawn from the population (:func:`simulate_headings`). Individual:
    each zebra before and after, with simulated headings of the same zebra. Also returns
    the rows of each population group.
    """
    rng = np.random.default_rng(seed)
    rel_new = simulate_headings(idata, df, n_draws, rng, spec, new_seed=seed)
    rel_same = simulate_headings(idata, df, n_draws, rng, spec)
    rel_obs = df["RelHeading"].to_numpy(float)
    individual, tracks = pd.factorize(df["Track"].astype(str), sort=True)
    period = df["Approach"].to_numpy(int)
    bins = quantile_bins(key, n_bins)
    pop = predictive_check(rel_obs, rel_new, {"Condition": period, "bin": bins},
                           statistic=statistic, prob=hdi_prob)
    indiv = predictive_check(rel_obs, rel_same, {"Track": individual, "Condition": period},
                             statistic=statistic, prob=hdi_prob)
    rows = [np.flatnonzero((period == c) & (bins == k)) for c, k in zip(pop["Condition"], pop["bin"])]
    indiv["Track"] = [tracks[t] for t in indiv["Track"]]
    for table in (pop, indiv):
        table["Condition"] = table["Condition"].map(PERIODS)
    return pop, indiv, rows


def ppc_stats(idata, df, *, statistic=circular_sd, n_draws=400, n_bins=8,
              hdi_prob=SUMMARY_HDI_PROB, seed=123, spec=None):
    """Posterior predictive check of how closely the zebras follow the group.

    The circular standard deviation (``statistic``, :func:`circular_sd`) of the heading
    relative to the neighbor direction, observed and in ``n_draws`` replicated data sets
    (:func:`simulate_rel_heading`), in bins of the group alignment and for each zebra,
    before and after the approach. A zebra with a single step in a period has no standard
    deviation there and is left out. Returns the two tables of :func:`run_checks`; ``alignment`` is the
    mean alignment of a bin.
    """
    alignment = df["GroupAlignment"].to_numpy(float)
    pop, indiv, rows = run_checks(idata, df, alignment, statistic, n_draws=n_draws,
                                  n_bins=n_bins, hdi_prob=hdi_prob, seed=seed, spec=spec)
    pop["alignment"] = [float(alignment[r].mean()) for r in rows]
    return pop, indiv[indiv["n"] > 1].reset_index(drop=True)


def ppc_individual_alignment(idata, df, *, statistic=circular_sd, n_draws=400,
                             n_bins=3, hdi_prob=SUMMARY_HDI_PROB, seed=123, spec=None):
    """Posterior predictive check of each zebra's alignment effect.

    As :func:`ppc_stats`, in ``n_bins`` bins at the quantiles of each zebra's
    own group alignment before and after the approach. Bins with fewer than
    two steps are left out. Returns one row per zebra, period and bin.
    """
    rng = np.random.default_rng(seed)
    rel_pp = simulate_headings(idata, df, n_draws, rng, spec)
    rel_obs = df["RelHeading"].to_numpy(float)
    alignment = df["GroupAlignment"].to_numpy(float)
    groups = df.groupby([df["Track"].astype(str).to_numpy(), df["Approach"].to_numpy(int)])
    tables = []
    for (track, period), steps in groups.indices.items():
        bins = quantile_bins(alignment[steps], n_bins)
        for k in range(n_bins):
            cell = steps[bins == k]
            if cell.size < 2:
                continue
            table = predictive_check(rel_obs[cell], rel_pp[:, cell], statistic=statistic, prob=hdi_prob)
            tables.append(table.assign(Track=track, Condition=PERIODS[period], bin=k,
                                       alignment=float(alignment[cell].mean())))
    return pd.concat(tables, ignore_index=True)


def ppc_direction_stats(idata, df, *, by="alignment", n_draws=400,
                        n_bins=8, hdi_prob=SUMMARY_HDI_PROB,
                        seed=123, spec=None):
    """Posterior predictive check of the zebras' mean direction.

    As :func:`ppc_stats` for the circular mean of the heading relative to the
    neighbor direction, in degrees (0 = travelling with the group, positive =
    clockwise of it).

    ``by`` chooses the population bins: ``"alignment"`` (quantiles of group
    alignment, column ``alignment``; alignment is not in the mean model, so
    a flat offset is what the model predicts) or ``"group_direction"``
    (quantiles of the group's compass heading, the mean model's offset,
    unwrapped around its circular mean; column ``group_direction`` holds
    the bin's circular-mean compass bearing in degrees, ``[0, 360)``).
    """
    heading = df["GroupHeading"].to_numpy(float)
    if by == "alignment":
        key = df["GroupAlignment"].to_numpy(float)
    elif by == "group_direction":
        centre = np.arctan2(np.sin(heading).mean(), np.cos(heading).mean())
        key = np.angle(np.exp(1j * (heading - centre)))
    else:
        raise ValueError(f"by must be 'alignment' or 'group_direction', not {by!r}")
    pop, indiv, rows = run_checks(idata, df, key, "mean_direction", n_draws=n_draws,
                                  n_bins=n_bins, hdi_prob=hdi_prob, seed=seed, spec=spec)
    angles = ["observed", "ppc_mean", "ppc_low", "ppc_high"]
    for table in (pop, indiv):
        table[angles] = np.rad2deg(table[angles])
    pop[by] = [float(key[r].mean()) if by == "alignment"
               else float(np.rad2deg(circular_mean(heading[r])) % 360.0) for r in rows]
    return pop, indiv
