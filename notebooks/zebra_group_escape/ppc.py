"""Posterior predictive checks: the observed statistics beside simulated ones."""
import numpy as np
import pandas as pd

from unwrap.circular import circular_mean
from unwrap.predictive import predictive_check, quantile_bins

from .consensus import FULL_MODEL, new_individual_parameters, step_parameters
from .consensus_results import SUMMARY_HDI_PROB


def simulate_headings(idata, df, n_draws, rng, model=FULL_MODEL, new_seed=None):
    """``(n_draws, n_steps)`` simulated headings relative to the neighbor direction.

    Each step is simulated from its own predictors, including the observed previous heading.
    With ``new_seed`` the individuals are new ones from the population."""
    total = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
    draws = rng.choice(total, size=min(n_draws, total), replace=False)
    mu, kappa = (step_parameters(idata, df, draws, model) if new_seed is None
                 else new_individual_parameters(idata, df, draws, new_seed, model))
    return rng.vonmises(mu, kappa) - df["NeighborDirection"].to_numpy(float)


#: Labels of the steps before and after the approach (``Approach`` is 0 or 1).
APPROACH_LABELS = {0: "pre-approach", 1: "post-approach"}


def circular_sd(headings, axis):
    """The circular standard deviation in degrees, ``sqrt(-2 ln R)``.

    R is the mean resultant length. It is bounded at 1, and for most individuals after the
    approach it is so close to 1 that differences are hard to see. The circular standard
    deviation has no such bound."""
    R = np.hypot(np.cos(headings).mean(axis), np.sin(headings).mean(axis))
    return np.rad2deg(np.sqrt(-2 * np.log(np.clip(R, 1e-12, 1.0))))


def run_checks(idata, df, key, statistic, *, n_draws, n_bins, hdi_prob, seed, model=FULL_MODEL):
    """The population and the individual :func:`unwrap.predictive.predictive_check`.

    Population: ``n_bins`` quantile bins of ``key`` before and after the approach,
    with headings simulated for individuals drawn from the population (:func:`simulate_headings`). Individual:
    each individual before and after, with simulated headings of the same individual. Also returns
    the rows of each population group.
    """
    rng = np.random.default_rng(seed)
    rel_new = simulate_headings(idata, df, n_draws, rng, model, new_seed=seed)
    rel_same = simulate_headings(idata, df, n_draws, rng, model)
    rel_obs = df["RelativeHeading"].to_numpy(float)
    individual, individuals = pd.factorize(df["Individual"].astype(str), sort=True)
    approach = df["Approach"].to_numpy(int)
    bins = quantile_bins(key, n_bins)
    pop = predictive_check(rel_obs, rel_new, {"Approach": approach, "bin": bins},
                           statistic=statistic, prob=hdi_prob)
    indiv = predictive_check(rel_obs, rel_same, {"Individual": individual, "Approach": approach},
                             statistic=statistic, prob=hdi_prob)
    rows = [np.flatnonzero((approach == c) & (bins == k)) for c, k in zip(pop["Approach"], pop["bin"])]
    indiv["Individual"] = [individuals[t] for t in indiv["Individual"]]
    for table in (pop, indiv):
        table["Approach"] = table["Approach"].map(APPROACH_LABELS)
    return pop, indiv, rows


def ppc_stats(idata, df, *, statistic=circular_sd, n_draws=400, n_bins=8,
              hdi_prob=SUMMARY_HDI_PROB, seed=123, model=FULL_MODEL):
    """Posterior predictive check of how closely the headings agree with the neighbor direction.

    The circular standard deviation (``statistic``, :func:`circular_sd`) of the heading
    relative to the neighbor direction, observed and in ``n_draws`` replicated data sets
    (:func:`simulate_headings`), in bins of the neighbor alignment and for each individual,
    before and after the approach. An individual with a single step before or after it has no standard
    deviation there and is left out. Returns the two tables of :func:`run_checks`; ``alignment`` is the
    mean alignment of a bin.
    """
    alignment = df["NeighborAlignment_R"].to_numpy(float)
    pop, indiv, rows = run_checks(idata, df, alignment, statistic, n_draws=n_draws,
                                  n_bins=n_bins, hdi_prob=hdi_prob, seed=seed, model=model)
    pop["alignment"] = [float(alignment[r].mean()) for r in rows]
    return pop, indiv[indiv["n"] > 1].reset_index(drop=True)


def ppc_individual_alignment(idata, df, *, statistic=circular_sd, n_draws=400,
                             n_bins=3, hdi_prob=SUMMARY_HDI_PROB, seed=123, model=FULL_MODEL):
    """Posterior predictive check of the alignment effect of each individual.

    As :func:`ppc_stats`, in ``n_bins`` bins at the quantiles of each
    individual's own neighbor alignment before and after the approach. Bins with fewer than
    two steps are left out. Returns one row per individual, before or after the approach, and bin.
    """
    rng = np.random.default_rng(seed)
    rel_pp = simulate_headings(idata, df, n_draws, rng, model)
    rel_obs = df["RelativeHeading"].to_numpy(float)
    alignment = df["NeighborAlignment_R"].to_numpy(float)
    groups = df.groupby([df["Individual"].astype(str).to_numpy(), df["Approach"].to_numpy(int)])
    tables = []
    for (individual, approach), steps in groups.indices.items():
        bins = quantile_bins(alignment[steps], n_bins)
        for k in range(n_bins):
            cell = steps[bins == k]
            if cell.size < 2:
                continue
            table = predictive_check(rel_obs[cell], rel_pp[:, cell], statistic=statistic, prob=hdi_prob)
            tables.append(table.assign(Individual=individual, Approach=APPROACH_LABELS[approach], bin=k,
                                       alignment=float(alignment[cell].mean())))
    return pd.concat(tables, ignore_index=True)


def ppc_direction_stats(idata, df, *, by="alignment", n_draws=400,
                        n_bins=8, hdi_prob=SUMMARY_HDI_PROB,
                        seed=123, model=FULL_MODEL):
    """Posterior predictive check of the mean directions.

    As :func:`ppc_stats` for the circular mean of the heading relative to the
    neighbor direction, in degrees (0 = travelling in the neighbor direction, positive =
    clockwise of it).

    ``by`` chooses the population bins: ``"alignment"`` (quantiles of neighbor
    alignment, column ``alignment``; the alignment changes
    the concentrations only) or ``"neighbor_direction"`` (quantiles of the neighbor direction,
    unwrapped around its circular mean; column ``neighbor_direction`` holds
    the bin's circular-mean compass bearing in degrees, ``[0, 360)``).
    """
    heading = df["NeighborDirection"].to_numpy(float)
    if by == "alignment":
        key = df["NeighborAlignment_R"].to_numpy(float)
    elif by == "neighbor_direction":
        centre = np.arctan2(np.sin(heading).mean(), np.cos(heading).mean())
        key = np.angle(np.exp(1j * (heading - centre)))
    else:
        raise ValueError(f"by must be 'alignment' or 'neighbor_direction', not {by!r}")
    pop, indiv, rows = run_checks(idata, df, key, "mean_direction", n_draws=n_draws,
                                  n_bins=n_bins, hdi_prob=hdi_prob, seed=seed, model=model)
    angles = ["observed", "ppc_mean", "ppc_low", "ppc_high"]
    for table in (pop, indiv):
        table[angles] = np.rad2deg(table[angles])
    pop[by] = [float(key[r].mean()) if by == "alignment"
               else float(np.rad2deg(circular_mean(heading[r])) % 360.0) for r in rows]
    return pop, indiv
