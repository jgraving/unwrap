"""Density, ELPD and alignment at the directions that the two hypotheses predict."""
import numpy as np
import pandas as pd

from unwrap.intervals import linear_hdi
from unwrap.mixture import (
    LOG_UNIFORM, compare_directions, mixture_alignment, mixture_log_density)
from unwrap.posterior import stack_draws

from .settings import Z, HDI_PROB

#: The direction that each hypothesis predicts: on with the optic flow, or
#: left or right towards a swarm (vectorial encoding).
OPTIC_FLOW = 0.0
VECTORIAL_ENCODING = (-np.pi / 2, np.pi / 2)


def mixture_parameters(trace_bimodal, level=""):
    """``mu``, ``kappa`` and ``w`` of the mixture with the draws on the first
    axis and the components on the last: per locust, or of the population with
    ``level="_pop"``."""
    posterior = trace_bimodal["posterior"]
    return tuple(stack_draws(posterior[f"{name}{level}_sorted"])
                 for name in ("mu", "kappa", "weights"))


def hypothesis_log_densities(trace_bimodal, level=""):
    """Log predictive density at each hypothesis's direction, per draw."""
    parameters = mixture_parameters(trace_bimodal, level)
    return {"optic flow": mixture_log_density(OPTIC_FLOW, *parameters),
            "vectorial encoding": mixture_log_density(VECTORIAL_ENCODING, *parameters)}


def with_pooled(log_densities):
    """The locusts' log densities with a last column for their mean per draw."""
    return {name: np.column_stack([values, values.mean(axis=1)])
            for name, values in log_densities.items()}


def elpd_and_se(log_density):
    """Mean of the log density over the draws and its standard error."""
    return (log_density.mean(axis=0),
            log_density.std(axis=0, ddof=1) / np.sqrt(len(log_density)))


def hypothesis_density_stats(trace_bimodal):
    """Population predictive density at the two hypotheses' directions: the
    median and 90% HDI. Returns ``centers`` (2,), ``xerr`` (2, 2) and the
    uniform baseline ``p_uniform``."""
    table = compare_directions(hypothesis_log_densities(trace_bimodal, "_pop"),
                               prob=HDI_PROB)
    centers = table["density"].to_numpy()
    return {"centers": centers,
            "xerr": np.vstack([centers - table["lo"], table["hi"] - centers]),
            "p_uniform": np.exp(LOG_UNIFORM)}


def hypothesis_elpd_stats(trace_bimodal):
    """Population ELPD (mean of the per-draw log predictive densities) at
    the hypothesized directions with +/- Z standard errors. Returns ``elpds``
    (2,), ``xerr`` (2,) and the log-uniform reference ``logp_uniform``."""
    elpd, se = np.transpose([elpd_and_se(values) for values in
                             hypothesis_log_densities(trace_bimodal, "_pop").values()])
    return {"elpds": elpd, "xerr": Z * se, "logp_uniform": LOG_UNIFORM}


def hypothesis_individual_stats(trace_bimodal):
    """Each locust's predictive density at the two hypotheses' directions
    (median and 90% HDI) and the probability that vectorial encoding has the
    higher one, with a last row for the mean over locusts."""
    table = compare_directions(with_pooled(hypothesis_log_densities(trace_bimodal)),
                               prob=HDI_PROB)
    forward, side = (rows for _, rows in table.groupby("hypothesis", sort=False))
    return {
        "center_f_all": forward["density"].to_numpy(),
        "center_p_all": side["density"].to_numpy(),
        "hdi_f_all": forward[["lo", "hi"]].to_numpy(),
        "hdi_p_all": side[["lo", "hi"]].to_numpy(),
        "p_VE_gt_OF_all": side["highest"].to_numpy(),
        "n_ind": len(forward) - 1,
        "p_uniform": np.exp(LOG_UNIFORM),
    }


def hypothesis_elpd_individual_stats(trace_bimodal):
    """Each locust's ELPD at the two hypotheses' directions with its standard
    error, and the probability that vectorial encoding has the higher density,
    with a last row for the mean over locusts (not the sum)."""
    forward, side = with_pooled(hypothesis_log_densities(trace_bimodal)).values()
    (elpd_f, se_f), (elpd_p, se_p) = elpd_and_se(forward), elpd_and_se(side)
    return {
        "elpd_f_all": elpd_f, "elpd_p_all": elpd_p,
        "se_f_all": se_f, "se_p_all": se_p,
        "p_gt_all": (side > forward).mean(axis=0),
        "n_ind": forward.shape[1] - 1,
        "logp_uniform": LOG_UNIFORM,
    }


def hypothesis_alignments(trace_bimodal, level=""):
    """Alignment of the component means with each hypothesis, per draw: the
    cosine to forward, and to the left-right axis."""
    mu, _, w = mixture_parameters(trace_bimodal, level)
    return (mixture_alignment(OPTIC_FLOW, mu, w),
            mixture_alignment(np.pi / 2, mu, w, axial=True))


def population_alignment_stats(trace_bimodal):
    """Population alignment with the two hypotheses, means and 90% HDIs.
    Returns ``means`` (2,) and ``xerr`` (2, 2)."""
    draws = np.column_stack(hypothesis_alignments(trace_bimodal, "_pop"))
    means = draws.mean(axis=0)
    lo, hi = linear_hdi(draws, HDI_PROB, axis=0)
    return {"means": means, "xerr": np.vstack([means - lo, hi - means])}


def individual_alignment_stats(trace_bimodal):
    """Each locust's alignment with the two hypotheses, means and 90% HDIs,
    and the probability that vectorial encoding has the higher one."""
    forward, side = hypothesis_alignments(trace_bimodal)
    return {
        "mean_f": forward.mean(axis=0), "mean_p": side.mean(axis=0),
        "hdi_f": np.column_stack(linear_hdi(forward, HDI_PROB, axis=0)),
        "hdi_p": np.column_stack(linear_hdi(side, HDI_PROB, axis=0)),
        "p_VE_gt_OF": (side > forward).mean(axis=0),
        "n_ind": forward.shape[1],
    }


def hypothesis_table(trace_bimodal):
    """The comparison of the two hypotheses for the population as a table: the
    predictive density at each direction (median and 90% HDI), their ratio, and
    the posterior probability that the lateral density is higher."""
    forward, lateral = (np.exp(np.ravel(v)) for v in
                        hypothesis_log_densities(trace_bimodal, "_pop").values())
    rows = {"Forward, 0° (optic flow)": forward,
            "Lateral, ±90° (vectorial encoding)": lateral,
            "Lateral / forward": lateral / forward}
    table = pd.DataFrame(
        {name: [np.median(x), *linear_hdi(x, HDI_PROB)] for name, x in rows.items()},
        index=["median", "low", "high"]).T
    table.attrs["p_lateral_higher"] = float((lateral > forward).mean())
    return table
