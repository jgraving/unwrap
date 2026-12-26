"""Three estimates of the population's heading density: the model, a histogram and a KDE."""
import numpy as np
import pandas as pd

from unwrap.bootstrap import bootstrap_histogram, bootstrap_kde
from unwrap.intervals import linear_hdi
from unwrap.mixture import vonmises_mixture_logpdf

from .settings import N_POINTS, HDI_PROB

# Magic constants from the original analysis (kept verbatim).
N_BINS = 16           # histogram bins over the full circle
N_BOOTSTRAPS = 1000   # population bootstrap reps
KAPPA_KDE_POP = 30.0  # fixed KDE kernel concentration (population KDE)
BOOTSTRAP_SEED = 123  # population bootstrap seed (deterministic pipeline)


def population_density(trace_bimodal):
    """Posterior predictive density of the population mixture on a 360-point
    grid (-pi..pi): the median and pointwise 90% HDI (on the log scale)
    across posterior draws of (mu_pop, kappa_pop, weights_pop).

    Returns a dict with keys ``angles``, ``density_median``,
    ``density_lower``, ``density_upper``."""
    posterior = trace_bimodal["posterior"]
    mu_p = posterior["mu_pop_sorted"].values.reshape(-1, 2)
    kappa_p = posterior["kappa_pop_sorted"].values.reshape(-1, 2)
    weights_p = posterior["weights_pop_sorted"].values.reshape(-1, 2)

    angle_values = np.linspace(-np.pi, np.pi, N_POINTS)
    logp_values = vonmises_mixture_logpdf(
        angle_values, mu_p[:, None], kappa_p[:, None], weights_p[:, None])

    logp_median = np.median(logp_values, axis=0)
    logp_lower, logp_upper = linear_hdi(logp_values, HDI_PROB, axis=0)

    return {
        "angles": angle_values,
        "density_lower": np.exp(logp_lower),
        "density_median": np.exp(logp_median),
        "density_upper": np.exp(logp_upper),
    }


def bootstrap_histogram_stats(df, n_bins=N_BINS, n_bootstraps=N_BOOTSTRAPS):
    """Bootstrap of the mean histogram of the animals (animals resampled with
    replacement, then their steps): bin centers, median and pointwise 90% HDI,
    as ``hist_bin_centers``, ``hist_median``, ``hist_lower_bounds``,
    ``hist_upper_bounds``, ``hist_errors``."""
    centers, histograms = bootstrap_histogram(
        df["direction"], n_bins, df["animal_id"], n_boot=n_bootstraps, seed=BOOTSTRAP_SEED)
    median = np.median(histograms, axis=0)
    lower, upper = linear_hdi(histograms, HDI_PROB, axis=0)
    return {
        "hist_bin_centers": centers,
        "hist_median": median,
        "hist_lower_bounds": lower,
        "hist_upper_bounds": upper,
        "hist_errors": np.array([median - lower, upper - median]),
    }


def bootstrap_kde_stats(df, kappa=KAPPA_KDE_POP, n_bootstraps=N_BOOTSTRAPS,
                        n_points=N_POINTS):
    """The same bootstrap of the animals' mean von Mises KDE: the grid
    ``kde_angles`` with ``kde_median``, ``kde_lower_bounds`` and
    ``kde_upper_bounds``."""
    angles = np.linspace(-np.pi, np.pi, n_points)
    densities = bootstrap_kde(df["direction"], angles, kappa, df["animal_id"],
                              n_boot=n_bootstraps, seed=BOOTSTRAP_SEED)
    lower, upper = linear_hdi(densities, HDI_PROB, axis=0)
    return {
        "kde_angles": angles,
        "kde_median": np.median(densities, axis=0),
        "kde_lower_bounds": lower,
        "kde_upper_bounds": upper,
    }


def population_validation_stats(trace_bimodal, df):
    """All three population-level directional density estimates (the
    bimodal model's posterior predictive density plus the bootstrap
    histogram and von Mises KDE baselines) in one dict, for the cartesian
    and polar validation figures."""
    return {
        **population_density(trace_bimodal),
        **bootstrap_histogram_stats(df),
        **bootstrap_kde_stats(df),
    }


def population_table(trace):
    """Mean and 90% HDI of the population parameters of either model
    (``bambi_fit.component_parameters``). Directions are in degrees, the
    concentrations are values of kappa, and the SDs are on the scale of the link
    (softplus for the concentrations and logit for the mixture weight)."""
    from unwrap.circular import circular_mean
    from unwrap.intervals import circ_hdi, linear_hdi_mean

    post = trace["posterior"]
    rows = {}

    def add(label, values, direction=False):
        x = np.ravel(np.asarray(values))
        if direction:
            low, high = np.ravel(circ_hdi(x, HDI_PROB))
            rows[label] = np.degrees([circular_mean(x), low, high])
        else:
            rows[label] = linear_hdi_mean(x, HDI_PROB)

    if "mu_pop_sorted" in post:
        for k, side in enumerate(("Component 1", "Component 2")):
            add(f"{side}: mean direction (degrees)", post["mu_pop_sorted"][..., k], direction=True)
            add(f"{side}: concentration between locusts, κ_μ", post["mu_kappa_sorted"][..., k])
            add(f"{side}: concentration within locusts, κ", post["kappa_pop_sorted"][..., k])
            add(f"{side}: SD of κ between locusts", post["kappa_sigma_sorted"][..., k])
        add("Mixture weight of component 1, ω", post["weights_pop_sorted"][..., 0])
        add("SD of ω between locusts", post["logit_sigma"])
    else:
        add("Mean direction μ₀ (degrees)", post["mu_pop"], direction=True)
        add("Concentration between locusts, κ_μ", post["mu_kappa"])
        add("Concentration within locusts, κ₀", np.logaddexp(0.0, post["kappa_log_pop"]))
        add("SD of κ between locusts, σ_κ", post["kappa_sigma"])
    return pd.DataFrame(rows, index=["mean", "low", "high"]).T
