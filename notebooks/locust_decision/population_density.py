"""The population's heading density under the model with two directions."""
import numpy as np
import pandas as pd

from unwrap.intervals import linear_hdi
from unwrap.mixture import vonmises_mixture_logpdf

from .settings import N_POINTS, HDI_PROB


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
            add(f"{side}: between-individual concentration, κ_μ", post["mu_kappa_sorted"][..., k])
            add(f"{side}: within-individual concentration, κ", post["kappa_pop_sorted"][..., k])
            add(f"{side}: SD of κ between individuals", post["kappa_sigma_sorted"][..., k])
        add("Mixture weight of component 1, ω", post["weights_pop_sorted"][..., 0])
        add("SD of ω between individuals", post["logit_sigma"])
    else:
        add("Mean direction μ₀ (degrees)", post["mu_pop"], direction=True)
        add("Between-individual concentration, κ_μ", post["mu_kappa"])
        add("Within-individual concentration, κ₀", np.logaddexp(0.0, post["kappa_log_pop"]))
        add("SD of κ between individuals, σ_κ", post["kappa_sigma"])
    return pd.DataFrame(rows, index=["mean", "low", "high"]).T
