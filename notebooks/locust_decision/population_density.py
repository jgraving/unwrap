"""Three estimates of the population's heading density: the model, a histogram and a KDE."""
import numpy as np
import pymc as pm
import pytensor.tensor as pt
from joblib import Parallel, delayed
from numba import jit

from unwrap.circular import von_mises_kde as _von_mises_kde, wrap_pi as wrap_pm_pi

from .mixture_density import N_POINTS, HDI_PROB, pointwise_hdi

# Magic constants from the original analysis (kept verbatim).
N_BINS = 16           # histogram bins over the full circle
N_BOOTSTRAPS = 1000   # population bootstrap reps
KAPPA_KDE_POP = 30.0  # fixed KDE kernel concentration (population KDE)
BOOTSTRAP_SEED = 123  # population bootstrap seed (deterministic pipeline)


def population_density(trace_bimodal):
    """Posterior predictive density of the population mixture on a 360-point
    grid (-pi..pi): the median and pointwise 90% HDI (on the log scale)
    across posterior draws of (mu_pop, kappa_pop, weights_pop), via a compiled logp.

    Returns a dict with keys ``angles``, ``density_median``,
    ``density_lower``, ``density_upper``."""
    posterior = trace_bimodal["posterior"]
    mu_p = posterior["mu_pop_sorted"].values.reshape(-1, 2)
    kappa_p = posterior["kappa_pop_sorted"].values.reshape(-1, 2)
    weights_p = posterior["weights_pop_sorted"].values.reshape(-1, 2)

    angles_var = pt.vector("angles")
    components = pm.VonMises.dist(mu=mu_p[:, None], kappa=kappa_p[:, None])
    mixture = pm.Mixture.dist(w=weights_p[:, None], comp_dists=components)
    logp = pm.logp(mixture, angles_var[None, :])
    logp_fn = pm.compile([angles_var], logp)

    angle_values = np.linspace(-np.pi, np.pi, N_POINTS).astype(np.float64)
    logp_values = logp_fn(angle_values)

    logp_median = np.median(logp_values, axis=0)
    logp_lower, logp_upper = pointwise_hdi(logp_values, HDI_PROB, axis=0)

    return {
        "angles": angle_values,
        "density_lower": np.exp(logp_lower),
        "density_median": np.exp(logp_median),
        "density_upper": np.exp(logp_upper),
    }


def _hierarchical_bootstrap(data, labels, compute_func, n_bootstraps,
                            n_jobs=-1, random_state=None):
    """Two-stage hierarchical bootstrap:
      (1) Bootstrap labels (clusters) with replacement.
      (2) For each selected label, bootstrap its observations with
          replacement.
      (3) Aggregate per-label results (mean along axis=0).

    Each iteration draws from its own seed (the seeds are pre-drawn from
    ``random_state``), so the result is reproducible and independent of the
    number of parallel workers.
    """
    data = np.asarray(data, float)
    labels = np.asarray(labels)

    rng = np.random.default_rng(random_state)

    unique_labels, inverse = np.unique(labels, return_inverse=True)
    label_to_indices = [np.flatnonzero(inverse == i)
                        for i in range(len(unique_labels))]
    n_labels = len(unique_labels)

    def single_bootstrap(seed):
        r = np.random.default_rng(seed)
        sampled_label_ids = r.integers(
            0, n_labels, size=n_labels, endpoint=False)
        per_label_results = []
        for lid in sampled_label_ids:
            idx = label_to_indices[lid]
            boot_idx = idx[r.integers(0, len(idx), size=len(idx), endpoint=False)]
            per_label_results.append(compute_func(data[boot_idx]))
        per_label_results = np.array(per_label_results)
        # duplicates are naturally weighted by multiplicity
        return np.mean(per_label_results, axis=0)

    seeds = rng.integers(0, np.iinfo(np.int32).max, size=n_bootstraps, endpoint=False)

    bootstrap_results = Parallel(n_jobs=n_jobs)(
        delayed(single_bootstrap)(int(s)) for s in seeds)

    return np.asarray(bootstrap_results)


def _bootstrap_summary_stats(bootstrap_samples, axis=0, prob=HDI_PROB):
    """Median and pointwise HDI bounds across bootstrap iterations."""
    median = np.median(bootstrap_samples, axis=axis)
    lower_bounds, upper_bounds = pointwise_hdi(bootstrap_samples, prob, axis=axis)
    errors = np.array([median - lower_bounds, upper_bounds - median])
    return {
        "median": median,
        "lower_bounds": lower_bounds,
        "upper_bounds": upper_bounds,
        "errors": errors,
    }


@jit(nopython=True)
def _histogram(data_sample, bins):
    """Histogram counts normalized to density (numba; the rightmost bin
    edge closes the interval)."""
    n_bins = len(bins) - 1
    hist = np.zeros(n_bins)

    for value in data_sample:
        for i in range(n_bins):
            if bins[i] <= value < bins[i + 1]:
                hist[i] += 1
                break
        if value == bins[-1]:
            hist[-1] += 1

    bin_widths = np.diff(bins)
    hist = hist / (np.sum(hist) * bin_widths)
    return hist


def bootstrap_histogram_stats(df, n_bins=N_BINS, n_bootstraps=N_BOOTSTRAPS):
    """Hierarchical-bootstrap circular histogram of the observed headings
    (animals resampled with replacement, then their steps). Returns bin
    centers and the median / pointwise 90% HDI of the bootstrap
    distribution of mean histograms, as ``hist_bin_centers``,
    ``hist_median``, ``hist_lower_bounds``, ``hist_upper_bounds``,
    ``hist_errors``."""
    data = wrap_pm_pi(df["direction"].to_numpy(float))
    labels = df["animal_id"].to_numpy()

    bins = np.linspace(-np.pi, np.pi, n_bins + 1)
    bin_centers = (bins[:-1] + bins[1:]) / 2

    def compute_histogram(data_sample):
        return _histogram(data_sample, bins=bins)

    bootstrap_histograms = _hierarchical_bootstrap(
        data, labels, compute_histogram, n_bootstraps,
        random_state=BOOTSTRAP_SEED)

    summary = _bootstrap_summary_stats(bootstrap_histograms)
    return {
        "hist_bin_centers": bin_centers,
        "hist_median": summary["median"],
        "hist_lower_bounds": summary["lower_bounds"],
        "hist_upper_bounds": summary["upper_bounds"],
        "hist_errors": summary["errors"],
    }


def bootstrap_von_mises_kde_stats(df, kappa=KAPPA_KDE_POP,
                                  n_bootstraps=N_BOOTSTRAPS,
                                  n_points=N_POINTS):
    """Bootstrapped von Mises KDE of the observed headings on the population
    grid (animals resampled with replacement, then their steps). Returns the
    grid ``kde_angles`` and the median / pointwise 90% HDI of the
    bootstrap KDE distribution as ``kde_median``, ``kde_lower_bounds``,
    ``kde_upper_bounds``."""
    data = wrap_pm_pi(df["direction"].to_numpy(float))
    labels = df["animal_id"].to_numpy()

    angles = np.linspace(-np.pi, np.pi, n_points)

    def compute_kde(bootstrapped_sample):
        return _von_mises_kde(bootstrapped_sample, angles, kappa)

    bootstrap_kdes = _hierarchical_bootstrap(
        data, labels, compute_kde, n_bootstraps, random_state=BOOTSTRAP_SEED)

    summary = _bootstrap_summary_stats(bootstrap_kdes)
    return {
        "kde_angles": angles,
        "kde_median": summary["median"],
        "kde_lower_bounds": summary["lower_bounds"],
        "kde_upper_bounds": summary["upper_bounds"],
    }


def population_validation_stats(trace_bimodal, df):
    """All three population-level directional density estimates (the
    bimodal model's posterior predictive density plus the bootstrap
    histogram and von Mises KDE baselines) in one dict, for the cartesian
    and polar validation figures."""
    return {
        **population_density(trace_bimodal),
        **bootstrap_histogram_stats(df),
        **bootstrap_von_mises_kde_stats(df),
    }
