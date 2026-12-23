"""Posterior predictive checks, and the check on the unimodal model's chains."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import os

import numpy as np
import pandas as pd

from unwrap.circular import (
    von_mises_kde as _von_mises_kde,
    vonmises_logpdf,
    wrap_pi as wrap_pm_pi,
)

from .population_density import N_BINS, KAPPA_KDE_POP
from .mixture_density import N_POINTS, EPS, HDI_PROB, pointwise_hdi

KAPPA_KDE = 15.0      # fixed KDE kernel concentration (individual KDE)
N_BOOT_KDE = 1000     # bootstrap reps per individual
BASE_SEED = 123       # individual KDE seeds: BASE_SEED + 10_000 + idx
N_ANGLES = 360        # individual PPC evaluation grid (endpoint=False)
N_PREDICTIVE = 100    # shared posterior draws per replicated-heading check
PRED_SEED = 42        # notebook SEED: draw pick and per-animal replication

N_JOBS = max(1, (os.cpu_count() or 2) - 1)


def _bootstrap_kde_summary(data, points, kappa, n_boot, seed):
    """Non-hierarchical bootstrap within one individual: median and
    pointwise 90% HDI bands for the von Mises KDE at `points`."""
    data = wrap_pm_pi(np.asarray(data, float))
    n = data.size
    if n == 0:
        A = points.size
        return (np.full(A, np.nan), np.full(A, np.nan), np.full(A, np.nan))

    rng = np.random.default_rng(seed)
    boot = np.empty((n_boot, points.size), dtype=np.float32)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        boot[b] = _von_mises_kde(data[idx], points, kappa).astype(np.float32)

    med = np.quantile(boot, 0.5, axis=0)
    lo, hi = pointwise_hdi(boot, HDI_PROB, axis=0)
    return med.astype(float), lo.astype(float), hi.astype(float)


def _kde_worker(idx, data_1d, points, kappa, n_boot, base_seed):
    """Picklable worker for the parallel per-individual bootstrap KDEs."""
    med, lo, hi = _bootstrap_kde_summary(
        data_1d, points, kappa, n_boot=n_boot, seed=base_seed + 10_000 + idx)
    return idx, med, lo, hi


def individual_ppc_stats(trace_bimodal, df):
    """52-panel individual-level PPC arrays.

    Model side: per-individual posterior mean mixture density plus a
    pointwise 90% HDI band across draws. Data side: per-individual
    non-hierarchical bootstrap von Mises KDE (median + 90% band, computed
    in parallel processes, seeds BASE_SEED + 10_000 + idx). Also returns
    the per-individual observed directions, the posterior-mean component
    parameters (for the component arrows) and the global density scale of
    the grid. Assumes a 2-component bimodal fit with posterior arrays of
    shape (chain, draw, n_individuals, 2) and dense ``df["animal_id"]``.
    """
    posterior = trace_bimodal["posterior"]
    mu_all = posterior["mu_sorted"].values            # (chain, draw, I, 2)
    kappa_all = posterior["kappa_sorted"].values      # (chain, draw, I, 2)
    weights_all = posterior["weights_sorted"].values  # (chain, draw, I, 2)

    n_chain, n_draw, n_individuals, n_components = mu_all.shape
    assert n_components == 2, "This code assumes 2 mixture components."

    n_samples = n_chain * n_draw
    mu_flat = mu_all.reshape(n_samples, n_individuals, 2)
    kappa_flat = kappa_all.reshape(n_samples, n_individuals, 2)
    weights_flat = weights_all.reshape(n_samples, n_individuals, 2)

    # Posterior means (for the mean density and the component arrows).
    mu_mean = wrap_pm_pi(mu_flat.mean(axis=0))               # (I, 2)
    kappa_mean = np.asarray(kappa_flat.mean(axis=0), float)  # (I, 2)
    weights_mean = np.asarray(weights_flat.mean(axis=0), float)
    weights_mean = weights_mean / weights_mean.sum(axis=1, keepdims=True)

    directions = wrap_pm_pi(df["direction"].to_numpy(float))
    individuals = np.asarray(df["animal_id"].to_numpy(), int)

    per_ind_data = [directions[individuals == idx]
                    for idx in range(n_individuals)]

    angles = np.linspace(-np.pi, np.pi, N_ANGLES, endpoint=False)
    A = angles.size

    # (A) Model: pointwise 90% credible band + mean PDF per individual.
    pdf_lower = np.zeros((n_individuals, A), dtype=float)
    pdf_upper = np.zeros((n_individuals, A), dtype=float)
    pdf_mean_vals = np.zeros((n_individuals, A), dtype=float)

    max_pdf_global = 0.0
    theta = angles[None, :].astype(float)  # (1, A)

    for idx in range(n_individuals):
        mu_draws = mu_flat[:, idx, :]          # (S, 2)
        kappa_draws = kappa_flat[:, idx, :]    # (S, 2)
        weight_draws = weights_flat[:, idx, :]  # (S, 2)

        mu0 = wrap_pm_pi(mu_draws[:, 0])[:, None]
        mu1 = wrap_pm_pi(mu_draws[:, 1])[:, None]
        k0 = np.asarray(kappa_draws[:, 0], float)[:, None]
        k1 = np.asarray(kappa_draws[:, 1], float)[:, None]

        w0 = np.clip(np.asarray(weight_draws[:, 0], float)[:, None], EPS, 1.0)
        w1 = np.clip(np.asarray(weight_draws[:, 1], float)[:, None], EPS, 1.0)
        ws = w0 + w1
        w0 = w0 / ws
        w1 = w1 / ws

        # Vectorized mixture PDF over (S, A).
        log_c1 = np.log(w0) + vonmises_logpdf(theta, mu0, k0)
        log_c2 = np.log(w1) + vonmises_logpdf(theta, mu1, k1)
        log_pdf_samples = np.logaddexp(log_c1, log_c2).astype(np.float32)
        pdf_samples = np.exp(log_pdf_samples).astype(np.float32)

        pdf_lower[idx], pdf_upper[idx] = pointwise_hdi(pdf_samples, HDI_PROB, axis=0)

        # Mean posterior PDF using the mean parameters.
        mu_ind = mu_mean[idx]
        kappa_ind = kappa_mean[idx]
        weights_ind = np.clip(weights_mean[idx], EPS, 1.0)
        weights_ind = weights_ind / weights_ind.sum()

        log_c1_mean = np.log(weights_ind[0]) + vonmises_logpdf(
            angles, mu_ind[0], kappa_ind[0])
        log_c2_mean = np.log(weights_ind[1]) + vonmises_logpdf(
            angles, mu_ind[1], kappa_ind[1])
        pdf_mean_vals[idx] = np.exp(np.logaddexp(log_c1_mean, log_c2_mean))

        max_pdf_global = max(max_pdf_global, float(np.nanmax(pdf_upper[idx])))

    # (B) Data: bootstrap KDE per individual (parallel).
    kde_med = np.full((n_individuals, A), np.nan, dtype=float)
    kde_lo = np.full((n_individuals, A), np.nan, dtype=float)
    kde_hi = np.full((n_individuals, A), np.nan, dtype=float)

    todo = [idx for idx in range(n_individuals) if per_ind_data[idx].size > 0]
    if len(todo) > 0:
        with ProcessPoolExecutor(max_workers=min(N_JOBS, len(todo))) as ex:
            futs = [
                ex.submit(_kde_worker, idx, per_ind_data[idx], angles,
                          KAPPA_KDE, N_BOOT_KDE, BASE_SEED)
                for idx in todo
            ]
            for f in as_completed(futs):
                idx, med, lo, hi = f.result()
                kde_med[idx] = med
                kde_lo[idx] = lo
                kde_hi[idx] = hi

        max_pdf_global = max(max_pdf_global, float(np.nanmax(kde_hi)))

    return {
        "angles": angles,
        "per_ind_data": per_ind_data,
        "pdf_lower": pdf_lower, "pdf_upper": pdf_upper,
        "pdf_mean_vals": pdf_mean_vals,
        "kde_med": kde_med, "kde_lo": kde_lo, "kde_hi": kde_hi,
        "mu_mean": mu_mean, "kappa_mean": kappa_mean,
        "weights_mean": weights_mean,
        "max_pdf_global": max_pdf_global,
        "n_individuals": n_individuals,
    }


def _reps_summary(reps, axis):
    """Median and pointwise 90% HDI band across a replicate axis."""
    lo, hi = pointwise_hdi(reps, HDI_PROB, axis=axis)
    return lo, np.median(reps, axis=axis), hi


def _replicate_model(mu, kappa, weights, n_steps_per_ind, angles_pop,
                     angles_ind, bins, draw_ids, seed_tag):
    """Per-animal replicated headings for one model.

    ``mu``/``kappa``/``weights`` are flattened (draws, individuals[, 2])
    arrays; ``weights`` is None for the unimodal fit. For every shared
    posterior draw each animal's observed step count is replicated - for
    the mixture, ``Binomial(n, weight)`` steps come from component 1 and
    the rest from component 2 - and every replica is wrapped, binned and
    smoothed (population and individual KDE grids). The per-animal RNG is
    seeded independently (``seed_tag + animal``) so results do not depend
    on core counts."""
    n_ind = n_steps_per_ind.size
    n_reps = draw_ids.size
    n = bins[1] - bins[0]
    hist_all = np.empty((n_ind, n_reps, len(bins) - 1), dtype=np.float32)
    pop_kde_all = np.empty((n_ind, n_reps, angles_pop.size), dtype=np.float32)
    ind_kde_all = np.empty((n_ind, n_reps, angles_ind.size), dtype=np.float32)
    for i in range(n_ind):
        rng = np.random.default_rng(seed_tag + i)
        n_i = int(n_steps_per_ind[i])
        for d in range(n_reps):
            draw = draw_ids[d]
            if weights is None:
                y = rng.vonmises(mu[draw, i], kappa[draw, i], size=n_i)
            else:
                first = int(rng.binomial(n_i, weights[draw, i, 0]))
                y = np.concatenate([
                    rng.vonmises(mu[draw, i, 0], kappa[draw, i, 0], size=first),
                    rng.vonmises(mu[draw, i, 1], kappa[draw, i, 1],
                                 size=n_i - first),
                ])
            y = wrap_pm_pi(np.asarray(y, float))
            counts, _ = np.histogram(y, bins=bins)
            hist_all[i, d] = counts / (n_i * n)
            pop_kde_all[i, d] = _von_mises_kde(
                y, angles_pop.astype(float), KAPPA_KDE_POP)
            ind_kde_all[i, d] = _von_mises_kde(
                y, angles_ind.astype(float), KAPPA_KDE)
    return hist_all, pop_kde_all, ind_kde_all


def both_models_ppc_stats(trace_bimodal, trace_unimodal, df, *,
                          n_predictive=N_PREDICTIVE, seed=PRED_SEED):
    """Replicated heading densities per animal under both models.

    For each of the animals, the observed number of heading steps is
    replicated under each model using one shared posterior draw per
    replicate (picked under ``seed + 1`` / ``seed + 2`` for the bimodal /
    unimodal fit, mirroring the R notebook); the per-animal replication
    streams are seeded ``seed + 90_000 + 1000 * model_tag + animal`` with
    model_tag 1 (bimodal) / 2 (unimodal). Population checks average the
    per-animal densities with equal weight, as in the observed
    bootstrap; individual checks keep the animal-specific densities.

    Returns a dict: per model, ``population`` (band across replicates of
    the per-animal-mean histogram and population KDE on the population
    grid) and ``individual`` (band across replicates of the
    animal-specific KDE on the individual grid)."""
    posterior_b = trace_bimodal["posterior"]
    mu_b = wrap_pm_pi(posterior_b["mu_sorted"].values)        # (chain, draw, I, 2)
    kappa_b = np.asarray(posterior_b["kappa_sorted"].values, float)
    weights_b = np.asarray(posterior_b["weights_sorted"].values, float)

    posterior_u = trace_unimodal["posterior"]
    mu_u = wrap_pm_pi(posterior_u["mu"].values)        # (chain, draw, I)
    kappa_u = np.asarray(posterior_u["kappa"].values, float)

    n_ind = mu_b.shape[2]
    if mu_b.shape[:2] != mu_u.shape[:2] or mu_u.shape[2] != n_ind:
        raise ValueError("The two fits must share shape (chain, draw, I[, c]).")

    directions = wrap_pm_pi(df["direction"].to_numpy(float))
    individuals = np.asarray(df["animal_id"].to_numpy(), int)
    n_steps_per_ind = np.array(
        [np.sum((individuals == i) & np.isfinite(directions))
         for i in range(n_ind)])

    angles_pop = np.linspace(-np.pi, np.pi, N_POINTS)
    angles_ind = np.linspace(-np.pi, np.pi, N_ANGLES, endpoint=False)
    bins = np.linspace(-np.pi, np.pi, N_BINS + 1)
    bin_centers = (bins[:-1] + bins[1:]) / 2

    def _run(mu, kappa, weights, model_tag):
        rng_pick = np.random.default_rng(seed + model_tag)
        n_rows = mu.shape[0] * mu.shape[1]
        n_comp = 2 if weights is not None else 1
        draw_ids = rng_pick.choice(
            n_rows, min(n_predictive, n_rows), replace=False)
        mu_r = mu.reshape(-1, n_ind, n_comp)
        kappa_r = kappa.reshape(-1, n_ind, n_comp)
        weights_r = None if weights is None else weights.reshape(-1, n_ind, 2)
        return _replicate_model(
            mu_r, kappa_r, weights_r, n_steps_per_ind, angles_pop,
            angles_ind, bins, draw_ids,
            seed + 90_000 + 1000 * model_tag)

    hist_b, pop_b, ind_b = _run(mu_b, kappa_b, weights_b, model_tag=1)
    hist_u, pop_u, ind_u = _run(mu_u, kappa_u, None, model_tag=2)

    def _bundle(hist, pop, ind):
        pop_hist = hist.mean(axis=0)                   # (reps, bins)
        pop_kde = pop.mean(axis=0)                     # (reps, angles)
        hi_lo, hi_med, hi_hi = _reps_summary(pop_hist, axis=0)
        pd_lo, pd_med, pd_hi = _reps_summary(pop_kde, axis=0)
        lo, med, hi = _reps_summary(ind, axis=1)       # (I, angles)
        return {
            "hist_median": hi_med, "hist_lower": hi_lo, "hist_upper": hi_hi,
            "kde_median": pd_med, "kde_lower": pd_lo, "kde_upper": pd_hi,
            "median": med, "lower": lo, "upper": hi,
        }

    return {
        "n_individuals": n_ind,
        "population_angles": angles_pop,
        "individual_angles": angles_ind,
        "bin_centers": bin_centers,
        "bins": bins,
        "Bimodal": _bundle(hist_b, pop_b, ind_b),
        "Unimodal": _bundle(hist_u, pop_u, ind_u),
    }


def unimodal_chain_gate(trace_bimodal, trace_unimodal, *, n_se=4.0):
    """The mixture against each chain of the one-component fit, by PSIS-LOO.

    The one-component posterior has several modes, so its R-hat and ESS are
    not gated. Instead each of its chains is scored on its own, and the
    mixture must beat every one by more than ``n_se`` standard errors of the
    paired difference (the best chain is the most favourable mode for the
    baseline); otherwise this raises ``AssertionError``. Prints the
    mixture's ELPD and returns one row per chain.
    """
    from unwrap.inference import elpd_diff_from_pointwise, loo_pointwise

    elpd_i_bimodal, _, _ = loo_pointwise(trace_bimodal)
    rows = []
    for chain in trace_unimodal.posterior.chain.values:
        elpd_i_chain, _, loo_chain = loo_pointwise(trace_unimodal.sel(chain=[chain]))
        diff, diff_se = elpd_diff_from_pointwise(elpd_i_bimodal, elpd_i_chain)
        rows.append({
            "chain": int(chain),
            "lp_mean": float(trace_unimodal.sample_stats.logp.sel(chain=chain).mean()),
            "elpd_loo": float(loo_chain.elpd),
            "se": float(loo_chain.se),
            "bimodal_minus_chain": diff,
            "diff_se": diff_se,
        })
    table = pd.DataFrame(rows)
    print("Bimodal elpd_loo (all chains): %.1f" % elpd_i_bimodal.sum())
    assert (table["bimodal_minus_chain"] > n_se * table["diff_se"]).all(), \
        f"the mixture does not beat every unimodal chain by > {n_se:g} SE"
    return table
