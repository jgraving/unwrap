"""Posterior predictive checks of the bat homing mixture: the population
hierarchical bootstrap and the per-tag panels, with their progress bars
(:func:`quiet_progress` silences them). Re-exported by
:mod:`bat_homing.posthoc`.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import matplotlib as mpl
from scipy.special import expit
from contextlib import contextmanager
from dataclasses import dataclass
from typing import Dict, List, Tuple

from unwrap.link import circular_modulo, softplus
from unwrap.circular import (
    von_mises_kde,
    wrap_0_2pi,
    wrap_pi as wrap_angle,
)

from matplotlib.patches import Circle

from .numerics import (
    KAPPA_UNIFORM,
    _stack_samples_first,
    format_treatment_nicely,
    hdi_1d,
    hdi_along_samples,
    hdi_band,
    sigmoid,
)


def tqdm(*args, **kwargs):
    """Load the notebook progress bar on use so the notebook can override it."""
    from tqdm.auto import tqdm as progress_bar
    return progress_bar(*args, **kwargs)

def directed_component_contrasts(posterior, prob: float = 0.90) -> Dict[str, dict]:
    """Treatment-minus-control contrasts in the vMU directed component.

    The directed-component concentration ``kappa_t = softplus(eta_kappa0 +
    kappa_treat[t])`` and the directed-step weight ``omega_t =
    expit(logit_p0 + beta_treat[t])``, with individual offsets set to zero,
    are differenced against the reference (control) treatment within each
    posterior draw. Returns, for ``"kappa"`` and ``"omega"``, the reference
    level and each non-reference treatment's contrast as
    ``(mean, hdi_low, hdi_high)`` at ``prob``; treatments are numbered
    from 2 in the fit's order (the reference is 1).
    """
    def stacked(name):
        return _stack_samples_first(posterior[name])

    k0, kt = stacked("eta_kappa0").reshape(-1), stacked("kappa_treat")
    p0, pt = stacked("logit_p0").reshape(-1), stacked("beta_treat")
    levels = {"kappa": softplus(np.column_stack([k0, k0[:, None] + kt])),
              "omega": expit(np.column_stack([p0, p0[:, None] + pt]))}
    out = {}
    for name, draws in levels.items():
        ref = draws[:, 0]
        out[name] = {"reference": (float(ref.mean()), *hdi_1d(ref, prob=prob)),
                     "contrasts": {}}
        for j in range(1, draws.shape[1]):
            d = draws[:, j] - ref
            out[name]["contrasts"][j + 1] = (float(d.mean()), *hdi_1d(d, prob=prob))
    return out


# ============================================================
# Grouping utilities
# ============================================================

@dataclass
class GroupData:
    treat_level: str
    tag_values: np.ndarray
    y_by_tag: List[np.ndarray]


# ============================================================
# Summaries + plot
# ============================================================

def summarize_band(mat: np.ndarray, prob: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    mat: (S, T)
    returns: median, lo, hi (T,)
    """
    med = np.median(mat, axis=0)
    lo, hi = hdi_along_samples(mat, prob=prob)
    return med, lo, hi


def format_polar(ax, edge_radius: float, outer_radius: float):
    ax.spines["polar"].set_visible(False)
    ax.grid(False)
    ax.set_yticks([])
    ax.set_yticklabels([])

    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)

    # Force full circle in [0, 2pi)
    ax.set_xlim(0, 2 * np.pi)

    ax.set_thetagrids(
        [0, 90, 180, 270],
        labels=[" 0°", "", "", ""]
    )

    # keep labels, but remove the tick marks (the little line at the rim)
    ax.tick_params(axis="x", which="major", pad=-2, length=0)

    # Reference circles
    ax.add_artist(Circle((0, 0), edge_radius,
                         transform=ax.transData._b,
                         color="0.35", fill=False, linewidth=0.7))
    ax.add_artist(Circle((0, 0), outer_radius,
                         transform=ax.transData._b,
                         color="0.85", fill=False, linewidth=0.7))

    # Reference ray at 0°
    ax.plot([0, 0], [edge_radius, outer_radius],
            color="0.85", lw=0.8, zorder=0)


def hist_density(data: np.ndarray, bin_edges: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """
    Histogram density (per radian) + bin centers.
    """
    h, _ = np.histogram(data, bins=bin_edges, density=True)
    centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    return centers, h


@contextmanager
def tqdm_joblib(tqdm_object):
    """
    Context manager to patch joblib to report into tqdm progress bar.
    """
    import joblib
    class TqdmBatchCompletionCallback(joblib.parallel.BatchCompletionCallBack):
        def __call__(self, *args, **kwargs):
            tqdm_object.update(n=self.batch_size)
            return super().__call__(*args, **kwargs)

    old = joblib.parallel.BatchCompletionCallBack
    joblib.parallel.BatchCompletionCallBack = TqdmBatchCompletionCallback
    try:
        yield tqdm_object
    finally:
        joblib.parallel.BatchCompletionCallBack = old
        tqdm_object.close()


def build_groups(
    df: pd.DataFrame,
    y_col: str = "HeadingRadians",
    tag_col: str = "tag",
    treat_col: str = "treatment",
) -> Tuple[List[str], Dict[str, GroupData]]:
    """
    Build per-treatment lists of per-tag y arrays for fast hierarchical bootstrap.
    """
    df = df.copy()

    # ensure treatment categorical (stable ordering)
    treat_cat = pd.Categorical(df[treat_col])
    df[treat_col] = treat_cat
    treat_levels = list(treat_cat.categories)

    groups: Dict[str, GroupData] = {}
    for t in treat_levels:
        sub = df[df[treat_col] == t]
        tags = sub[tag_col].to_numpy()
        y = wrap_angle(sub[y_col].to_numpy())

        uniq_tags = np.unique(tags)
        y_by_tag = []
        for tg in uniq_tags:
            y_by_tag.append(y[tags == tg])
        groups[t] = GroupData(treat_level=str(t), tag_values=uniq_tags, y_by_tag=y_by_tag)

    return treat_levels, groups


def hier_boot_resample_y(y_by_tag: List[np.ndarray], rng: np.random.Generator) -> np.ndarray:
    """
    Hierarchical bootstrap:
      - resample tags with replacement
      - within each selected tag, resample observations with replacement (same count as original tag)
    Returns a pooled y* array.
    """
    n_tags = len(y_by_tag)
    tag_idx_star = rng.integers(0, n_tags, size=n_tags)
    out = []
    for j in tag_idx_star:
        yj = y_by_tag[j]
        if yj.size == 0:
            continue
        out.append(rng.choice(yj, size=yj.size, replace=True))
    if not out:
        return np.array([], float)
    return wrap_angle(np.concatenate(out))


# ============================================================
# Observed bootstrap summaries
# ============================================================

def one_obs_boot_rep(
    y_by_tag: List[np.ndarray],
    angles: np.ndarray,
    bin_edges: np.ndarray,
    kde_kappa: float,
    seed: int,
) -> Tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    y_star = hier_boot_resample_y(y_by_tag, rng)
    kde = von_mises_kde(y_star, angles, kappa=kde_kappa)
    _, h = hist_density(y_star, bin_edges)
    return kde, h


def bootstrap_observed(
    groups: Dict[str, GroupData],
    angles: np.ndarray,
    bin_edges: np.ndarray,
    n_boot: int,
    kde_kappa: float,
    n_jobs: int,
    seed: int,
) -> Dict[str, Dict[str, np.ndarray]]:
    """
    Returns dict:
      obs_boot[treat]["kde"]  shape (B, P)
      obs_boot[treat]["hist"] shape (B, BINS)
    """
    from joblib import Parallel, delayed

    obs_boot: Dict[str, Dict[str, np.ndarray]] = {}
    base_rng = np.random.default_rng(seed)

    for t, gd in groups.items():
        seeds = base_rng.integers(1, 2**31 - 1, size=n_boot, dtype=np.int64)

        with tqdm_joblib(tqdm(total=n_boot, desc=f"Observed bootstrap ({t})", leave=False)):
            reps = Parallel(n_jobs=n_jobs)(
                delayed(one_obs_boot_rep)(gd.y_by_tag, angles, bin_edges, kde_kappa, int(s))
                for s in seeds
            )

        kde_mat = np.stack([r[0] for r in reps], axis=0)
        hist_mat = np.stack([r[1] for r in reps], axis=0)
        obs_boot[t] = {"kde": kde_mat, "hist": hist_mat}

    return obs_boot


# ============================================================
# Posterior extraction + simulation from fitted model (includes tag REs)
# ============================================================

def _stack_posterior(da) -> np.ndarray:
    """
    Stack chain/draw -> sample and return numpy array.
    """
    da2 = da.stack(sample=("chain", "draw"))
    other = [d for d in da2.dims if d != "sample"]
    da2 = da2.transpose("sample", *other)
    return np.asarray(da2.values)


def extract_simulation_arrays(idata, n_draws: int, seed: int = 123):
    """
    Extract mu, kappa, p from idata.posterior for simulation.

    Expects:
      - mu: shape (S, N)
      - kappa: shape (S, N)
      - p_goal: shape (S, N, 2) or equivalent; we take component 0 as p(directed)
    """
    post = idata.posterior

    if "mu" not in post.data_vars or "kappa" not in post.data_vars or "p_goal" not in post.data_vars:
        raise KeyError(
            "Need posterior vars 'mu', 'kappa', and 'p_goal' in idata. "
            f"Available: {list(post.data_vars)[:80]} ..."
        )

    mu = _stack_posterior(post["mu"])
    kappa = _stack_posterior(post["kappa"])
    p_goal = _stack_posterior(post["p_goal"])

    mu = mu.reshape(mu.shape[0], -1)
    kappa = kappa.reshape(kappa.shape[0], -1)

    if p_goal.ndim == 2:
        p_dir = p_goal.reshape(p_goal.shape[0], -1)
    elif p_goal.ndim == 3:
        if p_goal.shape[-1] == 2:
            p_dir = p_goal[..., 0].reshape(p_goal.shape[0], -1)
        elif p_goal.shape[1] == 2:
            p_dir = p_goal[:, 0, :].reshape(p_goal.shape[0], -1)
        elif p_goal.shape[2] == 2:
            p_dir = p_goal[:, :, 0].reshape(p_goal.shape[0], -1)
        else:
            raise ValueError(f"Unexpected p_goal shape: {p_goal.shape} (need a length-2 axis).")
    else:
        raise ValueError(f"Unexpected p_goal ndim={p_goal.ndim}, shape={p_goal.shape}")

    S = mu.shape[0]
    rng = np.random.default_rng(seed)

    if n_draws is not None and S > n_draws:
        idx = rng.choice(S, size=n_draws, replace=False)
        mu = mu[idx]
        kappa = kappa[idx]
        p_dir = p_dir[idx]

    return mu, kappa, p_dir


def simulate_one_draw(
    mu_s: np.ndarray,
    kappa_s: np.ndarray,
    p_s: np.ndarray,
    rng: np.random.Generator,
    kappa_uniform: float = 1e-6,
) -> np.ndarray:
    """
    Simulate y_rep for ONE posterior draw, for all observations (length N).
    Uses numpy's vonmises sampler.
    """
    N = mu_s.size
    u = rng.random(N)
    is_goal = u < p_s

    y_rep = np.empty(N, float)
    if is_goal.any():
        y_rep[is_goal] = rng.vonmises(mu_s[is_goal], kappa_s[is_goal])
    if (~is_goal).any():
        y_rep[~is_goal] = rng.vonmises(0.0, kappa_uniform, size=(~is_goal).sum())

    return wrap_angle(y_rep)


# ============================================================
# Posterior predictive summaries (simulate -> hierarchical bootstrap summaries)
# ============================================================

def one_ppc_rep_for_treatment(
    y_rep: np.ndarray,
    df: pd.DataFrame,
    treat_level: str,
    angles: np.ndarray,
    bin_edges: np.ndarray,
    kde_kappa: float,
    seed: int,
    n_boot_within: int = 1,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    For a fixed simulated dataset y_rep (length N), compute *n_boot_within* hierarchical-bootstrap
    summaries within one treatment. Returns the average over within-draw boot replicates.
    """
    rng = np.random.default_rng(seed)

    sub = df[df["treatment"] == treat_level]
    idx = sub.index.to_numpy()
    tags = sub["tag"].to_numpy()
    y_t = y_rep[idx]

    uniq_tags = np.unique(tags)
    y_by_tag = [y_t[tags == tg] for tg in uniq_tags]

    kde_acc = []
    hist_acc = []
    for _ in range(n_boot_within):
        y_star = hier_boot_resample_y(y_by_tag, rng)
        kde_acc.append(von_mises_kde(y_star, angles, kappa=kde_kappa))
        _, h = hist_density(y_star, bin_edges)
        hist_acc.append(h)

    return np.mean(np.stack(kde_acc, axis=0), axis=0), np.mean(np.stack(hist_acc, axis=0), axis=0)


def posterior_predictive_summaries(
    idata,
    df: pd.DataFrame,
    treat_levels: List[str],
    angles: np.ndarray,
    bin_edges: np.ndarray,
    kde_kappa: float,
    n_draws: int,
    n_boot_within_draw: int,
    n_jobs: int,
    seed: int,
) -> Dict[str, Dict[str, np.ndarray]]:
    """
    Returns dict:
      ppc[treat]["kde"]  shape (S, P)
      ppc[treat]["hist"] shape (S, BINS)
    where S = n_draws used.
    """
    from joblib import Parallel, delayed

    mu, kappa, p_dir = extract_simulation_arrays(idata, n_draws=n_draws, seed=seed)
    S, N = mu.shape

    if N != len(df):
        raise ValueError(f"Posterior N={N} does not match df length={len(df)}. Check indexing/order.")

    base_rng = np.random.default_rng(seed)
    draw_seeds = base_rng.integers(1, 2**31 - 1, size=S, dtype=np.int64)

    def work_one_draw(s: int):
        rng = np.random.default_rng(int(draw_seeds[s]))
        y_rep = simulate_one_draw(mu[s], kappa[s], p_dir[s], rng, kappa_uniform=KAPPA_UNIFORM)

        out = {}
        treat_seeds = rng.integers(1, 2**31 - 1, size=len(treat_levels), dtype=np.int64)
        for j, t in enumerate(treat_levels):
            kde_j, hist_j = one_ppc_rep_for_treatment(
                y_rep=y_rep,
                df=df,
                treat_level=t,
                angles=angles,
                bin_edges=bin_edges,
                kde_kappa=kde_kappa,
                seed=int(treat_seeds[j]),
                n_boot_within=n_boot_within_draw,
            )
            out[t] = (kde_j, hist_j)
        return out

    with tqdm_joblib(tqdm(total=S, desc="Posterior predictive (draws)", leave=False)):
        draw_results = Parallel(n_jobs=n_jobs)(
            delayed(work_one_draw)(s) for s in range(S)
        )

    ppc: Dict[str, Dict[str, np.ndarray]] = {t: {"kde": [], "hist": []} for t in treat_levels}
    for out in draw_results:
        for t in treat_levels:
            kde_j, hist_j = out[t]
            ppc[t]["kde"].append(kde_j)
            ppc[t]["hist"].append(hist_j)

    for t in treat_levels:
        ppc[t]["kde"] = np.stack(ppc[t]["kde"], axis=0)
        ppc[t]["hist"] = np.stack(ppc[t]["hist"], axis=0)

    return ppc


def format_treatment_title(code, label_map, drop_control_if_mixed=True):
    raw = str(label_map.get(code, code)).strip()
    if not raw:
        return str(code)

    parts = [p.strip() for p in raw.split(",") if p.strip()]

    if drop_control_if_mixed and len(parts) > 1:
        parts = [p for p in parts if p.lower() != "control"]

    parts = [p.lower().title() for p in parts]

    return ", ".join(parts) if parts else str(code)


# ---------------------------------------------------------------------------
# Individual-level posterior predictive check (per-tag bootstrap KDE vs
# simulated KDE, one panel per tag)
# ---------------------------------------------------------------------------

RNG_SEED = 123
EDGE_RADIUS = 0.55    # radial offset for the polar panels
AMP = 1.00            # polar radial gain
THETA_N = 360         # angles per panel
HDI_PROB = 0.90      # pointwise HDI of the per-tag KDE bands (paper convention)
KAPPA_KDE = 15.0      # von Mises KDE concentration for the per-tag bands
N_BOOT = 500          # observed-bootstrap resamples per tag
MAX_DRAWS = 500       # posterior subsample size per tag
N_JOBS = -1
PREFER = "threads"


def individual_ppc(idata_mix_full, df_track, *, n_cols=8):
    """Per-tag PPC: observed hierarchical-style bootstrap KDE vs the
    posterior-predictive KDE of each tag's goal-relative headings, with
    per-tag median + pointwise 90% HDI bands rescaled to the polar radius.

    Subsamples the vMU posterior to ``MAX_DRAWS`` draws and evaluates
    every tag in parallel (threads; the von Mises draws run in numpy).
    Returns a dict consumed by
    ``plots.plot_individual_ppc_grid``: ``results``
    (one row per tag with the band arrays), ``angles``, ``to_r``
    (density -> polar radius), ``RMAX``, the treatment labels/colors and
    the tag ordering.
    """
    from joblib import Parallel, delayed

    df = df_track.copy()

    treat_cat = pd.Categorical(df["treatment"])
    df["treatment"] = treat_cat
    treat_levels = list(treat_cat.categories)
    n_treat = len(treat_levels)

    if "treatmentName" in df.columns:
        treat_name_map = df.groupby("treatment", observed=False)["treatmentName"].first().to_dict()
    else:
        treat_name_map = {t: str(t) for t in treat_levels}

    nice_treat_label = {t: format_treatment_nicely(treat_name_map.get(t, t)) for t in treat_levels}

    tag_col   = "tag"
    y_col     = "HeadingRadians"
    treat_col = "treatment"

    tag_to_rows  = df.groupby(tag_col, observed=False).groups
    tag_to_treat = df.groupby(tag_col, observed=False)[treat_col].first().to_dict()

    tags = list(tag_to_rows.keys())

    # Colors by treatment (used later)
    cmap = mpl.colormaps.get_cmap("tab10")
    treat_to_color = {t: cmap(i % 10) for i, t in enumerate(treat_levels)}

    # Evaluation grid: full circle [0, 2π)
    angles = np.linspace(0.0, 2.0 * np.pi, THETA_N, endpoint=False)

    # ============================================================
    # Extract posterior arrays needed to compute per-tag parameters
    # ============================================================
    post = idata_mix_full.posterior

    required = ["mu0", "mu_tag", "eta_kappa0", "eta_kappa_tag", "sigma_kappa_tag",
                "logit_p0", "logit_p_tag", "sigma_p_tag"]
    missing = [v for v in required if v not in post.data_vars]
    if missing:
        raise KeyError(f"Missing {missing}. Available: {list(post.data_vars)[:80]} ...")

    has_mu_treat    = ("mu_treat" in post.data_vars) and (n_treat > 1)
    has_kappa_treat = ("kappa_treat" in post.data_vars) and (n_treat > 1)
    has_beta_treat  = ("beta_treat" in post.data_vars) and (n_treat > 1)

    mu0 = circular_modulo(_stack_samples_first(post["mu0"]).reshape(-1))
    mu_tag = _stack_samples_first(post["mu_tag"])
    eta_kappa0 = _stack_samples_first(post["eta_kappa0"]).reshape(-1)
    eta_kappa_tag = _stack_samples_first(post["eta_kappa_tag"])
    sigma_kappa_tag = _stack_samples_first(post["sigma_kappa_tag"]).reshape(-1)

    logit_p0 = _stack_samples_first(post["logit_p0"]).reshape(-1)
    logit_p_tag = _stack_samples_first(post["logit_p_tag"])
    sigma_p_tag = _stack_samples_first(post["sigma_p_tag"]).reshape(-1)

    if has_mu_treat:
        mu_treat = _stack_samples_first(post["mu_treat"])
        if mu_treat.ndim == 1:
            mu_treat = mu_treat[:, None]
    if has_kappa_treat:
        kappa_treat = _stack_samples_first(post["kappa_treat"])
        if kappa_treat.ndim == 1:
            kappa_treat = kappa_treat[:, None]
    if has_beta_treat:
        beta_treat = _stack_samples_first(post["beta_treat"])
        if beta_treat.ndim == 1:
            beta_treat = beta_treat[:, None]

    # Subsample posterior draws for PPC
    rng_global = np.random.default_rng(RNG_SEED)
    S = mu0.shape[0]
    if (MAX_DRAWS is not None) and (S > MAX_DRAWS):
        idx = rng_global.choice(S, size=MAX_DRAWS, replace=False)
        mu0 = mu0[idx]
        mu_tag = mu_tag[idx, :]
        eta_kappa0 = eta_kappa0[idx]
        eta_kappa_tag = eta_kappa_tag[idx, :]
        sigma_kappa_tag = sigma_kappa_tag[idx]
        logit_p0 = logit_p0[idx]
        logit_p_tag = logit_p_tag[idx, :]
        sigma_p_tag = sigma_p_tag[idx]
        if has_mu_treat:
            mu_treat = mu_treat[idx, :]
        if has_kappa_treat:
            kappa_treat = kappa_treat[idx, :]
        if has_beta_treat:
            beta_treat = beta_treat[idx, :]
        S = MAX_DRAWS

    tag_codes_model = np.unique(df[tag_col].to_numpy())
    tag_to_model_idx = {tag: i for i, tag in enumerate(tag_codes_model)}

    # ============================================================
    # Compute one individual's PPC (returns KDE summaries)
    # ============================================================
    def compute_one_tag(tag_value, seed=0):
        rng = np.random.default_rng(seed)

        rows = tag_to_rows[tag_value]
        y_obs = df.loc[rows, y_col].to_numpy(dtype=float)
        y_obs = wrap_0_2pi(y_obs)

        n_obs = y_obs.size
        treat = tag_to_treat[tag_value]

        if n_obs < 5:
            obs_mat = np.full((1, THETA_N), np.nan)
            ppc_mat = np.full((1, THETA_N), np.nan)
            obs_med, obs_lo, obs_hi = hdi_band(obs_mat, prob=HDI_PROB)
            ppc_med, ppc_lo, ppc_hi = hdi_band(ppc_mat, prob=HDI_PROB)
            return dict(
                tag=tag_value, treat=treat,
                obs_med=obs_med, obs_lo=obs_lo, obs_hi=obs_hi,
                ppc_med=ppc_med, ppc_lo=ppc_lo, ppc_hi=ppc_hi,
                peak=float(np.nanmax([np.nanmax(obs_hi), np.nanmax(ppc_hi)]))
            )

        treat_code = treat_levels.index(treat)

        if tag_value not in tag_to_model_idx:
            raise KeyError(f"Tag {tag_value} not found in model tag mapping.")
        j_tag = tag_to_model_idx[tag_value]

        mu_s = mu0 + mu_tag[:, j_tag]
        if has_mu_treat and (treat_code > 0):
            mu_s = mu_s + mu_treat[:, treat_code - 1]
        mu_s = circular_modulo(mu_s)

        eta_k_s = eta_kappa0 + eta_kappa_tag[:, j_tag] * sigma_kappa_tag
        if has_kappa_treat and (treat_code > 0):
            eta_k_s = eta_k_s + kappa_treat[:, treat_code - 1]
        kappa_s = softplus(eta_k_s)

        logit_p_s = logit_p0 + logit_p_tag[:, j_tag] * sigma_p_tag
        if has_beta_treat and (treat_code > 0):
            logit_p_s = logit_p_s + beta_treat[:, treat_code - 1]
        p_goal_s = sigmoid(logit_p_s)

        # Observed bootstrap KDE
        obs_kdes = np.empty((N_BOOT, THETA_N), dtype=float)
        for b in range(N_BOOT):
            boot = y_obs[rng.integers(0, n_obs, size=n_obs)]
            obs_kdes[b, :] = von_mises_kde(boot, angles, kappa=KAPPA_KDE)
        obs_med, obs_lo, obs_hi = hdi_band(obs_kdes, prob=HDI_PROB)

        # Posterior predictive KDE
        ppc_kdes = np.empty((S, THETA_N), dtype=float)
        for s in range(S):
            u = rng.uniform(size=n_obs)
            is_goal = (u < p_goal_s[s])

            n_goal = int(is_goal.sum())
            n_unif = n_obs - n_goal

            sim = np.empty(n_obs, dtype=float)
            if n_goal > 0:
                sim[is_goal] = rng.vonmises(mu_s[s], kappa_s[s], size=n_goal)
            if n_unif > 0:
                sim[~is_goal] = rng.vonmises(0.0, KAPPA_UNIFORM, size=n_unif)

            sim = wrap_0_2pi(sim)
            ppc_kdes[s, :] = von_mises_kde(sim, angles, kappa=KAPPA_KDE)

        ppc_med, ppc_lo, ppc_hi = hdi_band(ppc_kdes, prob=HDI_PROB)
        peak = float(np.nanmax([obs_hi.max(), ppc_hi.max()]))

        return dict(
            tag=tag_value, treat=treat,
            obs_med=obs_med, obs_lo=obs_lo, obs_hi=obs_hi,
            ppc_med=ppc_med, ppc_lo=ppc_lo, ppc_hi=ppc_hi,
            peak=peak
        )

    # ============================================================
    # Run compute (results used by plotting cell)
    # ============================================================
    results = Parallel(n_jobs=N_JOBS, prefer=PREFER)(
        delayed(compute_one_tag)(tag, seed=10_000 + i)
        for i, tag in enumerate(tqdm(tags, desc="Individual PPC (bootstrap KDE + PPC KDE)"))
    )

    treat_order = {t: i for i, t in enumerate(treat_levels)}
    results = sorted(results, key=lambda r: treat_order.get(r["treat"], 10**9))

    peak_max = max(r["peak"] for r in results if np.isfinite(r["peak"])) + 1e-12

    def to_r(density):
        return EDGE_RADIUS + AMP * (density / peak_max)

    RMAX = EDGE_RADIUS + AMP * 1.01

    return {
        "results": results,
        "angles": angles,
        "to_r": to_r,
        "RMAX": RMAX,
        "EDGE_RADIUS": EDGE_RADIUS,
        "AMP": AMP,
        "treat_levels": treat_levels,
        "treat_to_color": treat_to_color,
        "nice_treat_label": nice_treat_label,
        "treat_order": treat_order,
    }


class _QuietBar:
    """Stand-in for tqdm that renders nothing."""

    def __init__(self, iterable=None, *_a, **_k):
        self._it = iterable

    def __enter__(self):
        return self

    def __exit__(self, *_exc):
        return False

    def __iter__(self):
        return iter(self._it if self._it is not None else [])

    def update(self, *_a, **_k):
        pass

    def close(self):
        pass


@contextmanager
def quiet_progress():
    """Silence this module's tqdm progress bars (in a notebook they show as
    widget placeholders) while the deterministic, seeded computations run."""
    global tqdm
    original = tqdm
    tqdm = _QuietBar
    try:
        yield
    finally:
        tqdm = original


def ppc_grid(n_kde_points=360, n_hist_bins=16):
    """The KDE evaluation angles, histogram bin edges and bin centres of
    the population PPC."""
    angles = np.linspace(-np.pi, np.pi, n_kde_points, endpoint=False)
    bin_edges = np.linspace(-np.pi, np.pi, n_hist_bins + 1)
    return angles, bin_edges, 0.5 * (bin_edges[:-1] + bin_edges[1:])
