"""Post-hoc computations for notebooks/zebra_escape.ipynb.

Three entry points, each producing everything one figure cell displays (the
matplotlib "how" lives in zebra_plots.py, which calls into this module so
the notebook cells stay one call):

- :func:`posterior_directions`: per-draw per-track mean directions and
  concentrations (design grid, linear predictors, then the links);
- :func:`summary_stats`: the group/individual quantities behind the 2x2
  posterior summary figure;
- :func:`ppc_bootstrap_stats`: data-based (hierarchical bootstrap) and
  model-based (posterior) summaries behind the PPC figure, including the
  per-observation response parameters read straight from the PyMC graph.
"""

import numpy as np
import pandas as pd
import pymc as pm
from scipy.stats import circmean

from unwrap.inference import graph_free_rvs, graph_response_params
from unwrap.link import softplus as _softplus
from unwrap.circular import (
    A_of_kappa as _A_of_kappa,
    bootstrap_track_condition as _bootstrap_track_condition,
    circ_mean as _circ_mean,
    circ_mod as _circ_mod,
    circular_mean as _circ_mean_centered,
    hierarchical_bootstrap_group as _hierarchical_bootstrap_group,
    linear_hdi as _linear_hdi,
    resultant_length_angles as _resultant_length,
    sorted_groups as _sorted_tracks,
    stack_posterior_1d as _stack_1d,
    vonmises_logpdf,
    vonmises_pdf,
    wrap_0_2pi as _wrap_0_2pi,
)


# ===========================================================================
# Circular helpers (shared by the entry points below)
# ===========================================================================


# Interval level for the main-figure summaries in summary_stats (panels d and f).
SUMMARY_HDI_PROB = 0.90
# Interval level for the supplementary PPC figure (ppc_bootstrap_stats). The
# paper reports every interval at 90%.
PPC_HDI_PROB = 0.90

def _circ_hdi(samples, prob=0.95):
    """Smallest arc on [0, 2pi) containing `prob` mass."""
    a = np.sort(samples % (2 * np.pi))
    n = len(a)
    k = int(np.ceil(prob * n))
    a_ext = np.concatenate([a, a + 2 * np.pi])
    spans = a_ext[k - 1:n + k - 1] - a
    j = np.argmin(spans)
    low = a[j]
    high = (a_ext[j + k - 1]) % (2 * np.pi)
    return low, high


def _as_samples(da):
    """Flatten xarray (chain, draw, *levels) into (S, *levels)."""
    vals = da.values
    if vals.ndim == 2:  # (chain, draw)
        c, d = vals.shape
        return vals.reshape(c * d)
    elif vals.ndim == 1:
        return vals
    elif vals.ndim == 3:  # (chain, draw, level)
        c, d, L = vals.shape
        return vals.reshape(c * d, L)
    else:
        raise ValueError(f"Unexpected shape {vals.shape}")


def _circ_mean_series(a):
    a = np.asarray(a)
    if a.size == 0:
        return np.nan
    return _circ_mean(_wrap_0_2pi(a))


def _arc_width(a, b):
    return (b - a) % (2 * np.pi)


def _circ_hdi_centered(samples, prob=0.95):
    a = np.asarray(samples, float)
    m = _circ_mean_centered(a)
    d = _circ_mod(a - m)
    lo_d, hi_d = _linear_hdi(d, prob)
    lo = float(_circ_mod(m + lo_d))
    hi = float(_circ_mod(m + hi_d))
    return m, lo, hi


def posterior_directions(idata, df_blocks):
    """Per-draw per-track mean directions and concentrations from the fit.

    The fixed and random effect nodes are located in the posterior by
    pattern matching, so the extraction is robust to ``bambi``'s internal
    naming. Auxiliary nodes are excluded by name suffix: the random-effect
    ``*_kappa`` / ``*_sigma`` hyperparameter scales sit next to the
    random-effect value nodes in the posterior and share their factor
    dimension, and the ``*_offset`` factors of the non-centred kappa
    random effects (the stored effect value is ``sigma * offset``) — a
    pattern match on ``|Track`` alone would pick any of these up
    incorrectly.

    The Track x Condition design grid is evaluated per posterior draw and
    the circular-modulo / softplus links are applied, recovering the
    per-track direction and concentration in each condition.

    Returns
    -------
    dict
        ``mu``, ``kappa`` : (S, 2*nT) arrays - pre rows first, post after;
        ``tracks``, ``nT``, ``idx_pre``, ``idx_post`` : grid bookkeeping;
        ``grid`` : the (2*nT, 2) design table.
    """
    post = idata.posterior  # assumes `idata` already exists

    # fixed effects (mu)
    mu_intercept_name = "Intercept"
    mu_post_name = "PostStimulus" if "PostStimulus" in post.data_vars else None

    # group effect for mu (random intercept per Track)
    mu_g_name = None
    for v in post.data_vars:
        if ("|Track" in v) and (not v.startswith("kappa_")) and ("PostStimulus|Track" not in v) \
                and (not v.endswith(("_kappa", "_sigma", "_offset"))) and any(cn not in ("chain", "draw") for cn in post[v].coords):
            mu_g_name = v
            break

    # random slope for PostStimulus by Track for mu
    mu_g_post_name = None
    for v in post.data_vars:
        if ("PostStimulus|Track" in v) and (not v.startswith("kappa_")) \
                and (not v.endswith(("_kappa", "_sigma", "_offset"))) and any(cn not in ("chain", "draw") for cn in post[v].coords):
            mu_g_post_name = v
            break

    # fixed effects (kappa)
    k_intercept_name = "kappa_Intercept" if "kappa_Intercept" in post.data_vars else None
    k_post_name = "kappa_PostStimulus" if "kappa_PostStimulus" in post.data_vars else None

    # group effect for kappa (random intercept)
    k_g_name = None
    for v in post.data_vars:
        if v.startswith("kappa_") and ("|Track" in v) and ("PostStimulus|Track" not in v) \
                and (not v.endswith(("_kappa", "_sigma", "_offset"))) and any(cn not in ("chain", "draw") for cn in post[v].coords):
            k_g_name = v
            break

    # random slope for PostStimulus by Track for kappa
    k_g_post_name = None
    for v in post.data_vars:
        if v.startswith("kappa_") and ("PostStimulus|Track" in v) \
                and (not v.endswith(("_kappa", "_sigma", "_offset"))) and any(cn not in ("chain", "draw") for cn in post[v].coords):
            k_g_post_name = v
            break

    # sanity checks
    if mu_intercept_name not in post:
        raise RuntimeError("Could not find mu Intercept in posterior.")
    if (k_intercept_name is None) or (k_intercept_name not in post):
        raise RuntimeError("Could not find kappa_Intercept in posterior.")

    # Tracks and grid: each Track x {pre (0), post (1)}
    tracks = np.sort(df_blocks["Track"].unique())
    nT = len(tracks)

    grid = pd.DataFrame({
        "PostStimulus": np.repeat([0, 1], nT),
        "Track":        np.tile(tracks, 2),
    })

    idx_pre  = np.arange(0, nT)
    idx_post = np.arange(nT, 2 * nT)

    # Build linear predictors eta_mu, eta_kappa per posterior sample
    S = post.sizes["chain"] * post.sizes["draw"]
    eta_mu   = np.zeros((S, 2 * nT))
    eta_kapp = np.zeros((S, 2 * nT))

    # intercepts
    eta_mu   += _as_samples(post[mu_intercept_name])[:, None]
    eta_kapp += _as_samples(post[k_intercept_name])[:, None]

    # fixed effect PostStimulus
    if mu_post_name is not None:
        b = _as_samples(post[mu_post_name])  # (S,)
        eta_mu[:, idx_post] += b[:, None]
    if k_post_name is not None:
        bk = _as_samples(post[k_post_name])
        eta_kapp[:, idx_post] += bk[:, None]

    # random intercepts per Track for mu
    if mu_g_name is not None:
        mu_g = _as_samples(post[mu_g_name])  # (S, L)
        coord_name = [cn for cn in post[mu_g_name].coords if cn not in ("chain", "draw")][0]
        levels = np.array(post[mu_g_name][coord_name].values).astype(str)
        level_idx = {lev: i for i, lev in enumerate(levels)}
        miss = [t for t in tracks if t not in level_idx]
        if miss:
            raise RuntimeError(f"Tracks missing in posterior RE for mu: {miss}")
        for j, t in enumerate(tracks):
            eta_mu[:, j]       += mu_g[:, level_idx[t]]   # pre row
            eta_mu[:, nT + j]  += mu_g[:, level_idx[t]]   # post row

    # random slope PostStimulus|Track for mu (post rows only)
    if mu_g_post_name is not None:
        mu_g_post = _as_samples(post[mu_g_post_name])  # (S, L)
        coord_name_mu_post = [cn for cn in post[mu_g_post_name].coords
                              if cn not in ("chain", "draw")][0]
        levels_mu_post = np.array(post[mu_g_post_name][coord_name_mu_post].values).astype(str)
        level_idx_mu_post = {lev: i for i, lev in enumerate(levels_mu_post)}
        miss_mu_post = [t for t in tracks if t not in level_idx_mu_post]
        if miss_mu_post:
            raise RuntimeError(f"Tracks missing in mu PostStimulus|Track RE: {miss_mu_post}")
        for j, t in enumerate(tracks):
            eta_mu[:, nT + j] += mu_g_post[:, level_idx_mu_post[t]]

    # random intercepts per Track for kappa
    if k_g_name is not None:
        kg = _as_samples(post[k_g_name])  # (S, L)
        coord_name_k = [cn for cn in post[k_g_name].coords if cn not in ("chain", "draw")][0]
        levels_k = np.array(post[k_g_name][coord_name_k].values).astype(str)
        level_idx_k = {lev: i for i, lev in enumerate(levels_k)}
        missk = [t for t in tracks if t not in level_idx_k]
        if missk:
            raise RuntimeError(f"Tracks missing in posterior RE for kappa: {missk}")
        for j, t in enumerate(tracks):
            eta_kapp[:, j]      += kg[:, level_idx_k[t]]
            eta_kapp[:, nT + j] += kg[:, level_idx_k[t]]

    # random slope kappa_PostStimulus|Track (post rows only)
    if k_g_post_name is not None:
        kg_post = _as_samples(post[k_g_post_name])  # (S, L)
        coord_name_kg_post = [cn for cn in post[k_g_post_name].coords
                              if cn not in ("chain", "draw")][0]
        levels_kg_post = np.array(post[k_g_post_name][coord_name_kg_post].values).astype(str)
        level_idx_kg_post = {lev: i for i, lev in enumerate(levels_kg_post)}
        misskg_post = [t for t in tracks if t not in level_idx_kg_post]
        if misskg_post:
            raise RuntimeError(f"Tracks missing in kappa PostStimulus|Track RE: {misskg_post}")
        for j, t in enumerate(tracks):
            eta_kapp[:, nT + j] += kg_post[:, level_idx_kg_post[t]]

    # Apply links
    mu    = _circ_mod(eta_mu)     # (-pi, pi]
    kappa = _softplus(eta_kapp)   # > 0

    return {
        "mu": mu,
        "kappa": kappa,
        "tracks": tracks,
        "nT": nT,
        "idx_pre": idx_pre,
        "idx_post": idx_post,
        "grid": grid,
    }


# ===========================================================================
# Entry point 2: quantities for the 2x2 posterior summary figure
# ===========================================================================
def summary_stats(idata, df_blocks):
    """Group-level and individual-level posterior quantities.

    From the per-draw per-track directions and concentrations
    (:func:`posterior_directions`), computes the group-level mean-direction
    draws and their KDE radii, the group alignment (resultant length of the
    per-track mean directions) with 90% HDIs, the individual mean-direction
    KDE radii and empirical per-track means, and the individual
    concentration (kappa -> mean resultant length via A(kappa)) means and
    90% HDIs. Everything the two-by-two figure draws comes from this dict.
    """
    post = posterior_directions(idata, df_blocks)
    mu = post["mu"]
    kappa = post["kappa"]
    tracks = post["tracks"]
    nT = post["nT"]
    idx_pre = post["idx_pre"]
    idx_post = post["idx_post"]
    S = mu.shape[0]

    # GROUP-LEVEL mean direction per draw (the "population level")
    # mu is (-pi, pi]; wrap before averaging
    pre_mu_draw  = _circ_mean(_wrap_0_2pi(mu[:, idx_pre]),  axis=1)   # (S,)
    post_mu_draw = _circ_mean(_wrap_0_2pi(mu[:, idx_post]), axis=1)   # (S,)

    mu_group_pre  = _circ_mod(pre_mu_draw)   # (-pi, pi]
    mu_group_post = _circ_mod(post_mu_draw)

    # Group-level KDEs (von Mises kernel density over posterior draws)
    theta = np.linspace(-np.pi, np.pi, 200)
    kappa_bw_group = 500

    kde_mu_group_pre = np.mean(
        vonmises_pdf(theta[None, :], mu_group_pre[:, None], kappa_bw_group),
        axis=0
    )
    kde_mu_group_post = np.mean(
        vonmises_pdf(theta[None, :], mu_group_post[:, None], kappa_bw_group),
        axis=0
    )

    # Group alignment = R of individual mean directions (posterior, per draw)
    mu_ind_pre  = _circ_mod(mu[:, idx_pre])    # (S, nT)
    mu_ind_post = _circ_mod(mu[:, idx_post])   # (S, nT)

    R_group_pre_draw  = _resultant_length(mu_ind_pre,  axis=1)  # (S,)
    R_group_post_draw = _resultant_length(mu_ind_post, axis=1)  # (S,)

    R_group_pre_mean,  R_group_pre_lo,  R_group_pre_hi  = (
        float(np.mean(R_group_pre_draw)), *_linear_hdi(R_group_pre_draw, prob=SUMMARY_HDI_PROB))
    R_group_post_mean, R_group_post_lo, R_group_post_hi = (
        float(np.mean(R_group_post_draw)), *_linear_hdi(R_group_post_draw, prob=SUMMARY_HDI_PROB))

    # INDIVIDUAL-LEVEL concentration: convert kappa -> mean resultant length
    kappa_pre  = kappa[:, idx_pre]   # (S, nT)
    kappa_post = kappa[:, idx_post]  # (S, nT)

    R_ind_pre_samples  = _A_of_kappa(kappa_pre)   # (S, nT)
    R_ind_post_samples = _A_of_kappa(kappa_post)  # (S, nT)

    R_ind_pre_mean  = R_ind_pre_samples.mean(axis=0)
    R_ind_post_mean = R_ind_post_samples.mean(axis=0)

    R_ind_pre_hdi  = np.array([_linear_hdi(R_ind_pre_samples[:, j],  prob=SUMMARY_HDI_PROB) for j in range(nT)])
    R_ind_post_hdi = np.array([_linear_hdi(R_ind_post_samples[:, j], prob=SUMMARY_HDI_PROB) for j in range(nT)])

    # Empirical individual means (dots on the individual polar panel)
    emp_mu_pre = []
    emp_mu_post = []
    for t in tracks:
        d_t = df_blocks[df_blocks["Track"] == t]
        h_pre  = d_t.loc[d_t["PostStimulus"] == 0, "HeadingRadians"].dropna().values
        h_post = d_t.loc[d_t["PostStimulus"] == 1, "HeadingRadians"].dropna().values
        m_pre  = np.nan if h_pre.size  == 0 else circmean(h_pre,  high=np.pi, low=-np.pi)
        m_post = np.nan if h_post.size == 0 else circmean(h_post, high=np.pi, low=-np.pi)
        emp_mu_pre.append(m_pre)
        emp_mu_post.append(m_post)
    emp_mu_pre = np.array(emp_mu_pre)
    emp_mu_post = np.array(emp_mu_post)

    # INDIVIDUAL-LEVEL KDEs for mu (thin curves per individual)
    kappa_bw_ind = 300
    kde_mu_ind_pre  = np.zeros((nT, theta.size))
    kde_mu_ind_post = np.zeros((nT, theta.size))
    for j in range(nT):
        kde_mu_ind_pre[j] = np.mean(
            vonmises_pdf(theta[None, :], mu_ind_pre[:, j][:, None], kappa_bw_ind),
            axis=0
        )
        kde_mu_ind_post[j] = np.mean(
            vonmises_pdf(theta[None, :], mu_ind_post[:, j][:, None], kappa_bw_ind),
            axis=0
        )

    # Shared scaling for polar densities (1 = baseline, 2 = max)
    max_kde = max(
        kde_mu_group_pre.max(), kde_mu_group_post.max(),
        kde_mu_ind_pre.max(), kde_mu_ind_post.max()
    )

    def scale_kde_to_unit(kde):
        return 1.0 + (kde / (max_kde + 1e-12))

    r_group_pre  = scale_kde_to_unit(kde_mu_group_pre)
    r_group_post = scale_kde_to_unit(kde_mu_group_post)
    r_ind_pre    = scale_kde_to_unit(kde_mu_ind_pre)
    r_ind_post   = scale_kde_to_unit(kde_mu_ind_post)

    # Group-level mean directions (single scalar each) for the polar dots.
    mu_group_pre_mean = _circ_mod(_circ_mean(_wrap_0_2pi(mu_group_pre)))
    mu_group_post_mean = _circ_mod(_circ_mean(_wrap_0_2pi(mu_group_post)))

    return {
        "nT": nT,
        "theta": theta,
        "r_group_pre": r_group_pre,
        "r_group_post": r_group_post,
        "r_ind_pre": r_ind_pre,
        "r_ind_post": r_ind_post,
        "mu_group_pre_mean": mu_group_pre_mean,
        "mu_group_post_mean": mu_group_post_mean,
        "R_group_pre_mean": R_group_pre_mean,
        "R_group_pre_lo": R_group_pre_lo,
        "R_group_pre_hi": R_group_pre_hi,
        "R_group_post_mean": R_group_post_mean,
        "R_group_post_lo": R_group_post_lo,
        "R_group_post_hi": R_group_post_hi,
        "emp_mu_pre": emp_mu_pre,
        "emp_mu_post": emp_mu_post,
        "R_ind_pre_mean": R_ind_pre_mean,
        "R_ind_post_mean": R_ind_post_mean,
        "R_ind_pre_hdi": R_ind_pre_hdi,
        "R_ind_post_hdi": R_ind_post_hdi,
    }


# ===========================================================================
# Entry point 3: bootstrap (data) vs posterior (model) for the PPC figure
# ===========================================================================


def ppc_bootstrap_stats(idata, model, df_blocks):
    """Data-based (hierarchical bootstrap) and model-based (posterior)
    summaries for the PPC figure.

    Empirical side: a hierarchical bootstrap (resample tracks, resample
    windows within tracks) at the group level and per track-condition.
    Posterior side: per-observation response parameters (mean direction and
    concentration) from Bambi's ``predict(kind="response_params")`` (via
    :func:`unwrap.inference.graph_response_params`),
    cross-checked against the per-observation log-likelihood, then
    aggregated by Track x Condition and compared against the bootstraps.
    All 90% HDI summaries and the per-track tables returned come from this
    dict.
    """
    # ----------------------------
    # Data
    # ----------------------------
    df = df_blocks.copy()
    df["Track"] = (
        df["Track"].astype(str)
        .str.replace(r"^observation088-", "", regex=True)
    )
    tracks = _sorted_tracks(df["Track"])
    nT = len(tracks)

    # ----------------------------
    # Empirical bootstraps
    # ----------------------------
    B_GROUP = 2000
    B_INDIV = 1500

    bootG = _hierarchical_bootstrap_group(df, B=B_GROUP, seed=123)

    boot_mu_pre  = {}
    boot_mu_post = {}
    boot_R_pre   = {}
    boot_R_post  = {}

    for j, t in enumerate(tracks):
        y_pre  = df.loc[(df["Track"] == t) & (df["PostStimulus"] == 0), "HeadingRadians"].dropna().to_numpy(float)
        y_post = df.loc[(df["Track"] == t) & (df["PostStimulus"] == 1), "HeadingRadians"].dropna().to_numpy(float)

        mu_b, R_b = _bootstrap_track_condition(y_pre,  B=B_INDIV, seed=1000 + j)
        boot_mu_pre[t] = mu_b
        boot_R_pre[t]  = R_b

        mu_b, R_b = _bootstrap_track_condition(y_post, B=B_INDIV, seed=2000 + j)
        boot_mu_post[t] = mu_b
        boot_R_post[t]  = R_b

    # ----------------------------
    # Posterior stats for comparison
    # ----------------------------
    post = idata.posterior

    # fixed effects mu for group mean direction panel
    mu_intercept = _stack_1d(post, "Intercept")
    mu_post_fx   = _stack_1d(post, "PostStimulus") if "PostStimulus" in post.data_vars else np.zeros_like(mu_intercept)
    mu_pop_pre_draw  = _circ_mod(mu_intercept)
    mu_pop_post_draw = _circ_mod(mu_intercept + mu_post_fx)

    # Track-level posterior mu and kappa via response_params -> aggregate by Track x Condition.
    # Bambi >= 0.22 applies each component's actual link here
    # (bambinos/bambi#1085); graph_response_params wraps
    # model.predict(kind="response_params") without modifying the fit.
    params = graph_response_params(idata, model, ["mu", "kappa"])
    mu_da, kappa_da = params["mu"], params["kappa"]
    assert np.isfinite(mu_da.values).all()
    assert np.isfinite(kappa_da.values).all()
    assert (kappa_da.values > 0).all()

    # Cross-check the graph parameters against the per-observation
    # log-likelihood stored in the fit result: they must agree to
    # floating-point precision.
    _obs_ll = idata.log_likelihood["HeadingRadians"]
    _expected = vonmises_logpdf(
        df_blocks["HeadingRadians"].to_numpy(),
        mu_da.transpose(*_obs_ll.dims).values,
        kappa_da.transpose(*_obs_ll.dims).values,
    )
    np.testing.assert_allclose(_expected, _obs_ll.values, rtol=1e-10, atol=1e-10)
    print("response params from PyMC graph OK; log-likelihood cross-check passed")

    obs_dim = [d for d in mu_da.dims if d not in ("chain", "draw")][0]

    mu_samps    = mu_da.stack(sample=("chain", "draw")).transpose("sample", obs_dim).values
    kappa_samps = kappa_da.stack(sample=("chain", "draw")).transpose("sample", obs_dim).values
    S_total, n_obs = mu_samps.shape

    track_codes = pd.Categorical(df["Track"], categories=tracks).codes
    cond_codes  = df["PostStimulus"].to_numpy(int)
    group = track_codes + nT * cond_codes
    G = 2 * nT

    cnt = np.bincount(group, minlength=G).astype(float)
    cnt[cnt == 0] = np.nan

    z_mu = np.exp(1j * mu_samps)
    sum_re = np.vstack([np.bincount(group, weights=np.real(z_mu[s]), minlength=G) for s in range(S_total)])
    sum_im = np.vstack([np.bincount(group, weights=np.imag(z_mu[s]), minlength=G) for s in range(S_total)])
    mean_re = sum_re / cnt[None, :]
    mean_im = sum_im / cnt[None, :]
    mu_group_draw = _circ_mod(np.arctan2(mean_im, mean_re))  # (S, G)

    R_obsparam = _A_of_kappa(kappa_samps)
    sum_R = np.vstack([np.bincount(group, weights=R_obsparam[s], minlength=G) for s in range(S_total)])
    R_group_draw = sum_R / cnt[None, :]  # (S, G)

    mu_pre_draw  = mu_group_draw[:, 0:nT]
    mu_post_draw = mu_group_draw[:, nT:2 * nT]
    R_pre_draw   = R_group_draw[:, 0:nT]
    R_post_draw  = R_group_draw[:, nT:2 * nT]

    # Group alignment (posterior): alignment of individual mean directions per condition
    R_group_pre_draw  = _resultant_length(mu_pre_draw,  axis=1)
    R_group_post_draw = _resultant_length(mu_post_draw, axis=1)

    # ----------------------------
    # Summaries: 90% HDIs
    # ----------------------------
    # Group mean direction: bootstrap vs posterior fixed effects
    muG_pre_m_b,  muG_pre_lo_b,  muG_pre_hi_b  = _circ_hdi_centered(bootG["mu_pre"][~np.isnan(bootG["mu_pre"])],   prob=PPC_HDI_PROB)
    muG_post_m_b, muG_post_lo_b, muG_post_hi_b = _circ_hdi_centered(bootG["mu_post"][~np.isnan(bootG["mu_post"])], prob=PPC_HDI_PROB)
    muG_pre_m_p,  muG_pre_lo_p,  muG_pre_hi_p  = _circ_hdi_centered(mu_pop_pre_draw,  prob=PPC_HDI_PROB)
    muG_post_m_p, muG_post_lo_p, muG_post_hi_p = _circ_hdi_centered(mu_pop_post_draw, prob=PPC_HDI_PROB)

    # Group alignment: bootstrap Pre/Post and posterior Pre/Post
    R_pre_b = bootG["R_pre"][~np.isnan(bootG["R_pre"])]
    R_post_b = bootG["R_post"][~np.isnan(bootG["R_post"])]

    R_pre_m_b = float(np.nanmean(R_pre_b)) if R_pre_b.size else np.nan
    R_pre_lo_b, R_pre_hi_b = _linear_hdi(R_pre_b, prob=PPC_HDI_PROB) if R_pre_b.size else (np.nan, np.nan)

    R_post_m_b = float(np.nanmean(R_post_b)) if R_post_b.size else np.nan
    R_post_lo_b, R_post_hi_b = _linear_hdi(R_post_b, prob=PPC_HDI_PROB) if R_post_b.size else (np.nan, np.nan)

    R_pre_m_p = float(np.mean(R_group_pre_draw))
    R_pre_lo_p, R_pre_hi_p = _linear_hdi(R_group_pre_draw, prob=PPC_HDI_PROB)

    R_post_m_p = float(np.mean(R_group_post_draw))
    R_post_lo_p, R_post_hi_p = _linear_hdi(R_group_post_draw, prob=PPC_HDI_PROB)

    # Individual-level tables (mu and R)
    track_mu_rows = []
    track_R_rows  = []
    for j, t in enumerate(tracks):
        # bootstrap mu
        mu_b = boot_mu_pre[t]
        if mu_b.size:
            m, lo, hi = _circ_hdi_centered(mu_b, prob=PPC_HDI_PROB)
            track_mu_rows.append(("Pre", t, m, lo, hi, "bootstrap"))
        mu_b = boot_mu_post[t]
        if mu_b.size:
            m, lo, hi = _circ_hdi_centered(mu_b, prob=PPC_HDI_PROB)
            track_mu_rows.append(("Post", t, m, lo, hi, "bootstrap"))

        # posterior mu
        m, lo, hi = _circ_hdi_centered(mu_pre_draw[:, j], prob=PPC_HDI_PROB)
        track_mu_rows.append(("Pre", t, m, lo, hi, "posterior"))
        m, lo, hi = _circ_hdi_centered(mu_post_draw[:, j], prob=PPC_HDI_PROB)
        track_mu_rows.append(("Post", t, m, lo, hi, "posterior"))

        # bootstrap R
        Rb = boot_R_pre[t]
        if Rb.size:
            track_R_rows.append(("Pre", t, float(np.mean(Rb)), *_linear_hdi(Rb, prob=PPC_HDI_PROB), "bootstrap"))
        Rb = boot_R_post[t]
        if Rb.size:
            track_R_rows.append(("Post", t, float(np.mean(Rb)), *_linear_hdi(Rb, prob=PPC_HDI_PROB), "bootstrap"))

        # posterior R
        Rp = R_pre_draw[:, j]
        track_R_rows.append(("Pre", t, float(np.mean(Rp)), *_linear_hdi(Rp, prob=PPC_HDI_PROB), "posterior"))
        Rp = R_post_draw[:, j]
        track_R_rows.append(("Post", t, float(np.mean(Rp)), *_linear_hdi(Rp, prob=PPC_HDI_PROB), "posterior"))

    mu_tbl = pd.DataFrame(track_mu_rows, columns=["Condition", "Track", "mean", "low", "high", "Source"])
    R_tbl  = pd.DataFrame(track_R_rows,  columns=["Condition", "Track", "mean", "low", "high", "Source"])

    return {
        "tracks": tracks,
        "nT": nT,
        "muG_pre_m_b": muG_pre_m_b,  "muG_pre_lo_b": muG_pre_lo_b,  "muG_pre_hi_b": muG_pre_hi_b,
        "muG_post_m_b": muG_post_m_b, "muG_post_lo_b": muG_post_lo_b, "muG_post_hi_b": muG_post_hi_b,
        "muG_pre_m_p": muG_pre_m_p,  "muG_pre_lo_p": muG_pre_lo_p,  "muG_pre_hi_p": muG_pre_hi_p,
        "muG_post_m_p": muG_post_m_p, "muG_post_lo_p": muG_post_lo_p, "muG_post_hi_p": muG_post_hi_p,
        "R_pre_m_b": R_pre_m_b,  "R_pre_lo_b": R_pre_lo_b,  "R_pre_hi_b": R_pre_hi_b,
        "R_post_m_b": R_post_m_b, "R_post_lo_b": R_post_lo_b, "R_post_hi_b": R_post_hi_b,
        "R_pre_m_p": R_pre_m_p,  "R_pre_lo_p": R_pre_lo_p,  "R_pre_hi_p": R_pre_hi_p,
        "R_post_m_p": R_post_m_p, "R_post_lo_p": R_post_lo_p, "R_post_hi_p": R_post_hi_p,
        "mu_tbl": mu_tbl,
        "R_tbl": R_tbl,
    }


# ===========================================================================
# Group-response models (spatial steps, time-aligned neighbors)
# ===========================================================================
#
# The notebook's models of the step table from
# ``zebra_preprocess.build_zebra_step_table``. Every model has the same
# response (the step's travel direction), so PSIS-LOO compares them directly.

#: ``name -> (response, mu formula rhs, kappa formula rhs, question)``.
#: Every model takes the group direction as an offset in the mean (a fixed
#: coefficient of 1, so a zebra's mean direction is the group direction plus
#: a fitted shift) and adjusts the concentration for the approach (0
#: before, 1 after), the flight and the zebra's speed (``SpeedZ``,
#: standardized log1p of m/s: moving animals travel straighter, and moving
#: groups are aligned, so speed is a likely common cause of both). The
#: second model adds group alignment to the concentration and the third its
#: interaction with the approach. Alignment enters as ``AlignmentZ``, the
#: standardized log of the group's own concentration (see
#: ``zebra_preprocess``), and the concentration link is ``log``: a zebra's
#: kappa then scales as a power of the group's. In short test fits (seed 42,
#: 4 x 400 draws, tune 600) this fixed the post-approach misfit at low
#: alignment (observed mean resultant length 0.51 and 0.55 at alignment
#: <= 0.4 and 0.4-0.5; predicted 0.08 and 0.12 with linear alignment on
#: softplus, 0.41 and 0.50 with this form) and raised the leave-one-zebra-out
#: ELPD by about 450.
#: The symmetric model set: every predictor of the concentration enters
#: with an approach interaction and a per-zebra slope, so no predictor gets
#: more flexibility than another. "Self" has the zebra's own speed;
#: "+ neighbor speed" adds the group mates' speed; "+ others' motion" adds
#: the neighbor distance too; "+ neighbor alignment" adds the alignment of
#: the others. Each step adds one predictor, so leave-one-zebra-out judges
#: each on its own.
#: Own speed enters as a quadratic in SpeedZ (``SpeedSq``, population-level
#: with its approach interaction, no per-zebra slope), so its effect can
#: level off at flight speeds, which the pre-approach steps hardly cover.
#: Tested on the glitch-masked 5 m steps (seed 42, 4 x 2,000 draws,
#: target_accept 0.95; the "(linear speed)" variants in MODEL_VARIANTS):
#: leave-one-zebra-out prefers the quadratic modestly, by +15.8 +/- 9.0 ELPD
#: for "+ neighbor alignment" (37 of 59 zebras; +8.6 +/- 5.6 without
#: 083-3), +20 +/- 13 for "Self" and +40 +/- 17 for "+ others' motion".
#: The total approach effect is the same under both forms (+0.325); the
#: quadratic gives a direct effect of -0.157 [-0.236, -0.067] and speed
#: +0.187, the straight line -0.252 [-0.314, -0.188] and speed +0.293.
_BASE = []
_SELF = ["SpeedZ"]
_NSPEED = ["SpeedZ", "NeighborSpeedZ"]
_OTHERS = ["SpeedZ", "NeighborSpeedZ", "DistanceZ"]
_ALL = ["SpeedZ", "NeighborSpeedZ", "DistanceZ", "AlignmentZ"]
#: Every standardized concentration predictor a model can have.
KAPPA_TERMS = ("SpeedZ", "SpeedSq", "NeighborSpeedZ", "DistanceZ", "AlignmentZ")


def _kappa_rhs(terms, curved_speed=True):
    if not terms:
        return "Approach + (1 + Approach | Track)"
    t = " + ".join(terms)
    fixed = " + ".join((["SpeedSq"] if curved_speed and "SpeedZ" in terms else [])
                       + list(terms))
    return f"Approach * ({fixed}) + (1 + Approach + {t} | Track)"


def speed_sq_of(df, z):
    """``SpeedSq`` at SpeedZ values ``z``, with the standardization read back from ``df``."""
    sq = df["SpeedZ"].to_numpy(float) ** 2
    q = df["SpeedSq"].to_numpy(float)
    sd = float(np.std(sq) / np.std(q))
    mean = float(sq.mean() - sd * q.mean())
    return (np.asarray(z, float) ** 2 - mean) / sd


MODELS = {
    "Approach only": (
        "Heading", "offset(GroupHeading) + Approach + (1 | Track)", _kappa_rhs(_BASE),
        "How closely does a zebra follow the neighbor direction, before and after the approach?"),
    "Self": (
        "Heading", "offset(GroupHeading) + Approach + (1 | Track)", _kappa_rhs(_SELF),
        "Does a zebra's own speed set how closely it follows the neighbor direction?"),
    "+ neighbor speed": (
        "Heading", "offset(GroupHeading) + Approach + (1 | Track)", _kappa_rhs(_NSPEED),
        "Does the neighbors' speed add to the zebra's own speed?"),
    "+ others' motion": (
        "Heading", "offset(GroupHeading) + Approach + (1 | Track)", _kappa_rhs(_OTHERS),
        "Does the neighbor distance add to the zebra's and its neighbors' speed?"),
    "+ neighbor alignment": (
        "Heading", "offset(GroupHeading) + Approach + (1 | Track)", _kappa_rhs(_ALL),
        "Does the alignment of the neighbors add to their motion and distance?"),
}
#: The models pool every flight (``Observation``), with zebras (``Track``)
#: nested in flights. Compass bearings differ between flights, so every
#: model measures direction from the group (``offset(GroupHeading)``); an
#: approach-only model on compass bearings would mostly measure that the
#: flights fled different ways. Flights enter as fixed effects on both
#: submodels: with four flights a flight-level variance is barely
#: identified, and in a test fit a ``(1 | Observation)`` term traded off
#: against the intercepts (bulk ESS about 170 of 1,600 draws on
#: ``Intercept`` and ``1|Observation``; seed 42, 4 x 400 draws, tune 600).
#: With fixed flight effects the same test ("+ alignment") gave 0
#: divergences, max R-hat 1.01 and min bulk ESS 377 of 1,600
#: (``kappa_Observation``; ``Intercept`` 446). ``Intercept`` is therefore
#: flight 066's value and ``Observation`` the other flights' differences
#: from it.

#: Concentration link of the models (Bambi name) and its inverse.
KAPPA_LINK = "log"


def _kappa_of(eta):
    """Concentration from its linear predictor (inverse of :data:`KAPPA_LINK`)."""
    return np.exp(np.minimum(eta, 50.0))


#: Short codes for the fit-cache file names (``zebra_masked5m_M0`` ...).
#: "+ neighbor speed" was added after the other three, so it is M3, and
#: the "Approach only" baseline after that, M4.
CACHE_CODES = {"Approach only": "M4", "Self": "M0", "+ neighbor speed": "M3", "+ others' motion": "M1",
               "+ neighbor alignment": "M2"}
#: The concentration predictors of each model (with own speed's square).
MODEL_TERMS = {"Approach only": _BASE, "Self": _SELF, "+ neighbor speed": _NSPEED, "+ others' motion": _OTHERS,
               "+ neighbor alignment": _ALL}

#: The same models with own speed as a straight line (no ``SpeedSq``): the
#: comparison that justifies the quadratic. Not fitted by default; pass
#: their names to :func:`fit_models` and :func:`loio_comparison`.
MODEL_VARIANTS = {
    f"{name} (linear speed)": (resp, mu, _kappa_rhs(MODEL_TERMS[name], curved_speed=False),
                               question)
    for name, (resp, mu, _, question) in MODELS.items() if "SpeedZ" in MODEL_TERMS[name]}
CACHE_CODES.update({f"{name} (linear speed)": "L" + code[1:]
                    for name, code in CACHE_CODES.items() if "SpeedZ" in MODEL_TERMS[name]})
ALL_MODELS = {**MODELS, **MODEL_VARIANTS}

#: Sampling settings shared by every model fit (those of the original
#: zebra fit, tune 2,000 and target_accept 0.8) with 2,000 draws per chain.
#: At 4 x 1,000 the pooled "Group direction" fit (identity link, seed 42)
#: had 0 divergences and min bulk ESS 472 but circular R-hat 1.016 on
#: Observation[observation088], 1.014 on Intercept and 1.011 on one zebra
#: offset: each flight's shift trades off against the mean of its zebras'
#: offsets (posterior correlation about -0.87 in a short test), so the
#: chains mix slowly along that ridge. More draws, not new priors or
#: tuning; the 4 x 2,000 result is recorded in the PR.
#: target_accept 0.95 for the symmetric 5 m models: at 0.8 "+ others' motion"
#: had 21 divergences, all in one of four chains, with max R-hat 1.002 and min
#: bulk ESS 1,534 (seed 42, 4 x 2,000, tune 2,000). At 0.95 it had 0
#: divergences, max R-hat 1.004, min ESS 1,122; "+ neighbor alignment" 0, 1.005
#: and 737. The model and priors are unchanged.
MODEL_SAMPLING = {"tune": 2000, "draws": 2000, "chains": 4, "target_accept": 0.95}


def model_priors(mu_rhs, kappa_rhs):
    """Priors for one model, following the original zebra model.

    Mean direction: a circular-uniform intercept, a mild VonMises(0, 2)
    approach shift and per-zebra VonMises offsets whose
    concentration has a LogNormal(log 30, 0.5) hyperprior. Concentration
    (log scale): Normal(log 2, 1) intercept, Normal(0, 2) for the approach,
    Normal(0, 1) for the standardized speed, the alignment slope and the
    interaction, and non-centered per-zebra intercepts with a HalfNormal(2)
    scale.

    Flight terms of the pooled models (fixed effects, differences from
    flight 066): VonMises(0, 2) on the shift from the group direction and
    Normal(0, 2) on the concentration.
    """
    import bambi as bmb

    re_mu = bmb.Prior("VonMises", mu=0,
                      kappa=bmb.Prior("LogNormal", mu=np.log(30.0), sigma=0.5))
    pri = {"Intercept": bmb.Prior("VonMises", mu=0, kappa=1e-6)}
    if "Approach" in mu_rhs:
        pri["Approach"] = bmb.Prior("VonMises", mu=0, kappa=2.0)
    if "Observation" in mu_rhs:
        # Flight differences in the shift from the group direction: as mild
        # as the approach shift.
        pri["Observation"] = bmb.Prior("VonMises", mu=0, kappa=2.0)
    pri["1|Track"] = re_mu
    if "Approach | Track" in mu_rhs:
        pri["Approach|Track"] = re_mu

    k = {
        "Intercept": bmb.Prior("Normal", mu=np.log(2.0), sigma=1.0),
        "1|Track": bmb.Prior("Normal", mu=0,
                             sigma=bmb.Prior("HalfNormal", sigma=2.0),
                             noncentered=True),
    }
    if "Approach" in kappa_rhs:
        k["Approach"] = bmb.Prior("Normal", mu=0, sigma=2.0)
    # Standardized slopes and their approach interactions: Normal(0, 1).
    for term in KAPPA_TERMS:
        if term in kappa_rhs:
            k[term] = bmb.Prior("Normal", mu=0, sigma=1.0)
            k[f"Approach:{term}"] = bmb.Prior("Normal", mu=0, sigma=1.0)
    # Per-zebra slopes of the concentration (independent of the intercept:
    # Bambi has no correlated group-level terms), non-centered, HalfNormal(1).
    group_term = kappa_rhs[kappa_rhs.rfind("("):]
    for slope in ("Approach", "SpeedZ", "NeighborSpeedZ", "DistanceZ", "AlignmentZ"):
        if f"+ {slope} " in group_term or f"+ {slope}|" in group_term:
            k[f"{slope}|Track"] = bmb.Prior(
                "Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=1.0),
                noncentered=True)
    if "Observation" in kappa_rhs:
        k["Observation"] = bmb.Prior("Normal", mu=0, sigma=2.0)
    pri["kappa"] = k
    return pri


def build_model(name, df):
    """The Bambi model ``name`` from :data:`MODELS` on the step table ``df``."""
    import bambi as bmb
    from unwrap.link.bambi import LINKS

    response, mu_rhs, kappa_rhs, _ = ALL_MODELS[name]
    formula = bmb.Formula(f"{response} ~ {mu_rhs}", f"kappa ~ {kappa_rhs}")
    return bmb.Model(
        formula, df, family="vonmises",
        priors=model_priors(mu_rhs, kappa_rhs),
        # Identity link for the mean direction: the von Mises likelihood is
        # periodic in mu, so the linear predictor needs no wrapping; mu is
        # wrapped only where it is reported (group_summary_stats).
        link={"mu": "identity", "kappa": KAPPA_LINK},
        center_predictors=False, dropna=True, noncentered=False,
    )


def fit_models(df, names=None, *, seed=42, cache_prefix="zebra_masked5m",
               fit_cache=None):
    """Fit the models and attach their pointwise log-likelihoods.

    Returns ``{name: (model, idata)}``. With ``fit_cache`` (the notebooks'
    ``fit_cache`` module) each fit is stored as
    ``<cache_prefix>_<CACHE_CODES[name]>``,
    validated against its formulas, seed, data size, sampling settings and
    a hash of ``df``;
    the cache is a no-op unless ``UNWRAP_PY_FIT_CACHE=1``. Prints the
    divergence count of every fit.
    """
    from unwrap.inference import graph_log_likelihood

    names = list(MODELS) if names is None else list(names)
    out = {}
    for name in names:
        model = build_model(name, df)
        response, mu_rhs, kappa_rhs, _ = ALL_MODELS[name]

        def _fit(model=model):
            return model.fit(random_seed=seed, progressbar=False,
                             **MODEL_SAMPLING)

        if fit_cache is not None:
            idata = fit_cache.load_or_fit(
                f"{cache_prefix}_{CACHE_CODES[name]}", _fit,
                meta={"model": f"{cache_prefix} {name}",
                      "formula": f"{response} ~ {mu_rhs} | kappa ~ {kappa_rhs}",
                      "seed": int(seed), "n_obs": int(len(df)),
                      **MODEL_SAMPLING},
                data=df,
                label=f"zebra {name}",
            )
            if fit_cache.enabled():
                model.build()
        else:
            idata = _fit()
        idata = graph_log_likelihood(idata, model)
        n_div = int(idata.sample_stats.diverging.sum())
        print(f"{name}: {n_div} divergences")
        out[name] = (model, idata)
    return out


def elpd_by_track(elpd_i, tracks):
    """Sum pointwise ELPD within each zebra (``tracks`` labels each row)."""
    codes, uniq = pd.factorize(pd.Series(tracks))
    return np.bincount(codes, weights=np.asarray(elpd_i, float),
                       minlength=len(uniq))


def loo_comparison(fits, df):
    """PSIS-LOO table for the models, ranked best first.

    ``delta_elpd`` is each model minus the best. ``se_delta`` is the usual
    pointwise SE of the difference; ``se_delta_track`` sums the pointwise
    differences within each zebra first, then takes the SE across the 18
    zebras, which allows for dependence between steps of the same animal
    (the more conservative of the two).
    """
    from unwrap.inference import elpd_diff_from_pointwise, loo_pointwise

    rows, pointwise = [], {}
    for name, (_, idata) in fits.items():
        elpd_i, k, loo = loo_pointwise(idata)
        pointwise[name] = elpd_i
        response, mu_rhs, kappa_rhs, question = ALL_MODELS[name]
        rows.append({
            "model": name, "response": response,
            "mu": mu_rhs, "kappa": kappa_rhs, "question": question,
            "elpd": float(loo.elpd), "se": float(loo.se), "p_loo": float(loo.p),
            "pareto_k_max": float(np.max(k)),
            "n_k_over_0.7": int(np.sum(k > 0.7)),
        })
    table = pd.DataFrame(rows)
    best = table.loc[table["elpd"].idxmax(), "model"]
    tracks = df["Track"].to_numpy()
    d, se, se_t = [], [], []
    for name in table["model"]:
        dd, ss = elpd_diff_from_pointwise(pointwise[name], pointwise[best])
        per_track = elpd_by_track(pointwise[name] - pointwise[best], tracks)
        n = per_track.size
        d.append(dd)
        se.append(ss)
        se_t.append(float(np.sqrt(n * np.var(per_track, ddof=1))) if n > 1 else np.nan)
    table["delta_elpd"] = d
    table["se_delta"] = se
    table["se_delta_track"] = se_t
    return table.sort_values("delta_elpd", ascending=False).reset_index(drop=True)


#: Directions of the step-level fits, which need the circular diagnostics.
_STEP_ANGLES = ("Intercept", "Approach", "Observation", "Observation:Approach",
                "1|Observation", "1|Track", "Approach|Track")


def fit_gate(idata, model=None):
    """The notebook's convergence gate on a step-level fit, as numbers.

    Counts the divergences and the estimates with bulk ESS < 400 or R-hat >
    1.01 (``flagged``), with the circular versions for directions. ``model``
    only labels the fit (in the figure's summary cache).
    """
    from unwrap.circular import circular_summary

    summ = circular_summary(
        idata, circ_var_names=[v for v in _STEP_ANGLES if v in idata.posterior])
    return {"divergences": int(idata.sample_stats.diverging.values.sum()),
            "flagged": int(((summ["ess_bulk"] < 400) | (summ["r_hat"] > 1.01)).sum()),
            "max_r_hat": float(summ["r_hat"].max()),
            "min_ess_bulk": float(summ["ess_bulk"].min())}


def _has_group_offset(post):
    """Whether a fit measures direction from the group (``offset(GroupHeading)``).

    Every model in :data:`MODELS` does; older single-flight fits without
    alignment or flight terms did not.
    """
    return ("kappa_AlignmentZ" in post or "Observation" in post
            or "1|Observation" in post or "kappa_AlignmentZ|Track" in post
            or "kappa_Approach|Track" in post or "kappa_SpeedZ" in post)


def _fixed_parts(post, df):
    """``(S, n)`` mean-direction and kappa predictors without the zebra terms.

    The population part of each step's predictors for every posterior draw
    (chains stacked): the group offset (group models), intercepts, approach,
    flight terms and alignment slopes, but not ``1|Track`` /
    ``kappa_1|Track``. Used to integrate a held-out zebra's offsets out
    (:func:`loio_comparison`).
    """
    def v(name):
        if name not in post:
            return None
        return post[name].stack(sample=("chain", "draw")).to_numpy()

    x = df["Approach"].to_numpy(float)
    mu = v("Intercept")[:, None] + v("Approach")[:, None] * x
    if _has_group_offset(post):
        mu = mu + df["GroupHeading"].to_numpy(float)
    S = mu.shape[0]
    mu_obs, eta_obs = _observation_terms(post, df, x, draws=np.arange(S))
    mu = mu + mu_obs
    eta = v("kappa_Intercept")[:, None] + v("kappa_Approach")[:, None] * x + eta_obs
    for term in KAPPA_TERMS:
        if f"kappa_{term}" in post:
            col = df[term].to_numpy(float)
            eta = eta + v(f"kappa_{term}")[:, None] * col
            if f"kappa_Approach:{term}" in post:
                eta = eta + v(f"kappa_Approach:{term}")[:, None] * x * col
    return mu, eta


def loio_comparison(fits, df, *, n_nodes=40, n_slope_nodes=7, slope_thin=4,
                    n_qmc=1024, force_qmc=False, backend=None):
    """PSIS leave-one-zebra-out table for the models, ranked best first.

    The unit is the zebra: each zebra's whole track is scored with its own
    direction offset (``1|Track``, von Mises) and concentration intercept
    and slopes (``kappa_1|Track``, ``kappa_AlignmentZ|Track``,
    ``kappa_Approach|Track``, Normal) integrated over their population
    distributions (by adaptive quadrature: around each draw's and zebra's
    mode, adaptive Gauss-Hermite with ``n_slope_nodes`` per dimension, on
    every ``slope_thin``-th draw; 5, 7 and 9 nodes agree to about 0.01
    ELPD), and PSIS reweights the
    full-data posterior towards the fit without that zebra
    (:func:`unwrap.inference.loo_group_marginal`), so this asks how well a
    model predicts a new zebra. ``se_delta`` is the SE of the
    paired differences across zebras. ``pareto_k`` above 0.7 flags zebras
    whose PSIS estimate is unreliable (they would need an exact refit
    without that zebra). ``backend`` is passed to ``loo_group_marginal``;
    None uses ``"jax"`` when JAX is installed (the same numbers, much
    faster on a GPU) and ``"numpy"`` otherwise.
    """
    from unwrap.inference import compare_group_loo, loo_group_marginal

    if backend is None:
        import importlib.util
        backend = "jax" if importlib.util.find_spec("jax") else "numpy"

    results = {}
    for name, (_, idata) in fits.items():
        if any(f"kappa_{t}|Track_sigma" in idata.posterior
               for t in ("Approach",) + KAPPA_TERMS):
            # Every slope_thin-th draw keeps the cost of the adaptive rule down.
            idata = idata.isel(draw=slice(None, None, slope_thin))
        mu, eta = _fixed_parts(idata.posterior, df)
        # Per-zebra concentration slopes are integrated out jointly with the
        # intercept (adaptive quadrature, unwrap.inference).
        slopes = [(f"kappa_{col}|Track_sigma", df[col].to_numpy(float))
                  for col in ("Approach",) + KAPPA_TERMS
                  if f"kappa_{col}|Track_sigma" in idata.posterior]
        results[name] = loo_group_marginal(
            idata, df["Track"].astype(str).to_numpy(), mu=mu, eta=eta,
            y=df["Heading"].to_numpy(float), direction_kappa="1|Track_kappa",
            concentration_sigma="kappa_1|Track_sigma",
            concentration_slopes=slopes or None,
            n_nodes=n_slope_nodes if slopes else n_nodes,
            # Tensor-product Gauss-Hermite grows as n_slope_nodes**d; with
            # more than three concentration effects, randomized QMC from a
            # Student-t around the mode (n_qmc points) instead.
            rule="qmc" if len(slopes) + 1 > 3 or force_qmc else None, n_qmc=n_qmc,
            kappa_link="exp" if KAPPA_LINK == "log" else KAPPA_LINK,
            backend=backend)
        del mu, eta
    table = compare_group_loo(results).rename(
        columns={"elpd": "elpd_loio", "n_k_over_threshold": "n_k_over_0.7"})
    table["zebras_k_over_0.7"] = [
        ", ".join(str(g) for g in results[m].groups[results[m].pareto_k > 0.7])
        for m in table["model"]]
    for col, i in (("mu", 1), ("kappa", 2), ("question", 3)):
        table[col] = [ALL_MODELS[m][i] for m in table["model"]]
    # Column names shared with loo_comparison, so the plots take either
    # table: here every difference is already across zebras.
    table["elpd"] = table["elpd_loio"]
    table["se_delta_track"] = table["se_delta"]
    table = table.sort_values("delta_elpd", ascending=False).reset_index(drop=True)
    # Each zebra's ELPD and Pareto k per model, for the paired steps
    # (loio_steps) and the diagnostics.
    table.attrs["elpd_i"] = {m: pd.Series(np.asarray(r.elpd_i, float),
                                          index=np.asarray(r.groups).astype(str))
                             for m, r in results.items()}
    table.attrs["pareto_k"] = {m: pd.Series(np.asarray(r.pareto_k, float),
                                            index=np.asarray(r.groups).astype(str))
                               for m, r in results.items()}
    return table


def loio_steps(table, models=None, exclude=()):
    """Paired leave-one-zebra-out gains up the model ladder.

    For each model in ``models`` (default: :data:`MODELS`, in order) against
    the one before it: the ELPD gain summed over zebras, its standard error
    from the paired per-zebra differences (``sqrt(n) * sd``), and how many
    zebras the larger model predicts better. ``exclude`` drops zebras from
    the sums (a sensitivity check for zebras with a high Pareto k; their
    PSIS estimates are left out, nothing is refitted). ``table`` is the
    result of :func:`loio_comparison`.
    """
    e = table.attrs["elpd_i"]
    models = list(MODELS) if models is None else list(models)
    rows = []
    for small, large in zip(models, models[1:]):
        d = (e[large] - e[small]).drop(index=list(exclude), errors="ignore")
        rows.append({"step": f"{small} -> {large}", "delta_elpd": float(d.sum()),
                     "se": float(np.sqrt(len(d)) * d.std(ddof=1)),
                     "zebras_better": int((d > 0).sum()), "zebras": len(d)})
    return pd.DataFrame(rows)


def _alignment_to_z(df, alignment):
    """The model's alignment predictor (``AlignmentZ``) at raw group alignments.

    ``AlignmentZ`` standardizes ``LogGroupKappa``, the log of the group's
    concentration ``A^-1(alignment)`` (``zebra_preprocess``). The
    standardization is read back from the two columns rather than
    recomputed, so a subset of the fitted table (one flight) keeps the
    fit's scale.
    """
    import zebra_preprocess as pre
    from unwrap.circular import vonmises_kappa_from_R

    lk = df["LogGroupKappa"].to_numpy(float)
    z = df["AlignmentZ"].to_numpy(float)
    sd = float(np.std(lk) / np.std(z))
    mean = float(lk.mean() - sd * z.mean())
    a = np.clip(np.asarray(alignment, float), *pre.ALIGN_CLIP)
    return (np.log(vonmises_kappa_from_R(a)) - mean) / sd


def _n_draws(idata):
    return idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]


def _term_track_slopes(idata, tracks, term):
    """``(S, len(tracks))`` draws of the per-zebra slope ``kappa_{term}|Track`` (zeros without it)."""
    var = f"kappa_{term}|Track"
    if var not in idata.posterior:
        return np.zeros((_n_draws(idata), len(tracks)))
    a, labels = _track_draws(idata, var)
    return a[:, [labels.index(str(t)) for t in tracks]]


def _adjust_eta(idata, df, *, exclude=("AlignmentZ",), track=None, mean=False):
    """Concentration contribution of the kappa terms not in ``exclude``, at each row.

    For every term of :data:`KAPPA_TERMS` in the fit (other than
    ``exclude``), the population slope plus its approach interaction at
    the row's own ``Approach``, times the row's value; with ``track``, also
    that zebra's own slope on the term. Returns ``(S, n_rows)`` draws, or
    ``(n_rows,)`` at the posterior-mean coefficients with ``mean=True``.
    """
    post = idata.posterior
    x = df["Approach"].to_numpy(float)

    def coef(var):
        d = _draws(idata, var)
        return d.mean() if mean else d[:, None]

    out = np.zeros(len(df)) if mean else np.zeros((_n_draws(idata), len(df)))
    for t in KAPPA_TERMS:
        if t in exclude or f"kappa_{t}" not in post or t not in df:
            continue
        col = df[t].to_numpy(float)
        out = out + coef(f"kappa_{t}") * col
        if f"kappa_Approach:{t}" in post:
            out = out + coef(f"kappa_Approach:{t}") * (x * col)
        if track is not None and f"kappa_{t}|Track" in post:
            sl = _term_track_slopes(idata, [track], t)[:, 0]
            out = out + (sl.mean() if mean else sl[:, None]) * col
    return out


#: Observed steps averaged over when a curve is standardized over the
#: observed values of the other concentration predictors (see
#: :func:`_speed_terms`).
SPEED_NODES = 25


def _speed_terms(idata, df, approach=None, n=SPEED_NODES, *, exclude=("AlignmentZ",),
                 track=None):
    """``(S,)`` adjustment terms at ``n`` observed steps, for standardized curves.

    Curves average the predicted mean resultant length over these, so they
    are standardized over the values of the other concentration predictors
    (own speed, neighbor speed, neighbor distance, with their approach
    interactions; :func:`_adjust_eta`) actually seen together, in the
    period ``approach`` or in all of ``df``, rather than drawn at one
    value. The steps are those at evenly spaced quantiles of their
    posterior-mean adjustment term. With ``track``, the zebra's own slopes
    on those predictors are included.
    """
    sub = df if approach is None else df[df["Approach"].to_numpy() == approach]
    if not len(sub):
        return [np.zeros(_n_draws(idata))]
    c = _adjust_eta(idata, sub, exclude=exclude, track=track, mean=True)
    order = np.argsort(c, kind="stable")
    rows = order[np.minimum((((np.arange(n) + 0.5) / n) * c.size).astype(int), c.size - 1)]
    full = _adjust_eta(idata, sub.iloc[rows], exclude=exclude, track=track)
    return [full[:, k] for k in range(full.shape[1])]


def _step_kappa_eta(idata, df, draws, *, track=True, override=None):
    """``(len(draws), n_steps)`` concentration predictor of every step.

    Intercept, approach, every :data:`KAPPA_TERMS` slope with its approach
    interaction, the flight terms of a pooled fit and, with ``track``, the
    zebra's intercept and slopes (``kappa_1|Track``, ``kappa_Approach|Track``
    and ``kappa_{term}|Track``). ``override`` maps a column to the values
    used instead of the step's own (for example a fixed speed).
    """
    post = idata.posterior
    draws = np.asarray(draws)
    x = df["Approach"].to_numpy(float)
    override = dict(override or {})
    if "SpeedZ" in override and "SpeedSq" in df and "SpeedSq" not in override:
        override["SpeedSq"] = speed_sq_of(df, override["SpeedZ"])
    cols = {t: (np.broadcast_to(np.asarray(override[t], float), (len(df),))
                if t in override else df[t].to_numpy(float))
            for t in KAPPA_TERMS if t in df}

    def v(name):
        return _draws(idata, name)[draws][:, None]

    eta = v("kappa_Intercept") + v("kappa_Approach") * x
    for t, col in cols.items():
        if f"kappa_{t}" in post:
            eta = eta + v(f"kappa_{t}") * col
        if f"kappa_Approach:{t}" in post:
            eta = eta + v(f"kappa_Approach:{t}") * (x * col)
    _, eta_obs = _observation_terms(post, df, x, draws=draws)
    eta = eta + eta_obs
    if track:
        tr = df["Track"].astype(str).to_numpy()
        for name, cov in [("kappa_1|Track", 1.0), ("kappa_Approach|Track", x)] + \
                [(f"kappa_{t}|Track", col) for t, col in cols.items()]:
            if name in post:
                a, labels = _track_draws(idata, name)
                j = np.array([labels.index(t) for t in tr])
                eta = eta + a[draws][:, j] * cov
    return eta


def _draws(idata, var):
    return idata.posterior[var].stack(sample=("chain", "draw")).to_numpy().reshape(-1)


def _flight_kappa_terms(idata, df, flight=None):
    """Draws of each flight's concentration term, for flight-level curves.

    Returns a list of ``(S,)`` arrays (or ``[0.0]`` for a fit without
    flight terms): the flight ``flight`` alone, else every flight in
    ``df``. Curves are averaged over the list, so with several flights they
    describe the average flight, each weighted equally.
    """
    post = idata.posterior
    names = [n for n in ("kappa_Observation", "kappa_1|Observation") if n in post]
    if not names or "Observation" not in df:
        return [0.0]
    flights = [flight] if flight is not None else \
        [str(o) for o in pd.unique(df["Observation"].astype(str))]
    S = post.sizes["chain"] * post.sizes["draw"]
    out = []
    for f in flights:
        t = sum(_level_draws(post, n, [f], draws=np.arange(S))[:, 0] for n in names)
        out.append(t)
    return out


def alignment_response(idata, df, *, grid_size=60, hdi_prob=0.9, flight=None):
    """Population-level mean resultant length against group alignment.

    For pre- and post-approach, evaluates the kappa linear predictor of a model with
    ``AlignmentZ`` (and optionally ``Approach:AlignmentZ``) over a grid
    of raw alignment values spanning the data, with the zebra offsets at
    zero. In a pooled fit the curve is that of ``flight``, or with
    ``flight=None`` the equally weighted average over the flights in ``df``
    (:func:`_flight_kappa_terms`). Returns the
    grid and, before and after the approach, the posterior mean and HDI of the mean resultant
    length ``A(kappa)`` of the relative heading (1 = always moves exactly
    with the group). Speed is averaged over the speeds observed in each
    period (:func:`_speed_terms`).
    """
    post = idata.posterior
    a_raw = df["GroupAlignment"].to_numpy(float)
    grid = np.linspace(np.quantile(a_raw, 0.02), np.quantile(a_raw, 0.98), grid_size)
    z = _alignment_to_z(df, grid)

    b0 = _draws(idata, "kappa_Intercept")
    bp = _draws(idata, "kappa_Approach") if "kappa_Approach" in post else 0.0
    ba = _draws(idata, "kappa_AlignmentZ")
    bpa = (_draws(idata, "kappa_Approach:AlignmentZ")
           if "kappa_Approach:AlignmentZ" in post else np.zeros_like(b0))
    out = {"grid": grid}
    for label, p in (("pre-approach", 0.0), ("post-approach", 1.0)):
        eta = b0[None, :] + p * np.atleast_1d(bp)[None, :] + z[:, None] * (ba + p * bpa)[None, :]
        R = np.mean([_A_of_kappa(_kappa_of(eta + (t + v)[None, :]))
                     for t in _flight_kappa_terms(idata, df, flight)
                     for v in _speed_terms(idata, df, p)], axis=0)
        hdi = np.array([_linear_hdi(r, hdi_prob) for r in R])
        out[label] = {"mean": R.mean(axis=1), "low": hdi[:, 0], "high": hdi[:, 1]}
    return out


def neighbor_speed_to_z(df, speed):
    """The model's neighbor-speed predictor (``NeighborSpeedZ``) at speeds in m/s."""
    ls = np.log1p(df["NeighborSpeed"].to_numpy(float))
    z = df["NeighborSpeedZ"].to_numpy(float)
    sd = float(np.std(ls) / np.std(z))
    mean = float(ls.mean() - sd * z.mean())
    return (np.log1p(np.asarray(speed, float)) - mean) / sd


def distance_to_z(df, distance):
    """The model's neighbor-distance predictor (``DistanceZ``) at distances in m."""
    ld = np.log1p(df["GroupDistance"].to_numpy(float))
    z = df["DistanceZ"].to_numpy(float)
    sd = float(np.std(ld) / np.std(z))
    mean = float(ld.mean() - sd * z.mean())
    return (np.log1p(np.asarray(distance, float)) - mean) / sd


#: Predictors swept by :func:`predictor_density_curves`: raw column and the
#: override of the model's predictors at a raw value.
SWEPT_PREDICTORS = {
    "speed": ("Speed", lambda df, v: _speed_override(df, v)),
    "distance": ("GroupDistance", lambda df, v: {"DistanceZ": distance_to_z(df, v)}),
    "alignment": ("GroupAlignment", lambda df, v: {"AlignmentZ": _alignment_to_z(df, v)}),
}


def _speed_override(df, speed):
    """Override of the speed factor at ``speed`` m/s: the zebra's own speed
    (and its square) and its neighbors' speed together, as the decomposition
    moves them (they are correlated 0.91)."""
    ov = {"SpeedZ": speed_to_z(df, speed)}
    if "NeighborSpeedZ" in df:
        ov["NeighborSpeedZ"] = neighbor_speed_to_z(df, speed)
    return ov


def speed_density_curves(idata, df, *, min_speed=0.03, **kwargs):
    """:func:`predictor_density_curves` for speed."""
    return predictor_density_curves(idata, df, "speed", min_value=min_speed, **kwargs)


def predictor_density_curves(idata, df, predictor="speed", *, n_draws=400, n_steps=300,
                             grid_size=30, n_draws_ind=100, n_steps_ind=60, ind_grid=12,
                             range_q=(0.02, 0.98), ind_range_q=(0.05, 0.95),
                             min_value=0.0, hdi_prob=SUMMARY_HDI_PROB, seed=1):
    """Predictive density at the group direction against speed or neighbor distance.

    The companion of the alignment curves of :func:`approach_effects` and
    :func:`individual_density_curves`, with the speed factor (own speed, its
    square and the neighbors' speed, moved together; :func:`_speed_override`)
    swept over a log-spaced grid and every other predictor at its observed
    values:

    * ``pop``: ``{"pre"/"post": (grid, mean, low, high)}`` for a new zebra
      (zebra terms at zero), averaged over up to ``n_steps`` observed steps
      of the period, over the period's speed range (``range_q``);
    * ``ind``: ``[(track, "pre"/"post", grid, mean)]``, each zebra's
      posterior-mean curve with its own direction and concentration terms,
      over its own steps and speed range (``ind_range_q``).

    ``predictor`` is a key of :data:`SWEPT_PREDICTORS` (``"speed"``, or
    ``"distance"`` for the neighbor distance, the same way). Values below
    ``min_value`` (for speed, standing) are cut from the grids.
    """
    column, make_override = SWEPT_PREDICTORS[predictor]
    rng = np.random.default_rng(seed)
    S = _n_draws(idata)
    draws = rng.choice(S, size=min(n_draws, S), replace=False)
    b0 = _draws(idata, "Intercept"); b1 = _draws(idata, "Approach")
    b_i, tracks = _track_draws(idata, "1|Track")

    def dens(sub, p, speed, dr, track):
        eta = _step_kappa_eta(idata, sub, dr, track=track,
                              override=make_override(df, speed))
        mu = (b0[dr] + p * b1[dr])[:, None]
        if track:
            j = np.array([tracks.index(t) for t in sub["Track"].astype(str)])
            mu = mu + b_i[dr][:, j]
        return _window_density(mu, _kappa_of(eta)).mean(axis=1)

    def sample(d, n):
        return d if len(d) <= n else d.iloc[np.sort(rng.choice(len(d), n, replace=False))]

    out = {"pop": {}, "ind": []}
    for k, p in (("pre", 0), ("post", 1)):
        d = df[df["Approach"].to_numpy() == p]
        lo, hi = np.quantile(d[column], range_q)
        grid = np.geomspace(max(lo, min_value), hi, grid_size)
        sub = sample(d, n_steps)
        R = np.array([dens(sub, p, v, draws, False) for v in grid])
        h = np.array([_linear_hdi(r, hdi_prob) for r in R])
        out["pop"][k] = (grid, R.mean(axis=1), h[:, 0], h[:, 1])
    dr = draws[:n_draws_ind]
    for t, g in df.groupby("Track", sort=True, observed=True):
        for k, p in (("pre", 0), ("post", 1)):
            d = g[g["Approach"].to_numpy() == p]
            if len(d) < 5:
                continue
            lo, hi = np.quantile(d[column], ind_range_q)
            lo = max(lo, min_value)
            if hi <= lo:
                continue
            grid = np.geomspace(lo, hi, ind_grid)
            sub = sample(d, n_steps_ind)
            out["ind"].append((str(t), k, grid,
                               np.array([dens(sub, p, v, dr, True).mean() for v in grid])))
    return out


def joint_density_curves(idata, df, x, by, *, n_levels=3, n_draws=400, n_steps=300,
                         grid_size=30, range_q=(0.02, 0.98), level_q=(0.1, 0.9),
                         min_speed=0.03, hdi_prob=SUMMARY_HDI_PROB, seed=2):
    """Predictive density at the group direction against ``x`` at fixed ``by``.

    Two predictors of :data:`SWEPT_PREDICTORS` together, in the layout of
    the locust density x order summary: for a new zebra (zebra terms at
    zero) before and after the approach, the density against ``x`` over the
    period's range (``range_q``), one curve per level of ``by`` (``n_levels``
    values between the period's ``level_q`` quantiles; log-spaced for speed
    and distance), every other predictor at the observed values of up to
    ``n_steps`` steps of the period. Speed moves the zebra's own and its
    neighbors' speed together and starts at ``min_speed``.

    Returns ``{"pre"/"post": [(level, grid, mean, low, high)]}``.
    """
    col_x, ov_x = SWEPT_PREDICTORS[x]
    col_b, ov_b = SWEPT_PREDICTORS[by]
    rng = np.random.default_rng(seed)
    S = _n_draws(idata)
    draws = rng.choice(S, size=min(n_draws, S), replace=False)
    b0 = _draws(idata, "Intercept"); b1 = _draws(idata, "Approach")

    def space(lo, hi, n, name):
        if name == "alignment":
            return np.linspace(lo, hi, n)
        return np.geomspace(max(lo, min_speed if name == "speed" else 1e-3), hi, n)

    out = {}
    for k, p in (("pre", 0), ("post", 1)):
        d = df[df["Approach"].to_numpy() == p]
        sub = d if len(d) <= n_steps else d.iloc[np.sort(rng.choice(len(d), n_steps,
                                                                     replace=False))]
        grid = space(*np.quantile(d[col_x], range_q), grid_size, x)
        levels = space(*np.quantile(d[col_b], level_q), n_levels, by)
        mu = (b0[draws] + p * b1[draws])[:, None]
        rows = []
        for lev in levels:
            R = np.array([_window_density(mu, _kappa_of(_step_kappa_eta(
                idata, sub, draws, track=False,
                override={**ov_b(df, lev), **ov_x(df, v)}))).mean(axis=1)
                for v in grid])
            h = np.array([_linear_hdi(r, hdi_prob) for r in R])
            rows.append((float(lev), grid, R.mean(axis=1), h[:, 0], h[:, 1]))
        out[k] = rows
    return out


#: Transform of each swept predictor for kernel densities over its steps:
#: log speed and distance, logit alignment (bounded in (0, 1)).
def _kde_space(name, v):
    v = np.asarray(v, float)
    if name == "alignment":
        v = np.clip(v, 1e-4, 1 - 1e-4)
        return np.log(v / (1 - v))
    return np.log(np.maximum(v, 1e-3))


def joint_density_grid(idata, df, x, y, *, grid_size=36, n_draws=400, n_steps=300,
                       range_q=(0.01, 0.99), hull_q=0.02, min_speed=0.03, seed=3,
                       backend=None):
    """Predictive density at the group direction over a grid of two predictors.

    The two-predictor version of :func:`predictor_density_curves`: for a
    new zebra (zebra terms at zero) before and after the approach, the
    posterior-mean density at the group direction (``_window_density``,
    per radian) with ``x`` and ``y`` (keys of :data:`SWEPT_PREDICTORS`) set
    to each point of a ``grid_size`` x ``grid_size`` grid over the period's
    ``range_q`` range of each (log-spaced for speed and distance), and
    every other predictor at the observed values of up to ``n_steps`` steps
    of the period (the third predictor is averaged over, not fixed). Speed
    moves the zebra's own and its neighbors' speed together and starts at
    ``min_speed``.

    ``inside`` marks the grid points within the region the period's steps
    cover: a Gaussian kernel density of the steps (log speed and distance,
    logit alignment; Scott's rule) at least its value at the ``hull_q``
    quantile of the steps (the smallest region holding ``1 - hull_q`` of
    them), so the surface is not read where there are no steps.

    Returns ``{"pre"/"post": {"x": grid, "y": grid, "density": (len(y),
    len(x)), "inside": bool (len(y), len(x))}}``. ``backend`` is
    ``"jax"`` (when installed) or ``"numpy"``; both give the same numbers.
    """
    from scipy.stats import gaussian_kde

    if backend is None:
        import importlib.util
        backend = "jax" if importlib.util.find_spec("jax") else "numpy"
    if backend == "jax" and KAPPA_LINK != "log":
        raise ValueError("the JAX backend assumes the log concentration link")
    col_x, ov_x = SWEPT_PREDICTORS[x]
    col_y, ov_y = SWEPT_PREDICTORS[y]
    rng = np.random.default_rng(seed)
    S = _n_draws(idata)
    draws = rng.choice(S, size=min(n_draws, S), replace=False)
    b0 = _draws(idata, "Intercept"); b1 = _draws(idata, "Approach")
    offsets = _window_offsets()

    def space(lo, hi, name):
        if name == "alignment":
            return np.linspace(lo, hi, grid_size)
        return np.geomspace(max(lo, min_speed if name == "speed" else 1e-3), hi, grid_size)

    out = {}
    for k, p in (("pre", 0), ("post", 1)):
        d = df[df["Approach"].to_numpy() == p]
        sub = d if len(d) <= n_steps else d.iloc[np.sort(rng.choice(len(d), n_steps,
                                                                     replace=False))]
        gx = space(*np.quantile(d[col_x], range_q), x)
        gy = space(*np.quantile(d[col_y], range_q), y)

        def eta(vx, vy):
            return _step_kappa_eta(idata, sub, draws, track=False,
                                   override={**ov_x(df, vx), **ov_y(df, vy)})

        eta_x = np.array([eta(v, gy[0]) for v in gx])                    # (G, D, N)
        # The concentration predictor is additive in the two predictors, so
        # moving y adds the same amount to every step.
        d_y = np.array([(eta(gx[0], w) - eta_x[0])[:, 0] for w in gy])   # (H, D)
        mu = b0[draws] + p * b1[draws]
        if backend == "jax":
            from unwrap import _decomposition_jax
            dens = _decomposition_jax.window_density_grid(eta_x, d_y, mu, offsets)
        else:
            dens = np.array([_window_density(mu[None, :, None],
                                             _kappa_of(eta_x + dy[None, :, None]))
                             .mean(axis=(1, 2)) for dy in d_y])
        pts = np.vstack([_kde_space(x, d[col_x]), _kde_space(y, d[col_y])])
        kde = gaussian_kde(pts)
        at = pts[:, rng.choice(pts.shape[1], min(3000, pts.shape[1]), replace=False)]
        level = np.quantile(kde(at), hull_q)
        X, Y = np.meshgrid(_kde_space(x, gx), _kde_space(y, gy))
        inside = kde(np.vstack([X.ravel(), Y.ravel()])).reshape(X.shape) >= level
        out[k] = {"x": gx, "y": gy, "density": dens, "inside": inside}
    return out


def speed_to_z(df, speed):
    """The model's speed predictor (``SpeedZ``) at speeds in m/s.

    ``SpeedZ`` standardizes ``log1p(Speed)``; the standardization is read
    back from the two columns, as in :func:`_alignment_to_z`.
    """
    ls = np.log1p(df["Speed"].to_numpy(float))
    z = df["SpeedZ"].to_numpy(float)
    sd = float(np.std(ls) / np.std(z))
    mean = float(ls.mean() - sd * z.mean())
    return (np.log1p(np.asarray(speed, float)) - mean) / sd


def speed_alignment_response(idata, df, *, speeds=(0.1, 0.3, 1.0, 3.0),
                             alignments=(0.2, 0.4, 0.6, 0.8, 0.95),
                             grid_size=60, hdi_prob=0.9, flight=None,
                             range_q=(0.02, 0.98)):
    """Mean resultant length against alignment and speed together.

    Like the locust density x order summary: before and after the
    approach, curves of the population mean resultant length ``A(kappa)``
    against group alignment at fixed speeds (``by_speed``), and against
    speed at fixed alignments (``by_alignment``). Zebra offsets are zero
    and the flights are averaged with equal weight (or ``flight`` alone).
    Each period's curves span that period's observed range (``range_q``
    quantiles) of the swept variable, and only the fixed levels inside the
    period's range are drawn.

    Returns ``{"pre-approach": {...}, "post-approach": {...}}`` with
    ``by_speed`` and ``by_alignment`` lists of
    ``(level, grid, mean, low, high)``.
    """
    post = idata.posterior
    b0 = _draws(idata, "kappa_Intercept")
    bp = _draws(idata, "kappa_Approach") if "kappa_Approach" in post else 0.0
    ba = _draws(idata, "kappa_AlignmentZ")
    bpa = (_draws(idata, "kappa_Approach:AlignmentZ")
           if "kappa_Approach:AlignmentZ" in post else np.zeros_like(b0))
    def coef(var):
        return _draws(idata, var) if var in post else np.zeros_like(b0)

    bsp, bpsp = coef("kappa_SpeedZ"), coef("kappa_Approach:SpeedZ")
    bsq, bpsq = coef("kappa_SpeedSq"), coef("kappa_Approach:SpeedSq")
    terms = _flight_kappa_terms(idata, df, flight)

    def curve(z_al, z_sp, p):
        # The other concentration predictors (neighbor speed and distance)
        # averaged over their observed values in the period.
        others = _speed_terms(idata, df, p, exclude=("AlignmentZ", "SpeedZ", "SpeedSq"))
        terms_p = [np.atleast_1d(t) + o for t in terms for o in others]
        # z_al, z_sp: (G,) predictor values along the curve.
        q_sp = speed_sq_of(df, z_sp) if "SpeedSq" in df else np.zeros_like(z_sp)
        eta = (b0 + p * bp)[None, :] + z_al[:, None] * (ba + p * bpa)[None, :] \
            + z_sp[:, None] * (bsp + p * bpsp)[None, :] + q_sp[:, None] * (bsq + p * bpsq)[None, :]
        R = np.mean([_A_of_kappa(_kappa_of(eta + t[None, :]))
                     for t in terms_p], axis=0)                              # (G, S)
        hdi = np.array([_linear_hdi(r, hdi_prob) for r in R])
        return R.mean(axis=1), hdi[:, 0], hdi[:, 1]

    out = {}
    for label, p in (("pre-approach", 0.0), ("post-approach", 1.0)):
        sel = df["Approach"].to_numpy() == p
        a_lo, a_hi = np.quantile(df.loc[sel, "GroupAlignment"], range_q)
        s_lo, s_hi = np.quantile(df.loc[sel, "Speed"], range_q)
        a_grid = np.linspace(a_lo, a_hi, grid_size)
        s_grid = np.geomspace(max(s_lo, 1e-3), s_hi, grid_size)
        by_speed = []
        for v in speeds:
            if s_lo <= v <= s_hi:
                z_sp = np.full(grid_size, float(speed_to_z(df, v)))
                by_speed.append((v, a_grid, *curve(_alignment_to_z(df, a_grid), z_sp, p)))
        by_align = []
        for a in alignments:
            if a_lo <= a <= a_hi:
                z_al = np.full(grid_size, float(_alignment_to_z(df, a)))
                by_align.append((a, s_grid, *curve(z_al, speed_to_z(df, s_grid), p)))
        out[label] = {"by_speed": by_speed, "by_alignment": by_align}
    return out


def resultant_length_table(idata, df, alignments=(0.6, 0.8), *, hdi_prob=0.9,
                           flight=None):
    """Mean resultant length A(kappa) at chosen alignments, before and after.

    The readable version of the concentration coefficients: before and
    after the approach, at each raw group alignment in ``alignments``, the posterior mean and
    HDI of the population-level mean resultant length of the
    heading relative to the group (1 = every step goes the group's way).
    In a pooled fit, for ``flight`` or the average flight (as in
    :func:`alignment_response`), averaged over the speeds observed in each
    period.
    """
    post = idata.posterior
    b0 = _draws(idata, "kappa_Intercept")
    bp = _draws(idata, "kappa_Approach")
    ba = _draws(idata, "kappa_AlignmentZ")
    bpa = (_draws(idata, "kappa_Approach:AlignmentZ")
           if "kappa_Approach:AlignmentZ" in post else np.zeros_like(b0))
    rows = []
    for label, p in (("pre-approach", 0.0), ("post-approach", 1.0)):
        for a in alignments:
            z = float(_alignment_to_z(df, a))
            R = np.mean([_A_of_kappa(_kappa_of(b0 + p * bp + z * (ba + p * bpa) + v + t))
                         for t in _flight_kappa_terms(idata, df, flight)
                         for v in _speed_terms(idata, df, p)], axis=0)
            lo, hi = _linear_hdi(R, hdi_prob)
            rows.append({"approach": label, "group alignment": a,
                         "mean resultant length": R.mean(),
                         f"{int(hdi_prob * 100)}% HDI low": lo,
                         f"{int(hdi_prob * 100)}% HDI high": hi})
    return pd.DataFrame(rows)


def observed_alignment_bins(df, n_bins=8):
    """Observed mean resultant length of ``RelHeading`` in alignment bins, before and after the approach."""
    edges = np.quantile(df["GroupAlignment"], np.linspace(0, 1, n_bins + 1))
    rows = []
    for cond, g in df.groupby("Condition", observed=True):
        b = np.clip(np.digitize(g["GroupAlignment"], edges[1:-1]), 0, n_bins - 1)
        for i in range(n_bins):
            r = g["RelHeading"].to_numpy()[b == i]
            if r.size:
                rows.append({"Condition": str(cond),
                             "alignment": float(g["GroupAlignment"].to_numpy()[b == i].mean()),
                             "R": float(np.hypot(np.cos(r).mean(), np.sin(r).mean())),
                             "n": int(r.size)})
    return pd.DataFrame(rows)


def observed_alignment_bins_boot(df, n_bins=8, *, n_boot=1000, hdi_prob=SUMMARY_HDI_PROB,
                                 seed=123, stat="mrl", half_width=None):
    """:func:`observed_alignment_bins` with a hierarchical bootstrap interval.

    Zebras are resampled, then steps within each zebra (as in
    :func:`ppc_stats`), and the interval is the ``hdi_prob`` HDI of the
    replicated statistic. Bins are pooled-alignment quantiles. ``stat`` is
    ``"mrl"`` (mean resultant length of ``RelHeading``) or ``"density"``
    (the share of steps within ``half_width`` of the group direction
    divided by ``2 * half_width``: the observed density at 0 per radian).
    """
    rng = np.random.default_rng(seed)
    half_width = DENSITY_HALF_WIDTH if half_width is None else half_width
    edges = np.quantile(df["GroupAlignment"], np.linspace(0, 1, n_bins + 1))
    b = np.clip(np.digitize(df["GroupAlignment"], edges[1:-1]), 0, n_bins - 1)
    x = df["Approach"].to_numpy()
    rel = df["RelHeading"].to_numpy(float)
    al = df["GroupAlignment"].to_numpy(float)
    tr = df["Track"].astype(str).to_numpy()
    tracks = pd.unique(tr)
    by_track = [np.flatnonzero(tr == t) for t in tracks]

    def R(a):
        if not a.size:
            return np.nan
        if stat == "density":
            return float(np.mean(np.abs(a) < half_width) / (2 * half_width))
        return float(np.hypot(np.cos(a).mean(), np.sin(a).mean()))

    cells = [(c, k) for c in (0, 1) for k in range(n_bins) if np.any((x == c) & (b == k))]
    boot = np.empty((n_boot, len(cells)))
    for i in range(n_boot):
        pick = rng.integers(0, len(tracks), len(tracks))
        idx = np.concatenate([rng.choice(by_track[t], by_track[t].size) for t in pick])
        boot[i] = [R(rel[idx][(x[idx] == c) & (b[idx] == k)]) for c, k in cells]
    rows = []
    for m, (c, k) in enumerate(cells):
        sel = (x == c) & (b == k)
        lo, hi = _linear_hdi(boot[np.isfinite(boot[:, m]), m], hdi_prob)
        rows.append({"Condition": "post-approach" if c else "pre-approach",
                     "alignment": float(al[sel].mean()), "n": int(sel.sum()),
                     "observed": R(rel[sel]), "low": lo, "high": hi})
    return pd.DataFrame(rows)


def observed_following_trace(df, scare_frame, *, bin_s=30.0, min_steps=8, fps=30.0):
    """Observed mean resultant length around the group direction over time.

    The steps of one flight (``df``) are binned by their mid-frame time
    from the approach (``scare_frame``) into ``bin_s`` second bins; each bin
    with at least ``min_steps`` steps gives the mean resultant length of
    ``RelHeading`` (the empirical counterpart of the model's ``A(kappa)``)
    and the mean alignment of the other zebras over those steps.
    """
    t = ((df["FrameStart"] + df["FrameEnd"]) / 2 - scare_frame) / fps
    g = pd.DataFrame({"bin": np.floor(t / bin_s), "rel": df["RelHeading"].to_numpy(float),
                      "align": df["GroupAlignment"].to_numpy(float)})
    out = g.groupby("bin").agg(
        mrl=("rel", lambda a: float(np.hypot(np.cos(a).mean(), np.sin(a).mean()))),
        cos=("rel", lambda a: float(np.cos(a).mean())),
        alignment=("align", "mean"), n=("rel", "size")).reset_index()
    out["time_s"] = (out.pop("bin") + 0.5) * bin_s
    return out[out["n"] >= min_steps].reset_index(drop=True)


#: Half-width of the window around the group direction over which the
#: predictive and observed densities at the group direction are averaged.
DENSITY_HALF_WIDTH = np.deg2rad(15.0)


def _window_offsets(half_width=DENSITY_HALF_WIDTH, n=11):
    """The ``n`` midpoints of ``[-half_width, half_width]``."""
    return (np.arange(n) + 0.5) / n * 2 * half_width - half_width


def _window_density(mu, kappa, half_width=DENSITY_HALF_WIDTH, n=11):
    """Von Mises density averaged over ``[-half_width, half_width]`` (per radian).

    ``P(|theta| < half_width) / (2 * half_width)`` by the midpoint rule, so
    it is on the scale of the observed share of steps in that window.
    """
    from scipy.special import i0e

    x = _window_offsets(half_width, n)
    acc = 0.0
    for xi in x:
        acc = acc + np.exp(kappa * (np.cos(xi - mu) - 1.0))
    return acc / n / (2 * np.pi * i0e(kappa))


def approach_effects(idata, df, *, grid_size=50, hdi_prob=SUMMARY_HDI_PROB,
                     range_q=(0.02, 0.98)):
    """The summaries of the main figure's model panels, pooled over flights.

    * ``curves``: population mean resultant length against the other
      zebras' alignment before and after the approach, averaged over the
      flights (equal weight) and over each period's observed speeds, each
      over its own period's alignment range: ``{"pre"/"post": (grid, mean,
      low, high)}``;
    * ``ratio``: ``kappa_post / kappa_pre`` at the same alignment, speed,
      neighbor speed and distance, flight and zebra: ``exp(beta_approach +
      beta_interaction * z)`` times the other approach interactions, averaged
      over the observed post-approach steps, over the post-approach
      alignment range: ``(grid, mean, low, high)``;
    * ``effects``: posterior mean and HDI of the standardized log-kappa
      coefficients, largest first.
    """
    post = idata.posterior
    b0 = _draws(idata, "kappa_Intercept")
    bp = _draws(idata, "kappa_Approach")
    ba = _draws(idata, "kappa_AlignmentZ")
    bpa = (_draws(idata, "kappa_Approach:AlignmentZ")
           if "kappa_Approach:AlignmentZ" in post else np.zeros_like(b0))
    terms = _flight_kappa_terms(idata, df)

    def band(R):
        h = np.array([_linear_hdi(R[:, i], hdi_prob) for i in range(R.shape[1])])
        return R.mean(axis=0), h[:, 0], h[:, 1]

    curves = {}
    for k, p in (("pre", 0), ("post", 1)):
        lo, hi = np.quantile(df.loc[df["Approach"] == p, "GroupAlignment"], range_q)
        grid = np.linspace(lo, hi, grid_size)
        z = _alignment_to_z(df, grid)
        eta = (b0 + p * bp)[:, None] + z[None, :] * (ba + p * bpa)[:, None]
        R = np.mean([_A_of_kappa(_kappa_of(eta + (np.atleast_1d(t) + v)[:, None]))
                     for t in terms for v in _speed_terms(idata, df, p)], axis=0)
        curves[k] = (grid, *band(R))
    grid = np.linspace(*np.quantile(df.loc[df["Approach"] == 1, "GroupAlignment"], range_q),
                       grid_size)
    z = _alignment_to_z(df, grid)
    # The approach also changes the other predictors' slopes (their
    # approach interactions), so the ratio is averaged over the observed
    # post-approach values of those predictors.
    post_df = df[df["Approach"].to_numpy() == 1]
    inter = np.zeros((b0.size, len(post_df)))
    for t in KAPPA_TERMS:
        if t != "AlignmentZ" and f"kappa_Approach:{t}" in post and t in df:
            inter = inter + _draws(idata, f"kappa_Approach:{t}")[:, None] \
                * post_df[t].to_numpy(float)
    ratio = (grid, *band(np.exp(bp[:, None] + bpa[:, None] * z[None, :])
                         * np.exp(inter).mean(axis=1)[:, None]))
    del inter
    names = [("Neighbor alignment", "kappa_AlignmentZ"), ("Approach", "kappa_Approach"),
             ("Speed", "kappa_SpeedZ"), ("Neighbor speed", "kappa_NeighborSpeedZ"),
             ("Neighbor distance", "kappa_DistanceZ"),
             ("Approach \u00d7 neighbor alignment", "kappa_Approach:AlignmentZ"),
             ("Approach \u00d7 speed", "kappa_Approach:SpeedZ"),
             ("Approach \u00d7 neighbor speed", "kappa_Approach:NeighborSpeedZ"),
             ("Approach \u00d7 neighbor distance", "kappa_Approach:DistanceZ")]
    effects = []
    for label, var in names:
        if var in post:
            d = _draws(idata, var)
            lo, hi = _linear_hdi(d, hdi_prob)
            effects.append((label, float(d.mean()), lo, hi))
    effects.sort(key=lambda e: -e[1])
    out = {"curves": curves, "ratio": ratio, "effects": effects}

    # Predictive density at the group direction (averaged over the
    # +/- DENSITY_HALF_WIDTH window of the observed bins), per radian,
    # averaged over flights (their direction and concentration terms) and
    # the period's observed speeds; and the paired post - pre difference.
    b0m = _draws(idata, "Intercept")
    b1m = _draws(idata, "Approach")
    flights = ([str(o) for o in pd.unique(df["Observation"].astype(str))]
               if "Observation" in df else [None])
    if len(terms) != len(flights):
        # A fit without flight terms: one average flight, not one term per
        # flight (averaging over len(flights) would divide the density).
        flights = [None] * len(terms)
    S = b0.size

    def mu_terms(f, p):
        if f is None:
            return 0.0
        t = 0.0
        for name, w in (("Observation", 1.0), ("Observation:Approach", p),
                        ("1|Observation", 1.0)):
            a = _level_draws(post, name, [f], draws=np.arange(S))
            if a is not None:
                t = t + w * a[:, 0]
        return t

    def dens_at0(grid, p):
        z = _alignment_to_z(df, grid)
        eta = (b0 + p * bp)[:, None] + z[None, :] * (ba + p * bpa)[:, None]
        acc = 0.0
        for f, tk in zip(flights, terms):
            mu = (b0m + p * b1m + mu_terms(f, p))[:, None]
            for v in _speed_terms(idata, df, p):
                k = _kappa_of(eta + (np.atleast_1d(tk) + v)[:, None])
                acc = acc + _window_density(mu, k)
        return acc / (len(flights) * len(_speed_terms(idata, df, p)))

    dens = {}
    for k, p in (("pre", 0), ("post", 1)):
        grid = curves[k][0]
        dens[k] = (grid, *band(dens_at0(grid, p)))
    grid = ratio[0]
    out["density"] = dens
    out["density_diff"] = (grid, *band(dens_at0(grid, 1) - dens_at0(grid, 0)))
    return out


def _track_draws(idata, var):
    """``(S, n_tracks)`` draws of a per-zebra term, plus the track labels."""
    da = idata.posterior[var]
    dim = [d for d in da.dims if d not in ("chain", "draw")][0]
    st = da.stack(sample=("chain", "draw")).transpose("sample", dim)
    return st.to_numpy(), [str(t) for t in da[dim].to_numpy()]


def _track_kappa_slopes(idata, tracks):
    """Per-zebra concentration slopes on alignment and the approach.

    ``(S, n_tracks)`` draws of ``kappa_AlignmentZ|Track`` and
    ``kappa_Approach|Track`` in the order of ``tracks``, zeros for a fit
    without them (intercept-only zebra effects).
    """
    out = []
    for var in ("kappa_AlignmentZ|Track", "kappa_Approach|Track"):
        if var in idata.posterior:
            a, labels = _track_draws(idata, var)
            out.append(a[:, [labels.index(t) for t in tracks]])
        else:
            n = idata.posterior.sizes["chain"] * idata.posterior.sizes["draw"]
            out.append(np.zeros((n, len(tracks))))
    return out


def _level_draws(post, name, labels, *, draws=None):
    """Draws of a per-level term (``Observation``, ``1|Observation``, ...) for each step.

    Returns ``(chain, draw, n_steps)`` (or ``(len(draws), n_steps)`` for
    the given stacked sample indices ``draws``) holding each step's level value; levels the term
    does not carry (the reference level of a fixed effect) get zero. Returns
    ``None`` if the fit has no such term, so single-flight fits evaluate as
    before.
    """
    if name not in post:
        return None
    da = post[name]
    dim = [d for d in da.dims if d not in ("chain", "draw")][0]
    if draws is not None:
        da = da.stack(sample=("chain", "draw")).transpose("sample", dim)
    a = da.to_numpy()
    if draws is not None:
        a = a[np.asarray(draws)]
    a = np.concatenate([a, np.zeros(a.shape[:-1] + (1,))], axis=-1)
    levels = [str(t) for t in post[name][dim].to_numpy()]
    idx = np.array([levels.index(str(l)) if str(l) in levels else len(levels)
                    for l in labels])
    return a[..., idx]


def _observation_terms(post, df, x, *, draws=None):
    """Per-step flight terms of the pooled models: ``(mu_add, eta_add)``.

    ``mu_add`` is the flight's direction (``Observation`` and
    ``Observation:Approach`` fixed effects) or its offset from the group
    direction (``1|Observation``); ``eta_add`` is the flight's
    concentration offset (``kappa_Observation`` or ``kappa_1|Observation``). Zero when the fit has
    no flight terms (a single-flight fit) or the table no ``Observation``.
    """
    if "Observation" not in df:
        return 0.0, 0.0
    labels = df["Observation"].astype(str).to_numpy()
    mu_add, eta_add = 0.0, 0.0
    for name, w in (("Observation", 1.0), ("Observation:Approach", x),
                    ("1|Observation", 1.0)):
        a = _level_draws(post, name, labels, draws=draws)
        if a is not None:
            mu_add = mu_add + a * w
    for name in ("kappa_Observation", "kappa_1|Observation"):
        a = _level_draws(post, name, labels, draws=draws)
        if a is not None:
            eta_add = eta_add + a
    return mu_add, eta_add


def _circmean_rows(a, axis=-1):
    """Circular mean along ``axis`` (radians, in ``(-pi, pi]``)."""
    return np.arctan2(np.mean(np.sin(a), axis=axis), np.mean(np.cos(a), axis=axis))


def group_summary_stats(idata, df, *, hdi_prob=SUMMARY_HDI_PROB, grid_size=40,
                        flight=None):
    """Group- and individual-level quantities of the "× alignment" model.

    **Directions** are compass bearings, as on the map. A step's predicted
    mean direction is the group direction over that step plus the fitted
    shift (``Intercept`` + ``Approach``) and the zebra's ``1|Track``
    offset. A zebra's direction in a period is the circular mean of that
    over its steps, which is exactly the circular mean of the group
    direction over those steps plus the shift and offset. The group-level
    direction is the circular mean over zebras (each zebra weighted
    equally). Both are per draw, so they carry the posterior uncertainty.
    The observed counterparts are circular means of ``Heading``.

    **Alignment** is the mean resultant length ``A(kappa)`` against group
    alignment: the population curve (zebra offsets at zero) with HDI
    bands, and one posterior-mean curve per zebra (adding its
    ``kappa_1|Track`` offset) over the alignment range it experienced.
    In a pooled fit each zebra's direction and curve also include its
    flight's terms (``Observation``, ``kappa_Observation``), and the
    population curve is that of the flight ``flight``, or the equally
    weighted average over the flights in ``df`` (one flight for the main
    figure). Curves are averaged over the speeds observed in the period
    (each zebra's curve over its own observed speeds).
    """
    b0 = _draws(idata, "Intercept")
    b1 = _draws(idata, "Approach")
    a0 = _draws(idata, "kappa_Intercept")
    a1 = _draws(idata, "kappa_Approach")
    ba = _draws(idata, "kappa_AlignmentZ")
    bpa = _draws(idata, "kappa_Approach:AlignmentZ")
    b_i, tracks = _track_draws(idata, "1|Track")
    a_i, tracks_k = _track_draws(idata, "kappa_1|Track")
    if tracks_k != tracks:
        a_i = a_i[:, [tracks_k.index(t) for t in tracks]]
    aZ_i, aP_i = _track_kappa_slopes(idata, tracks)
    nT = len(tracks)
    # Pooled fits: each zebra also carries its flight's terms, and the
    # population curve is that of ``flight`` or of the average flight in df.
    post = idata.posterior
    S = b_i.shape[0]
    if "Observation" in df:
        obs_of = df.groupby(df["Track"].astype(str), observed=True)["Observation"].first()
        labels = obs_of.reindex(tracks).astype(str).to_numpy()
        keep = ~pd.isna(obs_of.reindex(tracks)).to_numpy()
        for name in ("Observation", "1|Observation"):
            t = _level_draws(post, name, labels, draws=np.arange(S))
            if t is not None:
                b_i = b_i + np.where(keep, t, 0.0)
        for name in ("kappa_Observation", "kappa_1|Observation"):
            t = _level_draws(post, name, labels, draws=np.arange(S))
            if t is not None:
                a_i = a_i + np.where(keep, t, 0.0)
    flight_terms = _flight_kappa_terms(idata, df, flight)

    theta = np.linspace(-np.pi, np.pi, 360)
    out = {"nT": nT, "tracks": tracks, "theta": theta}
    kde = {}
    for k, x in (("pre", 0), ("post", 1)):
        gbar = np.full(nT, np.nan)
        emp = np.full(nT, np.nan)
        for j, t in enumerate(tracks):
            d = df[(df["Track"] == t) & (df["Approach"] == x)]
            if len(d):
                gbar[j] = _circmean_rows(d["GroupHeading"].to_numpy())
                emp[j] = _circmean_rows(d["Heading"].to_numpy())
        ok = np.isfinite(gbar)
        mu_i = _circ_mod(gbar[None, ok] + (b0 + x * b1)[:, None] + b_i[:, ok])   # (S, n)
        mu_g = _circmean_rows(mu_i, axis=1)                                      # (S,)
        kde[f"group_{k}"] = np.mean(vonmises_pdf(theta[None, :], mu_g[:, None], 500), axis=0)
        kde[f"ind_{k}"] = np.array([np.mean(vonmises_pdf(theta[None, :], mu_i[:, j][:, None], 300), axis=0)
                                    for j in range(mu_i.shape[1])])
        out[f"mu_group_{k}"] = _circ_hdi_centered(mu_g, prob=hdi_prob)
        out[f"emp_ind_{k}"] = emp[ok]
        out[f"emp_group_{k}"] = float(_circmean_rows(emp[ok]))

        # Alignment curves, over the alignment range of this period (2-98%),
        # so a curve never extends past the alignments observed in it.
        lo, hi = np.quantile(df.loc[df["Approach"] == x, "GroupAlignment"], [0.02, 0.98])
        grid = np.linspace(lo, hi, grid_size)
        z = _alignment_to_z(df, grid)
        eta = (a0 + x * a1)[:, None] + z[None, :] * (ba + x * bpa)[:, None]    # (S, G)
        R = np.mean([_A_of_kappa(_kappa_of(eta + (np.atleast_1d(t) + v)[:, None]))
                     for t in flight_terms for v in _speed_terms(idata, df, x)], axis=0)
        hdi = np.array([_linear_hdi(R[:, g], hdi_prob) for g in range(grid_size)])
        out[f"R_group_{k}"] = {"grid": grid, "mean": R.mean(axis=0),
                               "low": hdi[:, 0], "high": hdi[:, 1]}
        curves, curve_tracks, curve_bands = [], [], []
        for j, t in enumerate(tracks):
            sel = (df["Track"] == t) & (df["Approach"] == x)
            al = df.loc[sel, "GroupAlignment"].to_numpy()
            if al.size < 5:
                continue
            gj = np.linspace(*np.quantile(al, [0.05, 0.95]), grid_size)
            zj = _alignment_to_z(df, gj)
            eta_j = ((a0 + x * a1 + a_i[:, j] + x * aP_i[:, j])[:, None]
                     + zj[None, :] * (ba + x * bpa + aZ_i[:, j])[:, None])
            # Averaged over the zebra's own observed speeds in this period.
            Rj = np.mean([_A_of_kappa(_kappa_of(eta_j + v[:, None]))
                          for v in _speed_terms(idata, df[sel], None, n=10, track=t)], axis=0)
            curves.append((gj, Rj.mean(axis=0)))
            curve_tracks.append(t)
            hj = np.array([_linear_hdi(Rj[:, g], hdi_prob) for g in range(grid_size)])
            curve_bands.append((hj[:, 0], hj[:, 1]))
        out[f"R_ind_{k}"] = curves
        out[f"R_ind_tracks_{k}"] = curve_tracks
        out[f"R_ind_hdi_{k}"] = curve_bands
    top = max(v.max() for v in kde.values())
    for key, v in kde.items():
        out[f"r_{key}"] = 1.0 + v / (top + 1e-12)
    return out


def relative_heading_densities(idata, df, *, n_draws=100, max_steps=3000,
                               n_theta=360, hdi_prob=SUMMARY_HDI_PROB, seed=7,
                               speed=None, alignment=None, distance=None,
                               individuals=True):
    """Predicted headings relative to the group direction, population and per zebra.

    The density of ``RelHeading`` under the "\u00d7 alignment" model before
    and after the approach, averaged over ``n_draws`` posterior draws and
    over the observed steps of the period (their flight, alignment and
    speed), so it is the distribution the model expects for those steps:

    * ``pop_{pre,post}``: zebra offsets at zero (a new zebra), over up to
      ``max_steps`` sampled steps, with ``mu_pop_*`` the HDI-centred mean
      direction (circular mean over steps, per draw) and ``emp_pop_*`` the
      observed circular mean;
    * ``ind_{pre,post}``: one posterior-mean density per zebra (its
      direction and concentration offsets, over its own steps), with
      ``emp_ind_*`` each zebra's observed circular mean.

    Densities are in radians\u207b\u00b9 over ``theta``. With ``speed`` (m/s)
    every step is evaluated at that speed instead of its own (the zebra's
    and its neighbors', :func:`_speed_override`), and with
    ``alignment`` (the others' mean resultant length, 0-1) at that group
    alignment instead of its own; ``individuals=False`` skips the per-zebra densities.
    """
    from scipy.special import i0e

    rng = np.random.default_rng(seed)
    b0 = _draws(idata, "Intercept"); b1 = _draws(idata, "Approach")
    b_i, tracks = _track_draws(idata, "1|Track")
    draws = rng.choice(b0.size, size=min(n_draws, b0.size), replace=False)
    x = df["Approach"].to_numpy(float)
    override = {}
    if speed is not None:
        override.update({c: float(v) for c, v in _speed_override(df, speed).items()})
    if alignment is not None:
        override["AlignmentZ"] = float(_alignment_to_z(df, alignment))
    if distance is not None:
        override["DistanceZ"] = float(distance_to_z(df, distance))
    tr = df["Track"].astype(str).to_numpy()
    j = np.array([tracks.index(t) for t in tr])
    rel = df["RelHeading"].to_numpy(float)
    mu_obs, _ = _observation_terms(idata.posterior, df, x, draws=draws)
    mu_obs = np.broadcast_to(mu_obs, (draws.size, len(df)))
    d = draws[:, None]
    mu = b0[d] + x * b1[d] + mu_obs                                   # (D, N)
    eta = _step_kappa_eta(idata, df, draws, track=False, override=override)
    # The zebras' own concentration terms (intercept and slopes), per step.
    eta_track = (_step_kappa_eta(idata, df, draws, track=True, override=override) - eta
                 if individuals else None)
    theta = np.linspace(-np.pi, np.pi, n_theta, endpoint=False)

    def dens(m, k):
        """Mean von Mises density over the columns of ``m``/``k`` (D, n)."""
        m, k = m.ravel(), k.ravel()
        out = np.zeros(theta.size)
        for c in range(0, m.size, 20000):
            mm, kk = m[c:c + 20000], k[c:c + 20000]
            out += (np.exp(kk[None, :] * (np.cos(theta[:, None] - mm[None, :]) - 1.0))
                    / (2 * np.pi * i0e(kk[None, :]))).sum(axis=1)
        return out / m.size

    out = {"theta": theta, "tracks": tracks}
    for key, p in (("pre", 0), ("post", 1)):
        rows = np.flatnonzero(x == p)
        pick = rows if rows.size <= max_steps else rng.choice(rows, max_steps, replace=False)
        out[f"pop_{key}"] = dens(mu[:, pick], _kappa_of(eta[:, pick]))
        out[f"mu_pop_{key}"] = _circ_hdi_centered(_circmean_rows(mu[:, rows], axis=1),
                                                  prob=hdi_prob)
        out[f"emp_pop_{key}"] = float(_circmean_rows(rel[rows]))
        if not individuals:
            continue
        ind, emp, kept = [], [], []
        for t in range(len(tracks)):
            sel = rows[j[rows] == t]
            if sel.size < 5:
                continue
            ind.append(dens(mu[:, sel] + b_i[draws, t][:, None],
                            _kappa_of(eta[:, sel] + eta_track[:, sel])))
            emp.append(float(_circmean_rows(rel[sel])))
            kept.append(tracks[t])
        out[f"ind_{key}"] = np.array(ind)
        out[f"emp_ind_{key}"] = np.array(emp)
        out[f"ind_tracks_{key}"] = kept
    return out


#: Predictors :func:`relative_densities_over_range` sweeps: the raw column,
#: the argument of :func:`relative_heading_densities` and the spacing.
_RANGE_PREDICTORS = {"alignment": ("GroupAlignment", np.linspace),
                     "speed": ("Speed", np.geomspace),
                     "distance": ("GroupDistance", np.geomspace)}


def relative_densities_over_range(idata, df, predictor, *, range_q=(0.02, 0.98),
                                  min_value=None, n=3):
    """Population heading densities at ``n`` values across each period's range.

    ``{"pre"/"post": [(value, density), ...]}`` from
    :func:`relative_heading_densities`, with ``predictor`` (``"alignment"``,
    ``"speed"`` or ``"distance"``) at values between the period's ``range_q``
    quantiles (log-spaced for speed and distance; not below ``min_value``)
    and every other predictor at its observed values.
    """
    column, spacing = _RANGE_PREDICTORS[predictor]
    out = {}
    for k, p in (("pre", 0), ("post", 1)):
        lo, hi = np.quantile(df.loc[df["Approach"] == p, column], range_q)
        if min_value is not None:
            lo = max(lo, min_value)
        out[k] = [(float(v), relative_heading_densities(
            idata, df, individuals=False, **{predictor: float(v)})[f"pop_{k}"])
            for v in spacing(lo, hi, n)]
    return out


def individual_density_curves(idata, df, *, n_draws=1000, grid_size=30,
                              n_speed=10, range_q=(0.05, 0.95), seed=11):
    """Each zebra's predictive density at the group direction against alignment.

    Posterior-mean curves (``n_draws`` draws) of the von Mises density around
    heading 0 (averaged over the DENSITY_HALF_WIDTH window, per radian) for each zebra, with its direction and
    concentration offsets and its flight's terms, averaged over its own
    observed speeds in the period, over the alignment range it experienced
    there (``range_q``). ``diff`` is its paired post - pre difference over
    its post-approach range. Also returns each zebra's posterior-mean
    concentration offset (``kappa_offset``), its flight, and its steps.
    """

    rng = np.random.default_rng(seed)
    post = idata.posterior
    b0 = _draws(idata, "Intercept"); b1 = _draws(idata, "Approach")
    a0 = _draws(idata, "kappa_Intercept"); a1 = _draws(idata, "kappa_Approach")
    ba = _draws(idata, "kappa_AlignmentZ")
    bpa = (_draws(idata, "kappa_Approach:AlignmentZ")
           if "kappa_Approach:AlignmentZ" in post else np.zeros_like(b0))
    b_i, tracks = _track_draws(idata, "1|Track")
    a_i, tracks_k = _track_draws(idata, "kappa_1|Track")
    if tracks_k != tracks:
        a_i = a_i[:, [tracks_k.index(t) for t in tracks]]
    aZ_i, aP_i = _track_kappa_slopes(idata, tracks)
    d = rng.choice(b0.size, size=min(n_draws, b0.size), replace=False)
    S = b0.size
    tr = df["Track"].astype(str).to_numpy()
    out = []
    for j, t in enumerate(tracks):
        sel = tr == t
        if not sel.any():
            continue
        f = str(df.loc[sel, "Observation"].iloc[0]) if "Observation" in df else None
        mu_f, eta_f = 0.0, 0.0
        if f is not None:
            for name in ("Observation", "1|Observation"):
                a = _level_draws(post, name, [f], draws=np.arange(S))
                if a is not None:
                    mu_f = mu_f + a[:, 0]
            for name in ("kappa_Observation", "kappa_1|Observation"):
                a = _level_draws(post, name, [f], draws=np.arange(S))
                if a is not None:
                    eta_f = eta_f + a[:, 0]
        mu_fa = 0.0
        a = _level_draws(post, "Observation:Approach", [f], draws=np.arange(S)) if f else None
        if a is not None:
            mu_fa = a[:, 0]

        def dens(grid, p, rows):
            z = _alignment_to_z(df, grid)
            mu = (b0 + p * b1 + b_i[:, j] + mu_f + p * mu_fa)[d][:, None]
            eta = ((a0 + p * a1 + a_i[:, j] + p * aP_i[:, j] + eta_f)[d][:, None]
                   + z[None, :] * (ba + p * bpa + aZ_i[:, j])[d][:, None])
            sub = df.loc[rows] if np.any(rows) else df
            terms = _speed_terms(idata, sub, None, n=n_speed, track=t)
            acc = 0.0
            for q in terms:
                k = _kappa_of(eta + q[d][:, None])
                acc = acc + _window_density(mu, k)
            return (acc / len(terms)).mean(axis=0)

        rec = {"track": t, "flight": f, "kappa_offset": float(a_i[:, j].mean()),
               "n": int(sel.sum())}
        for k, p in (("pre", 0), ("post", 1)):
            rows = sel & (df["Approach"].to_numpy() == p)
            al = df.loc[rows, "GroupAlignment"].to_numpy()
            if al.size < 5:
                continue
            g = np.linspace(*np.quantile(al, range_q), grid_size)
            rec[k] = (g, dens(g, p, rows))
            if p == 1:
                pre_rows = sel & (df["Approach"].to_numpy() == 0)
                rec["diff"] = (g, rec[k][1] - dens(g, 0, pre_rows if pre_rows.any() else rows))
        out.append(rec)
    return out


def _simulate_rel_heading(idata, df, n_draws, rng):
    """``(n_draws, n_steps)`` posterior predictive headings relative to the group direction.

    Each replicate simulates a travel direction for every observed step from
    the full "× alignment" model (the step's group direction and
    alignment, the approach, and the zebra's direction and concentration
    offsets, and the step's speed) for one posterior draw.
    """
    b0 = _draws(idata, "Intercept"); b1 = _draws(idata, "Approach")
    b_i, tracks = _track_draws(idata, "1|Track")
    j = np.array([tracks.index(t) for t in df["Track"].astype(str)])
    x = df["Approach"].to_numpy(float)
    g = df["GroupHeading"].to_numpy(float)
    draws = rng.choice(b0.size, size=min(n_draws, b0.size), replace=False)
    mu_obs, _ = _observation_terms(idata.posterior, df, x, draws=draws)
    out = np.empty((draws.size, len(df)))
    for c in range(0, draws.size, 50):
        dc = draws[c:c + 50]
        kappa_c = _kappa_of(_step_kappa_eta(idata, df, dc))
        for k, s in enumerate(dc):
            d = c + k
            mo = mu_obs if np.isscalar(mu_obs) else mu_obs[d]
            mu = g + b0[s] + x * b1[s] + b_i[s, j] + mo
            out[d] = rng.vonmises(mu, kappa_c[k]) - g
    return out


def ppc_stats(idata, df, *, n_draws=400, n_boot=1000, n_bins=8,
              hdi_prob=SUMMARY_HDI_PROB, seed=123):
    """Posterior predictive check of the "× alignment" model.

    Simulates a new travel direction for every observed step from the full
    model (the step's own group direction and alignment, the approach, and
    the zebra's direction and concentration offsets) for ``n_draws``
    posterior draws, and compares the replicated data with the observed
    steps on two summaries, both measured from the group direction:

    * **population:** the mean resultant length of the relative heading in
      ``n_bins`` group-alignment bins (the observed bins of
      :func:`observed_alignment_bins`), before and after the approach. The
      data uncertainty is a hierarchical bootstrap (resample zebras, then
      steps within each zebra; ``n_boot`` replicates);
    * **individual:** each zebra's mean resultant length of the relative
      heading before and after, with a within-zebra bootstrap of its steps.

    Returns two tables with the data-bootstrap and posterior-predictive
    means and HDIs.
    """
    rng = np.random.default_rng(seed)
    tracks = _track_draws(idata, "1|Track")[1]

    tr = df["Track"].astype(str).to_numpy()
    j = np.array([tracks.index(t) for t in tr])
    x = df["Approach"].to_numpy(float)
    edges = np.quantile(df["GroupAlignment"], np.linspace(0, 1, n_bins + 1))
    bins = np.clip(np.digitize(df["GroupAlignment"], edges[1:-1]), 0, n_bins - 1)
    cells = [(c, k) for c in (0, 1) for k in range(n_bins)]
    cell_of = {ck: np.flatnonzero((x == ck[0]) & (bins == ck[1])) for ck in cells}
    cells = [ck for ck in cells if cell_of[ck].size]
    ind = [(t, c) for t in range(len(tracks)) for c in (0, 1)]
    ind_of = {tc: np.flatnonzero((j == tc[0]) & (x == tc[1])) for tc in ind}
    ind = [tc for tc in ind if ind_of[tc].size]

    def R(a):
        return np.hypot(np.cos(a).mean(), np.sin(a).mean())

    # Posterior predictive replicates.
    rel_pp = _simulate_rel_heading(idata, df, n_draws, rng)
    pp_cell = np.array([[R(r[cell_of[ck]]) for ck in cells] for r in rel_pp])
    pp_ind = np.array([[R(r[ind_of[tc]]) for tc in ind] for r in rel_pp])

    # Data bootstrap: zebras, then steps within zebra (population); steps
    # within zebra (individual).
    rel_obs = df["RelHeading"].to_numpy(float)
    by_track = [np.flatnonzero(j == t) for t in range(len(tracks))]
    bs_cell = np.empty((n_boot, len(cells)))
    for b in range(n_boot):
        pick = rng.integers(0, len(tracks), len(tracks))
        idx = np.concatenate([rng.choice(by_track[t], by_track[t].size) for t in pick])
        xb, kb, rb = x[idx], bins[idx], rel_obs[idx]
        bs_cell[b] = [R(rb[(xb == c) & (kb == k)]) if np.any((xb == c) & (kb == k))
                      else np.nan for c, k in cells]
    bs_ind = np.array([[R(rel_obs[rng.choice(ind_of[tc], ind_of[tc].size)])
                        for tc in ind] for _ in range(n_boot)])

    def summ(a):
        a = a[np.isfinite(a)]
        lo, hi = _linear_hdi(a, hdi_prob)
        return float(a.mean()), float(lo), float(hi)

    label = {0: "pre-approach", 1: "post-approach"}
    al = df["GroupAlignment"].to_numpy(float)
    pop = pd.DataFrame([
        {"Condition": label[c], "alignment": float(al[cell_of[(c, k)]].mean()),
         "n": int(cell_of[(c, k)].size),
         "observed": R(rel_obs[cell_of[(c, k)]]),
         **dict(zip(("boot_mean", "boot_low", "boot_high"), summ(bs_cell[:, i]))),
         **dict(zip(("ppc_mean", "ppc_low", "ppc_high"), summ(pp_cell[:, i])))}
        for i, (c, k) in enumerate(cells)])
    indiv = pd.DataFrame([
        {"Track": tracks[t], "Condition": label[c], "n": int(ind_of[(t, c)].size),
         "observed": R(rel_obs[ind_of[(t, c)]]),
         **dict(zip(("boot_mean", "boot_low", "boot_high"), summ(bs_ind[:, i]))),
         **dict(zip(("ppc_mean", "ppc_low", "ppc_high"), summ(pp_ind[:, i])))}
        for i, (t, c) in enumerate(ind)])
    return pop, indiv


def pointwise_log_likelihood(idata, df):
    """``(chain, draw, step)`` von Mises log-likelihood of a stored fit.

    Evaluates the three models of :data:`MODELS` directly from their
    posterior draws (no Bambi graph), with the raw predictors exactly as
    the models were fitted (``center_predictors=False``): the mean
    direction is ``GroupHeading`` (if the model has it) + ``Intercept`` +
    ``Approach`` + the zebra's ``1|Track`` (and ``Approach|Track``)
    offsets, plus the flight terms of a pooled fit
    (:func:`_observation_terms`); the concentration is :func:`_kappa_of` of the
    kappa terms. Used by
    the publication figure, which reads cached fits without Bambi.
    """
    from scipy.special import i0e

    post = idata.posterior
    tracks = [str(t) for t in post["1|Track"].coords[
        [d for d in post["1|Track"].dims if d not in ("chain", "draw")][0]].to_numpy()]
    j = np.array([tracks.index(str(t)) for t in df["Track"]])
    x = df["Approach"].to_numpy(float)
    y = df["Heading"].to_numpy(float)

    def v(name):
        return post[name].to_numpy() if name in post else None

    def per_track(name):
        a = v(name)
        return None if a is None else a[..., j]

    mu = v("Intercept")[..., None] + v("Approach")[..., None] * x + per_track("1|Track")
    if "Approach|Track" in post:
        mu = mu + per_track("Approach|Track") * x
    # Group models carry the offset: every pooled model (they have flight
    # terms), and the single-flight models with an alignment term.
    if _has_group_offset(post):
        mu = mu + df["GroupHeading"].to_numpy(float)
    mu_obs, eta_obs = _observation_terms(post, df, x)
    mu = mu + mu_obs
    shape = post["kappa_Intercept"].shape
    S = shape[0] * shape[1]
    eta = np.concatenate([_step_kappa_eta(idata, df, np.arange(c, min(c + 500, S)))
                          for c in range(0, S, 500)]).reshape(shape + (len(df),))
    kappa = _kappa_of(eta)
    return kappa * (np.cos(y - mu) - 1.0) - np.log(2 * np.pi * i0e(kappa))


def ppc_individual_alignment(idata, df, *, n_draws=400, n_boot=1000,
                             n_bins=3, hdi_prob=SUMMARY_HDI_PROB, seed=123):
    """Posterior predictive check of each zebra's alignment effect.

    Splits each zebra's steps before and after the approach into
    ``n_bins`` bins at the quantiles of its own group alignment, and
    compares the observed mean resultant length of the heading relative to
    the group direction in each bin (with a bootstrap of the bin's steps)
    with the "× alignment" posterior predictive (``n_draws``
    replicates of every step, as in :func:`ppc_stats`). Returns one row per
    zebra, period and bin with the mean alignment, the observed value and
    the bootstrap and posterior predictive means and HDIs, and an
    ``inside`` flag for an observed value inside its predictive HDI.
    """
    rng = np.random.default_rng(seed)
    rel_pp = _simulate_rel_heading(idata, df, n_draws, rng)
    rel_obs = df["RelHeading"].to_numpy(float)
    al = df["GroupAlignment"].to_numpy(float)

    def R(a, axis=-1):
        return np.hypot(np.cos(a).mean(axis=axis), np.sin(a).mean(axis=axis))

    def summ(a):
        lo, hi = _linear_hdi(a, hdi_prob)
        return float(a.mean()), float(lo), float(hi)

    label = {0: "pre-approach", 1: "post-approach"}
    rows = []
    for (track, c), sub in df.groupby([df["Track"].astype(str), "Approach"],
                                      sort=True):
        idx = np.flatnonzero(df.index.isin(sub.index))
        edges = np.quantile(al[idx], np.linspace(0, 1, n_bins + 1))
        b = np.clip(np.digitize(al[idx], edges[1:-1]), 0, n_bins - 1)
        for k in range(n_bins):
            cell = idx[b == k]
            if cell.size < 2:
                continue
            boot = np.array([R(rel_obs[rng.choice(cell, cell.size)])
                             for _ in range(n_boot)])
            pp = R(rel_pp[:, cell], axis=1)
            obs = float(R(rel_obs[cell]))
            pm, plo, phi = summ(pp)
            rows.append({"Track": track, "Condition": label[int(c)],
                         "bin": k, "n": int(cell.size),
                         "alignment": float(al[cell].mean()),
                         "observed": obs,
                         **dict(zip(("boot_mean", "boot_low", "boot_high"),
                                    summ(boot))),
                         "ppc_mean": pm, "ppc_low": plo, "ppc_high": phi,
                         "inside": bool(plo <= obs <= phi)})
    return pd.DataFrame(rows)


def ppc_direction_stats(idata, df, *, by="alignment", n_draws=400,
                        n_boot=1000, n_bins=8, hdi_prob=SUMMARY_HDI_PROB,
                        seed=123):
    """Posterior predictive check of the mean direction ("× alignment").

    The companion of :func:`ppc_stats` for the circular mean of the heading
    measured from the group direction (degrees, 0 = travelling with the
    group, positive = clockwise of it), on the same summaries: the
    ``n_bins`` group-alignment bins before and after the approach (data
    from a hierarchical bootstrap of zebras, then steps) and each zebra
    before and after (bootstrap of its steps). Replicates come from
    :func:`_simulate_rel_heading`. Means are circular; intervals are the
    shortest ``hdi_prob`` interval of the deviations from that mean, so
    they stay contiguous across +-180 deg.

    ``by`` chooses the population bins: ``"alignment"`` (quantiles of group
    alignment, column ``alignment``; alignment is not in the mean model, so
    a flat offset is what the model predicts) or ``"group_direction"``
    (quantiles of the group's compass heading, the mean model's offset,
    unwrapped around its circular mean; column ``group_direction`` holds
    the bin's circular-mean compass bearing in degrees, ``[0, 360)``).
    """
    rng = np.random.default_rng(seed)
    rel_pp = _simulate_rel_heading(idata, df, n_draws, rng)
    rel_obs = df["RelHeading"].to_numpy(float)
    tracks = _track_draws(idata, "1|Track")[1]
    j = np.array([tracks.index(t) for t in df["Track"].astype(str)])
    x = df["Approach"].to_numpy(float)
    gh = df["GroupHeading"].to_numpy(float)
    if by == "alignment":
        key = df["GroupAlignment"].to_numpy(float)
    elif by == "group_direction":
        centre = np.arctan2(np.sin(gh).mean(), np.cos(gh).mean())
        key = np.angle(np.exp(1j * (gh - centre)))
    else:
        raise ValueError(f"by must be 'alignment' or 'group_direction', not {by!r}")
    edges = np.quantile(key, np.linspace(0, 1, n_bins + 1))
    bins = np.clip(np.digitize(key, edges[1:-1]), 0, n_bins - 1)
    cells = [(c, k) for c in (0, 1) for k in range(n_bins)]
    cell_of = {ck: np.flatnonzero((x == ck[0]) & (bins == ck[1])) for ck in cells}
    cells = [ck for ck in cells if cell_of[ck].size]
    ind = [(t, c) for t in range(len(tracks)) for c in (0, 1)]
    ind_of = {tc: np.flatnonzero((j == tc[0]) & (x == tc[1])) for tc in ind}
    ind = [tc for tc in ind if ind_of[tc].size]

    def M(a, axis=-1):
        return np.arctan2(np.sin(a).mean(axis=axis), np.cos(a).mean(axis=axis))

    def summ(a):
        a = a[np.isfinite(a)]
        m = float(M(a))
        dev = np.angle(np.exp(1j * (a - m)))
        lo, hi = _linear_hdi(dev, hdi_prob)
        # With few steps the bootstrap means spread around the circle and the
        # shortest interval need not contain their circular mean (a zebra
        # with a handful of steps in a period); widen it to reach the mean.
        lo, hi = min(lo, 0.0), max(hi, 0.0)
        return tuple(float(np.rad2deg(v)) for v in (m, m + lo, m + hi))

    pp_cell = np.stack([M(rel_pp[:, cell_of[ck]]) for ck in cells], axis=1)
    pp_ind = np.stack([M(rel_pp[:, ind_of[tc]]) for tc in ind], axis=1)
    by_track = [np.flatnonzero(j == t) for t in range(len(tracks))]
    bs_cell = np.empty((n_boot, len(cells)))
    for b in range(n_boot):
        pick = rng.integers(0, len(tracks), len(tracks))
        idx = np.concatenate([rng.choice(by_track[t], by_track[t].size) for t in pick])
        xb, kb, rb = x[idx], bins[idx], rel_obs[idx]
        bs_cell[b] = [M(rb[(xb == c) & (kb == k)]) if np.any((xb == c) & (kb == k))
                      else np.nan for c, k in cells]
    bs_ind = np.array([[M(rel_obs[rng.choice(ind_of[tc], ind_of[tc].size)])
                        for tc in ind] for _ in range(n_boot)])

    label = {0: "pre-approach", 1: "post-approach"}
    al = df["GroupAlignment"].to_numpy(float)
    keys = ("mean", "low", "high")

    def where(idx):
        if by == "alignment":
            return {"alignment": float(al[idx].mean())}
        return {"group_direction": float(np.rad2deg(M(gh[idx])) % 360.0)}

    pop = pd.DataFrame([
        {"Condition": label[c], **where(cell_of[(c, k)]),
         "n": int(cell_of[(c, k)].size),
         "observed": float(np.rad2deg(M(rel_obs[cell_of[(c, k)]]))),
         **dict(zip([f"boot_{q}" for q in keys], summ(bs_cell[:, i]))),
         **dict(zip([f"ppc_{q}" for q in keys], summ(pp_cell[:, i])))}
        for i, (c, k) in enumerate(cells)])
    indiv = pd.DataFrame([
        {"Track": tracks[t], "Condition": label[c], "n": int(ind_of[(t, c)].size),
         "observed": float(np.rad2deg(M(rel_obs[ind_of[(t, c)]]))),
         **dict(zip([f"boot_{q}" for q in keys], summ(bs_ind[:, i]))),
         **dict(zip([f"ppc_{q}" for q in keys], summ(pp_ind[:, i])))}
        for i, (t, c) in enumerate(ind)])
    return pop, indiv


#: The factors of :func:`approach_decomposition`, in display order: the
#: approach indicator itself (the direct effect) and the mediators. Own speed
#: (with its square) and the neighbors' speed move together as one factor:
#: they are correlated 0.91, and how the model splits their credit between
#: them depended on the form of the speed term, while their sum held.
DECOMPOSITION_FACTORS = (("Direct", None),
                         ("Speed", ("SpeedZ", "SpeedSq", "NeighborSpeedZ")),
                         ("Neighbor distance", "DistanceZ"),
                         ("Neighbor alignment", "AlignmentZ"))


def approach_decomposition(idata, df, *, stat="density", n_draws=400, n_pairs=800,
                           n_zebras=8, n_match=10, within="interventional",
                           hdi_prob=SUMMARY_HDI_PROB, n_theta=181,
                           seed=0, backend=None):
    """Split the approach's total effect on heading concentration: direct, indirect, attributions.

    Following is, with ``stat="density"``, the predictive density of
    headings at the group direction (averaged over the +/-
    ``DENSITY_HALF_WIDTH`` window, per radian, as in the main figure's
    panels g-j) or, with ``stat="mrl"``, the mean resultant length around
    the group direction, for a new zebra (its direction offset and
    concentration intercept and slopes drawn from their population
    distributions) on a randomly drawn step. Each step state has four
    factors: the approach indicator (the direct effect) and the three
    mediators, speed, neighbor distance and neighbor alignment.

    The attribution follows causal Shapley values (Heskes et al. 2020,
    NeurIPS, arXiv:2011.01625) under the causal ordering approach ->
    {speed, neighbor distance, neighbor alignment} -> heading
    concentration, with the three mediators as one chain component (no
    known order among them):

    * The mediators move as a block. A pre-approach step ``i`` and a
      post-approach step ``j`` are drawn at random; "mediators pre" reads
      all three from ``i`` and "mediators post" all three from ``j``, so
      both keep the mediators' observed joint distribution. The approach
      and the block share the total effect as a two-player Shapley value:
      ``Direct`` is the approach's average change with the block pre and
      post, and ``Indirect`` (the block's value) is the rest. Together they
      add up to the total effect for every posterior draw.
    * Within the block, the mediators are treated as causally linked
      (``within="interventional"``, the default): when a subset of
      mediators is moved to its post-approach values ``x_S(j)``, the
      others keep the step's own pre-approach values. A mediator then gets
      credit only through its own model terms, so a mediator with no
      effect gets zero even when it is correlated with others (neighbor
      speed is correlated 0.91 with own speed at 5 m steps). Each
      mediator's contribution is its Shapley value within the block,
      averaged over the approach off and on (the Owen value for the
      coalition structure {approach}, {mediators}), so they add up to
      ``Indirect``. ``within="conditional"`` instead treats the
      dependence as confounding and draws the unmoved mediators from a
      pre-approach step among the ``n_match`` nearest in ``x_S``
      (z-scored), an empirical ``p(x_rest | x_S, pre)``; that rule lets
      a correlated mediator carry the others' effect. Direct, Indirect
      and the total are the same under both.

    The per-mediator split is still an attribution, not path-specific
    effects: the mediators have no known order, the focal zebra and its
    neighbors influence each other, and the environment is unmeasured.
    Returns ``{"R": {state: (mean, lo, hi)}, "contrib": DataFrame,
    "theta": grid, "density": {state: density}}`` where ``state`` is
    ``"pre"``, ``"direct"`` (approach on, mediators pre) and ``"post"``.

    ``backend`` evaluates the model with ``"numpy"`` or ``"jax"`` (double
    precision, on a GPU when JAX has one); None uses ``"jax"`` when JAX is
    installed. Both use the same random draws and agree to rounding error.
    """
    from itertools import combinations
    from math import factorial

    from scipy.special import i0e

    if backend is None:
        import importlib.util
        backend = "jax" if importlib.util.find_spec("jax") else "numpy"
    if backend not in ("numpy", "jax"):
        raise ValueError(f"backend must be 'numpy' or 'jax', got {backend!r}")
    if backend == "jax":
        if KAPPA_LINK != "log":
            raise ValueError("the JAX backend assumes the log concentration link")
        from unwrap import _decomposition_jax

    post = idata.posterior
    rng = np.random.default_rng(seed)
    S = post.sizes["chain"] * post.sizes["draw"]
    d = np.sort(rng.choice(S, min(n_draws, S), replace=False))

    def draws(name):
        if name not in post:
            return np.zeros(d.size)
        return post[name].stack(sample=("chain", "draw")).to_numpy()[..., d].reshape(-1)

    b_mu = draws("Intercept")
    b_mu_a = draws("Approach")
    k_dir = draws("1|Track_kappa")
    k0, ka = draws("kappa_Intercept"), draws("kappa_Approach")
    # A factor moves one column or several together (own speed and its
    # square); it is in the model if its first column is.
    factors = [(n, None if c is None else ((c,) if isinstance(c, str) else tuple(c)))
               for n, c in DECOMPOSITION_FACTORS]
    factors = [(n, c) for n, c in factors if c is None or f"kappa_{c[0]}" in post]
    terms = [t for _, c in factors if c for t in c if t in df]
    kb = {c: draws(f"kappa_{c}") for c in terms}                  # slopes
    kx = {c: draws(f"kappa_Approach:{c}") for c in terms}         # x approach
    # A new zebra's concentration intercept and slopes: n_zebras per draw.
    zr = rng.standard_normal((2 + len(terms), d.size, n_zebras))
    u0 = draws("kappa_1|Track_sigma")[:, None] * zr[0]
    ua = draws("kappa_Approach|Track_sigma")[:, None] * zr[1]
    us = {c: draws(f"kappa_{c}|Track_sigma")[:, None] * zr[2 + q]
          for q, c in enumerate(terms)}
    v_dir = rng.vonmises(0.0, k_dir[:, None], (d.size, n_zebras))     # direction offsets

    from scipy.spatial import cKDTree

    pre_rows = np.flatnonzero(df["Approach"].to_numpy() == 0)
    post_rows = np.flatnonzero(df["Approach"].to_numpy() == 1)
    i = rng.choice(pre_rows, n_pairs)
    j = rng.choice(post_rows, n_pairs)
    cols = {c: df[c].to_numpy(float) for c in terms}
    names = [n for n, _ in factors]
    mediators = [n for n, c in factors if c]
    col_of = {n: c for n, c in factors if c}

    # Pre-approach step whose unshifted mediators go with the shifted
    # mediators' post values: i (none shifted), j itself (all shifted), or
    # a pre step drawn from the n_match nearest in the shifted mediators.
    zcols = {n: (cols[c[0]] - cols[c[0]][pre_rows].mean()) / cols[c[0]][pre_rows].std()
             for n, c in col_of.items()}
    match = {frozenset(): i, frozenset(mediators): j}
    for r in range(1, len(mediators)):
        for c in combinations(mediators, r):
            X = np.column_stack([zcols[n] for n in c])
            _, nn = cKDTree(X[pre_rows]).query(X[j], k=n_match)
            pick = pre_rows[nn[np.arange(n_pairs), rng.integers(0, n_match, n_pairs)]]
            # within="interventional": the unmoved mediators keep their own
            # pre-approach values (step i), independent of the moved ones.
            match[frozenset(c)] = i if within == "interventional" else pick

    def step_values(shifted):
        """The approach indicator and each mediator column in a step state."""
        S = frozenset(shifted) - {"Direct"}
        return (1.0 if "Direct" in shifted else 0.0,
                {t: cols[t][j if n in S else match[S]] for n, c in col_of.items()
                 for t in c if t in cols})

    def eta_mu(shifted):
        a, x = step_values(shifted)
        eta = (k0 + ka * a)[:, None, None] + u0[..., None] + ua[..., None] * a
        for c in terms:
            xc = x[c][None, None, :]
            eta = eta + (kb[c] + kx[c] * a)[:, None, None] * xc + us[c][..., None] * xc
        return eta, (b_mu + b_mu_a * a)[:, None, None] + v_dir[..., None]

    def jax_state(shifted):
        """``eta_mu``'s terms before they are expanded over the step pairs."""
        a, x = step_values(shifted)
        base = (k0 + ka * a)[:, None] + u0 + ua * a
        slope = np.array([(kb[c] + kx[c] * a)[:, None] + us[c] for c in terms])
        return (base, slope.reshape(len(terms), *u0.shape),
                np.array([x[c] for c in terms]).reshape(len(terms), n_pairs),
                (b_mu + b_mu_a * a)[:, None] + v_dir)

    def R_of(shifted):
        if backend == "jax":
            return _decomposition_jax.level(*jax_state(shifted), _window_offsets(), stat)
        eta, mu = eta_mu(shifted)
        kap = _kappa_of(eta)
        if stat == "density":
            return _window_density(mu, kap).mean(axis=(1, 2))           # (draws,)
        return (_A_of_kappa(kap) * np.cos(mu)).mean(axis=(1, 2))

    R = {frozenset(c): R_of(frozenset(c)) for r in range(len(names) + 1)
         for c in combinations(names, r)}
    none, block = frozenset(), frozenset(mediators)
    D = frozenset({"Direct"})
    total = R[block | D] - R[none]
    # Two-player Shapley value between the approach and the mediator block.
    phis = {"Direct": 0.5 * ((R[D] - R[none]) + (R[block | D] - R[block]))}
    # Shapley values within the block, averaged over the approach off and on.
    m = len(mediators)
    for f in mediators:
        others = [g for g in mediators if g != f]
        phi = np.zeros(d.size)
        for base in (none, D):
            for r in range(m):
                w = factorial(r) * factorial(m - r - 1) / factorial(m)
                for c in combinations(others, r):
                    S = frozenset(c) | base
                    phi = phi + 0.5 * w * (R[S | {f}] - R[S])
        phis[f] = phi
    rows = []
    for f in names:
        lo, hi = _linear_hdi(phis[f], hdi_prob)
        rows.append({"factor": f, "mean": float(phis[f].mean()), "lo": lo, "hi": hi,
                     "share": float(phis[f].mean() / total.mean())})
    lo, hi = _linear_hdi(total, hdi_prob)
    rows.append({"factor": "Total", "mean": float(total.mean()), "lo": lo, "hi": hi,
                 "share": 1.0})
    # The mediator block's value: the three mediators together.
    indirect = total - phis["Direct"]
    lo, hi = _linear_hdi(indirect, hdi_prob)
    rows.append({"factor": "Indirect", "mean": float(indirect.mean()), "lo": lo, "hi": hi,
                 "share": float(indirect.mean() / total.mean())})

    theta = np.linspace(-np.pi, np.pi, n_theta)
    states = {"pre": frozenset(), "direct": frozenset({"Direct"}),
              "post": frozenset(names)}
    out_R, dens = {}, {}
    for k, c in states.items():
        v = R[c]
        out_R[k] = (float(v.mean()), *_linear_hdi(v, hdi_prob))
        if backend == "jax":
            dens[k] = _decomposition_jax.density(*jax_state(c), theta)
            continue
        eta, mu = eta_mu(c)
        kap = _kappa_of(eta)                                            # (D, Z, P)
        acc = np.zeros(n_theta)
        for t, th in enumerate(theta):
            acc[t] = np.mean(np.exp(kap * (np.cos(th - mu) - 1.0))
                             / (2 * np.pi * i0e(kap)))
        dens[k] = acc
    return {"R": out_R, "contrib": pd.DataFrame(rows), "theta": theta, "density": dens,
            "stat": stat}
