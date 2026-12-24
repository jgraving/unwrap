"""Mean directions and concentrations per zebra, and the summary built on them."""
import numpy as np
import pandas as pd
from scipy.stats import circmean

from unwrap.link import softplus as _softplus
from unwrap.circular import (
    circ_mean as _circ_mean, circ_mod as _circ_mod, resultant_length_angles as _resultant_length,
    wrap_0_2pi as _wrap_0_2pi,
)
from unwrap.intervals import linear_hdi as _linear_hdi
from unwrap.vonmises import A_of_kappa as _A_of_kappa, vonmises_pdf

from .step_terms import SUMMARY_HDI_PROB, _as_samples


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

    R_ind_pre_hdi  = np.column_stack(_linear_hdi(R_ind_pre_samples, SUMMARY_HDI_PROB, axis=0))
    R_ind_post_hdi = np.column_stack(_linear_hdi(R_ind_post_samples, SUMMARY_HDI_PROB, axis=0))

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
