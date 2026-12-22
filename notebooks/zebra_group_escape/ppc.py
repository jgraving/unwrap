"""Posterior predictive checks: the observed statistics beside simulated ones."""
import numpy as np
import pandas as pd

from unwrap.inference import graph_response_params
from unwrap.circular import (
    A_of_kappa as _A_of_kappa,
    bootstrap_track_condition as _bootstrap_track_condition,
    circ_mod as _circ_mod,
    hierarchical_bootstrap_group as _hierarchical_bootstrap_group,
    linear_hdi as _linear_hdi,
    resultant_length_angles as _resultant_length,
    sorted_groups as _sorted_tracks,
    stack_posterior_1d as _stack_1d,
    vonmises_logpdf,
)

from .models import _kappa_of
from .step_terms import (
    PPC_HDI_PROB, SUMMARY_HDI_PROB, _circ_hdi_centered, _draws, _observation_terms,
    _step_kappa_eta, _track_draws,
)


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
