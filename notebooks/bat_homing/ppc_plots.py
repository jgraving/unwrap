"""Posterior predictive check figures of the bat homing mixture (by
treatment and per tag) and the mixture's polar densities. Re-exported by
:mod:`bat_homing.plots`.
"""


import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import (
    Circle,
)
import seaborn as sns


from .posthoc import (
    circular_modulo,
    sigmoid,
    softplus,
    _stack_samples_first,
    hdi_along_samples,
    _format_treatment_name,
    summarize_band,
    format_polar,
    format_treatment_title,
)

from .plot_common import AMP, DPI, EDGE_RADIUS, LINE_LW, N_COLS, OUTER_LW, _save

def plot_ppc_by_treatment(
    treat_levels, angles, bin_centers, obs_boot, ppc, treatment_label_map=None,
    *, save=True, save_path=None,
):
    """Polar population-level PPC per treatment: bootstrap KDE bands of the
    observed goal-relative headings vs the posterior-predictive KDE bands."""
    EDGE_RADIUS = 0.55
    BAND_ALPHA = 0.25
    HDI_PROB = 0.90  # 90% bands, matching the paper
    k = len(treat_levels)
    fig, axes = plt.subplots(
        1, k,
        figsize=(0.95 * k, 1.25),
        dpi=DPI,
        subplot_kw={"projection": "polar"},
        squeeze=True
    )
    if k == 1:
        axes = [axes]

    # --- swapped tab10 -> seaborn "colorblind" (keep cycling behavior) ---
    base_palette = sns.color_palette("colorblind", 10)
    colors = [base_palette[i % 10] for i in range(k)]

    # ---- convert theta to [0, 2pi) and sort for plotting ----
    theta_plot = (angles + 2 * np.pi) % (2 * np.pi)
    order = np.argsort(theta_plot)
    theta_plot = theta_plot[order]

    bins_plot = (bin_centers + 2 * np.pi) % (2 * np.pi)
    b_order = np.argsort(bins_plot)
    bins_plot = bins_plot[b_order]

    # ---- close the seam at 0° to avoid a thin renderer gap ----
    def _close_circle(theta, y):
        theta_c = np.concatenate([theta, [2.0 * np.pi]])
        y_c     = np.concatenate([y,     [y[0]]])
        return theta_c, y_c

    # Determine global density max (for consistent r scaling)
    global_hi = 0.0
    for t in treat_levels:
        _, o_lo, o_hi = summarize_band(obs_boot[t]["kde"], HDI_PROB)
        _, p_lo, p_hi = summarize_band(ppc[t]["kde"], HDI_PROB)
        global_hi = max(global_hi, float(np.nanmax(o_hi)), float(np.nanmax(p_hi)))

        _, _, o_hhi = summarize_band(obs_boot[t]["hist"], HDI_PROB)
        _, _, p_hhi = summarize_band(ppc[t]["hist"], HDI_PROB)
        global_hi = max(global_hi, float(np.nanmax(o_hhi)), float(np.nanmax(p_hhi)))

    # outer ring corresponds roughly to the upper density envelope (leave headroom)
    outer_ring = EDGE_RADIUS + 0.5
    rmax = EDGE_RADIUS + 0.5 * 1.15

    for ax, t, col in zip(axes, treat_levels, colors):
        format_polar(ax, edge_radius=EDGE_RADIUS, outer_radius=outer_ring)
        ax.set_ylim(0, rmax)

        # ---- Observed bootstrap KDE (black dashed + band) ----
        o_med, o_lo, o_hi = summarize_band(obs_boot[t]["kde"], HDI_PROB)
        o_med, o_lo, o_hi = o_med[order], o_lo[order], o_hi[order]

        theta_c, o_med_c = _close_circle(theta_plot, o_med)
        _,       o_lo_c  = _close_circle(theta_plot, o_lo)
        _,       o_hi_c  = _close_circle(theta_plot, o_hi)

        ax.fill_between(
            theta_c, EDGE_RADIUS + o_lo_c, EDGE_RADIUS + o_hi_c,
            color="black", alpha=BAND_ALPHA, edgecolor="none", zorder=1
        )
        ax.plot(
            theta_c, EDGE_RADIUS + o_med_c,
            color="black", ls="--", lw=LINE_LW, zorder=3
        )

        # ---- PPC KDE (color solid + band) ----
        p_med, p_lo, p_hi = summarize_band(ppc[t]["kde"], HDI_PROB)
        p_med, p_lo, p_hi = p_med[order], p_lo[order], p_hi[order]

        theta_c, p_med_c = _close_circle(theta_plot, p_med)
        _,       p_lo_c  = _close_circle(theta_plot, p_lo)
        _,       p_hi_c  = _close_circle(theta_plot, p_hi)

        ax.fill_between(
            theta_c, EDGE_RADIUS + p_lo_c, EDGE_RADIUS + p_hi_c,
            color=col, alpha=BAND_ALPHA, edgecolor="none", zorder=2
        )
        ax.plot(
            theta_c, EDGE_RADIUS + p_med_c,
            color=col, lw=LINE_LW, zorder=4
        )

        # # ---- Observed bootstrap histogram (points + error bars) ----
        # h_med, h_lo, h_hi = summarize_band(obs_boot[t]["hist"], HDI_PROB)
        # h_med, h_lo, h_hi = h_med[b_order], h_lo[b_order], h_hi[b_order]
        # yerr = np.vstack([h_med - h_lo, h_hi - h_med])
        #
        # # Optional seam-close for histogram too:
        # bins_c, h_med_c = _close_circle(bins_plot, h_med)
        # _,      h_lo_c  = _close_circle(bins_plot, h_lo)
        # _,      h_hi_c  = _close_circle(bins_plot, h_hi)
        # yerr_c = np.vstack([h_med_c - h_lo_c, h_hi_c - h_med_c])
        #
        # ax.errorbar(
        #     bins_c,
        #     EDGE_RADIUS + h_med_c,
        #     yerr=yerr_c,
        #     fmt="o",
        #     ecolor="black",
        #     markeredgecolor="black",
        #     markerfacecolor="black",
        #     lw=0.8,
        #     capsize=2,
        #     markersize=2,
        #     zorder=5
        # )

        title = str(t)
        if treatment_label_map is not None:
            title = format_treatment_title(t, treatment_label_map)

        ax.set_title(title, pad=6)

    # Shared legend
    handles = [
        mpl.lines.Line2D([0], [0], color="black", ls="--", lw=1.2, label="Data"),
        mpl.lines.Line2D([0], [0], color="black", lw=1.2, label="Model"),
    ]

    fig.legend(handles=handles, loc="center", bbox_to_anchor=(0.5, 0.02),
               ncol=3, frameon=True, handlelength=1.6, columnspacing=1.2)

    fig.subplots_adjust(left=0.03, right=0.99, top=0.93, bottom=0.18, wspace=0.22)

    _save(fig, save, save_path)
    return fig

def plot_individual_ppc_grid(ppc, *, save=True, save_path=None):
    """Polar grid (one panel per tag) of each animal's bootstrap KDE bands vs
    its posterior-predictive KDE bands; ``ppc`` is the dict from
    ``posthoc.individual_ppc``."""
    results = ppc["results"]
    angles = ppc["angles"]
    to_r = ppc["to_r"]
    RMAX = ppc["RMAX"]
    EDGE_RADIUS = ppc["EDGE_RADIUS"]
    AMP = ppc["AMP"]
    treat_levels = ppc["treat_levels"]
    treat_to_color = ppc["treat_to_color"]
    nice_treat_label = ppc["nice_treat_label"]
    treat_to_color = {
        t: c for t, c in zip(
            treat_levels,
            sns.color_palette("colorblind", n_colors=len(treat_levels))
        )
    }

    def _polar_format_grid(ax, rmax):
        ax.spines["polar"].set_visible(False)
        ax.grid(False)
        ax.set_yticks([])
        ax.set_yticklabels([])

        # Only show 0° label, with NO tick mark/line
        ax.set_xticks([0.0])
        ax.set_xticklabels(["0°"])
        ax.tick_params(axis="x", pad=-3, length=0, width=0)

        ax.set_ylim(0, rmax)
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)

        # Rings (outermost removed)
        ax.add_artist(Circle((0, 0), EDGE_RADIUS, transform=ax.transData._b,
                             color="0.80", fill=False, linewidth=0.6))
        ax.add_artist(Circle((0, 0), EDGE_RADIUS + 0.5 * AMP, transform=ax.transData._b,
                             color="0.86", fill=False, linewidth=0.6))

        # Gray radial reference line at 0°
        ax.plot([0, 0], [EDGE_RADIUS, rmax], color="0.85", lw=0.8, zorder=0)

    # ============================================================
    # Plot grid
    # ============================================================
    n = len(results)
    ncols = N_COLS
    nrows = int(np.ceil(n / ncols))

    fig, axes = plt.subplots(
        nrows, ncols,
        figsize=(0.86 * ncols, 0.86 * nrows),
        dpi=DPI,
        subplot_kw={"projection": "polar"},
        squeeze=False
    )

    # Delete unused axes
    for k in range(n, nrows * ncols):
        fig.delaxes(axes[k // ncols, k % ncols])

    for i, r in enumerate(results):
        ax = axes[i // ncols, i % ncols]
        _polar_format_grid(ax, rmax=RMAX)

        treat = r["treat"]
        col = treat_to_color.get(treat, "tab:blue")

        # Observed bootstrap KDE
        ax.fill_between(
            angles, to_r(r["obs_lo"]), to_r(r["obs_hi"]),
            facecolor="0.2", edgecolor="none", alpha=0.18, zorder=1
        )
        ax.plot(angles, to_r(r["obs_med"]), color="0.05", lw=0.9, ls="--", zorder=3)

        # PPC KDE
        ax.fill_between(
            angles, to_r(r["ppc_lo"]), to_r(r["ppc_hi"]),
            facecolor=col, edgecolor="none", alpha=0.28, zorder=2
        )
        ax.plot(angles, to_r(r["ppc_med"]), color=col, lw=1.0, ls="-", zorder=4)

        # Title (tight)
        ax.text(
            0.5, 1.2, f"{r['tag']}",
            transform=ax.transAxes, ha="center", va="bottom",
            fontsize=6, fontweight="bold",
        )

    # Legend
    handles_treat = [Line2D([0], [0], color=treat_to_color[t], lw=2.0) for t in treat_levels]
    labels_treat  = [nice_treat_label[t] for t in treat_levels]

    handles = [
        Line2D([0], [0], color="black", lw=1.6, ls="--"),
        Line2D([0], [0], color="black", lw=1.6, ls="-"),
    ] + handles_treat
    labels = ["Data", "Model"] + labels_treat

    fig.legend(
        handles, labels,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.012),
        ncol=min(6, len(labels)),
        frameon=True,
        handlelength=1.6,
        columnspacing=0.9
    )

    fig.subplots_adjust(
        left=0.015, right=0.985, top=0.985, bottom=0.085,
        wspace=0.25, hspace=0.45
    )

    _save(fig, save, save_path)
    return fig

def _polar_format_mix(ax, *, rmax):
    ax.spines["polar"].set_visible(False)
    ax.set_xticks([])
    ax.set_xticklabels([])
    ax.grid(False)
    ax.set_yticks([])
    ax.set_yticklabels([])

    ax.plot([0, 0], [EDGE_RADIUS, rmax], color="0.80", lw=0.9, ls="-", zorder=0)

    ax.add_artist(Circle((0, 0), EDGE_RADIUS,       transform=ax.transData._b,
                         color="0.75", fill=False, linewidth=OUTER_LW))
    ax.add_artist(Circle((0, 0), EDGE_RADIUS + AMP, transform=ax.transData._b,
                         color="0.85", fill=False, linewidth=OUTER_LW))

def _vonmises_pdf_mix(theta, mu, kappa):
    return np.exp(kappa * np.cos(theta - mu)) / (2 * np.pi * np.i0(kappa))

def plot_mixture_polar_pdfs(idata_mix_full, df_track, *, save=True, save_path=None):
    """2x2 polar panels of the full vMU mixture's predictive density on the
    goal-relative circle, population level, one panel per treatment band."""
    HDI_PROB = 0.95
    MAX_DRAWS = 4000
    EDGE_RADIUS = 1.0
    AMP = 1.0
    BAND_ALPHA = 0.35
    KAPPA_UNIFORM = 1e-6
    THETA_N = 900
    SHOW_LEGEND = False
    post = idata_mix_full.posterior

    # required base vars
    required = ["mu0", "eta_kappa0", "logit_p0"]
    missing = [v for v in required if v not in post.data_vars]
    if missing:
        raise KeyError(f"Missing {missing}. Available: {list(post.data_vars)[:120]} ...")

    # optional treatment vars (present in full model)
    has_mu_treat    = "mu_treat" in post.data_vars
    has_kappa_treat = "kappa_treat" in post.data_vars
    has_beta_treat  = "beta_treat" in post.data_vars

    # treatment levels/order (reference = first level)
    treat_levels = (
        df_track["treatment"].cat.categories.tolist()
        if hasattr(df_track["treatment"], "cat")
        else sorted(df_track["treatment"].unique())
    )
    ref = treat_levels[0]
    nonref = treat_levels[1:]

    # labels
    nice = {t: _format_treatment_name(t) for t in treat_levels}
    if "treatmentName" in df_track.columns:
        name_map = df_track.groupby("treatment", observed=False)["treatmentName"].first().to_dict()
        for t in treat_levels:
            nice[t] = _format_treatment_name(name_map.get(t, t))

    # panels: include all treatments if any treatment effect exists; else just control
    has_any_treat = (has_mu_treat or has_kappa_treat or has_beta_treat) and (len(nonref) > 0)
    if has_any_treat:
        panel_levels = [ref] + nonref
        panel_labels = ["Control"] + [nice[t] for t in nonref]
    else:
        panel_levels = [ref]
        panel_labels = ["Control"]

    # fixed 2x2 layout supports up to 4 panels
    if len(panel_levels) > 4:
        raise ValueError(
            f"2x2 layout supports up to 4 panels, but got {len(panel_levels)}. "
            "Filter panel_levels or switch to a larger grid."
        )

    # colors: seaborn colorblind (stable ordering by treat_levels)
    palette = sns.color_palette("colorblind", n_colors=max(3, len(treat_levels)))
    treat_to_color = {t: palette[i % len(palette)] for i, t in enumerate(treat_levels)}
    panel_colors = [treat_to_color[t] for t in panel_levels]

    # posterior draws (population-level only)
    rng = np.random.default_rng(123)
    theta = np.linspace(-np.pi, np.pi, THETA_N, endpoint=False)

    mu0 = circular_modulo(_stack_samples_first(post["mu0"]))          # (S,)
    ek0 = _stack_samples_first(post["eta_kappa0"]).reshape(-1)        # (S,)
    lp0 = _stack_samples_first(post["logit_p0"]).reshape(-1)          # (S,)

    if has_mu_treat:
        mu_tr = _stack_samples_first(post["mu_treat"])                # (S, Kmu)
        if mu_tr.ndim == 1:
            mu_tr = mu_tr[:, None]

    if has_kappa_treat:
        kt = _stack_samples_first(post["kappa_treat"])                # (S, Kk)
        if kt.ndim == 1:
            kt = kt[:, None]

    if has_beta_treat:
        bt = _stack_samples_first(post["beta_treat"])                 # (S, Kp)
        if bt.ndim == 1:
            bt = bt[:, None]

    # subsample once
    S = mu0.shape[0]
    if MAX_DRAWS is not None and S > MAX_DRAWS:
        idx = rng.choice(S, size=MAX_DRAWS, replace=False)
        mu0 = mu0[idx]
        ek0 = ek0[idx]
        lp0 = lp0[idx]
        if has_mu_treat:
            mu_tr = mu_tr[idx, :]
        if has_kappa_treat:
            kt = kt[idx, :]
        if has_beta_treat:
            bt = bt[idx, :]
        S = MAX_DRAWS

    # uniform component
    pdf_unif = _vonmises_pdf_mix(theta[None, :], 0.0, KAPPA_UNIFORM)  # (1, T)

    summ = {}
    peak_max = 0.0

    for t, lab in zip(panel_levels, panel_labels):
        is_ref = (t == ref)

        # mu(t): circular add on linear scale then wrap
        mu_t = mu0.copy()
        if (not is_ref) and has_mu_treat:
            j = nonref.index(t)
            mu_t = circular_modulo(mu_t + mu_tr[:, j])

        # kappa(t): eta_kappa0 + kappa_treat then softplus
        ek_t = ek0.copy()
        if (not is_ref) and has_kappa_treat:
            j = nonref.index(t)
            ek_t = ek_t + kt[:, j]
        k_t = softplus(ek_t)

        # p(t): logit_p0 + beta_treat then sigmoid
        lp_t = lp0.copy()
        if (not is_ref) and has_beta_treat:
            j = nonref.index(t)
            lp_t = lp_t + bt[:, j]
        p_goal = sigmoid(lp_t)

        # mixture pdf
        pdf_goal = _vonmises_pdf_mix(theta[None, :], mu_t[:, None], k_t[:, None])  # (S, T)
        pdf_mix  = p_goal[:, None] * pdf_goal + (1.0 - p_goal[:, None]) * pdf_unif  # (S, T)

        med = np.median(pdf_mix, axis=0)
        lo, hi = hdi_along_samples(pdf_mix, prob=HDI_PROB)

        summ[t] = dict(med=med, lo=lo, hi=hi, label=lab)
        peak_max = max(peak_max, float(np.nanmax(hi)))

    def to_r(y):
        return EDGE_RADIUS + AMP * (y / (peak_max + 1e-12))

    RMAX = EDGE_RADIUS + AMP * 1.03

    # ----------------------------
    # plot (fixed 2x2, compact)
    # ----------------------------
    k = len(panel_levels)
    nrows, ncols = 2, 2

    fig, axes = plt.subplots(
        nrows, ncols,
        figsize=(2.55, 2.35),  # compact overall figure
        dpi=DPI,
        subplot_kw={"projection": "polar"},
        squeeze=False
    )
    axes = axes.ravel()

    # hide unused panels (if k < 4)
    for ax in axes[k:]:
        ax.set_visible(False)

    for ax, t, col, lab in zip(axes[:k], panel_levels, panel_colors, panel_labels):
        _polar_format_mix(ax, rmax=RMAX)
        ax.set_ylim(0, RMAX)

        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)

        res = summ[t]
        ax.fill_between(
            theta, to_r(res["lo"]), to_r(res["hi"]),
            facecolor=col, edgecolor="none", alpha=BAND_ALPHA, zorder=1
        )
        ax.plot(theta, to_r(res["med"]), color=col, lw=LINE_LW, zorder=3)

        # Panel title helps in a 2x2 layout
        # ax.set_title(lab, pad=2, fontsize=FONT_SIZE)

    # legend (optional)
    if SHOW_LEGEND:
        handles = [Line2D([0], [0], color=treat_to_color[t], lw=1.6) for t in panel_levels]
        labels = panel_labels
        fig.legend(
            handles, labels,
            loc="lower center", bbox_to_anchor=(0.5, 0.01),
            ncol=min(2, k), frameon=True, handlelength=1.2, columnspacing=0.8
        )
        bottom = 0.14
    else:
        bottom = 0.05

    fig.subplots_adjust(
        left=0.04, right=0.99, top=0.95, bottom=bottom,
        wspace=0.06, hspace=0.10
    )

    _save(fig, save, save_path)
    return fig
