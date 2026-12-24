"""Per-treatment figures of the bat homing fits: the coefficients, the
predicted density at the goal, the PSIS-LOO deltas and the mean/HDI rows.
Re-exported by :mod:`bat_homing.plots`.
"""


import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import seaborn as sns

from unwrap import plots as _plots

from unwrap.circular import (
    circ_dist, circ_hdi_centered, linear_hdi_mean, stack_posterior_1d,
)
from unwrap.link import circular_modulo

from .numerics import _treat_levels_and_labels, treatment_draws
from .summaries import build_res_treat_from_vonmises_idata

from .plot_common import DPI, _save


def plot_treatment_coefficients_mu_kappa(idata_treatment, df_track, *, ax=None,
                                         save=True, save_path=None):
    """Population mu/kappa coefficients of the Bambi von Mises model (intercept + treatment effects) with circular/linear mean + 95% HDI.

    ``ax``: draw into an existing axes (for multi-panel figures) instead of
    creating its own figure; ``save`` is then the caller's business."""
    post = idata_treatment.posterior

    treat_levels, names = _treat_levels_and_labels(df_track)
    ref, nonref = treat_levels[0], treat_levels[1:]

    # ---- detect which coefficient blocks exist ----
    mu_has_intercept = "Intercept" in post.data_vars
    mu_has_treat     = "treatment" in post.data_vars

    k_has_intercept  = "kappa_Intercept" in post.data_vars
    k_has_treat      = "kappa_treatment" in post.data_vars

    have_mu_any = mu_has_intercept or mu_has_treat
    have_k_any  = k_has_intercept or k_has_treat
    if not (have_mu_any or have_k_any):
        raise ValueError(
            "Neither μ nor κ coefficients found in posterior. "
            "Expected at least one of: 'Intercept', 'treatment', 'kappa_Intercept', 'kappa_treatment'."
        )

    # ---- rows: include treatments if either μ or κ has treatment effects ----
    rows_have_treat = (mu_has_treat or k_has_treat) and (len(nonref) > 0)
    if rows_have_treat:
        terms_order = ["Control (Intercept)"] + names[1:]
        row_treatment = [ref] + nonref
    else:
        terms_order = ["Control (Intercept)"]
        row_treatment = [ref]

    y_base = np.arange(len(terms_order), dtype=float)

    # ---- colors by treatment row ----
    cmap = mpl.colormaps.get_cmap("tab10")
    treat_to_color = {t: cmap(i % 10) for i, t in enumerate(treat_levels)}

    # ---- allocate summaries (NaN = not present / not plotted) ----
    n = len(terms_order)
    mu_mean = np.full(n, np.nan)
    mu_lo   = np.full(n, np.nan)
    mu_hi   = np.full(n, np.nan)

    k_mean  = np.full(n, np.nan)
    k_lo    = np.full(n, np.nan)
    k_hi    = np.full(n, np.nan)

    # ---- fill intercept row (if present) ----
    if mu_has_intercept:
        mu_draws = circular_modulo(stack_posterior_1d(post, "Intercept"))
        mu_mean[0], mu_lo[0], mu_hi[0] = circ_hdi_centered(mu_draws, 0.95)

    if k_has_intercept:
        k_draws = stack_posterior_1d(post, "kappa_Intercept")
        k_mean[0], k_lo[0], k_hi[0] = linear_hdi_mean(k_draws, hdi_prob=0.95)

    # ---- fill treatment rows (only for the parameters that exist) ----
    if rows_have_treat:
        for i, lvl in enumerate(nonref, start=1):
            if mu_has_treat:
                mu_draws = circular_modulo(treatment_draws(post, "treatment", lvl, nonref))
                mu_mean[i], mu_lo[i], mu_hi[i] = circ_hdi_centered(mu_draws, 0.95)

            if k_has_treat:
                k_draws = treatment_draws(post, "kappa_treatment", lvl, nonref)
                k_mean[i], k_lo[i], k_hi[i] = linear_hdi_mean(k_draws, hdi_prob=0.95)

    # ---- xerr (NaN-safe; we’ll skip plotting where missing) ----
    mu_xerr = np.full((2, n), np.nan)
    for i in range(n):
        if np.isfinite(mu_mean[i]) and np.isfinite(mu_lo[i]) and np.isfinite(mu_hi[i]):
            mu_xerr[:, i] = [
                circ_dist(mu_lo[i], mu_mean[i]),
                circ_dist(mu_mean[i], mu_hi[i]),
            ]

    k_xerr = np.full((2, n), np.nan)
    for i in range(n):
        if np.isfinite(k_mean[i]) and np.isfinite(k_lo[i]) and np.isfinite(k_hi[i]):
            k_xerr[:, i] = [k_mean[i] - k_lo[i], k_hi[i] - k_mean[i]]

    # ---- y offsets: only separate μ/κ if both are present anywhere ----
    if have_mu_any and have_k_any:
        dy = 0.16
        y_mu = y_base - dy
        y_k  = y_base + dy
    else:
        dy = 0.0
        y_mu = y_base
        y_k  = y_base

    # ---- plot ----
    own_fig = ax is None
    if own_fig:
        fig = plt.figure(figsize=(1.8, 0.40 * len(terms_order)), dpi=_plots.DEFAULT_DISPLAY_DPI)
        ax = plt.gca()
    else:
        fig = ax.figure

    for i in range(n):
        c = treat_to_color[row_treatment[i]]

        # μ
        if np.isfinite(mu_mean[i]) and np.all(np.isfinite(mu_xerr[:, i])):
            ax.errorbar(
                mu_mean[i], y_mu[i], xerr=mu_xerr[:, [i]],
                fmt="D", color=c, ecolor=c,
                capsize=3, elinewidth=1, capthick=1,
                markersize=5,
                label=None,
            )

        # κ
        if np.isfinite(k_mean[i]) and np.all(np.isfinite(k_xerr[:, i])):
            ax.errorbar(
                k_mean[i], y_k[i], xerr=k_xerr[:, [i]],
                fmt="^", color=c, ecolor=c,
                capsize=3, elinewidth=1, capthick=1,
                markersize=5,
                label=None,
            )

    ax.axvline(0.0, linestyle="--", linewidth=1, color="k", zorder=0)
    ax.set_yticks(y_base)
    ax.set_yticklabels(terms_order)
    ax.invert_yaxis()
    ax.set_xlabel("Coefficient value")

    # ---- legend: only include what we actually plotted ----
    leg_c = "0.2"
    handles = []
    if have_mu_any:
        handles.append(Line2D([0], [0], marker="D", linestyle="None", color=leg_c, markersize=5, label="μ"))
    if have_k_any:
        handles.append(Line2D([0], [0], marker="^", linestyle="None", color=leg_c, markersize=5, label="κ"))
    if handles:
        ax.legend(handles=handles, loc="lower right", frameon=False)

    if own_fig:
        _save(fig, save, save_path)
    return fig

def plot_treatment_pred_density_at0_mu_kappa(idata_treatment, df_track, *, ax=None,
                                             save=True, save_path=None):
    """Predictive density at 0 deg of the Bambi von Mises model for the population intercept and each treatment shift (mean + 95% HDI, uniform reference line).

    ``ax``: draw into an existing axes (for multi-panel figures) instead of
    creating its own figure; ``save`` is then the caller's business."""
    # ----------------------
    # user knobs
    # ----------------------
    theta0_deg = 0.0

    # hide ONLY y ticks + labels (keep y-axis spine)
    HIDE_TREATMENT_TICKS_AND_LABELS = True
    show_treatment_labels = not HIDE_TREATMENT_TICKS_AND_LABELS
    show_treatment_ticks  = not HIDE_TREATMENT_TICKS_AND_LABELS

    # figure sizing (auto-narrow if both labels + ticks hidden)
    fig_width = None            # set a float to force width (e.g., 2.1)
    fig_width_with_labels = 3.3
    fig_width_no_labels   = 2.3

    # marker/interval style to match your other plots
    CAP = 0.18
    LW  = 1.2
    MS  = 5
    HDI_PROB = 0.95
    PALETTE_NAME = "colorblind"

    treat_levels, _ = _treat_levels_and_labels(df_track)
    summary = build_res_treat_from_vonmises_idata(
        idata_treatment, df_track, theta0_deg=theta0_deg, hdi_prob=HDI_PROB)
    labels = summary["label"].tolist()
    row_treatment = treat_levels[:len(labels)]
    mean, lo, hi = summary[["dens0_mean", "dens0_lo", "dens0_hi"]].to_numpy().T

    # ----------------------
    # seaborn colorblind palette (stable order by treat_levels)
    # ----------------------
    palette = sns.color_palette(PALETTE_NAME, n_colors=len(treat_levels))
    treat_to_color = {t: palette[i] for i, t in enumerate(treat_levels)}
    colors = [treat_to_color[t] for t in row_treatment]

    # ----------------------
    # figure width (auto-narrow if hiding both y labels + y ticks)
    # ----------------------
    if fig_width is None:
        if (not show_treatment_labels) and (not show_treatment_ticks):
            fig_width = fig_width_no_labels
        else:
            fig_width = fig_width_with_labels

    fig_height = 0.35 * len(labels)

    # ----------------------
    # plot (match horizontal mean ± HDI style)
    # ----------------------
    y = np.arange(len(labels), dtype=float)

    own_fig = ax is None
    if own_fig:
        fig = plt.figure(figsize=(fig_width, fig_height), dpi=DPI)
        ax = plt.gca()
    else:
        fig = ax.figure

    for i in range(len(labels)):
        c = colors[i]
        ax.hlines(y[i], lo[i], hi[i], color=c, linewidth=LW, zorder=2)
        ax.vlines([lo[i], hi[i]], y[i] - CAP, y[i] + CAP, color=c, linewidth=LW, zorder=2)
        ax.plot(mean[i], y[i], "o", color=c, markersize=MS, markeredgewidth=0.0, zorder=3)

    # uniform reference (constant density 1/(2π))
    unif = 1.0 / (2.0 * np.pi)
    ax.axvline(unif, color="black", linestyle="--", linewidth=1)

    # y-axis: keep spine, optionally hide ONLY ticks/labels
    ax.set_yticks(y)
    if show_treatment_labels:
        ax.set_yticklabels(labels, fontsize=8)
    else:
        ax.set_yticklabels([""] * len(y))

    ax.tick_params(
        axis="y",
        which="both",
        left=show_treatment_ticks,
        length=3 if show_treatment_ticks else 0,
        labelleft=show_treatment_labels,
    )

    ax.invert_yaxis()
    ax.margins(y=0.12)
    ax.set_xlabel("Predictive density")

    # x-lims (include uniform line)
    xmin = float(min(np.min(lo), unif))
    xmax = float(max(np.max(hi), unif))
    pad = 0.10 * (xmax - xmin if xmax > xmin else 1.0)
    ax.set_xlim(xmin - pad, xmax + pad)

    # style clean-up to match other plot
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)

    if own_fig:
        plt.tight_layout()
        _save(fig, save, save_path)
    return fig

def plot_delta_total_and_by_treatment(
    delta_df,
    *,
    treatment_order=None,
    save=True,
    save_path=None,
    title=None,
    xlabel="ELPD difference (vMU - vM)",
    dpi=_plots.DEFAULT_DISPLAY_DPI,
    vline_at_zero=True,
    y_step=1.35,
    y_margins=0.10,
    ax=None,
    treatment_colors=None,
):
    """Plot paired ELPD differences on a new or supplied axis."""
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt

    out = delta_df.copy().reset_index(drop=True)

    treat_rows = out[out["row_type"] == "treatment"].copy()
    total_row = out[out["row_type"] == "total"].copy()

    if treatment_order is None:
        treatment_order = (
            treat_rows["treatment"].cat.categories.tolist()
            if len(treat_rows) and hasattr(treat_rows["treatment"], "cat")
            else sorted(treat_rows["treatment"].dropna().unique())
        )

    treat_rows["treatment"] = pd.Categorical(
        treat_rows["treatment"], categories=list(treatment_order), ordered=True
    )
    treat_rows = treat_rows.sort_values("treatment")

    out = pd.concat([total_row, treat_rows], ignore_index=True)

    if treatment_colors is None:
        cmap = mpl.colormaps.get_cmap("tab10")
        treatment_colors = {t: cmap(i % 10) for i, t in enumerate(treatment_order)}

    y = np.arange(len(out), dtype=float) * float(y_step)

    standalone = ax is None
    if standalone:
        fig_h = max(1.35, (0.20 * y_step) * len(out) + 0.20)
        fig, ax = plt.subplots(figsize=(3.0, fig_h), dpi=dpi)
    else:
        fig = ax.figure

    if vline_at_zero:
        ax.axvline(0.0, linestyle="--", linewidth=1.0, color="k", zorder=0)

    for yy, (_, r) in zip(y, out.iterrows()):
        x = float(r["delta_elpd"])
        se = float(r["se_delta_elpd"]) if np.isfinite(r.get("se_delta_elpd", np.nan)) else np.nan

        if r["row_type"] == "total":
            color = "black"
            ecolor = "black"
        else:
            t = r["treatment"]
            color = treatment_colors.get(t, "black")
            ecolor = color

        if np.isfinite(se):
            # error bars + caps (NO marker here)
            ax.errorbar(
                x, yy, xerr=se,
                fmt="none",
                ecolor=ecolor,
                capsize=3, capthick=1,   # <-- caps WILL show
                elinewidth=1,
                zorder=2
            )

        # marker (no edge)
        ax.plot(
            x, yy, "o",
            color=color,
            markersize=6,
            markeredgecolor="none",     # <-- no outline
            markeredgewidth=0,
            zorder=3
        )

    ax.set_yticks(y)
    ax.set_yticklabels(out["label"].tolist(), fontsize=8)
    ax.margins(y=float(y_margins))
    ax.invert_yaxis()

    ax.set_xlabel(xlabel)
    if title:
        ax.set_title(title)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)

    if standalone:
        fig.tight_layout()
    _save(fig, save, save_path)
    return fig, ax

def plot_delta_subplots_by_treatment(res_ind, treatment_order, *, save=True, save_path=None):
    """
    One row of subplots, one per treatment.
    Within each subplot, y-axis = individuals (sorted by delta_elpd).
    """
    res = res_ind.copy()
    res["treatment"] = pd.Categorical(res["treatment"], categories=list(treatment_order), ordered=True)

    # seaborn colorblind palette (stable order)
    palette = sns.color_palette("colorblind", n_colors=len(treatment_order))
    treat_to_color = {t: palette[i] for i, t in enumerate(treatment_order)}
    k = len(treatment_order)

    # global x-limits incl. errorbars
    global_min, global_max = np.inf, -np.inf
    for t in treatment_order:
        sub = res[res["treatment"] == t].sort_values("delta_elpd", ascending=False)
        if sub.empty:
            continue
        x = sub["delta_elpd"].to_numpy()
        xe = sub["se_delta_elpd"].to_numpy()
        xe = np.where(np.isfinite(xe), xe, 0.0)
        global_min = min(global_min, float(np.min(x - xe)))
        global_max = max(global_max, float(np.max(x + xe)))

    if not np.isfinite(global_min):
        global_min, global_max = -1.0, 1.0
    pad = 0.06 * (global_max - global_min if global_max > global_min else 1.0)
    xlim = (global_min - pad, global_max + pad)

    # compact sizing
    max_n = int(res.groupby("treatment").size().max()) if len(res) else 1
    fig_w = max(5.5, 1.6 * k)
    fig_h = max(2.0, 0.18 * max_n + 0.8)

    fig, axes = plt.subplots(1, k, figsize=(fig_w, fig_h), dpi=_plots.DEFAULT_DISPLAY_DPI, sharex=True)
    if k == 1:
        axes = [axes]

    marker_size = 3
    cap_size = 2
    err_lw = 0.8
    title_fs = 9
    ytick_fs = 7
    xtick_fs = 8

    for i, t in enumerate(treatment_order):
        ax = axes[i]
        sub = (res[res["treatment"] == t]
               .sort_values("delta_elpd", ascending=False)
               .reset_index(drop=True))

        label = sub["treatment_label"].iloc[0] if len(sub) else str(t)
        ax.set_title(label, fontsize=title_fs)
        ax.axvline(0.0, linestyle="--", linewidth=0.9, color="k", alpha=0.8, zorder=0)

        if len(sub):
            y = np.arange(len(sub))
            x = sub["delta_elpd"].to_numpy()
            xe = sub["se_delta_elpd"].to_numpy()
            color = treat_to_color.get(t, "black")

            for yy, xx, xerr in zip(y, x, xe):
                if np.isfinite(xerr):
                    ax.errorbar(
                        xx, yy, xerr=xerr,
                        fmt="o", capsize=cap_size, elinewidth=err_lw,
                        markersize=marker_size,
                        color=color, markeredgecolor=color,
                        markeredgewidth=0.5, zorder=3
                    )
                else:
                    ax.plot(
                        xx, yy, "o",
                        markersize=marker_size,
                        color=color, markeredgecolor=color,
                        markeredgewidth=0.5, zorder=3
                    )

            ax.set_yticks(y)
            ax.set_yticklabels(sub["individual"].astype(str).tolist(), fontsize=ytick_fs)
            ax.invert_yaxis()
        else:
            ax.set_yticks([])

        ax.set_xlim(*xlim)
        ax.tick_params(axis="x", labelsize=xtick_fs)
        ax.grid(False)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        if i != 0:
            ax.tick_params(axis="y", length=0)
            ax.set_ylabel("")

    fig.supxlabel("ELPD difference (vMU - vM)", fontsize=9)
    plt.tight_layout()

    _save(fig, save, save_path)
    return fig

def plot_mean_hdi_horizontal(
    res, value_col, lo_col, hi_col, xlabel, *,
    xlim=None, save=True, save_path=None,
    cap=0.18,
    lw=1.2,
    ms=5,
    palette_name="colorblind",
    show_treatment_labels=True,  # show/hide y tick labels (treatment names)
    show_treatment_ticks=True,   # show/hide y tick marks
    fig_width=None,              # override width (optional)
    fig_width_with_labels=3.3,   # default width when labels/ticks shown
    fig_width_no_labels=2.3,     # default width when labels+ticks hidden
    vline_x=None,                # optional dashed vertical reference
    vline_color="black",
    vline_ls="--",
    vline_lw=1.0,
):
    colors = sns.color_palette(palette_name, n_colors=len(res))
    y = np.arange(len(res), dtype=float)

    # --- auto width: narrower when BOTH labels and ticks are hidden ---
    if fig_width is None:
        if (not show_treatment_labels) and (not show_treatment_ticks):
            fig_width = fig_width_no_labels
        else:
            fig_width = fig_width_with_labels

    fig_height = 0.35 * len(res)
    fig = plt.figure(figsize=(fig_width, fig_height), dpi=DPI)
    ax = plt.gca()

    for yy, (_, r), c in zip(y, res.iterrows(), colors):
        x  = float(r[value_col])
        lo = float(r[lo_col])
        hi = float(r[hi_col])

        ax.hlines(yy, lo, hi, color=c, linewidth=lw, zorder=2)
        ax.vlines([lo, hi], yy - cap, yy + cap, color=c, linewidth=lw, zorder=2)
        ax.plot(x, yy, "o", color=c, markersize=ms, markeredgewidth=0.0, zorder=3)

    if vline_x is not None:
        ax.axvline(float(vline_x), color=vline_color, linestyle=vline_ls, linewidth=vline_lw, zorder=1)

    # keep y-axis spine; hide only ticks/labels if requested
    ax.set_yticks(y)

    if show_treatment_labels:
        ax.set_yticklabels(res["label"].tolist(), fontsize=8)
    else:
        ax.set_yticklabels([""] * len(y))

    ax.tick_params(
        axis="y",
        which="both",
        left=show_treatment_ticks,
        length=3 if show_treatment_ticks else 0,
        labelleft=show_treatment_labels,
    )

    ax.invert_yaxis()
    ax.margins(y=0.12)

    ax.set_xlabel(xlabel)
    if xlim is not None:
        ax.set_xlim(*xlim)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)

    plt.tight_layout()
    _save(fig, save, save_path)
    return fig, ax

def plot_mean_hdi_horizontal_on_ax(
    ax,
    res,
    *,
    value_col,
    lo_col,
    hi_col,
    xlabel,
    xlim=None,
    vline_x=None,
    palette_name="colorblind",
    show_y=False,          # NO treatment labels/ticks
    cap=0.18,
    lw=1.2,
    ms=5,
):
    colors = sns.color_palette(palette_name, n_colors=len(res))
    y = np.arange(len(res), dtype=float)

    for yy, (_, r), c in zip(y, res.iterrows(), colors):
        x  = float(r[value_col])
        lo = float(r[lo_col])
        hi = float(r[hi_col])

        ax.hlines(yy, lo, hi, color=c, linewidth=lw, zorder=2)
        ax.vlines([lo, hi], yy - cap, yy + cap, color=c, linewidth=lw, zorder=2)
        ax.plot(x, yy, "o", color=c, markersize=ms, markeredgewidth=0.0, zorder=3)

    if vline_x is not None:
        ax.axvline(float(vline_x), color="black", linestyle="--", linewidth=1.0, zorder=1)

    ax.set_yticks(y)
    if show_y:
        ax.set_yticklabels(res["label"].tolist(), fontsize=8)
        ax.tick_params(axis="y", left=True, labelleft=True, length=3)
    else:
        ax.set_yticklabels([""] * len(y))
        ax.tick_params(axis="y", left=False, labelleft=False, length=0)

    ax.invert_yaxis()
    ax.margins(y=0.12)

    ax.set_xlabel(xlabel)
    if xlim is not None:
        ax.set_xlim(*xlim)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)
