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
import arviz as az

from unwrap import plots as _plots

from .posthoc import (
    circular_modulo,
    softplus,
    _title_first_alpha,
)

from .plot_common import DPI, _save


def plot_treatment_coefficients_mu_kappa(idata_treatment, df_track, *, ax=None,
                                         save=True, save_path=None):
    """Population mu/kappa coefficients of the Bambi von Mises model (intercept + treatment effects) with circular/linear mean + 95% HDI.

    ``ax``: draw into an existing axes (for multi-panel figures) instead of
    creating its own figure; ``save`` is then the caller's business."""
    post = idata_treatment.posterior

    def _has(varname: str) -> bool:
        return varname in post.data_vars

    def _stack_1d(varname: str) -> np.ndarray:
        if not _has(varname):
            raise KeyError(f"Missing '{varname}' in posterior. Available: {list(post.data_vars)[:40]} ...")
        return post[varname].stack(sample=("chain", "draw")).values.astype(float)

    def circular_modulo(x):
        return (x + np.pi) % (2 * np.pi) - np.pi

    def circular_mean(theta):
        z = np.exp(1j * np.asarray(theta, float))
        return float(circular_modulo(np.angle(z.mean())))

    def circular_hdi(theta, hdi_prob=0.95):
        theta = np.asarray(theta, float)
        mu_c = circular_mean(theta)
        centered = circular_modulo(theta - mu_c)
        h = az.hdi(centered, prob=hdi_prob, skipna=True)
        low_c, high_c = float(h[0]), float(h[1])
        low = float(circular_modulo(low_c + mu_c))
        high = float(circular_modulo(high_c + mu_c))
        return low, high, mu_c

    def linear_hdi_mean(x, hdi_prob=0.95):
        x = np.asarray(x, float)
        h = az.hdi(x, prob=hdi_prob, skipna=True)
        return float(np.nanmean(x)), float(h[0]), float(h[1])

    def circ_dist(a, b):
        return float(circular_modulo(b - a))

    def _cat_dim(varname: str):
        da = post[varname]
        dims = [d for d in da.dims if d not in ("chain", "draw")]
        if len(dims) != 1:
            raise ValueError(f"Expected 1 non-(chain/draw) dim for '{varname}', got {da.dims}")
        return dims[0]

    def _sel_level(varname: str, lvl, nonref_levels):
        dim = _cat_dim(varname)
        coords = list(post[varname].coords[dim].values)
        if lvl in coords:
            return {dim: lvl}
        idx = nonref_levels.index(lvl)
        return {dim: coords[idx]}

    def _format_treatment_name(name: str) -> str:
        s = str(name).strip().lower()
        parts = [p.strip() for p in s.split(",") if p.strip()]
        if "control" in parts and len(parts) > 1:
            parts = [p for p in parts if p != "control"]
        if not parts:
            parts = ["control"]
        parts = sorted(parts)
        parts = [_title_first_alpha(p) for p in parts]
        return ", ".join(parts)

    # ---- treatment levels in fit order (for consistent colors/labels) ----
    treat_levels = (
        df_track["treatment"].cat.categories.tolist()
        if hasattr(df_track["treatment"], "cat")
        else sorted(df_track["treatment"].unique())
    )
    ref = treat_levels[0]
    nonref = treat_levels[1:]

    # ---- nice labels ----
    nice = {t: str(t) for t in treat_levels}
    if "treatmentName" in df_track.columns:
        name_map = df_track.groupby("treatment")["treatmentName"].first().to_dict()
        for t in treat_levels:
            nice[t] = _format_treatment_name(name_map.get(t, t))
    else:
        for t in treat_levels:
            nice[t] = _format_treatment_name(t)

    # ---- detect which coefficient blocks exist ----
    mu_has_intercept = _has("Intercept")
    mu_has_treat     = _has("treatment")

    k_has_intercept  = _has("kappa_Intercept")
    k_has_treat      = _has("kappa_treatment")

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
        terms_order = ["Control (Intercept)"] + [nice[t] for t in nonref]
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
        mu_draws = circular_modulo(_stack_1d("Intercept"))
        mu_lo[0], mu_hi[0], mu_mean[0] = circular_hdi(mu_draws, hdi_prob=0.95)

    if k_has_intercept:
        k_draws = _stack_1d("kappa_Intercept")
        k_mean[0], k_lo[0], k_hi[0] = linear_hdi_mean(k_draws, hdi_prob=0.95)

    # ---- fill treatment rows (only for the parameters that exist) ----
    if rows_have_treat:
        for i, lvl in enumerate(nonref, start=1):
            if mu_has_treat:
                mu_draws = (
                    post["treatment"]
                    .sel(**_sel_level("treatment", lvl, nonref))
                    .stack(sample=("chain", "draw"))
                    .values.astype(float)
                )
                mu_draws = circular_modulo(mu_draws)
                mu_lo[i], mu_hi[i], mu_mean[i] = circular_hdi(mu_draws, hdi_prob=0.95)

            if k_has_treat:
                k_draws = (
                    post["kappa_treatment"]
                    .sel(**_sel_level("kappa_treatment", lvl, nonref))
                    .stack(sample=("chain", "draw"))
                    .values.astype(float)
                )
                k_mean[i], k_lo[i], k_hi[i] = linear_hdi_mean(k_draws, hdi_prob=0.95)

    # ---- xerr (NaN-safe; we’ll skip plotting where missing) ----
    mu_xerr = np.full((2, n), np.nan)
    for i in range(n):
        if np.isfinite(mu_mean[i]) and np.isfinite(mu_lo[i]) and np.isfinite(mu_hi[i]):
            mu_xerr[:, i] = [
                abs(circ_dist(mu_lo[i], mu_mean[i])),
                abs(circ_dist(mu_mean[i], mu_hi[i])),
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
    post = idata_treatment.posterior

    # ----------------------
    # user knobs
    # ----------------------
    theta0_deg = 0.0
    theta0 = np.deg2rad(theta0_deg)  # radians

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

    # ----------------------
    # helpers
    # ----------------------
    def _has(varname: str) -> bool:
        return varname in post.data_vars

    def vonmises_pdf(theta, mu, kappa):
        # pdf(theta | mu, kappa) = exp(kappa cos(theta-mu)) / (2π I0(kappa))
        return np.exp(kappa * np.cos(theta - mu)) / (2.0 * np.pi * np.i0(kappa))

    def _stack_samples(da):
        return da.stack(sample=("chain", "draw")).values.astype(float)

    def _format_treatment_name(name: str) -> str:
        s = str(name).strip().lower()
        parts = [p.strip() for p in s.split(",") if p.strip()]
        if "control" in parts and len(parts) > 1:
            parts = [p for p in parts if p != "control"]
        if not parts:
            parts = ["control"]
        parts = sorted(parts)
        parts = [_title_first_alpha(p) for p in parts]
        return ", ".join(parts)

    def _cat_dim(varname: str):
        da = post[varname]
        dims = [d for d in da.dims if d not in ("chain", "draw")]
        if len(dims) != 1:
            raise ValueError(f"Expected 1 non-(chain/draw) dim for '{varname}', got {da.dims}")
        return dims[0]

    def _sel_level(varname: str, lvl, nonref_levels):
        dim = _cat_dim(varname)
        coords = list(post[varname].coords[dim].values)
        if lvl in coords:
            return {dim: lvl}
        idx = nonref_levels.index(lvl)
        return {dim: coords[idx]}

    # ----------------------
    # require intercepts for μ and κ (density needs both)
    # ----------------------
    if not _has("Intercept"):
        raise KeyError(f"Missing 'Intercept' (needed for μ). Available: {list(post.data_vars)[:40]} ...")
    if not _has("kappa_Intercept"):
        raise KeyError(f"Missing 'kappa_Intercept' (needed for κ). Available: {list(post.data_vars)[:40]} ...")

    mu_has_treat = _has("treatment")
    k_has_treat  = _has("kappa_treatment")

    # ----------------------
    # treatment levels (fit order)
    # ----------------------
    treat_levels = (
        df_track["treatment"].cat.categories.tolist()
        if hasattr(df_track["treatment"], "cat")
        else sorted(df_track["treatment"].unique())
    )
    ref = treat_levels[0]
    nonref = treat_levels[1:]

    # ----------------------
    # nice labels
    # ----------------------
    nice = {t: str(t) for t in treat_levels}
    if "treatmentName" in df_track.columns:
        # observed=False avoids dropping unused categories if treatment is categorical
        name_map = df_track.groupby("treatment", observed=False)["treatmentName"].first().to_dict()
        for t in treat_levels:
            nice[t] = _format_treatment_name(name_map.get(t, t))
    else:
        for t in treat_levels:
            nice[t] = _format_treatment_name(t)

    # ----------------------
    # rows to plot
    # include treatment rows if either μ or κ has treatment effects
    # ----------------------
    rows_have_treat = (mu_has_treat or k_has_treat) and (len(nonref) > 0)
    if rows_have_treat:
        labels = ["Control"] + [nice[t] for t in nonref]
        row_treatment = [ref] + nonref
    else:
        labels = ["Control"]
        row_treatment = [ref]

    # ----------------------
    # pull population-level intercept draws
    # ----------------------
    b0_mu = _stack_samples(post["Intercept"])        # (S,)
    b0_k  = _stack_samples(post["kappa_Intercept"])  # (S,)

    # ----------------------
    # compute density at theta0 for each row
    # ----------------------
    dens_draws_by_row = []
    for t in row_treatment:
        eta_mu = b0_mu.copy()
        eta_k  = b0_k.copy()

        if t != ref:
            if mu_has_treat:
                b_trt_mu = _stack_samples(post["treatment"].sel(**_sel_level("treatment", t, nonref)))
                eta_mu = eta_mu + b_trt_mu
            if k_has_treat:
                b_trt_k = _stack_samples(post["kappa_treatment"].sel(**_sel_level("kappa_treatment", t, nonref)))
                eta_k = eta_k + b_trt_k

        mu    = circular_modulo(eta_mu)
        kappa = softplus(eta_k)

        dens0 = vonmises_pdf(theta0, mu, kappa)  # (S,)
        dens_draws_by_row.append(dens0)

    # ----------------------
    # summaries: mean + HDI
    # ----------------------
    mean = np.array([d.mean() for d in dens_draws_by_row], float)
    hdi  = np.array([az.hdi(d, prob=HDI_PROB) for d in dens_draws_by_row], float)  # (K, 2)
    lo, hi = hdi[:, 0], hdi[:, 1]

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
