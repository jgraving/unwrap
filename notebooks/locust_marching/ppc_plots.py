"""The posterior predictive check figures."""
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.legend_handler import HandlerBase

from unwrap import plots

from . import posthoc
from .plot_common import _save, style_axis

#: Interval level for the supplementary PPC figures (alignment curves vs
#: bootstrap, cell-level and individual-level PPCs). The paper reports every
#: interval at 90%.
PPC_INTERVAL_PROB = 0.90


def set_ppc_style():
    """Type and line sizes of the two predictive check figures (changes the
    global rcParams)."""
    mpl.rcParams.update({
        "font.size": 8, "ytick.major.width": 1, "xtick.major.width": 1,
        "axes.linewidth": 1, "font.family": "Arial",
    })


class HandlerPatchOverLine(HandlerBase):
    """Legend key for a ``(band, line)`` pair: the band with the line through it."""
    def create_artists(self, legend, orig_handle, xdescent, ydescent, width, height,
                       fontsize, trans):
        band, line = orig_handle
        r = Rectangle(
            (xdescent, ydescent), width, height,
            facecolor=band.get_facecolor(), edgecolor="none",
            alpha=band.get_alpha(), transform=trans)
        l = Line2D(
            [xdescent, xdescent + width],
            [ydescent + 0.5 * height, ydescent + 0.5 * height],
            color=line.get_color(), lw=line.get_linewidth(), transform=trans)
        return [r, l]


# ---------------------------------------------------------------------------
# Two-column small multiples. Left: alignment vs Order, one row per density.
# Right: alignment vs Density, one row per order. Model prediction curves +
# HDI band overlaid with the empirical bootstrap means/HDIs at the observed
# cells. 90% HDI, grid of 80.
# ---------------------------------------------------------------------------
def plot_alignment_ppc_bootstrap(idata, df, *, save=True,
                                 save_path="figures/locust/order_density_alignment_ppc_bootstrap.pdf"):
    """Final-fit alignment curves (90 % HDI, grid of 80) with the
    hierarchical data-bootstrap means/HDIs at the observed cells (open
    markers, sized by the number of animals)."""
    FONT_SIZE = 7
    AX_LW = 0.8
    TICK_LW = 0.8
    TICK_LEN = 2.5

    mpl.rcParams.update({
        "font.size": FONT_SIZE, "axes.labelsize": FONT_SIZE,
        "axes.titlesize": FONT_SIZE, "legend.fontsize": FONT_SIZE,
        "xtick.labelsize": FONT_SIZE, "ytick.labelsize": FONT_SIZE,
        "axes.linewidth": AX_LW,
        "xtick.major.width": TICK_LW, "ytick.major.width": TICK_LW,
        "xtick.major.size": TICK_LEN, "ytick.major.size": TICK_LEN,
        "savefig.dpi": 300, "figure.dpi": plots.DEFAULT_DISPLAY_DPI,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })

    stats = posthoc.alignment_stats(idata, df, hdi_prob=PPC_INTERVAL_PROB,
                                    grid_size=80)
    order_grid = stats["order_grid"]
    density_grid = stats["density_grid"]
    dens_levels = stats["dens_levels"]
    order_levels = stats["order_levels"]
    pred_i = stats["pred_i"]
    pred_ii = stats["pred_ii"]

    emp = posthoc.data_cell_bootstrap(df, B=1000, ci=PPC_INTERVAL_PROB, seed=123)

    def emp_for_density(d):
        sub = emp.loc[np.isclose(emp["density"], float(d))].sort_values("order")
        return None if sub.empty else sub

    def emp_for_order(o):
        sub = emp.loc[np.isclose(emp["order"], float(o))].sort_values("density")
        return None if sub.empty else sub

    n_rows = max(len(dens_levels), len(order_levels))
    fig_h = max(2.2, 1.25 * n_rows)
    fig = plt.figure(figsize=(7.4, fig_h), dpi=plots.DEFAULT_DISPLAY_DPI)
    gs = fig.add_gridspec(n_rows, 2, wspace=0.28, hspace=0.35, width_ratios=[1.0, 1.0])

    dens_cols = [plt.cm.Reds(v)    for v in np.linspace(0.95, 0.58, len(dens_levels))]
    ord_cols  = [plt.cm.Purples(v) for v in np.linspace(0.95, 0.58, len(order_levels))]

    Y_LIM = (-0.55, 1.05)
    Y_TICKS = [-0.5, 0.0, 0.5, 1.0]
    BAND_ALPHA = 0.28
    LINE_LW = 1.8
    DATA_LW = 0.9

    for r in range(n_rows):
        ax = fig.add_subplot(gs[r, 0])
        if r >= len(dens_levels):
            ax.axis("off"); continue
        d = float(dens_levels[r]); col = dens_cols[r]

        y = np.asarray(pred_i[d]["mean"], float)
        lo = np.asarray(pred_i[d]["low"], float)
        hi = np.asarray(pred_i[d]["high"], float)

        ax.plot(order_grid, y, color=col, lw=LINE_LW, zorder=3)
        ax.fill_between(order_grid, lo, hi, color=col, alpha=BAND_ALPHA, linewidth=0, zorder=2)

        sub = emp_for_density(d)
        if sub is not None:
            x = sub["order"].to_numpy(float)
            m = sub["emp_mean"].to_numpy(float)
            el = m - sub["emp_low"].to_numpy(float)
            eh = sub["emp_high"].to_numpy(float) - m
            nA = sub["n_animals"].to_numpy(int)
            ms = 2.6 + 0.12 * np.sqrt(nA)
            ax.errorbar(x, m, yerr=np.vstack([el, eh]),
                        fmt="o", ms=0, lw=DATA_LW, color=col, zorder=4, capsize=2)
            ax.scatter(x, m, s=(ms**2), facecolors="white", edgecolors=col,
                       linewidths=DATA_LW, zorder=5)

        ax.set_title(f"Density = {d:g}", loc="center", pad=2)
        ax.set_xlim(-0.05, 1.05); ax.set_ylim(*Y_LIM); ax.set_yticks(Y_TICKS)
        plots.despine(ax)
        ax.axhline(0, linestyle="--", color="k", lw=0.8, zorder=1)
        if r < n_rows - 1:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel("Order"); ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
        ax.set_ylabel("Alignment" if r == 0 else "")

    for r in range(n_rows):
        ax = fig.add_subplot(gs[r, 1])
        if r >= len(order_levels):
            ax.axis("off"); continue
        o = float(order_levels[r]); col = ord_cols[r]

        y = np.asarray(pred_ii[o]["mean"], float)
        lo = np.asarray(pred_ii[o]["low"], float)
        hi = np.asarray(pred_ii[o]["high"], float)

        ax.plot(density_grid, y, color=col, lw=LINE_LW, zorder=3)
        ax.fill_between(density_grid, lo, hi, color=col, alpha=BAND_ALPHA, linewidth=0, zorder=2)

        sub = emp_for_order(o)
        if sub is not None:
            x = sub["density"].to_numpy(float)
            m = sub["emp_mean"].to_numpy(float)
            el = m - sub["emp_low"].to_numpy(float)
            eh = sub["emp_high"].to_numpy(float) - m
            nA = sub["n_animals"].to_numpy(int)
            ms = 2.6 + 0.12 * np.sqrt(nA)
            ax.errorbar(x, m, yerr=np.vstack([el, eh]),
                        fmt="o", ms=0, lw=DATA_LW, color=col, zorder=4, capsize=2)
            ax.scatter(x, m, s=(ms**2), facecolors="white", edgecolors=col,
                       linewidths=DATA_LW, zorder=5)

        ax.set_title(f"Order = {o:g}", loc="center", pad=2)
        ax.set_xscale("log", base=2); ax.set_xlim(0.9, 70); ax.set_ylim(*Y_LIM)
        ax.set_yticks(Y_TICKS)
        ax.set_xticks([1, 2, 4, 8, 16, 32, 64])
        ax.set_xticklabels([1, 2, 4, 8, 16, 32, 64])
        plots.despine(ax)
        ax.axhline(0, linestyle="--", color="k", lw=0.8, zorder=1)
        ax.set_ylabel("")
        if r < n_rows - 1:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel("Density")
        if r == 5:
            model_handle = (Patch(facecolor="0.70", alpha=BAND_ALPHA, edgecolor="none"),
                            Line2D([0], [0], color="k", lw=LINE_LW))
            data_handle = Line2D([0], [0], marker="o", linestyle="none",
                                 markerfacecolor="white", markeredgecolor="k",
                                 color="k", markersize=5)
            ax.legend([model_handle, data_handle], ["Model", "Data"],
                      handler_map={tuple: HandlerPatchOverLine()},
                      frameon=True, loc="upper right", borderaxespad=0.1,
                      handlelength=1.2)

    plots.tight_layout(fig)
    _save(fig, save, save_path)
    plt.show()


# ---------------------------------------------------------------------------
# Small multiples of dots + errorbars, model (filled) vs data (open), at the
# observed (density, order) cells. Left: vs Order per density; Right: vs
# Density per order. Data bootstrap vs individual-level posterior predictive.
# ---------------------------------------------------------------------------
def plot_cell_ppc_dots(idata, df, *, save=True,
                       save_path="figures/locust/order_density_cell_ppc_dots.pdf"):
    """Cell-level alignment: data-bootstrap means/HDIs (open markers) vs
    individual-level posterior predictive means/HDIs (filled markers) at
    each observed order–density cell."""
    set_ppc_style()

    emp = posthoc.data_cell_bootstrap(df, B=1000, ci=PPC_INTERVAL_PROB, seed=123)
    mod = posthoc.model_cell_ppc(df, idata, B=600, ci=PPC_INTERVAL_PROB, seed=2025,
                                 bootstrap_steps=True)

    dens_levels = np.sort(df["density"].unique())[::-1]
    order_levels = np.sort(df["order"].unique())[::-1]

    n_rows = max(len(dens_levels), len(order_levels))
    fig_h = max(2.2, 1.25 * n_rows)
    fig = plt.figure(figsize=(7.4, fig_h), dpi=plots.DEFAULT_DISPLAY_DPI)
    gs = fig.add_gridspec(n_rows, 2, wspace=0.28, hspace=0.35, width_ratios=[1.0, 1.0])

    dens_cols = [plt.cm.Reds(v) for v in np.linspace(0.90, 0.45, len(dens_levels))]
    ord_cols  = [plt.cm.Purples(v) for v in np.linspace(0.90, 0.45, len(order_levels))]

    Y_LIM = (-0.55, 1.05)
    Y_TICKS = [-0.5, 0.0, 0.5, 1.0]
    DX_ORDER = 0.02
    DENS_FAC = 1.08

    for r in range(n_rows):
        ax = fig.add_subplot(gs[r, 0])
        if r >= len(dens_levels):
            ax.axis("off"); continue
        d = float(dens_levels[r]); col = dens_cols[r]

        subd = emp.loc[np.isclose(emp["density"], d)].sort_values("order")
        subm = mod.loc[np.isclose(mod["density"], d)].sort_values("order")
        if subd.empty and subm.empty:
            ax.axis("off"); continue
        sub = pd.merge(subd, subm, on=["density", "order"], how="outer",
                       suffixes=("", "_model")).sort_values("order")

        x = sub["order"].to_numpy(float)
        x_data = x - DX_ORDER; x_model = x + DX_ORDER
        nA = sub["n_animals"].to_numpy()
        if np.all(pd.isna(nA)):
            nA = sub["n_animals_model"].to_numpy()
        nA = np.where(pd.isna(nA), 1.0, nA).astype(float)
        ms = 2.6 + 0.12 * np.sqrt(nA)

        if "emp_mean" in sub.columns:
            m = sub["emp_mean"].to_numpy(float)
            lo = sub["emp_low"].to_numpy(float); hi = sub["emp_high"].to_numpy(float)
            ok = ~np.isnan(m) & ~np.isnan(lo) & ~np.isnan(hi)
            if np.any(ok):
                ax.errorbar(x_data[ok], m[ok], yerr=np.vstack([m[ok]-lo[ok], hi[ok]-m[ok]]),
                            fmt="o", ms=0, lw=0.9, color=col, zorder=3, capsize=2)
                ax.scatter(x_data[ok], m[ok], s=(ms[ok]**2), facecolors="white",
                           edgecolors=col, linewidths=0.9, zorder=4)
        if "model_mean" in sub.columns:
            m = sub["model_mean"].to_numpy(float)
            lo = sub["model_low"].to_numpy(float); hi = sub["model_high"].to_numpy(float)
            ok = ~np.isnan(m) & ~np.isnan(lo) & ~np.isnan(hi)
            if np.any(ok):
                ax.errorbar(x_model[ok], m[ok], yerr=np.vstack([m[ok]-lo[ok], hi[ok]-m[ok]]),
                            fmt="o", ms=0, lw=1.0, color=col, zorder=5, capsize=2)
                ax.scatter(x_model[ok], m[ok], s=(ms[ok]**2)*0.9, facecolors=col,
                           edgecolors=col, linewidths=0.8, zorder=6)

        ax.set_title(f"Density = {d:g}", loc="center", pad=2)
        ax.set_xlim(-0.05, 1.05); ax.set_ylim(*Y_LIM); ax.set_yticks(Y_TICKS)
        plots.despine(ax)
        if r < n_rows - 1:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel("Order"); ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
        ax.set_ylabel("Alignment" if r == 0 else "")
        ax.axhline(0, linestyle="--", color="k", zorder=0)

    for r in range(n_rows):
        ax = fig.add_subplot(gs[r, 1])
        if r >= len(order_levels):
            ax.axis("off"); continue
        o = float(order_levels[r]); col = ord_cols[r]

        subd = emp.loc[np.isclose(emp["order"], o)].sort_values("density")
        subm = mod.loc[np.isclose(mod["order"], o)].sort_values("density")
        if subd.empty and subm.empty:
            ax.axis("off"); continue
        sub = pd.merge(subd, subm, on=["density", "order"], how="outer",
                       suffixes=("", "_model")).sort_values("density")

        x = sub["density"].to_numpy(float)
        x_data = x / DENS_FAC; x_model = x * DENS_FAC
        nA = sub["n_animals"].to_numpy()
        if np.all(pd.isna(nA)):
            nA = sub["n_animals_model"].to_numpy()
        nA = np.where(pd.isna(nA), 1.0, nA).astype(float)
        ms = 2.6 + 0.12 * np.sqrt(nA)

        if "emp_mean" in sub.columns:
            m = sub["emp_mean"].to_numpy(float)
            lo = sub["emp_low"].to_numpy(float); hi = sub["emp_high"].to_numpy(float)
            ok = ~np.isnan(m) & ~np.isnan(lo) & ~np.isnan(hi)
            if np.any(ok):
                ax.errorbar(x_data[ok], m[ok], yerr=np.vstack([m[ok]-lo[ok], hi[ok]-m[ok]]),
                            fmt="o", ms=0, lw=0.9, color=col, zorder=3, capsize=2)
                ax.scatter(x_data[ok], m[ok], s=(ms[ok]**2), facecolors="white",
                           edgecolors=col, linewidths=0.9, zorder=4)
        if "model_mean" in sub.columns:
            m = sub["model_mean"].to_numpy(float)
            lo = sub["model_low"].to_numpy(float); hi = sub["model_high"].to_numpy(float)
            ok = ~np.isnan(m) & ~np.isnan(lo) & ~np.isnan(hi)
            if np.any(ok):
                ax.errorbar(x_model[ok], m[ok], yerr=np.vstack([m[ok]-lo[ok], hi[ok]-m[ok]]),
                            fmt="o", ms=0, lw=1.0, color=col, zorder=5, capsize=2)
                ax.scatter(x_model[ok], m[ok], s=(ms[ok]**2)*0.9, facecolors=col,
                           edgecolors=col, linewidths=0.8, zorder=6)

        ax.set_title(f"Order = {o:g}", loc="center", pad=2)
        if r == 5:
            data_proxy = Line2D([0], [0], marker="o", linestyle="none",
                                markerfacecolor="white", markeredgecolor="black",
                                markeredgewidth=1.0, color="black", markersize=5)
            model_proxy = Line2D([0], [0], marker="o", linestyle="none",
                                 markerfacecolor="black", markeredgecolor="black",
                                 color="black", markersize=5)
            ax.legend([model_proxy, data_proxy], ["Model", "Data"],
                      loc="upper right", frameon=True, borderaxespad=0.1,
                      handlelength=0.8, fontsize=7)
        ax.set_xscale("log", base=2); ax.set_xlim(0.8, 75); ax.set_ylim(*Y_LIM)
        ax.set_yticks(Y_TICKS)
        ax.set_xticks([1, 2, 4, 8, 16, 32, 64])
        ax.set_xticklabels([1, 2, 4, 8, 16, 32, 64])
        plots.despine(ax)
        if r < n_rows - 1:
            ax.set_xticklabels([])
        else:
            ax.set_xlabel("Density")
        ax.set_ylabel("")
        ax.axhline(0, linestyle="--", color="k", zorder=0)

    plots.tight_layout(fig)
    _save(fig, save, save_path)
    plt.show()


# ---------------------------------------------------------------------------
# Grid of subplots by (density, order); x = individual, y = alignment.
# Data = open black dots + bootstrap CI; Model = filled red dots + PPC CI.
# ---------------------------------------------------------------------------
def plot_individual_ppc(idata, df, *, save=True,
                        save_path="figures/locust/order_density_individual_cell_ppc.pdf"):
    """Individual-level PPC: per-animal alignment, within-animal data
    bootstrap (open markers + CI) vs the individual-level posterior
    predictive (filled markers + CI), one panel per order–density cell."""
    set_ppc_style()

    ppc_df = posthoc.individual_ppc(df, idata, b_boot=800, s_ppc=400,
                                    boot_seed=123, ppc_seed=2025, hdp=PPC_INTERVAL_PROB)

    dens_levels = np.sort(ppc_df["density"].unique())
    order_levels = np.sort(ppc_df["order"].unique())
    nrows = len(dens_levels); ncols = len(order_levels)

    fig_w = max(6.8, 2.2 * ncols)
    fig_h = max(3.2, 1.8 * nrows)
    fig, axs = plt.subplots(nrows, ncols, figsize=(fig_w, fig_h),
                            dpi=plots.DEFAULT_DISPLAY_DPI, sharey=True)
    axs = np.atleast_2d(axs).reshape(nrows, ncols)

    Y_LIM = (-1.05, 1.05)
    Y_TICKS = [-1.0, -0.5, 0.0, 0.5, 1.0]

    for ri, d in enumerate(dens_levels):
        for ci, o in enumerate(order_levels):
            ax = axs[ri, ci]
            sub = ppc_df.loc[(np.isclose(ppc_df["density"], d)) &
                             (np.isclose(ppc_df["order"], o))].copy()
            if sub.empty:
                ax.axis("off"); continue
            sub = sub.sort_values("animal_id").reset_index(drop=True)
            x = np.arange(len(sub), dtype=float)
            x_data = x - 0.14; x_model = x + 0.14

            ax.vlines(x_data, sub["data_low"], sub["data_high"], colors="black", lw=0.9, zorder=2)
            ax.scatter(x_data, sub["data_mean"], s=18, facecolors="white", edgecolors="black",
                       linewidths=0.9, zorder=3)
            ax.vlines(x_model, sub["model_low"], sub["model_high"], colors="tab:red", lw=1.0, zorder=1)
            ax.scatter(x_model, sub["model_mean"], s=16, facecolors="tab:red", edgecolors="tab:red",
                       linewidths=0.8, zorder=2)

            ax.set_ylim(*Y_LIM); ax.set_yticks(Y_TICKS)
            plots.despine(ax)
            ax.set_xticks(x)
            ax.set_xticklabels(sub["animal_id"].tolist(), rotation=90, fontsize=6)
            if ri == 0:
                ax.set_title(f"Order={o:g}", pad=2)
            if ci == 0:
                ax.set_ylabel(f"Density={d:g}\nAlignment")
            else:
                ax.set_ylabel("")
            ax.axhline(0, linestyle="--", color="k", zorder=0)

    data_proxy = Line2D([0], [0], marker="o", linestyle="none",
                        markerfacecolor="white", markeredgecolor="black",
                        markeredgewidth=1.0, color="black", markersize=5)
    model_proxy = Line2D([0], [0], marker="o", linestyle="none",
                         markerfacecolor="tab:red", markeredgecolor="tab:red",
                         color="tab:red", markersize=5)
    axs[-1, -1].legend([model_proxy, data_proxy], ["Model", "Data"],
                       loc="lower right", frameon=True, borderaxespad=0.2,
                       handletextpad=0.4)

    fig.tight_layout(rect=[0, 0, 0.97, 1])
    _save(fig, save, save_path)
    plt.show()


def plot_resultant_length_ppc(check, *, save=True,
                              save_path="figures/locust/order_density_resultant_length_ppc.pdf"):
    """Mean resultant length within (top) and between animals (bottom) against
    order, one column per density: the data (open markers) and the experiments
    simulated by ``posthoc.resultant_length_ppc`` (filled markers, 90 % HDI)."""
    from .result_plots import ORDER_EFFECT_STYLE

    densities = np.sort(check["density"].unique())
    fig, axes = plt.subplots(2, len(densities), figsize=(7.4, 2.9), sharex=True, sharey=True,
                             dpi=plots.DEFAULT_DISPLAY_DPI)
    for level, row in zip(("within", "between"), axes, strict=True):
        color, marker, _ = ORDER_EFFECT_STYLE[level]
        for density, ax in zip(densities, row, strict=True):
            t = check[(check["level"] == level) & (check["density"] == density)]
            ax.errorbar(t["order"] + 0.025, t["mean"],
                        yerr=[t["mean"] - t["low"], t["high"] - t["mean"]], color=color,
                        marker=marker, ls="none", markersize=3.5, elinewidth=0.9, capsize=2)
            ax.plot(t["order"] - 0.025, t["observed"], marker, mfc="none", mec=color,
                    ms=4.5, mew=0.9)
            ax.set(xlim=(-0.09, 1.09), ylim=(0, 1), xticks=[0, 0.5, 1], yticks=[0, 0.5, 1])
            ax.set_xticklabels(["0", "0.5", "1"])
            style_axis(ax)
            if level == "within":
                ax.set_title(f"Density {density:g}", fontsize=8)
            else:
                ax.set_xlabel("Order")
        row[0].set_ylabel(f"{level.capitalize()} locusts")
    keys = [Line2D([], [], ls="none", marker="o", mfc="none", mec="#3a3a3a", ms=4.5),
            Line2D([], [], ls="none", marker="o", color="#3a3a3a", ms=3.5)]
    fig.supylabel("Mean resultant length", fontsize=8, x=0.012)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.legend(keys, ["data", "simulated from the model (90% HDI)"], loc="upper center", ncol=2,
               frameon=False, fontsize=7)
    _save(fig, save, save_path)
