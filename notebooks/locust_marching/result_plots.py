"""The order effects, the predicted alignment and the predicted headings."""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

from unwrap import plots

from . import posthoc
from .plot_common import _save, style_axis


# ---------------------------------------------------------------------------
# Full model: two-panel predictive alignment of a new locust. Panel i: vs
# Order colored by Density; Panel ii: vs Density colored by Order. 90% HDI,
# grid of 50.
# ---------------------------------------------------------------------------
def plot_alignment(idata, df, *, save=True,
                   save_path="figures/locust/order_density_alignment.pdf"):
    """Posterior predictive alignment of a new locust under the full model
    (90 % HDI, grid of 50)."""
    stats = posthoc.alignment_stats(idata, df, hdi_prob=0.9,
                                    grid_size=50)
    order_grid = stats["order_grid"]
    density_grid = stats["density_grid"]
    dens_levels = stats["dens_levels"]
    order_levels = stats["order_levels"]
    pred_i = stats["pred_i"]
    pred_ii = stats["pred_ii"]

    mpl.rcParams.update({
        "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7,
        "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.linewidth": 0.8, "lines.linewidth": 1.0,
        "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    })
    fig_w = 1.8 * 2 + 0.6
    fig_h = 1.55
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(fig_w, fig_h), dpi=plots.DEFAULT_DISPLAY_DPI)

    cmap_density = plt.cm.Reds
    cmap_order = plt.cm.Purples
    fill_alpha = 0.35
    cmap_min, cmap_max = 0.45, 0.95

    colors_d = np.linspace(cmap_max, cmap_min, len(dens_levels))
    h_i, l_i = [], []
    for i, d in enumerate(dens_levels):
        col = cmap_density(colors_d[i])
        y = pred_i[d]["mean"]; lo = pred_i[d]["low"]; hi = pred_i[d]["high"]
        ax1.fill_between(order_grid, lo, hi, color=col, alpha=fill_alpha,
                         edgecolor="none", zorder=1)
        line, = ax1.plot(order_grid, y, color=col, lw=1.0, zorder=2)
        h_i.append(line); l_i.append(f"{d:g}")
    ax1.set_xlabel("Order")
    ax1.set_ylabel("Alignment")
    ax1.set_xlim(order_grid.min(), order_grid.max())
    ax1.set_ylim(-0.0, 1.0)
    ax1.set_yticks([0.0, 0.5, 1.0])
    ax1.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax1.set_xticklabels(["0", "0.2", "0.4", "0.6", "0.8", "1.0"])
    style_axis(ax1)
    ax1.legend(h_i, l_i, title="Density", loc="center left",
               bbox_to_anchor=(1.02, 0.5), frameon=False, handlelength=1.2,
               borderpad=0.3, labelspacing=0.25, handletextpad=0.4)

    colors_o = np.linspace(cmap_max, cmap_min, len(order_levels))
    h_ii, l_ii = [], []
    for i, o in enumerate(order_levels):
        col = cmap_order(colors_o[i])
        y = pred_ii[o]["mean"]; lo = pred_ii[o]["low"]; hi = pred_ii[o]["high"]
        ax2.fill_between(density_grid, lo, hi, color=col, alpha=fill_alpha,
                         edgecolor="none", zorder=1)
        line, = ax2.plot(density_grid, y, color=col, lw=1.0, zorder=2)
        h_ii.append(line)
        l_ii.append(f"{o:.1f}" if (o % 1) else f"{int(o)}")
    ax2.set_xscale("log", base=2)
    ax2.set_xlabel("Density")
    ax2.set_xlim(density_grid.min(), density_grid.max())
    ax2.set_xticks([1, 2, 4, 8, 16, 32, 64])
    ax2.set_xticklabels([1, 2, 4, 8, 16, 32, 64])
    ax2.set_yticks([0.0, 0.5, 1.0])
    ax2.set_ylim(-0.0, 1.0)
    style_axis(ax2)
    ax2.legend(h_ii, l_ii, title="Order", loc="center left",
               bbox_to_anchor=(1.02, 0.5), frameon=False, handlelength=1.2,
               borderpad=0.3, labelspacing=0.25, handletextpad=0.4)

    fig.tight_layout()
    _save(fig, save, save_path)
    plt.show()


# ---------------------------------------------------------------------------
# Two rows of polar small-multiples, multiple von Mises predictive PDFs per
# panel. Row 1: columns = order, curves = density (Reds);
# Row 2: columns = density, curves = order (Purples).
# ---------------------------------------------------------------------------
def plot_polar_pdfs(idata, df, *, save=True,
                    save_path="figures/locust/order_density_polar_pdfs_grid.pdf"):
    """Per-cell posterior predictive density of a heading of a new locust
    under the full model on a 900-point circle (median + 90 % HDI band),
    per order (row 1) and per density (row 2)."""
    from matplotlib.lines import Line2D

    mpl.rcParams.update({
        "font.size": 5, "axes.labelsize": 5, "axes.titlesize": 5,
        "legend.fontsize": 5, "xtick.labelsize": 5, "ytick.labelsize": 5,
        "font.family": "Arial", "svg.fonttype": "none",
        "axes.linewidth": 0.8, "lines.linewidth": 0.5,
        "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    })

    stats = posthoc.polar_pdf_stats(idata, df, hdi_prob=0.90, max_draws=1200,
                                    seed=123,
                                    theta=np.linspace(-np.pi, np.pi, 900, endpoint=False))
    theta = stats["theta"]
    summ = stats["summ"]
    order_levels = stats["order_levels"]
    dens_levels = stats["dens_levels"]
    peak_max = stats["peak_max"]

    EDGE_RADIUS = 1.0
    AMP = 1.0
    OUTER_LW = 0.6
    cmap_density = plt.cm.Reds
    cmap_order = plt.cm.Purples
    cmap_min, cmap_max = 0.45, 0.95

    RMAX = EDGE_RADIUS + AMP * 1.03

    dens_pos = np.linspace(cmap_max, cmap_min, len(dens_levels))
    order_pos = np.linspace(cmap_max, cmap_min, len(order_levels))
    dens_colors = {d: cmap_density(dens_pos[i]) for i, d in enumerate(dens_levels)}
    order_colors = {o: cmap_order(order_pos[i]) for i, o in enumerate(order_levels)}

    def to_r(y):
        return EDGE_RADIUS + AMP * (y / (peak_max + 1e-12))

    def format_polar(ax):
        ax.set_theta_zero_location("E")
        ax.set_theta_direction(1)
        plots.bare_polar(ax, ray=(EDGE_RADIUS, RMAX, "0.80", 0.9),
                          rings=[(EDGE_RADIUS, "0.75", OUTER_LW),
                                 (EDGE_RADIUS + AMP, "0.85", OUTER_LW)])

    n1 = len(order_levels)
    n2 = len(dens_levels)
    ncol = max(n1, n2)
    panel_w = 0.8
    fig_h = 2.0
    fig, axes = plt.subplots(
        2, ncol, figsize=(panel_w * ncol, fig_h), dpi=plots.DEFAULT_DISPLAY_DPI,
        subplot_kw={"projection": "polar"}, squeeze=True,
    )
    axes = np.atleast_2d(axes)
    for j in range(ncol):
        if j >= n1:
            axes[0, j].axis("off")
        if j >= n2:
            axes[1, j].axis("off")

    # Row 1: panels = order; curves = density
    for j, o in enumerate(order_levels[::-1]):
        ax = axes[0, j]
        format_polar(ax)
        ax.set_ylim(0, RMAX)
        for i, d in enumerate(dens_levels):
            col = dens_colors[d]
            res = summ[(float(o), float(d))]
            ax.fill_between(theta, to_r(res["lo"]), to_r(res["hi"]),
                            facecolor=col, edgecolor="none", zorder=1, alpha=0.5)
        for i, d in enumerate(dens_levels):
            col = dens_colors[d]
            res = summ[(float(o), float(d))]
            ax.plot(theta, to_r(res["med"]), color=col, lw=0.5, zorder=3)
        ax.text(0.5, 0.5, f"Order\n{float(o):g}", ha="center", va="center",
                fontsize=5, color="k", transform=ax.transAxes, zorder=10)

    # Row 2: panels = density; curves = order
    for j, d in enumerate(dens_levels[::-1]):
        ax = axes[1, j]
        format_polar(ax)
        ax.set_ylim(0, RMAX)
        for i, o in enumerate(order_levels):
            col = order_colors[o]
            res = summ[(float(o), float(d))]
            ax.fill_between(theta, to_r(res["lo"]), to_r(res["hi"]),
                            facecolor=col, edgecolor="none", zorder=1, alpha=0.5)
        for i, o in enumerate(order_levels):
            col = order_colors[o]
            res = summ[(float(o), float(d))]
            ax.plot(theta, to_r(res["med"]), color=col, lw=0.5, zorder=3)
        ax.text(0.5, 0.5, f"Density\n{float(d):g}", ha="center", va="center",
                fontsize=5, color="k", transform=ax.transAxes, zorder=10)

    dens_handles = [Line2D([0], [0], color=dens_colors[d], lw=1.6) for d in dens_levels]
    dens_labels = [f"{d:g}" for d in dens_levels]
    order_handles = [Line2D([0], [0], color=order_colors[o], lw=1.6) for o in order_levels]
    order_labels = [f"{o:g}" for o in order_levels]

    fig.subplots_adjust(left=0.03, right=0.90, top=0.92, bottom=0.06,
                        wspace=0.22, hspace=-0.15)
    fig.legend(dens_handles, dens_labels, title="Density", loc="center",
               bbox_to_anchor=(0.95, 0.69), frameon=True, handlelength=1.2,
               borderpad=0.3, labelspacing=0.25, handletextpad=0.4)
    fig.legend(order_handles, order_labels, title="Order", loc="center",
               bbox_to_anchor=(0.95, 0.29), frameon=True, handlelength=1.2,
               borderpad=0.3, labelspacing=0.25, handletextpad=0.4)

    _save(fig, save, save_path)
    plt.show()


#: Colour, marker and label of each quantity of ``posthoc.order_effects``.
ORDER_EFFECT_STYLE = {
    "agreement": ("#2f64ad", "o", "between individuals: agreement\nof locusts' mean directions"),
    "concentration": ("#f4a300", "s", "within individuals: concentration\nof each locust's headings"),
}


def plot_observed_resultant_lengths(observed, *, save=True,
                                    save_path="figures/locust/observed_resultant_lengths.pdf"):
    """How consistent each locust's headings are and how closely the locusts'
    mean directions agree, by order (``posthoc.observed_resultant_lengths``)."""
    fig, ax = plt.subplots(figsize=(4.8, 1.9), dpi=plots.DEFAULT_DISPLAY_DPI)
    for column, quantity in (("within", "concentration"), ("between", "agreement")):
        color, marker, label = ORDER_EFFECT_STYLE[quantity]
        ax.plot(observed.index, observed[column], color=color, marker=marker, mfc="none",
                markersize=4, lw=1.0, label=label)
    ax.set(xlabel="Order", ylabel="Mean resultant length", ylim=(0, 1), xlim=(-0.05, 1.05),
           yticks=[0, 0.5, 1], xticks=[0, 0.2, 0.4, 0.6, 0.8, 1])
    style_axis(ax)
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.02, 0.5), fontsize=7)
    fig.tight_layout()
    _save(fig, save, save_path)


def plot_order_effects(effects, observed=None, *, save=True,
                       save_path="figures/locust/order_effects.pdf"):
    """Mean resultant lengths by order (``posthoc.order_effects``) with 90 %
    HDIs, and optionally the observed agreement (open circles)."""
    fig, ax = plt.subplots(figsize=(4.8, 1.9), dpi=plots.DEFAULT_DISPLAY_DPI)
    for quantity, t in effects.groupby("quantity", sort=False):
        color, marker, label = ORDER_EFFECT_STYLE[quantity]
        ax.errorbar(t["order"], t["mean"], yerr=[t["mean"] - t["low"], t["high"] - t["mean"]],
                    color=color, marker=marker, markersize=3.5, lw=1.0, elinewidth=0.8,
                    capsize=2, label=label)
    if observed is not None:
        ax.plot(observed.index, observed.to_numpy(), "o", mfc="none", mec="#3a3a3a", ms=6,
                mew=0.8, label="observed agreement")
    ax.set(xlabel="Order", ylabel="Mean resultant length", ylim=(0, 1), xlim=(-0.05, 1.05),
           yticks=[0, 0.5, 1], xticks=[0, 0.2, 0.4, 0.6, 0.8, 1])
    style_axis(ax)
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.02, 0.5),
              fontsize=7)
    fig.tight_layout()
    _save(fig, save, save_path)


def plot_resultant_length_check(observed, predicted, *, save=True,
                                save_path="figures/locust/resultant_length_check.pdf"):
    """The mean resultant lengths of the data (open circles,
    ``posthoc.observed_resultant_lengths``) against those of headings simulated
    from a model (means and 90 % intervals,
    ``posthoc.simulated_resultant_lengths``): within locusts on the left and
    between locusts on the right. ``predicted`` is one table, or a dictionary
    of titles and tables with one row of panels per model."""
    models = predicted if isinstance(predicted, dict) else {None: predicted}
    fig, axes = plt.subplots(len(models), 2, figsize=(4.8, 0.45 + 1.5 * len(models)), sharex=True,
                             sharey=True, squeeze=False, dpi=plots.DEFAULT_DISPLAY_DPI)
    columns = (("within", "concentration", "Within locusts"),
               ("between", "agreement", "Between locusts"))
    for row, (title, table) in zip(axes, models.items()):
        for ax, (column, quantity, name) in zip(row, columns):
            color, marker, _ = ORDER_EFFECT_STYLE[quantity]
            t = table[table["quantity"] == column]
            ax.errorbar(t["order"], t["mean"], yerr=[t["mean"] - t["low"], t["high"] - t["mean"]],
                        color=color, marker=marker, markersize=3.5, lw=1.0, elinewidth=0.8,
                        capsize=2, label="simulated from the model")
            ax.plot(observed.index, observed[column], "o", mfc="none", mec="#3a3a3a", ms=6,
                    mew=0.8, label="observed")
            ax.set(ylim=(0, 1), xlim=(-0.05, 1.05), yticks=[0, 0.5, 1],
                   xticks=[0, 0.2, 0.4, 0.6, 0.8, 1])
            ax.set_title(name if title is None else f"{title}: {name[0].lower()}{name[1:]}", fontsize=7)
            style_axis(ax)
            ax.legend(frameon=False, loc="lower right", fontsize=6)
        row[0].set_ylabel("Mean resultant length")
    for ax in axes[-1]:
        ax.set_xlabel("Order")
    fig.tight_layout()
    _save(fig, save, save_path)
