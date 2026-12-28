"""The order effects, the predicted alignment and the predicted headings."""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

from unwrap import plots

from . import posthoc
from .plot_common import _save, style_axis


# ---------------------------------------------------------------------------
# Full model: two-panel population-level predictive alignment. Panel i: vs
# Order colored by Density; Panel ii: vs Density colored by Order. 90% HDI,
# grid of 50.
# ---------------------------------------------------------------------------
def plot_alignment(idata, df, *, save=True,
                   save_path="figures/locust/order_density_alignment.pdf"):
    """Population-level posterior predictive alignment under the full model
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
# Predictive densities on the circle, between (a) and within individuals (b).
# Each has two rows of small multiples. Row 1: columns = order, curves =
# density (Reds). Row 2: columns = density, curves = order (Purples).
# ---------------------------------------------------------------------------
POLAR_LEVELS = (("a", "between", "Between individuals"), ("b", "within", "Within individuals"))


def plot_polar_pdfs(idata, df, *, save=True,
                    save_path="figures/locust/order_density_polar_pdfs_grid.pdf"):
    """Predictive densities of the full model on the circle (median and 90 %
    HDI band), per order and per density: of the individuals' mean directions
    (a), and of the headings of an individual whose mean direction is the
    population's (b). Both use the same radial scale."""
    from matplotlib.lines import Line2D

    mpl.rcParams.update({
        "font.size": 5, "axes.labelsize": 5, "axes.titlesize": 5,
        "legend.fontsize": 5, "xtick.labelsize": 5, "ytick.labelsize": 5,
        "font.family": "Arial", "svg.fonttype": "none",
        "axes.linewidth": 0.8, "lines.linewidth": 0.5,
        "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    })

    stats = posthoc.polar_pdf_stats(idata, df, hdi_prob=0.90, max_draws=1200, seed=123)
    theta = np.append(stats["theta"], np.pi)  # close the curves
    order_levels = stats["order_levels"]
    dens_levels = stats["dens_levels"]

    EDGE_RADIUS, AMP, OUTER_LW = 1.0, 1.0, 0.6
    RMAX = EDGE_RADIUS + AMP * 1.03
    shades = np.linspace(0.95, 0.45, max(len(order_levels), len(dens_levels)))
    dens_colors = {d: plt.cm.Reds(shades[i]) for i, d in enumerate(dens_levels)}
    order_colors = {o: plt.cm.Purples(shades[i]) for i, o in enumerate(order_levels)}

    def to_r(y):
        return EDGE_RADIUS + AMP * np.append(y, y[0]) / stats["peak_max"]

    def draw_cell(ax, label, curves):
        """One circle with a curve for each (color, summary) of ``curves``."""
        ax.set_theta_zero_location("E")
        ax.set_theta_direction(1)
        plots.bare_polar(ax, ray=(EDGE_RADIUS, RMAX, "0.80", 0.9),
                         rings=[(EDGE_RADIUS, "0.75", OUTER_LW),
                                (EDGE_RADIUS + AMP, "0.85", OUTER_LW)])
        ax.set_ylim(0, RMAX)
        for color, res in curves:
            ax.fill_between(theta, to_r(res["lo"]), to_r(res["hi"]), facecolor=color,
                            edgecolor="none", zorder=1, alpha=0.5)
            ax.plot(theta, to_r(res["med"]), color=color, lw=0.5, zorder=3)
        ax.text(0.5, 0.5, label, ha="center", va="center", fontsize=5, color="k",
                transform=ax.transAxes, zorder=10)

    # Positions in inches from the top left of the page.
    size, step, row_step, head = 0.68, 0.8, 0.8, 0.24
    level_step = head + 2 * row_step + 0.06
    ncol = max(len(order_levels), len(dens_levels))
    fig_w, fig_h = step * ncol + 0.42, level_step * len(POLAR_LEVELS)
    fig = plt.figure(figsize=(fig_w, fig_h), dpi=plots.DEFAULT_DISPLAY_DPI)

    for k, (letter, level, title) in enumerate(POLAR_LEVELS):
        top = k * level_step
        summ = stats["summ"][level]
        fig.text(0.0, 1 - top / fig_h, f"{letter}.", fontsize=8, fontweight="bold", va="top")
        fig.text(step * ncol / 2 / fig_w, 1 - (top + 0.02) / fig_h, title, fontsize=6.5,
                 fontweight="bold", ha="center", va="top")
        rows = (
            [(f"Order\n{o:g}", [(dens_colors[d], summ[(float(o), float(d))]) for d in dens_levels])
             for o in order_levels[::-1]],
            [(f"Density\n{d:g}", [(order_colors[o], summ[(float(o), float(d))]) for o in order_levels])
             for d in dens_levels[::-1]])
        for i, row in enumerate(rows):
            y = top + head + i * row_step
            for j, (label, curves) in enumerate(row):
                ax = fig.add_axes([(j * step + 0.04) / fig_w, 1 - (y + size) / fig_h,
                                   size / fig_w, size / fig_h], projection="polar")
                draw_cell(ax, label, curves)
            name, colors = (("Density", dens_colors), ("Order", order_colors))[i]
            fig.legend([Line2D([0], [0], color=c, lw=1.6) for c in colors.values()],
                       [f"{v:g}" for v in colors], title=name, loc="center left",
                       bbox_to_anchor=((step * ncol + 0.02) / fig_w, 1 - (y + size / 2) / fig_h),
                       frameon=False, handlelength=1.2, borderpad=0, labelspacing=0.25,
                       handletextpad=0.4)

    _save(fig, save, save_path)
    plt.show()


#: Colour, marker and label of each quantity of ``posthoc.order_effects``.
ORDER_EFFECT_STYLE = {
    "between": ("#54278f", "o", "between individuals: concentration\nof mean directions"),
    "within": ("#9e9ac8", "s", "within individuals: concentration\nof headings"),
}


def plot_observed_resultant_lengths(observed, *, save=True,
                                    save_path="figures/locust/observed_resultant_lengths.pdf"):
    """How consistent each locust's headings are and how closely the locusts'
    mean directions agree, by order (``posthoc.observed_resultant_lengths``)."""
    fig, ax = plt.subplots(figsize=(4.8, 1.9), dpi=plots.DEFAULT_DISPLAY_DPI)
    for quantity in ("within", "between"):
        color, marker, label = ORDER_EFFECT_STYLE[quantity]
        ax.plot(observed.index, observed[quantity], color=color, marker=marker, mfc="none",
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
    HDIs. ``observed`` adds the values in the data
    (``posthoc.observed_resultant_lengths``) as open markers in the same colours."""
    fig, ax = plt.subplots(figsize=(4.8, 1.9), dpi=plots.DEFAULT_DISPLAY_DPI)
    for quantity, t in effects.groupby("quantity", sort=False):
        color, marker, label = ORDER_EFFECT_STYLE[quantity]
        ax.errorbar(t["order"], t["mean"], yerr=[t["mean"] - t["low"], t["high"] - t["mean"]],
                    color=color, marker=marker, markersize=3.5, lw=1.0, elinewidth=0.8,
                    capsize=2, label=label)
        if observed is not None:
            ax.plot(observed.index, observed[quantity], marker, mfc="none", mec=color, ms=6,
                    mew=0.8)
    if observed is not None:
        ax.plot([], [], "o", mfc="none", mec="#3a3a3a", ms=6, mew=0.8,
                label="Data")
    ax.set(xlabel="Order", ylabel="Mean resultant length", ylim=(0, 1), xlim=(-0.05, 1.05),
           yticks=[0, 0.5, 1], xticks=[0, 0.2, 0.4, 0.6, 0.8, 1])
    style_axis(ax)
    handles, labels = ax.get_legend_handles_labels()
    by_label = dict(zip(labels, handles, strict=True))
    order = [ORDER_EFFECT_STYLE[q][2] for q in ("within", "between")]
    order = [x for x in order if x in by_label] + [x for x in labels if x not in order]
    ax.legend([by_label[x] for x in order], order, frameon=False, loc="center left",
              bbox_to_anchor=(1.02, 0.5), fontsize=7)
    fig.tight_layout()
    _save(fig, save, save_path)


def plot_model_comparison(table, *, save=True,
                          save_path="figures/locust/model_comparison.pdf"):
    """ELPD of each set of predictors minus that of the best one, with its
    standard error (``posthoc.direction_agreement_comparison``). Purple circles are
    models with order, gray squares models without it."""
    fig, ax = plt.subplots(figsize=(3.6, 1.9), dpi=plots.DEFAULT_DISPLAY_DPI)
    rows = table.sort_values("delta")
    for y, row in enumerate(rows.itertuples()):
        color, marker = ("#54278f", "o") if "Order" in row.model else ("#808080", "s")
        ax.errorbar(row.delta, y, xerr=row.se_delta, color=color, marker=marker,
                    markersize=4.5, elinewidth=1.0, capsize=2.5)
    ax.axvline(0, color="#3a3a3a", lw=0.8, ls=(0, (4, 3)), zorder=0)
    ax.set(xlabel="ELPD difference from the best model", ylim=(-0.5, len(rows) - 0.5))
    ax.set_yticks(range(len(rows)), rows["model"])
    style_axis(ax)
    fig.tight_layout()
    _save(fig, save, save_path)
