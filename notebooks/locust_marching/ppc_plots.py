"""The posterior predictive check figures."""
import matplotlib as mpl
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from unwrap import plots

from .plot_common import _save, cell_color, style_axis

#: The label of each row of :func:`plot_condition_ppc`.
SUMMARY_LABELS = {
    "within": "Mean resultant length\nwithin individuals",
    "between": "Mean resultant length\nbetween individuals",
    "alignment": "Alignment with\ngroup direction",
}
DATA_COLOR = "#3a3a3a"
#: The model in the legends, whose color in the panels depends on the condition.
MODEL_KEY_COLOR = "0.45"


#: Type sizes of the check figures.
PPC_RC = {"font.family": "Arial", "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
          "xtick.labelsize": 7, "ytick.labelsize": 7, "xtick.major.size": 2.5,
          "ytick.major.size": 2.5}


def condition_colors(orders, densities):
    """The color of each (order, density) condition, as in the grids of trajectories."""
    return {(order, density): cell_color(i, j, len(orders), len(densities))
            for i, order in enumerate(orders) for j, density in enumerate(densities)}


def data_and_model_legend(fig):
    """The key of the check figures, above the panels."""
    fig.legend([Line2D([], [], ls="none", marker="o", mfc="white", mec=DATA_COLOR, ms=4.5),
                Line2D([], [], lw=0.9, marker="o", color=MODEL_KEY_COLOR, ms=3.5)],
               ["Data", "Model"], loc="upper center", ncol=2,
               frameon=False, fontsize=7)


@mpl.rc_context(PPC_RC)
def plot_condition_ppc(check, *, save=True,
                       save_path="figures/locust/order_density_condition_ppc.pdf"):
    """Summaries of each condition against order, one column per density.

    Rows: the mean resultant length within animals, the mean resultant length
    between animals, and the alignment with the direction of the group
    (``check``, from ``posthoc.condition_ppc``). Open markers are the data, and filled
    markers, in the color of the condition, the mean and 90% HDI of experiments
    simulated with animals drawn from the population."""
    densities, orders = (np.sort(check[name].unique()) for name in ("density", "order"))
    colors = condition_colors(orders, densities)
    fig, axes = plt.subplots(3, len(densities), figsize=(7.4, 4.1), sharex=True, sharey="row",
                             dpi=plots.DEFAULT_DISPLAY_DPI)
    for (summary, label), row in zip(SUMMARY_LABELS.items(), axes, strict=True):
        for density, ax in zip(densities, row, strict=True):
            t = check[(check["summary"] == summary) & (check["density"] == density)]
            for c in t.itertuples():
                ax.errorbar(c.order + 0.025, c.mean, yerr=[[c.mean - c.low], [c.high - c.mean]],
                            color=colors[c.order, density], marker="o", ls="none",
                            markersize=3, elinewidth=0.9, capsize=2)
            ax.plot(t["order"] - 0.025, t["observed"], "o", mfc="white", mec=DATA_COLOR,
                    ms=4, mew=0.9)
            ax.set(xlim=(-0.09, 1.09), xticks=[0, 0.5, 1])
            ax.set_xticklabels(["0", "0.5", "1"])
            if summary == "alignment":
                ax.set(ylim=(-0.5, 1), yticks=[-0.5, 0, 0.5, 1])
                ax.axhline(0, color="0.6", lw=0.6, ls="--", zorder=0)
                ax.set_xlabel("Order")
            else:
                ax.set(ylim=(0, 1), yticks=[0, 0.5, 1])
            style_axis(ax)
            if summary == "within":
                ax.set_title(f"Density {density:g}", fontsize=8)
        row[0].set_ylabel(label)
    fig.align_ylabels()
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    data_and_model_legend(fig)
    _save(fig, save, save_path)


@mpl.rc_context(PPC_RC)
def plot_individual_ppc(idata, df, *, save=True,
                        save_path="figures/locust/order_density_individual_cell_ppc.pdf"):
    """Alignment of each animal, one panel per condition.

    Open markers are the data and bars, in the color of the condition, the 90% HDI of
    simulated headings of the same animal (``posthoc.individual_ppc``). The animals of a condition are sorted
    by their observed alignment."""
    from . import posthoc

    check = posthoc.individual_ppc(df, idata)
    densities, orders = (np.sort(check[name].unique()) for name in ("density", "order"))
    colors = condition_colors(orders, densities)
    fig, axes = plt.subplots(len(densities), len(orders), figsize=(7.4, 6.6), sharey=True,
                             squeeze=False, dpi=plots.DEFAULT_DISPLAY_DPI)
    for density, row in zip(densities, axes, strict=True):
        for order, ax in zip(orders, row, strict=True):
            t = check[(check["density"] == density) & (check["order"] == order)]
            t = t.sort_values("observed")
            x = np.arange(len(t))
            ax.vlines(x, t["low"], t["high"], color=colors[order, density], lw=1.4, alpha=0.7, zorder=1)
            ax.plot(x, t["observed"], "o", mfc="white", mec=DATA_COLOR, ms=2.8, mew=0.7, zorder=2)
            ax.axhline(0, color="0.6", lw=0.6, ls="--", zorder=0)
            ax.set(ylim=(-1.05, 1.05), yticks=[-1, 0, 1], xticks=[], xlim=(-1, max(len(t), 2)))
            style_axis(ax)
            if density == densities[0]:
                ax.set_title(f"Order {order:g}", fontsize=8)
        row[0].set_ylabel(f"Density {density:g}")
    fig.supylabel("Alignment with group direction", fontsize=8, x=0.012)
    fig.supxlabel("Individuals, sorted by alignment", fontsize=8, y=0.012)
    fig.tight_layout(rect=(0.01, 0.01, 1, 0.97))
    fig.legend([Line2D([], [], ls="none", marker="o", mfc="white", mec=DATA_COLOR, ms=4, mew=0.7),
                Line2D([], [], color=MODEL_KEY_COLOR, alpha=0.7, lw=2)],
               ["Data", "Model"], loc="upper center", ncol=2,
               frameon=False, fontsize=7)
    _save(fig, save, save_path)
