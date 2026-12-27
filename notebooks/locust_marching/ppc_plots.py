"""The posterior predictive check figures."""
import matplotlib as mpl
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from unwrap import plots

from .plot_common import _save, style_axis
from .result_plots import ORDER_EFFECT_STYLE

#: Color and marker of each row of :func:`plot_condition_ppc`, and its label.
SUMMARY_STYLE = {
    "within": (*ORDER_EFFECT_STYLE["within"][:2], "Mean resultant length\nwithin locusts"),
    "between": (*ORDER_EFFECT_STYLE["between"][:2], "Mean resultant length\nbetween locusts"),
    "alignment": ("#3a3a3a", "D", "Alignment with\nthe group"),
}


#: Type sizes of the check figures.
PPC_RC = {"font.family": "Arial", "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
          "xtick.labelsize": 7, "ytick.labelsize": 7, "xtick.major.size": 2.5,
          "ytick.major.size": 2.5}


def data_and_model_legend(fig):
    """The key of the check figures, above the panels."""
    fig.legend([Line2D([], [], ls="none", marker="o", mfc="white", mec="#3a3a3a", ms=4.5),
                Line2D([], [], lw=0.9, marker="o", color="#3a3a3a", ms=3.5)],
               ["Data", "Simulated from the model (90% HDI)"], loc="upper center", ncol=2,
               frameon=False, fontsize=7)


@mpl.rc_context(PPC_RC)
def plot_condition_ppc(check, *, save=True,
                       save_path="figures/locust/order_density_condition_ppc.pdf"):
    """Summaries of each condition against order, one column per density.

    Rows: the mean resultant length within animals, the mean resultant length
    between animals, and the alignment with the group (``check``, from
    ``posthoc.condition_ppc``). Open markers are the data, and filled markers the
    mean and 90% HDI of experiments simulated with new animals."""
    densities = np.sort(check["density"].unique())
    fig, axes = plt.subplots(3, len(densities), figsize=(7.4, 4.1), sharex=True, sharey="row",
                             dpi=plots.DEFAULT_DISPLAY_DPI)
    for (summary, (color, marker, label)), row in zip(SUMMARY_STYLE.items(), axes, strict=True):
        for density, ax in zip(densities, row, strict=True):
            t = check[(check["summary"] == summary) & (check["density"] == density)]
            ax.errorbar(t["order"] + 0.025, t["mean"],
                        yerr=[t["mean"] - t["low"], t["high"] - t["mean"]], color=color,
                        marker=marker, ls="none", markersize=3, elinewidth=0.9, capsize=2)
            ax.plot(t["order"] - 0.025, t["observed"], marker, mfc="white", mec=color,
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

    Open markers are the data and bars the 90% HDI of simulated headings of the
    same animal (``posthoc.individual_ppc``). The animals of a condition are sorted
    by their observed alignment."""
    from . import posthoc

    check = posthoc.individual_ppc(df, idata)
    densities, orders = (np.sort(check[name].unique()) for name in ("density", "order"))
    fig, axes = plt.subplots(len(densities), len(orders), figsize=(7.4, 6.6), sharey=True,
                             squeeze=False, dpi=plots.DEFAULT_DISPLAY_DPI)
    for density, row in zip(densities, axes, strict=True):
        for order, ax in zip(orders, row, strict=True):
            t = check[(check["density"] == density) & (check["order"] == order)]
            t = t.sort_values("observed")
            x = np.arange(len(t))
            ax.vlines(x, t["low"], t["high"], color="#2f64ad", lw=1.4, alpha=0.55, zorder=1)
            ax.plot(x, t["observed"], "o", mfc="white", mec="#3a3a3a", ms=2.8, mew=0.7, zorder=2)
            ax.axhline(0, color="0.6", lw=0.6, ls="--", zorder=0)
            ax.set(ylim=(-1.05, 1.05), yticks=[-1, 0, 1], xticks=[], xlim=(-1, max(len(t), 2)))
            style_axis(ax)
            if density == densities[0]:
                ax.set_title(f"Order {order:g}", fontsize=8)
        row[0].set_ylabel(f"Density {density:g}")
    fig.supylabel("Alignment with the group", fontsize=8, x=0.012)
    fig.supxlabel("Locusts, sorted by their observed alignment", fontsize=8, y=0.012)
    fig.tight_layout(rect=(0.01, 0.01, 1, 0.97))
    fig.legend([Line2D([], [], ls="none", marker="o", mfc="white", mec="#3a3a3a", ms=4, mew=0.7),
                Line2D([], [], color="#2f64ad", alpha=0.55, lw=2)],
               ["Data", "Simulated from the model (90% HDI)"], loc="upper center", ncol=2,
               frameon=False, fontsize=7)
    _save(fig, save, save_path)
