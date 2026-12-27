"""Figure of the posterior predictive check of each locust."""
import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import numpy as np

from unwrap import plots

from . import posthoc
from .plot_common import BIMODAL, OBSERVED, _save

SIMULATED_LABEL = "Simulated from the model (90% HDI)"


def plot_individual_ppc(trace, df, *, color=BIMODAL, save=True,
                        save_path="figures/locust/locust_directional_individual_ppc.pdf"):
    """One ring plot per locust, from the most to the fewest headings.

    Dots are the observed headings, the dark line their kernel density, and the colored
    line and band the median and 90% HDI of the densities of simulated headings of the
    same locust. Each panel has its own scale, because a locust with few or concentrated
    headings has a high peak."""
    check = posthoc.individual_ppc(trace, df)
    angles = check["angles"]
    order = sorted(range(len(check["headings"])),
                   key=lambda i: -len(check["headings"][i]))
    columns = 9
    rows = int(np.ceil(len(order) / columns))
    fig, axes = plt.subplots(rows, columns, subplot_kw={"projection": "polar"},
                             figsize=(7.2, 0.82 * rows + 0.3),
                             dpi=plots.DEFAULT_DISPLAY_DPI)
    for ax in axes.flat[len(order):]:
        ax.set_visible(False)
    for ax, i in zip(axes.flat, order):
        plots.ring_axes(ax, zero="E", clockwise=False, labels=None)
        ax.plot([0, 0], [plots.RING_BASE, plots.RING_RIM], color="#c8c8c8", lw=0.6, zorder=0)
        scale = 0.9 / max(check["upper"][i].max(), check["observed"][i].max())
        plots.ring_density(ax, angles, check["median"][i], check["lower"][i],
                           check["upper"][i], color=color, scale=scale, lw=0.9, alpha=0.3)
        plots.ring_density(ax, angles, check["observed"][i], color=OBSERVED,
                           scale=scale, lw=0.8, fill=False, zorder=4)
        plots.ring_points(ax, check["headings"][i], color=OBSERVED, s=3, linewidths=0,
                          alpha=0.5)
    handles = [mlines.Line2D([], [], color=OBSERVED, lw=1, marker="o", ms=2.5),
               (mlines.Line2D([], [], color=color, lw=6, alpha=0.3),
                mlines.Line2D([], [], color=color, lw=1))]
    fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.05, wspace=0.05, hspace=0.05)
    fig.legend(handles, ["Data", SIMULATED_LABEL], loc="lower center", ncol=2,
               frameon=False, fontsize=7)
    _save(fig, save, save_path)
