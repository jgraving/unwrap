"""Posterior predictive check figures of the bat homing mixture, by treatment
and per bat. Re-exported by :mod:`bat_homing.plots`.
"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from unwrap import plots

from .plot_common import INK, PALETTE, _save

SIMULATED_LABEL = "Simulated from the model (90% HDI)"
TREATMENT_LABELS = ("Control", "Eye cover", "+ Magnet", "+ Anosmia")


def draw_check(ax, angles, check, color, scale, lw):
    """Ring plot of one check: the observed density as a dark line, the simulated ones as
    a colored line and band, and a line toward the goal at 0°."""
    plots.ring_axes(ax, labels=None)
    ax.plot([0, 0], [plots.RING_BASE, plots.RING_RIM], color="#c8c8c8", lw=0.6, zorder=0)
    plots.ring_density(ax, angles, check["median"], check["lower"], check["upper"],
                       color=color, scale=scale, lw=lw, alpha=0.3)
    plots.ring_density(ax, angles, check["observed"], color=INK, scale=scale,
                       lw=0.7 * lw, fill=False, zorder=4)


def check_legend(fig, y):
    """The legend of :func:`draw_check` at the height ``y`` of the figure."""
    handles = [Line2D([], [], color=INK, lw=1),
               (Line2D([], [], color="0.45", lw=6, alpha=0.3), Line2D([], [], color="0.45", lw=1))]
    fig.legend(handles, ["Data", SIMULATED_LABEL], loc="lower center", ncol=2, frameon=False,
               fontsize=7, bbox_to_anchor=(0.5, y))


def density_scale(checks):
    """The scale at which the highest density of ``checks`` stays below the outer circle."""
    return 0.9 / max(max(c["upper"].max(), c["observed"].max()) for c in checks)


def plot_population_ppc(check, *, save=True, save_path=None):
    """One ring plot per treatment of :func:`bat_homing.ppc.population_ppc`."""
    treatments = check["treatments"]
    fig, axes = plt.subplots(1, len(treatments), figsize=(7.2, 2.3),
                             dpi=plots.DEFAULT_DISPLAY_DPI, subplot_kw={"projection": "polar"})
    scale = density_scale(treatments)
    for ax, treatment, label, color in zip(axes, treatments, TREATMENT_LABELS, PALETTE):
        draw_check(ax, check["angles"], treatment, color, scale, lw=1.4)
        ax.set_title(f"{label}\n{treatment['n']} bats", color=color, fontsize=8, pad=2)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.84, bottom=0.11, wspace=0.05)
    check_legend(fig, 0.0)
    _save(fig, save, save_path)
    return fig


def plot_individual_ppc(check, *, save=True, save_path=None):
    """One ring plot per bat of :func:`bat_homing.ppc.individual_ppc`, with the bats of
    each treatment together. Each panel has its own scale, because the densities of the
    bats have peaks of very different heights."""
    columns, cell, margin, gap, legend, edge = 10, 0.63, 1.0, 0.14, 0.3, 0.1   # inches
    individuals = check["individuals"]
    blocks = [[c for c in individuals if c["treatment"] == t]
              for t in range(len(TREATMENT_LABELS))]
    rows = [int(np.ceil(len(block) / columns)) for block in blocks]
    width = margin + columns * cell + edge
    height = sum(rows) * cell + gap * (len(rows) - 1) + legend + 2 * edge
    fig = plt.figure(figsize=(width, height), dpi=plots.DEFAULT_DISPLAY_DPI)
    top = height - edge
    for block, label, color, n_rows in zip(blocks, TREATMENT_LABELS, PALETTE, rows):
        fig.text(edge / width, (top - cell / 2) / height, label, color=color, fontsize=8, va="center")
        for k, individual in enumerate(block):
            row, column = divmod(k, columns)
            ax = fig.add_axes([(margin + column * cell) / width,
                               (top - (row + 1) * cell) / height,
                               cell / width, cell / height], projection="polar")
            draw_check(ax, check["angles"], individual, color,
                       density_scale([individual]), lw=0.9)
        top -= n_rows * cell + gap
    check_legend(fig, edge / height)
    _save(fig, save, save_path)
    return fig
