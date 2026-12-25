"""Posterior predictive check figures of the bat homing mixture, by treatment
and per tag. Re-exported by :mod:`bat_homing.plots`.
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import seaborn as sns

from unwrap import plots

from .posthoc import (
    format_treatment_name,
    summarize_band,
    format_polar,
)

from .plot_common import DPI, LINE_LW, N_COLS, _save


def draw_data_and_model_bands(ax, angles, data, model, color, *, data_style, model_style):
    """Draw the kernel densities of the observed headings (``data``, dashed
    black line) and of the model's simulated headings (``model``, solid line in
    ``color``) on a polar axis. Each is a (median, low, high) triple of radii at
    ``angles``, drawn as a line with a shaded band."""
    bands = ((data, "black", "--", data_style), (model, color, "-", model_style))
    for layer, ((median, low, high), color, line, style) in enumerate(bands):
        style = {"face": color, "ink": color, **style}
        ax.fill_between(angles, low, high, facecolor=style["face"], edgecolor="none",
                        alpha=style["alpha"], zorder=1 + layer)
        ax.plot(angles, median, color=style["ink"], ls=line, lw=style["lw"], zorder=3 + layer)


def around_circle(angles):
    """Sort ``angles`` from 0 to 2 pi and close the circle.

    Returns the sorted angles with 2 pi added at the end, and the index array
    that puts values computed at ``angles`` in the same order (the first value
    is repeated at the end)."""
    angles = np.mod(angles, 2 * np.pi)
    order = np.argsort(angles)
    return np.append(angles[order], 2 * np.pi), np.append(order, order[0])


def plot_ppc_by_treatment(
    treat_levels, angles, bin_centers, obs_boot, ppc, treatment_label_map=None,
    *, save=True, save_path=None,
):
    """Polar population-level PPC per treatment: bootstrap KDE bands of the
    observed goal-relative headings vs the posterior-predictive KDE bands
    (medians and 90% bands). The histograms of ``obs_boot`` and ``ppc``, at
    ``bin_centers``, are not drawn."""
    ring = 0.55
    k = len(treat_levels)
    fig, axes = plt.subplots(1, k, figsize=(0.95 * k, 1.25), dpi=DPI,
                             subplot_kw={"projection": "polar"}, squeeze=False)
    circle, order = around_circle(angles)
    style = {"alpha": 0.25, "lw": LINE_LW}

    def radii(curves):
        return [ring + density[order] for density in summarize_band(curves["kde"], 0.90)]

    for ax, t, color in zip(axes[0], treat_levels, sns.color_palette("colorblind", k)):
        format_polar(ax, edge_radius=ring, outer_radius=ring + 0.5)
        ax.set_ylim(0, ring + 0.5 * 1.15)
        draw_data_and_model_bands(ax, circle, radii(obs_boot[t]), radii(ppc[t]), color,
                                  data_style=style, model_style=style)
        title = str(t)
        if treatment_label_map is not None:
            title = format_treatment_name(treatment_label_map.get(t, t))
        ax.set_title(title, pad=6)

    fig.legend(handles=[Line2D([0], [0], color="black", ls="--", lw=1.2, label="Data"),
                        Line2D([0], [0], color="black", lw=1.2, label="Model")],
               loc="center", bbox_to_anchor=(0.5, 0.02),
               ncol=3, frameon=True, handlelength=1.6, columnspacing=1.2)
    fig.subplots_adjust(left=0.03, right=0.99, top=0.93, bottom=0.18, wspace=0.22)

    _save(fig, save, save_path)
    return fig


def format_tag_panel(ax, ppc):
    """Set up one bat's polar axis: 0° (the goal) at the top and labelled, a
    line from the ring towards the goal, and rings at zero and half density.
    ``ppc`` is the dict from :func:`bat_homing.ppc.individual_ppc`."""
    ring, radius_max = ppc["EDGE_RADIUS"], ppc["RMAX"]
    plots.bare_polar(ax, ray=(ring, radius_max, "0.85", 0.8),
                     rings=[(ring, "0.80", 0.6), (ring + 0.5 * ppc["AMP"], "0.86", 0.6)])
    ax.set_xticks([0.0])
    ax.set_xticklabels(["0°"])
    ax.tick_params(axis="x", pad=-3, length=0, width=0)
    ax.set_ylim(0, radius_max)
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)


def plot_individual_ppc_grid(ppc, *, save=True, save_path=None):
    """Polar grid (one panel per tag) of each animal's bootstrap KDE bands vs
    its posterior-predictive KDE bands; ``ppc`` is the dict from
    ``posthoc.individual_ppc``."""
    tags, levels = ppc["results"], ppc["treat_levels"]
    colors = dict(zip(levels, sns.color_palette("colorblind", n_colors=len(levels))))

    n_rows = int(np.ceil(len(tags) / N_COLS))
    fig, axes = plt.subplots(n_rows, N_COLS, figsize=(0.86 * N_COLS, 0.86 * n_rows), dpi=DPI,
                             subplot_kw={"projection": "polar"}, squeeze=False)
    axes = axes.ravel()
    for ax in axes[len(tags):]:
        fig.delaxes(ax)

    for ax, tag in zip(axes, tags):
        format_tag_panel(ax, ppc)
        draw_data_and_model_bands(
            ax, ppc["angles"],
            [ppc["to_r"](tag[f"obs_{part}"]) for part in ("med", "lo", "hi")],
            [ppc["to_r"](tag[f"ppc_{part}"]) for part in ("med", "lo", "hi")],
            colors[tag["treat"]],
            data_style={"face": "0.2", "ink": "0.05", "alpha": 0.18, "lw": 0.9},
            model_style={"alpha": 0.28, "lw": 1.0})
        ax.text(0.5, 1.2, f"{tag['tag']}", transform=ax.transAxes, ha="center", va="bottom",
                fontsize=6, fontweight="bold")

    handles = [Line2D([0], [0], color="black", lw=1.6, ls="--", label="Data"),
               Line2D([0], [0], color="black", lw=1.6, ls="-", label="Model")]
    handles += [Line2D([0], [0], color=colors[t], lw=2.0, label=ppc["nice_treat_label"][t])
                for t in levels]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.012),
               ncol=min(6, len(handles)), frameon=True, handlelength=1.6, columnspacing=0.9)
    fig.subplots_adjust(left=0.015, right=0.985, top=0.985, bottom=0.085,
                        wspace=0.25, hspace=0.45)

    _save(fig, save, save_path)
    return fig
