"""Figures of the periwinkle rotation example.

Axes-level panels (:func:`plot_mean_direction`, :func:`plot_bias`,
:func:`plot_elpd_diff`) are shared by the notebook's figures and by
:func:`multipanel`, the published supplement figure: (a) original and
(b) rotated fitted mean directions, (c) residual bias and (d) ELPD
difference from the best model in each frame.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.gridspec import GridSpec
from matplotlib.legend_handler import HandlerBase
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from unwrap import plots
from unwrap.circular import wrap_pi
from unwrap.intervals import circular_band
from unwrap.plots import plot_wrapped_band, save_by_path

from periwinkle_rotation import data, models, posthoc

REPO = Path(__file__).resolve().parents[2]
FIG_DIR = REPO / "figures" / "periwinkles"
#: One colour per model (Seaborn's "deep" palette) and black observations, as
#: in the published figure: the models here are compared with each other, so
#: the house colours by role (AGENTS.md, Figure style) do not apply.
COLORS = {"vm_identity": "#4c72b0", "vm_tan2": "#dd8452", "gaussian": "#55a868"}
INK = "#3a3a3a"
HDI_PROB = 0.90
BAND_ALPHA = 0.35
RC = {"font.size": 7, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
      "ytick.major.width": 0.6, "xtick.direction": "out", "ytick.direction": "out",
      "axes.spines.top": False, "axes.spines.right": False}
FRAME_TITLES = {"original": "Original", "rotated": "Rotated"}
#: The same on the example page, where "original" is spelled out.
PAGE_TITLES = {"original": "Recorded headings", "rotated": "Rotated headings"}
#: Top of the density scale, shared by the three models (1 = uniform).
DENSITY_MAX = 4


def set_style():
    """Arial, thin axes, outward ticks, no top or right spines."""
    plots.set_style(FIG_DIR, extra_rc=RC)


def save(fig, save_path, **kw):
    """Save into ``figures/periwinkles`` (repo-relative path)."""
    save_by_path(fig, FIG_DIR, save_path, **kw)


def style_radian_axis(ax):
    ax.set_ylim(-np.pi, np.pi)
    ax.set_yticks([-np.pi, 0, np.pi])
    ax.set_yticklabels(["\u2212\u03c0", "0", "\u03c0"])


def not_converged_label(g):
    return f"did not converge\n(R-hat {g['rhat']:.2f}, bulk ESS {g['ess']:.0f})"


def plot_mean_direction(ax, frame, name, idata, df, gate=None, n_grid=400):
    """Observed headings and the 90% HDI of the fitted mean direction
    against distance, shown in the original frame (the rotated fits are
    rotated back by pi/2), so panels of the two frames are comparable."""
    dist, x = posthoc.distance_grid(df, n_grid)
    center, lo, hi = circular_band(posthoc.mean_direction_draws(frame, name, idata, x), HDI_PROB)
    plot_wrapped_band(ax, dist, center, lo, hi, lower=-np.pi, degrees=False,
                      color=COLORS[name], alpha=BAND_ALPHA, lw=1.5)
    ax.scatter(df["distance"], wrap_pi(df["direction_unshifted"]), s=6, color="k",
               lw=0, zorder=3)
    ax.set_xlim(dist.min(), dist.max())
    style_radian_axis(ax)
    if gate is not None and not posthoc.converged(gate, frame, name):
        ax.text(0.5, 0.04, not_converged_label(gate[(frame, name)]), transform=ax.transAxes,
                ha="center", va="bottom", fontsize=6, color=INK, zorder=5,
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=1.5))


def label_models(ax, frame, gate):
    labels = [models.LABELS[n] + ("\nnot converged" if gate is not None
                                  and not posthoc.converged(gate, frame, n) else "")
              for n in models.MODELS]
    ax.set_xticks(range(len(models.MODELS)))
    ax.set_xticklabels(labels, fontsize=6)
    ax.set_xlim(-0.5, len(models.MODELS) - 0.5)


def plot_bias(ax, frame, by_model, df, gate=None):
    """Violins of the per-draw residual bias of each model in ``frame``."""
    for i, name in enumerate(models.MODELS):
        bias = posthoc.residual_bias(frame, name, by_model[name][1], df)
        nc = gate is not None and not posthoc.converged(gate, frame, name)
        parts = ax.violinplot(bias, positions=[i], widths=0.8, showextrema=False)
        for body in parts["bodies"]:
            body.set_facecolor(COLORS[name])
            body.set_edgecolor("k")
            body.set_linewidth(0.8)
            body.set_alpha(0.3 if nc else 1.0)
    ax.axhline(0, ls="--", lw=0.8, color="k")
    label_models(ax, frame, gate)
    ax.set_title(FRAME_TITLES[frame], fontsize=8, weight="bold")


def plot_elpd_diff(ax, frame, by_model, gate=None):
    """Each model's PSIS-LOO ELPD minus the best converged model's in
    ``frame``, with the standard error of the paired difference. Returns
    the lowest and highest ends of the error bars (see :func:`elpd_ylim`)."""
    diffs, _ = posthoc.elpd_diff_vs_best(by_model, frame, gate)
    ax.axhline(0, ls="--", lw=0.8, color="k")
    for i, name in enumerate(models.MODELS):
        d, se = diffs[name]
        nc = gate is not None and not posthoc.converged(gate, frame, name)
        ax.errorbar(i, d, yerr=se, fmt="o", color=COLORS[name], elinewidth=1.2, capsize=3,
                    markersize=4, zorder=3, alpha=0.3 if nc else 1.0,
                    markerfacecolor="none" if nc else COLORS[name])
    label_models(ax, frame, gate)
    ax.set_title(FRAME_TITLES[frame], fontsize=8, weight="bold")
    return (min(d - se for d, se in diffs.values()), max(d + se for d, se in diffs.values()))


def elpd_ylim(axes, extents):
    """One y range for ELPD panels that share an axis: every error bar
    inside, zero near the top."""
    lo = min(e[0] for e in extents)
    hi = max(max(e[1] for e in extents), 0.0)
    pad = 0.1 * max(abs(lo), 1.0)
    for ax in axes:
        ax.set_ylim(lo - pad, hi + max(5.0, pad))


class LineOnBandHandler(HandlerBase):
    """Legend key: the band colour with the centre line on top."""

    def create_artists(self, legend, handle, xdescent, ydescent, width, height,
                       fontsize, trans):
        color = handle.get_color()
        rect = Rectangle((xdescent, ydescent), width, height, transform=trans,
                         facecolor=color, edgecolor="none", alpha=BAND_ALPHA)
        y = ydescent + height / 2
        return [rect, Line2D([xdescent, xdescent + width], [y, y], transform=trans,
                             color=color, lw=1.5)]


def model_legend(fig, **kw):
    handles = [Line2D([], [], color=COLORS[n]) for n in models.MODELS]
    return fig.legend(handles, [models.LABELS[n] for n in models.MODELS],
                      handler_map={Line2D: LineOnBandHandler()}, fontsize=6.5, **kw)


def style_degree_axis(ax):
    ax.set_ylim(-180, 180)
    ax.set_yticks([-180, -90, 0, 90, 180])
    ax.set_yticklabels(["\u2212180°", "\u221290°", "0°", "90°", "180°"])


def headings_figure(df):
    """The recorded and the rotated headings against distance."""
    fig, axes = plt.subplots(1, 2, figsize=(5.6, 2.5), sharey=True)
    for ax, (frame, column) in zip(axes, data.FRAMES.items()):
        ax.scatter(df["distance"], np.degrees(df[column]), s=14, facecolor="white",
                   edgecolor=INK, lw=0.8, clip_on=False, zorder=3)
        style_degree_axis(ax)
        ax.set_xlim(0, 125)
        ax.set_title(PAGE_TITLES[frame], fontsize=8)
        ax.set_xlabel("Distance (cm)")
    axes[0].set_ylabel("Heading")
    fig.tight_layout()
    return fig


def predictive_density_figure(by_frame, name, df, gate=None):
    """Posterior predictive density of a new heading against distance, from
    the recorded and the rotated headings, with the mean direction (90% HDI)
    and the observed headings. Rotated fits are drawn rotated back."""
    distances = np.linspace(df["distance"].min(), df["distance"].max(), 90)
    directions = np.radians(np.linspace(-180, 180, 145))
    cmap = LinearSegmentedColormap.from_list("density", ["white", COLORS[name]])
    fig, axes = plt.subplots(1, 2, figsize=(6.0, 2.7), sharey=True, layout="constrained")
    for ax, frame in zip(axes, data.FRAMES):
        idata = by_frame[frame][1]
        density = posthoc.predictive_density(
            frame, name, idata, distances, directions)
        image = ax.pcolormesh(distances, np.degrees(directions), 2 * np.pi * density, cmap=cmap,
                              vmin=0, vmax=DENSITY_MAX, shading="gouraud", rasterized=True)
        center, low, high = circular_band(
            posthoc.mean_direction_draws(frame, name, idata, np.log1p(distances)), HDI_PROB)
        for edge in (low, high):
            plot_wrapped_band(ax, distances, edge, color=INK, lw=0.7, ls="--")
        plot_wrapped_band(ax, distances, center, color=INK, lw=1.4)
        points = ax.scatter(df["distance"], np.degrees(df["direction_unshifted"]), s=14,
                            facecolor="white", edgecolor=INK, lw=0.8, clip_on=False, zorder=3)
        style_degree_axis(ax)
        ax.set_xlim(0, 125)
        ax.set_title(f"Fitted to the {PAGE_TITLES[frame].lower()}", fontsize=8)
        ax.set_xlabel("Distance (cm)")
        if gate is not None and not posthoc.converged(gate, frame, name):
            ax.text(0.98, 0.04, not_converged_label(gate[(frame, name)]),
                    transform=ax.transAxes, ha="right", va="bottom", fontsize=6.5, color=INK)
    axes[0].set_ylabel("Heading")
    bar = fig.colorbar(image, ax=axes, ticks=[0, 1, 2, 3, 4], extend="max", pad=0.02)
    bar.set_label("Density relative to\nuniform headings", fontsize=7)
    bar.outline.set_linewidth(0.6)
    fig.legend([points, Line2D([], [], color=INK, lw=1.4)], ["Data", "Model"],
               loc="outside lower center", ncols=2, frameon=False, fontsize=8)
    return fig


def bias_figure(fits, df, gate=None):
    fig, axes = plt.subplots(1, 2, figsize=(5.0, 2.6), sharey=True)
    for ax, frame in zip(axes, data.FRAMES):
        plot_bias(ax, frame, fits[frame], df, gate)
    for ax, frame in zip(axes, data.FRAMES):
        ax.set_title(PAGE_TITLES[frame], fontsize=8)
    axes[0].set_ylabel("Mean residual (rad)", fontsize=7)
    fig.tight_layout()
    return fig


def elpd_figure(fits, gate=None):
    fig, axes = plt.subplots(1, 2, figsize=(5.0, 2.6), sharey=True)
    elpd_ylim(axes, [plot_elpd_diff(ax, frame, fits[frame], gate)
                     for ax, frame in zip(axes, data.FRAMES)])
    for ax, frame in zip(axes, data.FRAMES):
        ax.set_title(PAGE_TITLES[frame], fontsize=8)
    axes[0].set_ylabel("ELPD difference", fontsize=7)
    fig.tight_layout()
    return fig


def multipanel(fits, df, gate=None):
    """The published supplement figure (panels a-d), transparent background."""
    fig = plt.figure(figsize=(8.2, 5.8))
    fig.patch.set_alpha(0)
    outer = GridSpec(2, 1, figure=fig, height_ratios=[1.70, 1.30], hspace=0.55,
                     left=0.07, right=0.86, bottom=0.12, top=0.95)
    top = outer[0].subgridspec(2, 3, hspace=0.5, wspace=0.12)
    bot = outer[1].subgridspec(1, 5, width_ratios=[1, 1, 0.35, 1, 1], wspace=0.12)

    first = None
    for r, (frame, tag) in enumerate(zip(data.FRAMES, ("a", "b"))):
        for c, name in enumerate(models.MODELS):
            ax = fig.add_subplot(top[r, c], sharex=first, sharey=first)
            first = first or ax
            plot_mean_direction(ax, frame, name, fits[frame][name][1], df, gate)
            ax.tick_params(labelleft=c == 0, labelbottom=r == 1)
            if r == 1:
                ax.set_xlabel("Distance (cm)", fontsize=8)
            if c == 0:
                ax.set_ylabel("Direction (rad)", fontsize=8)
                ax.text(-0.06, 1.10, f"{tag}. {FRAME_TITLES[frame]}", transform=ax.transAxes,
                        ha="left", va="bottom", fontsize=10, weight="bold")
    model_legend(fig, loc="center left", bbox_to_anchor=(0.87, 0.75), frameon=True).get_frame() \
        .set_facecolor("none")

    pairs = ((0, "bias", "Residuals (rad)", "c."), (3, "elpd", "ELPD difference", "d."))
    for col, kind, ylabel, tag in pairs:
        left, axes, extents = None, [], []
        for j, frame in enumerate(data.FRAMES):
            ax = fig.add_subplot(bot[0, col + j], sharey=left)
            left = left or ax
            axes.append(ax)
            if kind == "bias":
                plot_bias(ax, frame, fits[frame], df, gate)
            else:
                extents.append(plot_elpd_diff(ax, frame, fits[frame], gate))
            ax.tick_params(labelleft=j == 0)
            if j == 0:
                ax.set_ylabel(ylabel, fontsize=8)
                ax.text(-0.2, 1.0, tag, transform=ax.transAxes, ha="right", va="bottom",
                        fontsize=10, weight="bold")
        if extents:
            elpd_ylim(axes, extents)
    for ax in fig.axes:
        ax.set_facecolor("none")
    return fig
