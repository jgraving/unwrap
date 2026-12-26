"""The posterior predictive density of each model of the bat homing notebook,
with the observed bearings. Re-exported by :mod:`bat_homing.plots`.
"""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from unwrap import plots
from unwrap.circular import circular_mean
from unwrap.intervals import linear_hdi_mean

from .plot_common import INK, PALETTE, _save
from .predictions import TREATMENTS, individual_density, new_individual_density, observed_density

#: Width of the bins of the observed density.
BIN_DEG = 20
#: Radii of the zero-density ring and of the ring with the observed mean
#: directions, and the density that would reach it: for bearings, and for mean
#: directions.
BASE, RING, RING_DENSITY = 0.34, 1.0, (0.56, 1.15)
MUTED = "#8a8a8a"


def plot_new_individual(idata, df_track, *, save=True, save_path=None):
    """The posterior predictive density of a new bat under each treatment, for
    any of the four models: its bearings (top) and its mean direction (bottom),
    relative to the goal at the top of each ring.

    The curves are drawn outward from the inner ring (posterior mean and
    pointwise 90% HDI). The dashed ring is the density of uniform directions,
    1/(2 pi). The two rows have different scales. Open circles are the observed values: the density of the bearings
    in bins of 20 degrees, averaged over bats, and the mean direction of each bat."""
    theta = np.linspace(-np.pi, np.pi, 180, endpoint=False)
    densities = new_individual_density(idata.posterior, theta, n_draws=500)
    edges = np.deg2rad(np.arange(-180, 180 + BIN_DEG, BIN_DEG))
    centers = (edges[:-1] + edges[1:]) / 2
    observed = observed_density(df_track, edges)
    circle = np.linspace(-np.pi, np.pi, 361)

    fig, axes = plt.subplots(2, 4, subplot_kw={"projection": "polar"}, figsize=(7.4, 4.7))
    treated = [t for _, t in df_track.groupby("treatment", observed=True)]
    for row, density in enumerate(densities):
        scale = (RING - BASE) / RING_DENSITY[row]
        for t, (ax, color) in enumerate(zip(axes[row], PALETTE)):
            ax.set_theta_zero_location("N")
            ax.set_theta_direction(-1)
            ax.set_axis_off()
            if row == 1:
                ax.plot(circle, np.full_like(circle, RING), lw=0.7, color="#c9c9c9", zorder=1)
            ax.plot(circle, np.full_like(circle, BASE + scale / (2 * np.pi)), lw=0.7,
                    ls=(0, (4, 3)), color=MUTED, zorder=1)
            low, high = np.array([linear_hdi_mean(d, hdi_prob=0.90)[1:] for d in density[t].T]).T
            plots.ring_density(ax, theta, density[t].mean(axis=0), low, high, color=color,
                               base=BASE, scale=scale, alpha=0.3, lw=1.6)
            if row == 0:
                angles, radius = centers, BASE + scale * observed[t]
                ax.set_title(f"{TREATMENTS[t]}\n{treated[t]['tag'].nunique()} bats", fontsize=9,
                             color=color, pad=9)
            else:
                angles = [float(circular_mean(bat["HeadingRadians"].to_numpy()))
                          for _, bat in treated[t].groupby("tag", observed=True)]
                radius = np.full(len(angles), RING)
            ax.scatter(angles, radius, s=16, facecolor="white", edgecolor=color, linewidth=1.0,
                       zorder=5, clip_on=False)
            for angle, label in ((0, "goal"), (np.pi, "180°")):
                ax.text(angle, 1.13, label, ha="center", va="center", color=MUTED, fontsize=7)
            ax.set_ylim(0, 1.15)
    fig.legend(handles=[
        Line2D([], [], color=INK, lw=1.6, label="New bat (mean, 90% HDI)"),
        Line2D([], [], color=INK, marker="o", mfc="white", mew=1.0, ls="none", ms=4.5,
               label="Observed"),
        Line2D([], [], color=MUTED, lw=0.7, ls=(0, (4, 3)), label="Uniform"),
    ], loc="lower center", ncol=3, frameon=False, fontsize=8, handlelength=1.8,
        columnspacing=1.8, bbox_to_anchor=(0.5, 0.0))
    for y, label in ((0.70, "Bearings"), (0.29, "Mean direction\nof a bat")):
        fig.text(0.015, y, label, rotation=90, ha="center", va="center", fontsize=8.5, color=INK)
    fig.subplots_adjust(left=0.04, right=0.99, top=0.86, bottom=0.08, wspace=0.05, hspace=0.16)
    if save_path is not None:
        _save(fig, save, save_path)
    return fig


def plot_individual_bearings(fits, df_track, tags, *, save=True, save_path=None):
    """The bearings of a few observed bats and the density that each model in
    ``fits`` (``{label: idata}``) gives them, with the bat's own direction and
    concentration (posterior mean and pointwise 90% HDI). Open circles are the
    observed density in bins of 20 degrees, and the dotted line is the uniform
    density. The last model is drawn in the color of the treatment."""
    theta = np.linspace(-np.pi, np.pi, 361)
    edges = np.deg2rad(np.arange(-180, 180 + BIN_DEG, BIN_DEG))
    centers = np.rad2deg((edges[:-1] + edges[1:]) / 2)
    densities = {label: individual_density(idata.posterior, df_track, theta)
                 for label, idata in fits.items()}
    levels = list(df_track["treatment"].cat.categories)
    fig, axes = plt.subplots(1, len(tags), figsize=(7.4, 2.15), sharey=True)
    for ax, tag in zip(axes, tags):
        bat = df_track[df_track["tag"] == tag]
        treatment = levels.index(bat["treatment"].iloc[0])
        ax.axhline(1 / (2 * np.pi), color=MUTED, lw=0.7, ls=(0, (1, 2)), zorder=1)
        for i, density in enumerate(densities.values()):
            last = i == len(fits) - 1
            color = PALETTE[treatment] if last and len(fits) > 1 else "#6e6e6e"
            low, high = np.array([linear_hdi_mean(d, hdi_prob=0.90)[1:]
                                  for d in density[tag].T]).T
            ax.fill_between(np.rad2deg(theta), low, high, color=color, alpha=0.25, lw=0)
            ax.plot(np.rad2deg(theta), density[tag].mean(axis=0), color=color, lw=1.5,
                    ls="-" if last else (0, (4, 2)))
        observed = np.histogram(bat["HeadingRadians"], edges, density=True)[0]
        ax.scatter(centers, observed, s=14, facecolor="white", edgecolor=INK, linewidth=0.9, zorder=5)
        ax.set_title(f"Bat {tag}\n{TREATMENTS[treatment]}", fontsize=8.5, color=PALETTE[treatment])
        ax.set(xlim=(-180, 180), xticks=[-180, -90, 0, 90, 180], ylim=(0, None))
        ax.set_xticklabels(["", "−90°", "goal", "90°", ""], fontsize=7.5)
        ax.tick_params(axis="y", labelsize=7.5)
        plots.despine(ax)
    axes[0].set_ylabel("Density (1/rad)", fontsize=8.5)
    handles = [Line2D([], [], color="#6e6e6e" if i < len(fits) - 1 or len(fits) == 1 else INK,
                      lw=1.5, ls="-" if i == len(fits) - 1 else (0, (4, 2)), label=label)
               for i, label in enumerate(fits)]
    handles += [Line2D([], [], color=INK, marker="o", mfc="white", mew=0.9, ls="none", ms=4.2,
                       label="Observed"),
                Line2D([], [], color=MUTED, lw=0.8, ls=(0, (1, 2)), label="Uniform")]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0.09, 1, 1), pad=0.4)
    if save_path is not None:
        _save(fig, save, save_path)
    return fig
