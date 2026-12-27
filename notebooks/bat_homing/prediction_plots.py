"""The posterior predictive density of each model of the bat homing notebook,
with the observed bearings. Re-exported by :mod:`bat_homing.plots`.
"""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from unwrap import plots
from unwrap.circular import circular_mean
from unwrap.intervals import linear_hdi_mean
from unwrap.vonmises import kde_concentration, vonmises_kde

from .plot_common import INK, PALETTE, _save
from .ppc import KAPPA_KDE_POPULATION
from .predictions import TREATMENTS, individual_density, new_individual_density

#: Radius of the ring where the density is zero and of the circles for the mean
#: directions of the observed bats, and the density that would reach radius 1:
#: for bearings, and for mean directions.
RING, DIRECTIONS, DENSITY_AT_1 = 0.5, 0.41, (0.60, 1.15)
MUTED = "#8a8a8a"


def plot_new_individual(idata, df_track, *, save=True, save_path=None):
    """The population-level posterior predictive density under each treatment, for
    any of the four models: of the bearings (top) and of the mean directions (bottom).
    The line marks the direction to the goal. The density of the bearings is an average
    over bats from the fitted population, and its band the uncertainty of this average.

    The curves are drawn outward from the ring (posterior mean and pointwise
    90% HDI), and the two rows have different scales. In the top row, the dark
    line is the kernel density of the observed bearings, averaged over bats, and
    the model density is smoothed with the same kernel. In the bottom row, each
    circle inside the ring is the mean direction of one bat."""
    theta = np.linspace(-np.pi, np.pi, 180, endpoint=False)
    densities = new_individual_density(idata.posterior, theta, n_draws=4000,
                                       kernel=KAPPA_KDE_POPULATION)
    circle = np.linspace(-np.pi, np.pi, 361)

    fig, axes = plt.subplots(2, 4, subplot_kw={"projection": "polar"}, figsize=(7.4, 4.3))
    treated = [t for _, t in df_track.groupby("treatment", observed=True)]
    for row, density in enumerate(densities):
        scale = (1 - RING) / DENSITY_AT_1[row]
        for t, (ax, color) in enumerate(zip(axes[row], PALETTE)):
            ax.set_theta_zero_location("N")
            ax.set_theta_direction(-1)
            ax.set_axis_off()
            ax.plot(circle, np.full_like(circle, RING), lw=0.7, color="#aaaaaa", zorder=1)
            ax.plot([0, 0], [RING, 1.06], lw=0.7, color="#9a9a9a", zorder=1)
            low, high = np.array([linear_hdi_mean(d, hdi_prob=0.90)[1:] for d in density[t].T]).T
            plots.ring_density(ax, theta, density[t].mean(axis=0), low, high, color=color,
                               base=RING, scale=scale, alpha=0.3, lw=1.5)
            if row == 0:
                observed = np.mean([vonmises_kde(bat["HeadingRadians"], theta, KAPPA_KDE_POPULATION)
                                    for _, bat in treated[t].groupby("tag", observed=True)], axis=0)
                plots.ring_density(ax, theta, observed, color=INK, base=RING, scale=scale,
                                   lw=1.0, fill=False, zorder=4)
                ax.set_title(f"{TREATMENTS[t]}\n{treated[t]['tag'].nunique()} individuals", fontsize=9,
                             color=color, pad=5)
            else:
                angles = [float(circular_mean(bat["HeadingRadians"].to_numpy()))
                          for _, bat in treated[t].groupby("tag", observed=True)]
                ax.scatter(angles, np.full(len(angles), DIRECTIONS), s=13, facecolor="white",
                           edgecolor=INK, linewidth=0.8, zorder=5, clip_on=False)
            ax.set_ylim(0, 1.06)
    fig.legend(handles=[
        (Line2D([], [], color=INK, lw=1.0),
         Line2D([], [], color=INK, marker="o", mfc="white", mew=0.8, ls="none", ms=4.2)),
        (Line2D([], [], color="0.45", lw=6, alpha=0.3), Line2D([], [], color="0.45", lw=1.5)),
    ], labels=["Data", "Model"],
        loc="lower center", ncol=2, frameon=False, fontsize=8, handlelength=1.8,
        columnspacing=1.8, bbox_to_anchor=(0.5, 0.0))
    for y, label in ((0.66, "Bearings"), (0.27, "Mean direction")):
        fig.text(0.03, y, label, rotation=90, ha="center", va="center", fontsize=8.5, color=INK)
    fig.subplots_adjust(left=0.05, right=0.99, top=0.84, bottom=0.05, wspace=0, hspace=0)
    if save_path is not None:
        _save(fig, save, save_path)
    return fig


def plot_individual_bearings(fits, df_track, tags, title=None, *, save=True, save_path=None):
    """The bearings of a few observed bats and the density that each model in
    ``fits`` (``{label: idata}``) gives them, with the bat's own direction and
    concentration (posterior mean and pointwise 90% HDI). The dark line is the
    kernel density of the bearings, and the model densities are smoothed with the
    same kernel. The dotted line is the uniform density. The last model is drawn in the color of the treatment. ``title`` says how
    the bats were chosen."""
    theta = np.linspace(-np.pi, np.pi, 361)
    densities = {label: individual_density(idata.posterior, df_track, theta,
                                           kernel=kde_concentration)
                 for label, idata in fits.items()}
    levels = list(df_track["treatment"].cat.categories)
    fig, axes = plt.subplots(1, len(tags), figsize=(7.4, 2.25), sharey=True)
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
        ax.plot(np.rad2deg(theta), vonmises_kde(bat["HeadingRadians"], theta,
                                                     kde_concentration(len(bat))),
                color=INK, lw=1.0, zorder=4)
        ax.set_title(f"{TREATMENTS[treatment]} (individual {tag})", fontsize=8.5, color=PALETTE[treatment])
        ax.set(xlim=(-180, 180), xticks=[-180, -90, 0, 90, 180], ylim=(0, None))
        ax.set_xticklabels(["", "−90°", "goal", "90°", ""], fontsize=7.5)
        ax.tick_params(axis="y", labelsize=7.5)
        plots.despine(ax)
    axes[0].set_ylabel("Density (rad$^{-1}$)", fontsize=8.5)
    handles = [Line2D([], [], color=INK, lw=1.0, label="Data")]
    handles += [Line2D([], [], color="#6e6e6e", lw=1.5,
                       ls="-" if i == len(fits) - 1 else (0, (4, 2)), label=label)
                for i, label in enumerate(fits)]
    handles += [Line2D([], [], color=MUTED, lw=0.8, ls=(0, (1, 2)), label="Uniform")]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, fontsize=8)
    if title:
        fig.suptitle(title, fontsize=9, color=INK)
    fig.tight_layout(rect=(0, 0.09, 1, 1), pad=0.4)
    if save_path is not None:
        _save(fig, save, save_path)
    return fig
