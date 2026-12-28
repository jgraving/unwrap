"""The onset of directed flight in example flights: the route with the directedness of
each step, the cumulative directedness, and the posterior of the onset."""
import matplotlib as mpl
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import figure_core as core, figures

#: The flights, from left to right, and what each one shows.
EXAMPLES = {
    7599: "One clear switch",
    7551: "One switch,\nweaker evidence",
    7547: "Directed, undirected,\nthen directed",
    7541: "Directed, undirected,\nthen directed",
    7738: "Directed early,\nundirected near the end",
    7736: "Weakly directed\nthroughout",
}
ONSET_COLOR = "#2f64ad"  # posteriors and estimates
ONSET_REGION_COLOR = "#b3c6e1"
RC = {"font.family": "Arial", "font.size": 7, "axes.linewidth": .6,
      "xtick.major.width": .6, "ytick.major.width": .6,
      "xtick.major.size": 2.5, "ytick.major.size": 2.5,
      "axes.spines.top": False, "axes.spines.right": False,
      "pdf.fonttype": 42}


def map_limits(positions, ratio):
    """Limits around a route for a map with this ratio of width to height."""
    low, high = positions.min(axis=0), positions.max(axis=0)
    width, height = (high - low) * 1.16 + 100
    height = max(height, width / ratio)
    x, y = (low + high) / 2
    return (x - height * ratio / 2, x + height * ratio / 2), (y - height / 2, y + height / 2)


def draw_route(ax, flight, maps):
    """The route in the colors of the directedness, with a dot at each peak of the onset."""
    steps = flight["steps"]
    positions = steps[["x_m", "y_m"]].to_numpy()
    ratio = ax.bbox.width / ax.bbox.height
    treatment = int(steps["treatment"].iloc[0])
    xlim, ylim = map_limits(positions, ratio)
    figures.draw_trajectory_map(
        ax, maps["map_data"], steps, maps["colors"][treatment], xlim, ylim,
        scores=pd.Series(flight["directedness"], index=steps.index))
    ax.set(xlim=xlim, ylim=ylim)
    for step, _, _, probability in flight["peaks"]:
        figures.draw_probability_dot(ax, *positions[step], probability, size=5, fill=ONSET_COLOR,
                                     outline="white", line=.6, zorder=8)
    ax.spines[["top", "right"]].set_visible(True)
    left, bottom = xlim[0] + .06 * (xlim[1] - xlim[0]), ylim[0] + .925 * (ylim[1] - ylim[0])
    ax.plot([left, left + 500], [bottom, bottom], color=figures.INK, lw=1.1, zorder=7)
    ax.text(left, bottom + .015 * (ylim[1] - ylim[0]), "500 m", fontsize=5.5, zorder=7)


def draw_cumulative(ax, flight):
    """The cumulative directedness with each peak of the onset posterior and its
    highest density region."""
    remaining = flight["remaining_km"]
    step_km = core.STEP_LENGTH_M / 1000
    for step, first, last, _ in flight["peaks"]:
        # The line keeps a peak of one step visible.
        ax.axvspan(remaining[first] + step_km / 2, remaining[last] - step_km / 2,
                   facecolor=ONSET_REGION_COLOR, edgecolor=ONSET_REGION_COLOR, lw=1.2, zorder=.5)
        ax.axvline(remaining[step], color=ONSET_COLOR, lw=.7)
    ax.axhline(0, color="0.75", lw=.6, ls="--", zorder=0)
    mean, lower, upper = np.column_stack([np.zeros(3), flight["cumulative"]])
    distance = np.r_[remaining[0] + step_km, remaining]
    ax.fill_between(distance, lower, upper, color="#3a3a3a", alpha=.25, lw=0)
    ax.plot(distance, mean, color="#3a3a3a", lw=.9)
    ax.set_xlim(remaining[0] + .05, -.05)
    ax.locator_params(axis="x", nbins=4, integer=True)
    ax.locator_params(axis="y", nbins=5)


def draw_onset_posterior(ax, flight):
    """The posterior probability of each onset step near the peaks, with the
    probability of each peak above it."""
    remaining, probability = flight["remaining_km"], flight["probability"]
    step_km = core.STEP_LENGTH_M / 1000
    peaks = flight["peaks"]
    inside = np.zeros(len(probability), bool)
    for _, first, last, _ in peaks:
        inside[first:last + 1] = True
    ax.bar(remaining, probability, width=step_km, lw=0,
           color=np.where(inside, ONSET_COLOR, "#c4c4c4"))
    margin = max(4, .15 * (peaks[-1][2] - peaks[0][1])) * step_km
    ax.set_xlim(remaining[peaks[0][1]] + margin, remaining[peaks[-1][2]] - margin)
    top = probability.max()
    for step, first, last, total in peaks:
        ax.text((remaining[first] + remaining[last]) / 2, probability[step] + .04 * top,
                f"{total:.0%}", ha="center", va="bottom", fontsize=5.5, color=ONSET_COLOR)
        figures.draw_probability_dot(ax, remaining[step], 0, total, size=4.5, fill=ONSET_COLOR,
                                     outline="white", line=.5, clip_on=False, zorder=5)
    ax.set(ylim=(0, 1.25 * top), yticks=[])
    ax.locator_params(axis="x", nbins=3)


def plot_onsets(flights, maps, examples=EXAMPLES):
    """One column per flight of ``examples`` (its tag and a note): the route, the cumulative
    directedness and the posterior of the onset. ``flights`` has the result of
    :func:`bat_homing.directedness.describe_onset` by tag, and ``maps`` is
    :func:`bat_homing.panels.map_inputs`'s."""
    fig = plt.figure(figsize=(7.2, 4.95))
    grid = fig.add_gridspec(3, len(examples), height_ratios=(2.5, 1.45, .8), left=.105, right=.992,
                            top=.875, bottom=.155, hspace=.26, wspace=.42)
    rows = []
    for column, (tag, note) in enumerate(examples.items()):
        flight = flights[tag]
        route, top, bottom = axes = [fig.add_subplot(grid[row, column]) for row in range(3)]
        draw_route(route, flight, maps)
        draw_cumulative(top, flight)
        draw_onset_posterior(bottom, flight)
        treatment = int(flight["steps"]["treatment"].iloc[0])
        name = figures.LABELS[maps["levels"].index(treatment)]
        route.text(.5, 1.17, f"{tag}, {name}", transform=route.transAxes, ha="center", va="bottom",
                   color=maps["colors"][treatment], fontweight="bold")
        route.text(.5, 1.03, note, transform=route.transAxes, ha="center", va="bottom", fontsize=6)
        rows.append(axes)
    rows[0][1].set_ylabel("Cumulative\ndirectedness")
    rows[0][2].set_ylabel("Onset\nposterior")
    for letter, ax in zip("abc", rows[0]):
        box = ax.get_position()
        fig.text(.005, box.y1, letter, fontweight="bold", fontsize=9, va="top")
    fig.text(.54, .083, "Path distance remaining (km)", ha="center")
    key = fig.add_axes((.11, .045, .13, .014))
    bar = fig.colorbar(mpl.cm.ScalarMappable(norm=figures.HEATMAP_NORM, cmap=figures.DIRECTEDNESS_CMAP),
                       cax=key, orientation="horizontal")
    bar.outline.set_linewidth(.5)
    bar.ax.set_title("Directedness", fontsize=6.5, pad=2)
    bar.ax.set_xticks((0, .5, 1), labels=("0", "0.5", "1"), fontsize=6)
    fig.legend(handles=[
        Line2D([], [], color=ONSET_COLOR, marker="o", ms=5, mec="white", lw=.9, label="Onset (90% HDI shaded)"),
        Line2D([], [], color=figures.INK, marker="X", ls="none", ms=4.5, mec="white", label="Release site"),
        Line2D([], [], color=figures.INK, marker="*", ls="none", ms=6.5, mec="white", label="Roost")],
        loc="lower right", bbox_to_anchor=(.995, .0), ncols=3, frameon=False, fontsize=6.5)
    return fig
