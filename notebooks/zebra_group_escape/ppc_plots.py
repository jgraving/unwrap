"""The posterior predictive check figure of the zebra notebook (:func:`plot_ppc`)
and the functions that draw its panels."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator

from unwrap.circular import circular_mean
from unwrap.plots import plot_interval

from .plot_common import (
    LEGEND_MS, POST_COLOR, POST_MARK, PRE_COLOR, PRE_MARK, despine, restore_ticks,
    _save,
)


def flight_of(individual):
    """Flight number of an individual: ``"observation088-1"`` -> ``"088"``."""
    return str(individual).removeprefix("observation").rsplit("-", 1)[0]


def sort_key(individual):
    """Sort key of an individual: the flight, then its id as a number, so
    ``"observation088-2"`` comes before ``"observation088-10"``."""
    f, _, i = str(individual).removeprefix("observation").rpartition("-")
    return (f, int(i) if i.isdigit() else i)


def individual_label(individual):
    """Short label, flight and id: ``"observation088-1"`` -> ``"088-1"``."""
    return str(individual).removeprefix("observation")


#: The steps before and after the approach: label in the tables (``ppc.APPROACH_LABELS``),
#: color and marker.
APPROACH_STYLES = (("pre-approach", PRE_COLOR, PRE_MARK),
                   ("post-approach", POST_COLOR, POST_MARK))


def draw_data_and_model(ax, x, row, color, marker, offset, size=3.2):
    """Draw one row of a posterior predictive check table: the observed value as an
    open marker at ``x - offset``, and the simulated ones as a filled marker with
    their HDI at ``x + offset``."""
    plot_interval(ax, x + offset, row["ppc_mean"], row["ppc_low"], row["ppc_high"], vertical=True,
                  color=color, marker=marker, ms=size, lw=0.8, zorder=3)
    ax.plot(x - offset, row["observed"], marker, ms=size, color=color, mfc="white", mew=0.8,
            zorder=4)


def distinct_labels(values, digits=2):
    """Labels for the means of bins, with ``digits`` decimals, or as many more as a
    value needs to differ from the others and from 1 (0.98, 0.99, 0.996)."""
    labels = []
    for value in values:
        n = digits
        while n < 8 and ([f"{v:.{n}f}" for v in values].count(f"{value:.{n}f}") > 1
                         or (value < 1 and float(f"{value:.{n}f}") == 1)):
            n += 1
        labels.append(f"{value:.{n}f}")
    return labels


def draw_binned(ax, table, x_column):
    """Draw every bin of ``table``, orange before and purple after the approach
    (:data:`APPROACH_STYLES`), at equal distances. The bins are labeled with their mean
    ``x_column``."""
    for (approach, color, marker), side in zip(APPROACH_STYLES, (-0.2, 0.2)):
        for _, row in table[table["Approach"] == approach].iterrows():
            draw_data_and_model(ax, row["bin"] + side, row, color, marker, 0.08)
    centers = table.groupby("bin")[x_column].agg(
        lambda v: v.mean() if x_column == "alignment"
        else np.rad2deg(circular_mean(np.deg2rad(v))) % 360)
    ax.set_xlim(-0.6, centers.index.max() + 0.6)
    ax.set_xticks(centers.index, distinct_labels(centers.to_numpy()) if x_column == "alignment"
                  else [f"{c:.0f}°" for c in centers],
                  rotation=45, ha="right", rotation_mode="anchor")
    ax.tick_params(axis="x", labelsize=6)


def draw_individuals(ax, table, positions):
    """Draw every individual before and after the approach, side by side at its x
    position from :func:`individual_positions`."""
    for (approach, color, marker), side in zip(APPROACH_STYLES, (-0.2, 0.2)):
        for _, row in table[table["Approach"] == approach].iterrows():
            draw_data_and_model(ax, positions[row["Individual"]] + side, row, color, marker, 0.09, 2.6)
    ax.set_xlim(-0.8, max(positions.values()) + 0.8)
    ax.set_xticks(list(positions.values()), [individual_label(t) for t in positions], rotation=90)
    ax.tick_params(axis="x", labelsize=5.5, pad=1.5, length=2)


def individual_positions(individuals):
    """The x position of every individual, sorted by flight and id, with a
    gap between flights."""
    positions, x, previous = {}, 0, None
    for individual in sorted(individuals, key=sort_key):
        flight = flight_of(individual)
        x += previous is not None and flight != previous
        positions[individual], previous, x = x, flight, x + 1
    return positions


def draw_observed_against_simulated(ax, table):
    """Draw each row of ``table`` as its observed value against the mean and 90% HDI
    of the simulated ones, with a line where the two are equal."""
    for approach, color, marker in APPROACH_STYLES:
        rows = table[table["Approach"] == approach]
        ax.hlines(rows["observed"], rows["ppc_low"], rows["ppc_high"], color=color, lw=0.6,
                  alpha=0.35, zorder=2)
        ax.plot(rows["ppc_mean"], rows["observed"], marker, color=color, ms=2.6, mew=0, zorder=3)
    ax.axline((10, 10), (100, 100), color="0.6", lw=0.6, ls="--", zorder=1)
    spread_axis(ax.xaxis)
    spread_axis(ax.yaxis)


#: Limits and ticks of the circular standard deviations (degrees, log scale).
SPREAD_LIMITS, SPREAD_TICKS = (3, 180), (5, 10, 20, 50, 100)


def spread_axis(axis):
    """A log axis of circular standard deviations, in degrees. On a log scale, the small
    values after the approach are as easy to compare as the large ones before it."""
    axis._set_axes_scale("log")
    axis.set_minor_locator(NullLocator())
    axis.set_ticks(SPREAD_TICKS, [f"{t}°" for t in SPREAD_TICKS])
    axis.axes.set(**{f"{axis.axis_name}lim": SPREAD_LIMITS})


def direction_axis(ax, limit, step):
    """A y axis in degrees from ``-limit`` to ``limit``, around the neighbor direction."""
    ticks = np.arange(-limit, limit + 1, step)
    ax.set_ylim(-limit, limit)
    ax.set_yticks(ticks, [f"{t:.0f}°".replace("-", "−") for t in ticks])
    ax.axhline(0.0, color="0.6", lw=0.6, ls="--", zorder=0)


def plot_ppc(pop, indiv, thirds, dir_pop, dir_ind, dir_pop_neighbor, *, save=True,
             save_path="figures/zebra/zebra_group_ppc.pdf"):
    """Posterior predictive check of the full model.

    Headings are measured from the neighbor direction, orange before and purple
    after the approach. Open markers are the data, and filled markers the mean and
    90% HDI of 400 simulated data sets. The circular standard deviation, sqrt(-2 ln R),
    replaces the mean resultant length R, which is bounded at 1: most values after the
    approach are close to that bound, where their differences are hard to see.

    * **a to c. Population level:** circular standard deviation in eight bins of alignment
      (``pop``), and mean direction in the same bins (``dir_pop``) and in bins of the
      neighbor direction (``dir_pop_neighbor``).
    * **d, e. Individual level:** circular standard deviation (``indiv``) and mean direction
      (``dir_ind``) of each individual, labeled by flight and id.
    * **f to h. Low, medium and high alignment** (``thirds``, from
      :func:`ppc.ppc_individual_alignment`): circular standard deviation of each
      individual in the data against the model, with the individual's steps split
      into three equal groups by alignment.
    """
    positions = individual_positions(indiv["Individual"].unique())
    fig = plt.figure(figsize=(7.2, 7.7))
    # the odd rows are the gaps for tick labels, axis labels and titles
    outer = fig.add_gridspec(7, 1, height_ratios=[1.35, 0.95, 1.2, 0.68, 1.2, 1.15, 1.5], hspace=0,
                             left=0.085, right=0.99, top=0.965, bottom=0.1)
    top, bottom = (outer[i].subgridspec(1, 3, wspace=0.38) for i in (0, 6))
    top = [fig.add_subplot(top[i]) for i in range(3)]
    individuals = [fig.add_subplot(outer[i]) for i in (2, 4)]
    bottom = [fig.add_subplot(bottom[i]) for i in range(3)]

    for ax, table, column in ((top[0], pop, "alignment"), (top[1], dir_pop, "alignment"),
                              (top[2], dir_pop_neighbor, "neighbor_direction")):
        draw_binned(ax, table, column)
        ax.set_xlabel("Neighbor alignment" if column == "alignment" else "Neighbor direction")
    # One heading per level, above the middle of its panels.
    top[1].set_title("Population level")
    draw_individuals(individuals[0], indiv, positions)
    draw_individuals(individuals[1], dir_ind, positions)
    individuals[0].set_title("Individual level")
    individuals[1].set_xlabel("Individual")
    for ax in (top[0], individuals[0]):
        spread_axis(ax.yaxis)
        ax.set_ylabel("Circular SD")
    for ax, limit, step in ((top[1], 75, 25), (top[2], 75, 25), (individuals[1], 180, 90)):
        direction_axis(ax, limit, step)
        ax.set_ylabel("Mean direction")
    for ax, k, name in zip(bottom, range(3), ("Low", "Medium", "High")):
        draw_observed_against_simulated(ax, thirds[thirds["bin"] == k])
        ax.set_title(f"{name} alignment\n(circular SD)")
        ax.set_xlabel("Model")
    bottom[0].set_ylabel("Data")

    for ax, letter in zip((*top, *individuals, *bottom), "abcdefgh"):
        despine(ax)
        restore_ticks(ax)
        box = ax.get_position()
        fig.text(box.x0 - 0.07, box.y1 + 0.008, letter, fontsize=10, fontweight="bold",
                 ha="left", va="bottom")
    point = dict(lw=0, ms=LEGEND_MS)
    fig.legend(handles=[
        Line2D([0], [0], color=PRE_COLOR, marker=PRE_MARK, label="Pre", **point),
        Line2D([0], [0], color=POST_COLOR, marker=POST_MARK, label="Post", **point),
        Line2D([0], [0], color="0.3", marker="o", mfc="white", label="Data", **point),
        Line2D([0], [0], color="0.3", marker="o", lw=0.8, ms=LEGEND_MS,
               label="Model"),
    ], loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 0.0))
    _save(fig, save, save_path)
    return fig
