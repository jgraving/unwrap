"""The posterior predictive check figure of the zebra notebook (:func:`plot_ppc`)
and the functions that draw its panels."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from unwrap.plots import plot_interval

from .plot_common import (
    LEGEND_MS, POST_COLOR, POST_MARK, PRE_COLOR, PRE_MARK, despine, restore_ticks,
    _save,
)


def group_flight(track):
    """Flight number of a track label: ``"observation088-1"`` -> ``"088"``."""
    return str(track).removeprefix("observation").rsplit("-", 1)[0]


def group_sort_key(track):
    """Sort key of a track label: the flight, then the track id as a number, so
    ``"observation088-2"`` comes before ``"observation088-10"``."""
    f, _, i = str(track).removeprefix("observation").rpartition("-")
    return (f, int(i) if i.isdigit() else i)


def individual_label(track):
    """Short zebra label, flight and track id: ``"observation088-1"`` -> ``"088-1"``."""
    return str(track).removeprefix("observation")


#: The two conditions: label in the tables, key in ``posthoc.group_summary_stats``,
#: color and marker.
CONDITIONS = (("pre-approach", "pre", PRE_COLOR, PRE_MARK),
              ("post-approach", "post", POST_COLOR, POST_MARK))


def draw_data_and_model(ax, x, row, color, marker, offset, size=3.2):
    """Draw one row of a posterior predictive check table as two points with
    intervals: the observed value (open, bootstrap interval) at ``x - offset`` and
    the model's (filled, HDI) at ``x + offset``."""
    for source, position, face in (("boot", x - offset, "white"), ("ppc", x + offset, color)):
        mean, low, high = row[f"{source}_mean"], row[f"{source}_low"], row[f"{source}_high"]
        plot_interval(ax, position, mean, low, high, vertical=True, color=color, marker=marker,
                      ms=size, lw=0.8, zorder=4, mfc=face, mew=0.8 if source == "boot" else None)


def draw_binned(ax, table, x_column, offset, size=3.2):
    """Draw every row of ``table`` at its ``x_column``, orange before and purple
    after the approach (:data:`CONDITIONS`)."""
    for condition, _, color, marker in CONDITIONS:
        for _, row in table[table["Condition"] == condition].iterrows():
            draw_data_and_model(ax, row[x_column], row, color, marker, offset, size)


def draw_individuals(ax, table, positions):
    """Draw every zebra before and after the approach, side by side at its x
    position from :func:`individual_positions`."""
    for (condition, _, color, marker), side in zip(CONDITIONS, (-0.2, 0.2)):
        for _, row in table[table["Condition"] == condition].iterrows():
            draw_data_and_model(ax, positions[row["Track"]] + side, row, color, marker, 0.09)
    ax.set_xlim(-0.8, max(positions.values()) + 0.8)
    ax.set_xticks(list(positions.values()), [individual_label(t) for t in positions], rotation=90)
    ax.tick_params(axis="x", labelsize=5.5, pad=1.5, length=2)
    ax.set_xlabel("Zebra (flight-track)")


def individual_positions(tracks):
    """The x position of every zebra, sorted by flight and track id, with a
    gap between flights."""
    positions, x, previous = {}, 0, None
    for track in sorted(tracks, key=group_sort_key):
        flight = group_flight(track)
        x += previous is not None and flight != previous
        positions[track], previous, x = x, flight, x + 1
    return positions


def unit_x_axis(ax, labels=("0", "0.5", "1.0")):
    """An x axis from 0 to 1 (a mean resultant length or an alignment)."""
    ax.set_xlim(0, 1)
    ax.set_xticks([0, 0.5, 1], labels)


def unit_y_axis(ax, labels=("0", "0.5", "1.0")):
    """A y axis from 0 to 1 (a mean resultant length)."""
    ax.set_ylim(0, 1)
    ax.set_yticks([0, 0.5, 1], labels)


def direction_axis(ax, tables):
    """A y axis in degrees, symmetric around the neighbor direction, that fits
    every interval of ``tables``."""
    largest = max(float(np.nanmax(np.abs(table[column]))) for table in tables
                  for column in ("boot_low", "boot_high", "ppc_low", "ppc_high"))
    limit = 15.0 * np.ceil(largest * 1.05 / 15.0)
    step = 15.0 if limit <= 45 else (30.0 if limit <= 90 else 60.0)
    above = np.arange(step, limit + 1e-9, step)
    ticks = np.concatenate([-above[::-1], [0.0], above])
    ax.set_ylim(-limit, limit)
    ax.set_yticks(ticks, [f"{t:+.0f}°".replace("+0°", "0°").replace("-", "−") for t in ticks])
    ax.axhline(0.0, color="0.6", lw=0.6, ls="--", zorder=0)
    ax.set_ylabel("Mean direction from group")


def draw_each_individual(fig, grid, tracks, table, stats):
    """One panel per zebra: its concentration against neighbor alignment, with
    the model's curve and 90% HDI band. Returns the axes in ``tracks`` order."""
    n_rows, n_columns = grid.get_geometry()
    axes = []
    for i, track in enumerate(tracks):
        row, column = divmod(i, n_columns)
        ax = fig.add_subplot(grid[row, column])
        axes.append(ax)
        for _, key, color, _ in CONDITIONS:
            if track in stats[f"R_ind_tracks_{key}"]:
                j = stats[f"R_ind_tracks_{key}"].index(track)
                alignment, mean = stats[f"R_ind_{key}"][j]
                low, high = stats[f"R_ind_hdi_{key}"][j]
                ax.fill_between(alignment, low, high, color=color, alpha=0.2, lw=0, zorder=1)
                ax.plot(alignment, mean, color=color, lw=1.1, zorder=2)
        draw_binned(ax, table[table["Track"] == track], "alignment", 0.012, size=2.6)
        unit_x_axis(ax, ("0", "0.5", "1") if row == n_rows - 1 else [])
        unit_y_axis(ax, ("0", "0.5", "1.0") if column == 0 else [])
        finish_axes(ax)
        ax.set_title(individual_label(track), fontsize=7, pad=2)
    return axes


def finish_axes(ax):
    """Remove the top and right spines and draw the tick marks."""
    despine(ax)
    restore_ticks(ax)


def plot_ppc(pop, indiv, ind_align, stats, dir_pop, dir_ind, dir_pop_group, *, save=True,
             save_path="figures/zebra/zebra_group_ppc.pdf"):
    """Posterior predictive check of the "Approach × group" model.

    Summaries of the heading measured from the neighbor direction, orange
    before and purple after the approach. Data are open markers (bootstrap
    mean and 90% interval), the posterior predictive filled markers (mean
    and 90% HDI of 400 replicated data sets).

    * **a. Population concentration:** mean resultant length in eight
      group-alignment bins (hierarchical bootstrap: zebras, then steps),
      with the population curve (posterior mean, 90% HDI band).
    * **b. Mean direction by neighbor direction** (``dir_pop_group``,
      from :func:`posthoc.ppc_direction_stats` ``by="group_direction"``):
      the circular mean heading relative to the neighbor direction in bins of
      the group's compass heading, the predictor of the mean.
    * **c. Mean direction by alignment** (``dir_pop``, the default
      ``by="alignment"``): the same summary in the alignment bins of a.
      Alignment is not in the mean model, so the model predicts a flat
      offset here; this checks for an effect it leaves out.
    * **d, e. Individuals:** each zebra's mean resultant length and mean
      direction before and after (bootstrap of its steps), labelled by
      flight and track id (``088-1``) and grouped by flight.
    * **f. Each zebra's alignment effect** (``ind_align``, from
      :func:`posthoc.ppc_individual_alignment` and ``stats``): one
      panel per zebra, its posterior-mean curve with 90% HDI band, and the
      data and posterior predictive in thirds of its own alignment range.
    """
    positions = individual_positions(indiv["Track"].unique())
    n_columns = 8
    n_rows = int(np.ceil(len(positions) / n_columns))
    heights = [2.0, 1.9, 1.9, 1.05 * n_rows]
    fig = plt.figure(figsize=(7.2, sum(heights) + 1.6))
    outer = fig.add_gridspec(4, 1, height_ratios=heights, hspace=0.42, left=0.08, right=0.985,
                             top=0.975, bottom=0.055)
    top = outer[0].subgridspec(1, 3, wspace=0.42)
    concentration, by_direction, by_alignment = (fig.add_subplot(top[i]) for i in range(3))
    each_concentration, each_direction = fig.add_subplot(outer[1]), fig.add_subplot(outer[2])
    individual_grid = outer[3].subgridspec(n_rows, n_columns, hspace=0.6, wspace=0.3)
    concentration_label = "Heading concentration\n(resultant length)"

    for _, key, color, _ in CONDITIONS:
        band = stats[f"R_group_{key}"]
        concentration.fill_between(band["grid"], band["low"], band["high"],
                                   color=color, alpha=0.2, lw=0, zorder=1)
        concentration.plot(band["grid"], band["mean"], color=color, lw=1.4, zorder=2)
    draw_binned(concentration, pop, "alignment", 0.008)
    unit_x_axis(concentration)
    unit_y_axis(concentration)
    concentration.set(xlabel="Neighbor alignment", ylabel=concentration_label)

    draw_binned(by_direction, dir_pop_group, "group_direction", 2.5)
    by_direction.set(xlim=(0, 360), xlabel="Neighbor direction")
    by_direction.set_xticks([0, 90, 180, 270, 360], ["N", "E", "S", "W", "N"])
    direction_axis(by_direction, [dir_pop, dir_pop_group])

    draw_binned(by_alignment, dir_pop, "alignment", 0.008)
    unit_x_axis(by_alignment)
    direction_axis(by_alignment, [dir_pop, dir_pop_group])
    by_alignment.set(xlabel="Neighbor alignment", ylabel="")

    draw_individuals(each_concentration, indiv, positions)
    unit_y_axis(each_concentration)
    each_concentration.set_ylabel(concentration_label)
    draw_individuals(each_direction, dir_ind, positions)
    direction_axis(each_direction, [dir_ind])

    for ax, title in ((concentration, "Concentration"), (by_direction, "Direction"),
                      (by_alignment, "Direction"),
                      (each_concentration, "Individuals: concentration"),
                      (each_direction, "Individuals: mean direction")):
        finish_axes(ax)
        ax.set_title(title, fontweight="bold", pad=6)

    individuals = draw_each_individual(fig, individual_grid, positions, ind_align, stats)
    first, last = individuals[0].get_position(), individuals[-1].get_position()
    x_mid = 0.5 * (first.x0 + individuals[n_columns - 1].get_position().x1)
    fig.text(x_mid, last.y0 - 0.03, "Neighbor alignment", ha="center", va="top")
    fig.text(0.015, 0.5 * (first.y1 + last.y0), concentration_label, rotation=90,
             ha="left", va="center")
    fig.text(x_mid, first.y1 + 0.022, "Each zebra: concentration against neighbor alignment",
             ha="center", va="bottom", fontweight="bold")

    panels = (concentration, by_direction, by_alignment, each_concentration, each_direction, individuals[0])
    for ax, letter in zip(panels, "abcdef"):
        box = ax.get_position()
        fig.text(max(box.x0 - (0.065 if box.width > 0.3 else 0.06), 0.004),
                 box.y1 + (0.022 if ax is individuals[0] else 0.012), f"{letter}.",
                 fontsize=10, fontweight="bold", ha="left", va="bottom")

    point = dict(lw=0, ms=LEGEND_MS)
    fig.legend(handles=[
        Line2D([0], [0], color=PRE_COLOR, marker=PRE_MARK, label="Pre", **point),
        Line2D([0], [0], color=POST_COLOR, marker=POST_MARK, label="Post", **point),
        Line2D([0], [0], color="0.3", marker="o", mfc="white", label="Data", **point),
        Line2D([0], [0], color="0.3", marker="o", label="Posterior predictive", **point),
        Line2D([0], [0], color="0.3", lw=1.4, label="Model (90% HDI band)"),
    ], loc="lower center", ncol=5, frameon=False, bbox_to_anchor=(0.5, 0.0),
               columnspacing=0.9, handletextpad=0.3)
    _save(fig, save, save_path)
    return fig
