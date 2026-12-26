"""The onset of directed flight in six example flights.

Supplement to the bat homing composite (panel d). For each flight, it draws the
route with the directedness of each step, the cumulative directedness (the running
sum of the steps' log odds, with its pointwise 90% HDI), and the posterior
of the onset (:func:`bat_homing.directedness.onset_probability`). The flights were
chosen to show where one switch describes a flight well and where it does not.

    python notebooks/bat_homing/onset_examples.py --data-root PATH \
        --font-dir /path/to/arial-fonts
"""
import argparse
import json
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

NB = Path(__file__).resolve().parents[1]
if str(NB) not in sys.path:
    sys.path.insert(0, str(NB))  # the study package

from unwrap.datasets import bat_homing_lake_outline_path  # noqa: E402
from unwrap.intervals import linear_hdi  # noqa: E402
from unwrap.link.numpy import inverse_logit  # noqa: E402

from bat_homing import figure_core as core, figures, panels, plots, posthoc  # noqa: E402
from bat_homing.layout_data import flight_log_ratios  # noqa: E402

OUTPUT_DIR = Path(__file__).resolve().parents[2] / "assets" / "goldshtein-bats-onset-examples"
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


def example_flights(data_root):
    """What is drawn for each flight of :data:`EXAMPLES`, by tag."""
    flights = {}
    for tag, steps, usable, log_ratio in flight_log_ratios(data_root):
        if int(tag) not in EXAMPLES:
            continue
        probability = posthoc.onset_probability(log_ratio, usable)
        cumulative = np.cumsum(np.where(usable[:, None], log_ratio, 0.0), axis=0)
        directedness = inverse_logit(log_ratio).mean(axis=1)
        flights[int(tag)] = {
            "steps": steps,
            "directedness": np.where(usable, directedness, np.nan),
            "cumulative": np.stack([cumulative.mean(axis=1), *linear_hdi(cumulative, .90, axis=1)]),
            "remaining_km": np.arange(len(steps))[::-1] * core.STEP_LENGTH_M / 1000,
            "probability": probability[:-1],
            "onset": posthoc.summarize_onset(probability)}
    return flights


def map_limits(positions, ratio):
    """Limits around a route for a map with this ratio of width to height."""
    low, high = positions.min(axis=0), positions.max(axis=0)
    width, height = (high - low) * 1.16 + 100
    height = max(height, width / ratio)
    x, y = (low + high) / 2
    return (x - height * ratio / 2, x + height * ratio / 2), (y - height / 2, y + height / 2)


def draw_route(ax, flight, maps):
    steps = flight["steps"]
    positions = steps[["x_m", "y_m"]].to_numpy()
    ratio = ax.bbox.width / ax.bbox.height
    treatment = int(steps["treatment"].iloc[0])
    xlim, ylim = map_limits(positions, ratio)
    figures.draw_trajectory_map(
        ax, maps["map_data"], steps, maps["colors"][treatment], xlim, ylim,
        scores=pd.Series(flight["directedness"], index=steps.index))
    ax.set(xlim=xlim, ylim=ylim)
    ax.plot(*positions[flight["onset"][1]], "o", ms=5, mfc=ONSET_COLOR, mec="white", mew=.8, zorder=8)
    ax.spines[["top", "right"]].set_visible(True)
    left, bottom = xlim[0] + .06 * (xlim[1] - xlim[0]), ylim[0] + .925 * (ylim[1] - ylim[0])
    ax.plot([left, left + 500], [bottom, bottom], color=figures.INK, lw=1.1, zorder=7)
    ax.text(left, bottom + .015 * (ylim[1] - ylim[0]), "500 m", fontsize=5.5, zorder=7)


def draw_evidence(top, bottom, flight):
    """The cumulative directedness above the posterior of the onset."""
    remaining = flight["remaining_km"]
    low, median, high = remaining[list(flight["onset"])]
    for ax in (top, bottom):
        ax.axvspan(low, high, color=ONSET_COLOR, alpha=.18, lw=0)
        ax.axvline(median, color=ONSET_COLOR, lw=.9)
        ax.set_xlim(remaining[0] + .05, -.05)
        ax.locator_params(axis="x", nbins=4, integer=True)
    top.axhline(0, color="0.75", lw=.6, ls="--", zorder=0)
    start = remaining[0] + core.STEP_LENGTH_M / 1000
    mean, lower, upper = np.column_stack([np.zeros(3), flight["cumulative"]])
    distance = np.r_[start, remaining]
    top.fill_between(distance, lower, upper, color="#3a3a3a", alpha=.25, lw=0)
    top.plot(distance, mean, color="#3a3a3a", lw=.9)
    top.tick_params(labelbottom=False)
    top.locator_params(axis="y", nbins=5)
    bottom.fill_between(remaining, 0, flight["probability"], step="mid", color=ONSET_COLOR, lw=.6)
    bottom.set(yticks=[], ylim=(0, None))


def plot(flights, maps, output_dir):
    fig = plt.figure(figsize=(7.2, 4.55))
    grid = fig.add_gridspec(3, len(EXAMPLES), height_ratios=(2.5, 1.45, .6), left=.105, right=.992,
                            top=.86, bottom=.14, hspace=.16, wspace=.42)
    rows = []
    for column, (tag, note) in enumerate(EXAMPLES.items()):
        flight = flights[tag]
        route, top, bottom = axes = [fig.add_subplot(grid[row, column]) for row in range(3)]
        draw_route(route, flight, maps)
        draw_evidence(top, bottom, flight)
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
    fig.text(.54, .075, "Path distance remaining (km)", ha="center")
    key = fig.add_axes((.11, .045, .13, .014))
    bar = fig.colorbar(mpl.cm.ScalarMappable(norm=figures.HEATMAP_NORM, cmap=figures.DIRECTEDNESS_CMAP),
                       cax=key, orientation="horizontal")
    bar.outline.set_linewidth(.5)
    bar.ax.set_title("Directedness", fontsize=6.5, pad=2)
    bar.ax.set_xticks((0, .5, 1), labels=("0", "0.5", "1"), fontsize=6)
    fig.legend(handles=[
        Line2D([], [], color=ONSET_COLOR, marker="o", ms=5, mec="white", lw=.9, label="Onset (median, 90% HDI shaded)"),
        Line2D([], [], color=figures.INK, marker="X", ls="none", ms=4.5, mec="white", label="Release site"),
        Line2D([], [], color=figures.INK, marker="*", ls="none", ms=6.5, mec="white", label="Roost")],
        loc="lower right", bbox_to_anchor=(.995, .0), ncols=3, frameon=False, fontsize=6.5)
    output_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_dir / "bat_onset_examples.pdf",
                metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(output_dir / "bat_onset_examples.png", dpi=300)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--font-dir", type=Path)
    args = parser.parse_args()
    core.resolve_fonts(args.font_dir)
    mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": .6,
                         "xtick.major.width": .6, "ytick.major.width": .6,
                         "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42})
    root = core.prepare_inputs(args.data_root, download=args.download)
    tracks, _, _ = core.model_table(root)
    maps = panels.map_inputs(tracks, bat_homing_lake_outline_path(data_root=root), plots)
    flights = example_flights(root)
    plot(flights, maps, args.output_dir)
    fit = f"fit_cache/{core.FIELD_FITS['harmonic']['vmu']}.nc"
    result = {"onset_km_before_end": {
                  tag: dict(zip(("hdi_start", "median", "hdi_end"),
                                (round(float(flights[tag]["remaining_km"][step]), 2)
                                 for step in flights[tag]["onset"]))) for tag in EXAMPLES},
              "provenance": {"fit": fit, "sha256": core.INPUT_HASHES[fit],
                             "data_revision": core.DATA_REVISION, "hdi_prob": .90}}
    (args.output_dir / "bat_onset_examples.json").write_text(json.dumps(result, indent=1) + "\n")


if __name__ == "__main__":
    main()
