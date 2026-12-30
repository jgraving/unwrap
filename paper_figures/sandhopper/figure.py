"""Draw the sandhopper figure of the paper from the saved results in ``results/figure/``.

The headings are downloaded (``data.py``, needs pyreadr) and shown relative to the saved
fitted directions. Nothing is fitted. Needs Arial::

    python paper_figures/sandhopper/figure.py [--output-dir DIR] [--font-dir DIR]
"""
import argparse
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from unwrap.plots import resolve_fonts
from unwrap.plots.export import check_pdf_fonts, save_pdf

from data import load

HERE = Path(__file__).parent
OUTPUT = HERE.parents[1] / "assets" / "paper_figures" / "sandhopper"
GREY, BLUE, DARK, AMBER = "#9e9e9e", "#2f64ad", "#3a3a3a", "#f4a300"


def deviations(directions):
    """Each heading minus its fitted direction, in degrees from -180 to 180."""
    headings = np.degrees(load()["y"])[directions.individual, directions.release - 1]
    return (headings - directions.direction + 180) % 360 - 180


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--output-dir", type=Path, default=OUTPUT)
    parser.add_argument("--font-dir", type=Path, help="directory with Arial .ttf files")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    resolve_fonts(args.font_dir, italic=True)
    mpl.rcParams.update({
        "font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6, "pdf.fonttype": 42,
        "axes.spines.top": False, "axes.spines.right": False, "xtick.major.width": 0.6,
        "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "axes.labelsize": 7, "legend.frameon": False, "legend.fontsize": 6.5,
        "text.color": "#222222", "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic"})
    data = HERE / "results/figure"
    individuals = pd.read_csv(data / "individuals.csv").sort_values("R_constant").reset_index(drop=True)
    directions = pd.read_csv(data / "directions.csv")
    expected = pd.read_csv(data / "expected.csv")
    n = len(individuals)
    y = np.arange(1, n + 1)
    row = pd.Series(y, index=individuals.individual)

    fig, axes = plt.subplots(1, 4, figsize=(7.05, 4.1), sharey=True,
                             gridspec_kw=dict(wspace=0.2, width_ratios=[1.1, 1, 1, 1]))
    a, b, c, d = axes

    a.axvline(0, color=GREY, lw=0.6, ls=(0, (3, 2)), zorder=0)
    a.plot(deviations(directions), row[directions.individual], "o", ms=2, mew=0, color=DARK, alpha=0.75)
    a.set(xlim=(-180, 180), xticks=[-180, -90, 0, 90, 180], ylim=(0, n + 1), yticks=[1, 20, 40, 59],
          xlabel="Heading relative to the\nanimal's mean direction (°)",
          ylabel="Animals, from least to most consistent")

    for name, color, label in (("constant", GREY, "Shared $\\kappa$"),
                               ("log", BLUE, "Individual $\\kappa$")):
        e = expected[expected.model == name].sort_values("rank")
        b.fill_betweenx(e["rank"], e.low, e.high, color=color, alpha=0.4 if name == "constant" else 0.3, lw=0,
                        label=f"{label}, expected")
    b.plot(individuals.R_constant, y, "o", ms=2.2, mew=0, color=DARK, label="Observed")
    b.set(xlim=(0, 1), xticks=[0, 0.5, 1], xticklabels=["0", "0.5", "1"],
          xlabel="Residual mean\nresultant length")

    c.axvspan(individuals.kappa_constant_low[0], individuals.kappa_constant_high[0], color=GREY,
              alpha=0.45, lw=0)
    c.hlines(y, individuals.kappa_log_low, individuals.kappa_log_high, color=BLUE, lw=0.6, alpha=0.6)
    c.plot(individuals.kappa_log, y, "o", ms=2.2, mew=0, color=BLUE)
    c.set(xscale="log", xlabel="Within-individual\nconcentration, $\\kappa$")
    c.set_xticks([0.1, 1, 10, 100, 1000], ["0.1", "1", "10", "100", "1000"])
    c.minorticks_off()

    gain = individuals.elpd_log - individuals.elpd_constant
    better = gain > 0
    d.barh(y, gain, height=1, color=np.where(better, BLUE, GREY), lw=0)
    d.axvline(0, color=DARK, lw=0.6, ls=(0, (3, 2)))
    d.text(3.9, 27, f"Individual: {better.sum()}", color=BLUE, ha="right", va="center")
    d.text(3.9, 23.5, f"Shared: {(~better).sum()}", color="#757575", ha="right", va="center")
    d.set(xlabel="ELPD difference\n(individual − shared $\\kappa$)", xticks=[-2, 0, 2, 4])

    titles = ("Headings", "Consistency", "Concentration", "Prediction")
    for ax, letter, title in zip(axes, "abcd", titles):
        ax.text(-0.02, 1.02, f"{letter}.", transform=ax.transAxes, fontweight="bold", fontsize=9.5)
        ax.text(0.12, 1.02, title, transform=ax.transAxes, fontweight="bold", fontsize=8)
    fig.legend(*b.get_legend_handles_labels(), loc="lower center", ncols=3,
               bbox_to_anchor=(0.5, 0.92))
    save_pdf(fig, args.output_dir / "sandhopper_consistency.pdf")
    fig.savefig(args.output_dir / "sandhopper_consistency.png", dpi=300, bbox_inches="tight",
                pad_inches=0.01)
    print(check_pdf_fonts(args.output_dir / "sandhopper_consistency.pdf"))
    print(gain.describe(), (gain > 0).sum(), gain.sum())


if __name__ == "__main__":
    main()
