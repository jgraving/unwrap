"""Draw the comparison of the hidden Markov model (HMM) with the study's mixture, a
figure of the paper's appendix, in the style of the paper's bat figure. Open dots are the
von Mises-uniform mixture (vMU) and filled dots the HMM.

    python figure.py [--font-dir DIR]
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

from unwrap.plots import resolve_fonts
from unwrap.plots.export import check_pdf_fonts

from bat_homing.checks.hmm.steps import RESULTS, TREATMENTS

OUTPUT_DIR = Path(__file__).resolve().parents[4] / "assets" / "bat_homing" / "hmm"

#: The colors of the treatments in the paper's bat figure.
PALETTE = ("#0072B2", "#BC7300", "#008664", "#C95118")
INK = "#222222"
#: The model with one effect of covered eyes: its name and color in the paper's bat figure.
POOLED_LABEL, POOLED_COLOR = "Pooled treatments", "#6e6e6e"
EFFECTS = (("kappa", "Concentration of\ndirected headings, Δ$\\kappa$"),
           ("w", "Directed component\nweight, Δ$\\omega$"),
           ("goalward_30", "Directed headings\nwithin ±30°"),
           ("goalward_90", "Directed headings\nwithin ±90°"),
           ("goalward_30_all", "All headings\nwithin ±30°"))


def style():
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 7, "axes.linewidth": 0.6, "axes.spines.top": False,
        "axes.spines.right": False, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "pdf.fonttype": 42, "axes.labelsize": 7,
        "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.unicode_minus": True,
        "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic"})


def effects_panel(axes, effects):
    table = effects[effects["kind"] == "minus control"].set_index(["model", "quantity", "coding", "group"])
    columns = [("full", group, color) for group, color in zip(TREATMENTS[1:], PALETTE[1:])]
    columns.append(("pooled", "Eyes covered", POOLED_COLOR))
    for ax, (quantity, title) in zip(axes, EFFECTS):
        ax.axhline(0, color="#777777", lw=0.6, ls=(0, (3, 2)), zorder=0)
        ax.axvline(2.5, color="#c8c8c8", lw=0.5, zorder=0)
        for x, (coding, group, color) in enumerate(columns):
            for model, shift in (("mixture", -0.17), ("hmm", 0.17)):
                mean, lo, hi = table.loc[(model, quantity, coding, group), ["mean", "lo", "hi"]]
                ax.errorbar(x + shift, mean, yerr=[[mean - lo], [hi - mean]], fmt="o", color=color, ms=3.8,
                            markerfacecolor=color if model == "hmm" else "white", markeredgewidth=0.75,
                            elinewidth=0.8, capsize=1.8, capthick=0.7)
        ax.set_title(title, fontsize=7)
        ax.set(xlim=(-0.5, 3.5), xticks=[])
        ax.spines["bottom"].set_visible(False)
        ax.yaxis.set_major_locator(MaxNLocator(4, steps=[1, 2, 5, 10]))
    # the four probabilities and shares have one scale
    for ax in axes[1:]:
        ax.set(ylim=(-0.27, 0.07), yticks=[-0.2, -0.1, 0])


def left_out_panel(ax, scores):
    """The ELPD difference with its standard error over bats, in total and by treatment."""
    difference = scores["elpd_hmm_full"] - scores["elpd_mixture_full"]
    rows = [("Total", INK, difference)]
    rows += [(t, c, difference[scores["treatment"] == g + 1]) for g, (t, c) in enumerate(zip(TREATMENTS, PALETTE))]
    for y, (_, color, d) in enumerate(rows):
        ax.errorbar(d.sum(), y, xerr=np.sqrt(len(d)) * d.std(ddof=1), fmt="o", color=color, ms=4.2,
                    elinewidth=1, capsize=2.2, capthick=0.8)
    ax.axvline(0, color="k", lw=0.8, ls="--", zorder=0)
    ax.set(ylim=(4.5, -0.5), yticks=range(5), xlabel="ELPD difference\n(HMM − vMU)")
    ax.set_yticklabels([label for label, _, _ in rows], fontsize=7)
    for tick, (_, color, _) in zip(ax.get_yticklabels(), rows):
        tick.set_color(color)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)


def coding_panel(ax, scores):
    """The ELPD of the model with each set of treatment terms minus that of the pooled model."""
    codings = (("pooled", POOLED_LABEL.replace(" ", "\n")), ("full", "All treatments"), ("null", "No treatments"))
    ax.axvline(0, color="k", lw=0.8, ls="--", zorder=0)
    for y, (coding, _) in enumerate(codings):
        for model, shift in (("mixture", -0.15), ("hmm", 0.15)):
            d = scores[f"elpd_{model}_{coding}"] - scores[f"elpd_{model}_pooled"]
            ax.errorbar(d.sum(), y + shift, xerr=np.sqrt(len(d)) * d.std(ddof=1) or None, fmt="o", color=INK,
                        ms=4.2, markerfacecolor=INK if model == "hmm" else "white", markeredgewidth=0.75,
                        elinewidth=1, capsize=2.2, capthick=0.8)
    ax.set(ylim=(2.6, -0.6), yticks=range(3), xlabel="ELPD difference")
    ax.set_yticklabels([label for _, label in codings], fontsize=7)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)


def residual_panel(ax, residual, reference):
    for model, label, line in (("mixture", "vMU", (0, (4, 2))), ("hmm", "HMM", "-")):
        t = residual[residual["model"] == model]
        ax.fill_between(t["separation_m"], t["lo"], t["hi"], color="#9e9e9e" if model == "mixture" else INK,
                        alpha=0.25, lw=0)
        ax.plot(t["separation_m"], t["mean"], color=INK, lw=1.2, ls=line, label=label)
    t = reference[reference["model"] == "hmm"]
    ax.plot(t["separation_m"], t["null_hi"], color="#9e9e9e", lw=0.8, ls=":", label="Random")
    ax.set(xlabel="Distance between steps (m)", ylabel="Correlation", ylim=(0, 0.85), xlim=(0, 610))
    ax.legend(frameon=False, loc="upper right", handlelength=2.2, borderaxespad=0.1)


def onset_curves_panel(ax, curves):
    """The directedness of the steps around the onset of directed flight."""
    x = curves["distance_km"]
    for key, label, color, line in (("mixture", "vMU, each heading alone", INK, (0, (4, 2))),
                                    ("hmm_at_mixture_onset", "HMM, each heading alone", INK, "-"),
                                    ("hmm_states_at_mixture_onset", "HMM, whole sequence of headings", "#2f64ad", "-")):
        ax.fill_between(x, curves[f"{key}_lo"], curves[f"{key}_hi"], color="#9e9e9e" if line != "-" else color,
                        alpha=0.25, lw=0)
        ax.plot(x, curves[f"{key}_mean"], color=color, lw=1.2, ls=line, label=label)
    ax.axvline(0, color="#c8c8c8", lw=0.6, zorder=0)
    ax.set(xlim=(-1, 3), ylim=(0, 1), xticks=range(-1, 4), yticks=(0, 0.5, 1), ylabel="Directedness",
           xlabel="Path distance from the vMU onset of directed flight (km)")
    ax.legend(frameon=False, loc="lower right", handlelength=2.2, borderaxespad=0.1)


def onsets_panel(ax, onsets):
    """The onset of each bat in both models."""
    km = onsets.dropna(subset=["onset_mixture", "onset_states"])
    ax.axline((0, 0), slope=1, color="#777777", lw=0.6, ls=(0, (3, 2)), zorder=0)
    for treatment, color in enumerate(PALETTE, 1):
        t = km[km["treatment"] == treatment]
        ax.plot(t["onset_mixture"] * 0.02, t["onset_states"] * 0.02, "o", color=color, ms=3.4, alpha=0.8,
                markeredgewidth=0, clip_on=False)
    ax.set(xlim=(0, 8), ylim=(0, 8), xticks=(0, 4, 8), yticks=(0, 4, 8), aspect="equal",
           xlabel="Onset, vMU (km)", ylabel="Onset, HMM (km)")


def draw(results):
    effects, scores, residual, reference, onsets, curves = (pd.read_csv(Path(results) / f"{name}.csv") for name in (
        "effects", "group_loo", "residual_autocorrelation_individuals", "residual_autocorrelation",
        "onset", "onset_curves"))
    style()
    fig = plt.figure(figsize=(180 / 25.4, 160 / 25.4))
    top = fig.add_gridspec(1, 5, left=0.055, right=0.99, top=0.885, bottom=0.69, wspace=0.38)
    low = fig.add_gridspec(1, 3, left=0.085, right=0.99, top=0.595, bottom=0.41, wspace=0.55,
                           width_ratios=[1, 0.85, 1.15])
    effects_panel([fig.add_subplot(cell) for cell in top], effects)
    left_out_panel(fig.add_subplot(low[0]), scores)
    coding_panel(fig.add_subplot(low[1]), scores)
    residual_panel(fig.add_subplot(low[2]), residual, reference)
    onset = fig.add_gridspec(1, 2, left=0.085, right=0.99, top=0.265, bottom=0.075, wspace=0.3,
                             width_ratios=[1.5, 1])
    onset_curves_panel(fig.add_subplot(onset[0]), curves)
    onsets_panel(fig.add_subplot(onset[1]), onsets)
    markers = [Line2D([], [], ls="none", marker="o", ms=3.8, color=INK, markeredgewidth=0.75,
                      markerfacecolor=face, label=label) for face, label in (("white", "vMU"), (INK, "HMM"))]
    fig.legend(handles=markers, loc="upper right", bbox_to_anchor=(0.995, 1.0), ncol=2, frameon=False,
               handletextpad=0.2)
    for x, label, color in ((0.36, "Eye cover", PALETTE[1]), (0.455, "+ Magnet", PALETTE[2]),
                            (0.55, "+ Anosmia", PALETTE[3]), (0.655, POOLED_LABEL, POOLED_COLOR)):
        fig.text(x, 0.973, label, fontsize=7.5, color=color)
    for letter, title, x, y in (("a.", "Treatment − control", 0.008, 0.973), ("b.", "Model comparison", 0.008, 0.622),
                                ("c.", "Treatment", 0.325, 0.622),
                                ("d.", "Residual autocorrelation", 0.66, 0.622),
                                ("e.", "Directedness around the onset", 0.008, 0.292),
                                ("f.", "Onset of each individual", 0.66, 0.292)):
        fig.text(x, y, letter, fontsize=10, fontweight="bold")
        fig.text(x + 0.028, y, title, fontsize=8.5, fontweight="bold")
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--font-dir", type=Path, help="folder with the Arial fonts, if they are not installed")
    args = parser.parse_args()
    resolve_fonts(args.font_dir, italic=True)
    fig = draw(args.results)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output_dir / "bat_hmm.pdf", metadata={"CreationDate": None})
    fig.savefig(args.output_dir / "bat_hmm.png", dpi=300)
    check_pdf_fonts(args.output_dir / "bat_hmm.pdf")


if __name__ == "__main__":
    main()
