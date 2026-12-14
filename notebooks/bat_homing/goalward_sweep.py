"""Goalward probability across sector half-widths for the bat vMU fit.

Supplement to the bat homing composite (panel c). For each half-width from
0° to 90°, integrate the population directed-component (von Mises) heading
density over the goal sector (individual offsets set to zero) and take treatment-minus-control
differences within paired posterior draws. Uses the same pinned fit and the
same sector integral as ``layout_data``.

    python notebooks/bat_homing/goalward_sweep.py --data-root PATH \
        --font-dir /path/to/arial-fonts
"""
import argparse
import json
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib import font_manager

from unwrap.link.numpy import circular_modulo, softplus

NB = Path(__file__).resolve().parents[1]
if str(NB) not in sys.path:
    sys.path.insert(0, str(NB))  # the study package

from bat_homing import figure_core as core  # noqa: E402
from bat_homing.layout_data import (  # noqa: E402
    PANEL_C_CLOSE_HALF_WIDTH_DEG, PANEL_C_GOAL_HALF_WIDTH_DEG, PANEL_C_HDI_PROB,
    _goal_window_probability)

OUTPUT_DIR = Path(__file__).resolve().parents[2] / "assets" / "goldshtein-bats-goalward-sweep"
LABELS = ("Control", "Eye cover", "+ Magnet", "+ Anosmia")
PALETTE = ("#0072B2", "#BC7300", "#008664", "#C95118")
HALF_WIDTHS = np.arange(0, 91)


def hdi(x, prob=PANEL_C_HDI_PROB):
    x = np.sort(x)
    m = int(np.floor(prob * x.size))
    i = np.argmin(x[m:] - x[:x.size - m])
    return float(x[i]), float(x[i + m])


def population_parameters(path):
    posterior = xr.open_dataset(path, group="posterior")

    def draws(intercept, effect):
        base = posterior[intercept].values.reshape(-1)
        offsets = posterior[effect].values.reshape(base.size, -1)
        return base[:, None] + np.column_stack([np.zeros(base.size), offsets])

    return (circular_modulo(draws("mu0", "mu_treat")),
            softplus(draws("eta_kappa0", "kappa_treat")))


def sweep(mu, kappa):
    out = {"half_width_degrees": HALF_WIDTHS.tolist(), "groups": {}, "contrasts": {}}
    mass = np.stack([_goal_window_probability(mu, kappa, d) for d in HALF_WIDTHS])
    summary = lambda a: [[float(v.mean()), *hdi(v)] for v in a]
    for i, label in enumerate(LABELS):
        out["groups"][label] = summary(mass[:, :, i])
        if i:
            out["contrasts"][label] = summary(mass[:, :, i] - mass[:, :, 0])
    return out


def plot(result, output_dir):
    d = np.asarray(result["half_width_degrees"])
    marks = (PANEL_C_CLOSE_HALF_WIDTH_DEG, PANEL_C_GOAL_HALF_WIDTH_DEG)
    fig = plt.figure(figsize=(7.2, 2.5))
    ax = fig.add_subplot(fig.add_gridspec(1, 1, left=.06, right=.33, bottom=.17, top=.86)[0])
    ax.plot(d, d / 180, ls="--", color="0.45", lw=.8, label="Uniform")
    for label, color in zip(LABELS, PALETTE):
        g = np.asarray(result["groups"][label])
        ax.fill_between(d, g[:, 1], g[:, 2], color=color, alpha=.18, lw=0)
        ax.plot(d, g[:, 0], color=color, lw=1.1, label=label)
    for x in marks:
        ax.axvline(x, color="0.8", lw=.6, zorder=0)
    ax.set(xlim=(0, 90), ylim=(0, 1), xticks=range(0, 91, 15),
           xlabel="Sector half-width (±°)", ylabel="Goalward probability")
    ax.legend(frameon=False, loc="lower right", handlelength=1.4, fontsize=6, labelspacing=.25, borderaxespad=0)
    ax.text(-.2, 1.1, "a", transform=ax.transAxes, fontweight="bold", fontsize=9, va="top")
    grid = fig.add_gridspec(1, 3, wspace=.12, left=.43, right=.99, bottom=.17, top=.86)
    for i, (label, color) in enumerate(zip(LABELS[1:], PALETTE[1:])):
        a = fig.add_subplot(grid[i])
        c = np.asarray(result["contrasts"][label])
        a.axhline(0, color="0.45", ls="--", lw=.8)
        for x in marks:
            a.axvline(x, color="0.8", lw=.6, zorder=0)
        a.fill_between(d, c[:, 1], c[:, 2], color=color, alpha=.22, lw=0)
        a.plot(d, c[:, 0], color=color, lw=1.1)
        for x in marks:
            a.plot(x, c[x, 0], "o", ms=3.5, mec=color, mfc="white" if x == marks[0] else color,
                   mew=.9, zorder=3)
        a.set(xlim=(0, 90), ylim=(-.25, .07), xticks=range(0, 91, 15))
        a.set_title(f"{label} − Control", fontsize=7)
        if i:
            a.tick_params(labelleft=False)
        else:
            a.set_ylabel("Difference in goalward probability")
            a.text(-.2, 1.1, "b", transform=a.transAxes, fontweight="bold", fontsize=9, va="top")
        if i == 1:
            a.set_xlabel("Sector half-width (±°)")
    output_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(output_dir / f"bat_goalward_sweep.{ext}", dpi=300)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--font-dir", type=Path)
    args = parser.parse_args()
    if args.font_dir:
        for font in sorted(args.font_dir.glob("*.[Tt][Tt][Ff]")):
            font_manager.fontManager.addfont(str(font))
    font_manager.findfont("Arial", fallback_to_default=False)
    mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": .6,
                         "xtick.major.width": .6, "ytick.major.width": .6,
                         "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "pdf.fonttype": 42})
    root = core.prepare_inputs(args.data_root, download=args.download)
    fit = f"fit_cache/{core.FIELD_FITS['harmonic']['vmu']}.nc"
    result = sweep(*population_parameters(root / fit))
    contrasts = {k: np.asarray(v) for k, v in result["contrasts"].items()}
    result["provenance"] = {"fit": fit, "sha256": core.INPUT_HASHES[fit],
                            "data_revision": core.DATA_REVISION, "hdi_prob": PANEL_C_HDI_PROB}
    result["largest_difference_half_width_degrees"] = {
        k: int(d[np.argmin(c[:, 0])]) for k, c in contrasts.items()
        for d in [np.asarray(result["half_width_degrees"])]}
    result["interval_below_zero_up_to_degrees"] = {
        # End of the unbroken run from 1°: every half-width up to this one has its
        # interval below zero. None when the 1° interval does not.
        k: int(np.argmax(np.append(c[1:, 2], 0) >= 0)) or None
        for k, c in contrasts.items()}
    plot(result, args.output_dir)
    (args.output_dir / "bat_goalward_sweep.json").write_text(json.dumps(result, indent=1))
    print(json.dumps({k: result[k] for k in ("largest_difference_half_width_degrees",
                                             "interval_below_zero_up_to_degrees")}))


if __name__ == "__main__":
    main()
