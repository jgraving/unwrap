"""Shared style, colours and saving for the locust decision figures.

The bimodal model ("Vec. encoding") is orange and the unimodal model ("Optic
flow") is blue, as in the paper figure.
"""
from pathlib import Path

import numpy as np

from unwrap import plots

#: Publication figures for this study live in
#: <repo>/figures/locust/, anchored on this file's location so the output
#: does not depend on the kernel cwd (the notebook may run from notebooks/
#: or from the repository root).
FIG_DIR = Path(__file__).resolve().parents[2] / "figures" / "locust"

FONT_SZ = 8
AX_LW = 1.0
TICK_W = 1.0
LINE_W = 1.0

BIMODAL = "#de8f05"   # Vec. encoding (seaborn colorblind orange)
UNIMODAL = "#0173b2"  # Optic flow (seaborn colorblind blue)
OBSERVED = "#3a3a3a"     # observations (the paper's colour by role)

EXTRA_RC = {
    "font.size": FONT_SZ,
    "axes.linewidth": AX_LW,
    "xtick.major.width": TICK_W,
    "ytick.major.width": TICK_W,
    "lines.linewidth": LINE_W,
}


set_style, _save = plots.study_style(FIG_DIR, EXTRA_RC)


def density_disc(ax, edge_radius, density_max):
    """Polar axis for a density drawn outward from the circle at
    ``edge_radius``, with the four directions in degrees."""
    ax.spines["polar"].set_visible(False)
    ax.set_ylim(0, edge_radius + density_max * 1.2)
    ax.set_xlim(-np.pi, np.pi)
    ax.set_yticks([edge_radius, edge_radius + 0.5])
    ax.set_yticklabels(["", ""])
    ax.set_xticks([-np.pi / 2, 0, np.pi / 2, np.pi])
    ax.set_xticklabels(["−90°", "0°", " 90°", "±180°     "])
    ax.tick_params(axis="x", pad=-4)


def despine(ax):
    plots.despine(ax)
    for sp in ax.spines.values():
        sp.set_linewidth(AX_LW)
    ax.tick_params(axis="both", which="both",
                   bottom=True, top=False, left=True, right=False,
                   width=TICK_W)
