"""Shared style, colours and saving for the locust decision figures.

The bimodal model ("Vec. encoding") is orange and the unimodal model ("Optic
flow") is blue, as in the paper figure.
"""
from pathlib import Path

import matplotlib.lines as mlines
import matplotlib.legend_handler as ml_handler
import matplotlib.patches as mpatches
import numpy as np

from unwrap import plots as _plots

#: Publication figures for this study live in
#: <repo>/figures/locust/, anchored on this file's location so the output
#: does not depend on the kernel cwd (the notebook may run from notebooks/
#: or from the repository root).
FIG_DIR = Path(__file__).resolve().parents[2] / "figures" / "locust"

FONT_SZ = 8
AX_LW = 1.0
TICK_W = 1.0
LINE_W = 1.0

BIMODAL = "tab:orange"   # Vec. encoding
UNIMODAL = "tab:blue"    # Optic flow
OBSERVED = "#3a3a3a"     # observations (the paper's colour by role)
MODEL_RED = BIMODAL      # the bimodal model's posterior predictive curves (as in the paper figure)

_EXTRA_RC = {
    "font.size": FONT_SZ,
    "axes.linewidth": AX_LW,
    "xtick.major.width": TICK_W,
    "ytick.major.width": TICK_W,
    "lines.linewidth": LINE_W,
}

#: Heading tick labels on linear axes, in degrees as in the paper figure.
DEGREE_TICKS = ["\u2212180\u00b0", "\u221290\u00b0", "0\u00b0", "90\u00b0", "180\u00b0"]


set_style, _save = _plots.study_style(FIG_DIR, _EXTRA_RC)


def _density_disc(ax, edge_radius, density_max):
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


def _despine(ax):
    _plots.despine(ax)
    for sp in ax.spines.values():
        sp.set_linewidth(AX_LW)
    ax.tick_params(axis="both", which="both",
                   bottom=True, top=False, left=True, right=False,
                   width=TICK_W)


def _density_legend_handler(color, linestyle=None, alpha=0.25, linewidth=1.5):
    """Legend handler: filled patch (alpha) + centre line, for density bands."""
    class HandlerLineInPatch(ml_handler.HandlerBase):
        def create_artists(self, legend, orig_handle, xdescent, ydescent,
                           width, height, fontsize, trans):
            patch = mpatches.Rectangle(
                xy=(-xdescent, -ydescent), width=width, height=height,
                facecolor=color, edgecolor="none", alpha=alpha, transform=trans,
            )
            line = mlines.Line2D(
                [-0.05 * width, 1.05 * width], [0.5 * height, 0.5 * height],
                color=color, linestyle=linestyle if linestyle else "-",
                linewidth=linewidth, transform=trans,
            )
            return [patch, line]
    return HandlerLineInPatch()
