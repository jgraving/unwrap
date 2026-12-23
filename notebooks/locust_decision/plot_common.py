"""Shared style, colours and saving for the locust decision figures.

The bimodal model ("Vec. encoding") is orange and the unimodal model ("Optic
flow") is blue, as in the paper figure.
"""
from pathlib import Path

import matplotlib.lines as mlines
import matplotlib.legend_handler as ml_handler
import matplotlib.patches as mpatches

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


def set_style():
    """One figure style for every figure in this notebook (the shared house
    convention from ``unwrap.plots`` plus the study's type size; figures are
    saved 300 dpi under ``FIG_DIR`` while rendering 100 dpi inline)."""
    _plots.set_style(FIG_DIR, _EXTRA_RC)


def _save(fig, save, save_path):
    """Write ``fig`` to ``save_path`` (a repo-relative path such as
    ``figures/locust/x.pdf``) through the house two-res saver. The file
    format follows the path's suffix."""
    if not save:
        return
    _plots.save_by_path(fig, FIG_DIR, save_path)


def _despine(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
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
