"""Shared style, colours and saving for the zebra figures.

Palette: pre-stimulus is orange, post-stimulus is purple (colorblind-safe).
"""
from pathlib import Path

import numpy as np
import seaborn as sns

from unwrap import plots

#: Publication figures for this study live in
#: <repo>/figures/zebra/, anchored on this file's location so the output does
#: not depend on the kernel cwd (the notebook may run from notebooks/ or from
#: the repository root).
FIG_DIR = Path(__file__).resolve().parents[2] / "figures" / "zebra"

TICK_LEN = 3
TICK_W = 0.6
AX_LW = 0.6
FONT_SZ = 7

EXTRA_RC = {
    # Math text (e.g. rad$^{-1}$) in the figure font, not DejaVu.
    "mathtext.fontset": "custom", "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic", "mathtext.default": "regular",
    # Name a calligraphic font too: its default ("cursive") is looked up
    # when the custom fontset loads, and logs a findfont message when no
    # cursive font is installed. No figure uses \mathcal.
    "mathtext.cal": "Arial:italic",
    "font.size": FONT_SZ,
    "axes.labelsize": FONT_SZ,
    "axes.titlesize": FONT_SZ,
    "legend.fontsize": FONT_SZ,
    "xtick.labelsize": FONT_SZ,
    "ytick.labelsize": FONT_SZ,
    "axes.linewidth": AX_LW,
    "xtick.major.width": TICK_W,
    "ytick.major.width": TICK_W,
    "xtick.major.size": TICK_LEN,
    "ytick.major.size": TICK_LEN,
}


set_style, _save = plots.study_style(FIG_DIR, EXTRA_RC)


COLORBLIND = sns.color_palette("colorblind")
PRE_COLOR = COLORBLIND[1]  # orange
POST_COLOR = COLORBLIND[4]  # purple

# Marker scheme.
PRE_MARK = "s"  # square
POST_MARK = "o"  # circle

MARKER_SHRINK = 0.70

LEGEND_MS = 5 * MARKER_SHRINK


def restore_ticks(ax):
    plots.tick_style(ax, width=TICK_W, length=TICK_LEN)


def despine(ax):
    plots.despine(ax)
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(AX_LW)
    restore_ticks(ax)


ESTIMATE_COLOR = COLORBLIND[0]       # posterior estimates (blue of the same palette)
OBS_COLOR = "#3a3a3a"        # observations (house dark grey)

#: Display names of the models (keys of ``models.MODELS`` and ``consensus.STUDY_FITS``).
MODEL_LABELS = {"Approach only": "Approach only", "+ focal speed": "+ Focal speed",
                "+ neighbor speed": "+ Neighbor speed",
                "+ neighbor distance": "+ Neighbor distance",
                "+ neighbor alignment": "+ Neighbor alignment",
                "Neighbor direction": "Neighbor direction",
                "+ previous heading": "+ Previous heading & shared direction",
                "+ each neighbor": "+ Each neighbor",
                "+ speed and distance": "+ Speed & distance"}


def color_shades(color, n, lo=0.45, hi=1.0):
    """``n`` shades of ``color`` from light (mixed with white) to full."""
    from matplotlib.colors import to_rgb
    c = np.array(to_rgb(color))
    return [tuple(1 - t * (1 - c)) for t in np.linspace(lo, hi, n)]
