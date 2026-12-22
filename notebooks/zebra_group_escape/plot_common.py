"""Shared style, colours and saving for the zebra figures.

Palette: pre-stimulus is orange, post-stimulus is purple (colorblind-safe).
"""
from pathlib import Path

import warnings

import numpy as np
import seaborn as sns

from unwrap import plots as _plots

#: Publication figures for this study live in
#: <repo>/figures/zebra/, anchored on this file's location so the output does
#: not depend on the kernel cwd (the notebook may run from notebooks/ or from
#: the repository root).
FIG_DIR = Path(__file__).resolve().parents[2] / "figures" / "zebra"

TICK_LEN = 3
TICK_W = 0.6
AX_LW = 0.6
FONT_SZ = 7

_EXTRA_RC = {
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


def set_style():
    """Consistent figure style across the notebook (the shared house
    convention from ``unwrap.plots`` plus the study's small type additions;
    figures under ``FIG_DIR``)."""
    _plots.set_style(FIG_DIR, _EXTRA_RC)


_CB = sns.color_palette("colorblind")
PRE_COLOR = _CB[1]  # orange
POST_COLOR = _CB[4]  # purple

# Marker scheme.
PRE_MARK = "s"  # square
POST_MARK = "o"  # circle

MARKER_SHRINK = 0.70
SCALE_S = MARKER_SHRINK**2

S_GROUP_POLAR = 18 * SCALE_S
S_EMP_POLAR = 8 * SCALE_S

LEGEND_MS = 5 * MARKER_SHRINK


def _save(fig, save, save_path):
    """Write ``fig`` to ``save_path`` (a repo-relative path such as
    ``figures/zebra/x.pdf``) through the house two-res saver. The file
    format follows the path's suffix."""
    if not save:
        return
    _plots.save_by_path(fig, FIG_DIR, save_path)


def _tight_layout(fig):
    """``fig.tight_layout()`` without the benign 'Axes are not compatible'
    UserWarning: this grid carries inset/twin axes that tight_layout skips
    around, so the layout is correct and the warning is noise the published
    notebook should not surface."""
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message="This figure includes Axes that are not compatible with "
                    "tight_layout",
            category=UserWarning)
        fig.tight_layout()


def _restore_ticks(ax):
    _plots.tick_style(ax, width=TICK_W, length=TICK_LEN)


def _despine(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(AX_LW)
    _restore_ticks(ax)


ESTIMATE_COLOR = _CB[0]       # posterior estimates (blue of the same palette)
OBS_COLOR = "#3a3a3a"        # observations (house dark grey)

#: Display names of the models (``posthoc.MODELS`` keys, which also
#: name the fit caches, stay as they are).
MODEL_LABELS = {"Approach only": "Approach only", "Self": "+ Focal speed",
                "+ neighbor speed": "+ Neighbor speed",
                "+ others' motion": "+ Neighbor distance",
                "+ neighbor alignment": "+ Neighbor alignment"}


def _shades(color, n, lo=0.45, hi=1.0):
    """``n`` shades of ``color`` from light (mixed with white) to full."""
    from matplotlib.colors import to_rgb
    c = np.array(to_rgb(color))
    return [tuple(1 - t * (1 - c)) for t in np.linspace(lo, hi, n)]
