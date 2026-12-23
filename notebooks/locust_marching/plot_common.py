"""Shared style, colours and saving for the locust marching figures.

Density series are red and order series are purple, as in the drawings of the
stimulus and the 2D order/density key.
"""
from pathlib import Path
import warnings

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

_EXTRA_RC = {
    "font.size": FONT_SZ,
    "axes.linewidth": AX_LW,
    "xtick.major.width": TICK_W,
    "ytick.major.width": TICK_W,
    "lines.linewidth": LINE_W,
}


def set_style():
    """One figure style for every figure in this notebook (the shared house
    convention from ``unwrap.plots`` plus the study's type size; figures are
    saved 300 dpi under ``FIG_DIR`` while rendering 100 dpi inline)."""
    _plots.set_style(FIG_DIR, _EXTRA_RC)


def _save(fig, save, save_path, transparent=False):
    """Write ``fig`` to ``save_path`` (a repo-relative path such as
    ``figures/locust/x.pdf``) through the house two-res saver. The file
    format follows the path's suffix."""
    if not save:
        return
    _plots.save_by_path(fig, FIG_DIR, save_path, transparent=transparent)


def _tight_layout(fig):
    """``fig.tight_layout()`` without the benign 'Axes are not compatible'
    UserWarning: these grids carry colorbar/inset axes that tight_layout
    skips around, so the layout is correct and the warning is noise the
    published notebook should not surface."""
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message="This figure includes Axes that are not compatible with "
                    "tight_layout",
            category=UserWarning)
        fig.tight_layout()


def _lerp(a, b, t):
    return (1.0 - t) * np.asarray(a, float) + t * np.asarray(b, float)


def cell_color(order_idx, density_idx, n_rows, n_cols,
               tmin=0.10, tmax=0.95,
               blue=(0.10, 0.25, 1.00),
               red=(1.00, 0.15, 0.15),
               gamma=1.15,
               mix="max"):
    """Deep-purple 2D colormap: black->red (order, top->bottom) + black->blue
    (density, left->right). Returns an RGB tuple."""
    to = order_idx / max(n_rows - 1, 1)
    td = density_idx / max(n_cols - 1, 1)
    to = np.power(to, gamma)
    td = np.power(td, gamma)
    to = tmin + (tmax - tmin) * to
    td = tmin + (tmax - tmin) * td
    black = np.array([0.0, 0.0, 0.0], float)
    c_order = _lerp(black, red, to)   # black -> red
    c_dens = _lerp(black, blue, td)   # black -> blue
    if mix == "add":
        c = c_order + c_dens
    else:  # "max": channelwise max keeps the field deep
        c = np.maximum(c_order, c_dens)
    return tuple(np.clip(c, 0, 1))


def _color_key_axes(fig, n_rows, n_cols, x=0.88, size=0.12, key="cell_color"):
    """Draw the shared square 2D order/density color key off to the right of
    ``fig``, matching the ``cell_color`` panel palette (row 0 on top)."""
    key_ax = fig.add_axes([x, 0.5 - size / 2, size, size])
    grid = np.zeros((n_rows, n_cols, 3), float)
    for rr in range(n_rows):
        for cc in range(n_cols):
            grid[rr, cc, :] = cell_color(rr, cc, n_rows, n_cols)
    key_ax.imshow(grid, origin="upper", aspect="equal")
    key_ax.set_xlabel("Density", labelpad=2)
    key_ax.set_ylabel("Order", labelpad=2)
    key_ax.set_xticks([0, n_cols - 1] if n_cols > 1 else [0])
    key_ax.set_yticks([0, n_rows - 1] if n_rows > 1 else [0])
    key_ax.set_xticklabels(["low", "high"] if n_cols > 1 else [""])
    key_ax.set_yticklabels(["low", "high"] if n_rows > 1 else [""])
    for s in key_ax.spines.values():
        s.set_linewidth(1)
    return key_ax


def _style_axis(ax, ax_lw=0.6):
    """The paper's axis style: open top and right, thin spines, outward
    ticks."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for s in ax.spines.values():
        s.set_linewidth(ax_lw)
    ax.tick_params(direction="out", width=ax_lw)
