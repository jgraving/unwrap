"""Shared style, colours and saving for the locust marching figures.

Density series are red and order series are purple, as in the drawings of the
stimulus and the 2D order/density key.
"""
from pathlib import Path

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


set_style, _save = _plots.study_style(FIG_DIR, _EXTRA_RC)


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
    _plots.despine(ax)
    for s in ax.spines.values():
        s.set_linewidth(ax_lw)
    ax.tick_params(direction="out", width=ax_lw)
