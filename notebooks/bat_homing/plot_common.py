"""Shared pieces of the bat homing figures: the house style and saver, the
colours and map constants, the basemap tiles, scale bar, compass and lake
outline. Re-exported by :mod:`bat_homing.plots`.
"""
from pathlib import Path

import os
import warnings
from contextlib import contextmanager

import matplotlib.pyplot as plt
from shapely.geometry import Polygon, MultiPolygon
from matplotlib.lines import Line2D
from matplotlib.transforms import offset_copy
from matplotlib.patches import (
    ArrowStyle,
    FancyArrowPatch,
    Patch,
)

from unwrap import plots as _plots
from unwrap.datasets import bat_homing_lake_outline_path


#: Publication figures for this study live in
#: <repo>/figures/bats/, anchored on this file's location so the output
#: does not depend on the kernel cwd (the notebook may run from notebooks/
#: or from the repository root).
FIG_DIR = Path(__file__).resolve().parents[2] / "figures" / "bats"

# Mathtext (tick labels with a Unicode minus, $...$ labels) defaults to
# DejaVu; set it in Arial so every glyph in the figures is Arial.
_EXTRA_RC = {
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
}


def set_style():
    """One figure style for every figure in this notebook (the shared
    house convention; figures are saved under ``FIG_DIR`` while
    rendering 100 dpi inline)."""
    _plots.set_style(FIG_DIR, _EXTRA_RC)


def _save(fig, save, save_path, transparent=False, dpi=300):
    """Write ``fig`` to ``save_path`` (a repo-relative path such as
    ``figures/bats/x.pdf``) through the house two-res saver. The file
    format follows the path's suffix."""
    if not save:
        return
    _plots.save_by_path(fig, FIG_DIR, save_path,
                        transparent=transparent, dpi=dpi)


@contextmanager
def _cartodb_quiet():
    """Silence contextily's 'CartoDB tiles now require an API key' notice
    while tiles are fetched or their URLs built. The tiles still render
    fine (the key is not enforced for these figures), so the notice is
    noise the published notebook should not surface."""
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message="CartoDB tiles now require an API key.*",
            category=UserWarning)
        yield


def _carto_auth(source):
    """Attach a CARTO basemap API key to a basemap source when one is
    configured. The key is read from the ``CARTO_API_KEY`` environment
    variable (it is never stored in the repository); requests made with
    it are served against the key instead of the anonymous pool, which
    is being throttled with watermarked 'API key required' block tiles.
    xyzservices CartoDB providers carry the key through a ``{apikey}``
    template variable, so this sets it on a copy of the provider; with
    the variable unset the source is returned unchanged and public
    readers keep the anonymous fallback."""
    key = os.environ.get("CARTO_API_KEY", "")
    if not key:
        return source
    if isinstance(source, dict):
        existing = str(source.get("apikey") or "")
        if existing and "<insert your" not in existing:
            return source
        url = str(source.get("url", ""))
        if "cartocdn.com" not in url:
            return source
        provider = source.copy()
        provider["apikey"] = key
        return provider
    url = str(getattr(source, "url", source))
    if "cartocdn.com" not in url:
        return source
    if "{apikey}" in url:
        return url.replace("{apikey}", key)
    if "?key=" in url:
        return source
    # CARTO's documented parameter name for plain URL templates.
    return f"{url}?key={key}"


# ------------------------------------------------------------------
#: colorbar/axis name of the posterior-directedness view (per step, the
#: directed component's share of the combined directed + undirected
#: component densities, baseline weight removed; 0.5 = equal)
EVIDENCE_LABEL = "Posterior directedness"


# ------------------------------------------------------------------ anchors
#: map anchors and the Web Mercator EPSG for every basemap figure
LAKE_GEOJSON = bat_homing_lake_outline_path()
#: the lake is the homing destination, so it reads as water against the
#: pale basemap: cyan fill with a deeper shore line, shared by the map
#: cells and the composite's flight maps (and its legend key)
LAKE_FILL, LAKE_EDGE = "#7fd3e0", "#3f97a5"
LAKE_LEGEND_LABEL = "Lake"
ROOST_LAT, ROOST_LON = 33.112373, 35.584135
TRANS_POINTS = [(33.135136, 35.592712), (33.081932, 35.604462)]

# radial scaling of the polar figure families (the annotated notebook
# used slightly different constants per cell; the values below are the
# cell-local ones of the figure they belong to, set in that function)
DPI = _plots.DEFAULT_DISPLAY_DPI
LINE_LW = 0.8


N_COLS = 8  # grid columns of the individual PPC polar grid

#: radial constants of the 2x2 mixture-polar family (plot_mixture_polar_pdfs and its _polar_format_mix helper)
EDGE_RADIUS = 1.0
AMP = 1.0
OUTER_LW = 0.8

def add_scale_bar_dual(
    ax,
    total_length_m=20.0,
    n_segments=2,
    segment_colors=("#f2f2f2", "#222222"),
    segment_height_pt=8,
    edgecolor="#f2f2f2",
    edgewidth=0.9,
    label=True,
    label_above=False,
    label_kwargs=None,
    ax_xy=(0.95, 0.08),
    offset_pt=(0, -41),
    align="right",
    direction="left",
    pad_text_pt=4,
    return_info=False
):
    """
    Two-tone horizontal scale bar (meters, data units).
    Placement uses axes coords + point offset. Drawn as rectangles in data coords.
    """
    if label_kwargs is None:
        label_kwargs = dict(
            color="#f2f2f2",
            fontsize=9.5,
            ha="center",
            va="top",
            fontname="Arial",
            fontstretch="normal",
        )

    fig = ax.figure
    if fig.canvas is not None:
        fig.canvas.draw()

    base = offset_copy(ax.transAxes, fig=fig, x=offset_pt[0], y=offset_pt[1], units="points")
    x_disp, y_disp = base.transform(ax_xy)
    x_anchor, y_anchor = ax.transData.inverted().transform((x_disp, y_disp))

    seg_len = total_length_m / float(max(n_segments, 1))
    if direction == "left":
        x0 = (x_anchor if align == "left" else x_anchor - total_length_m)
        xdir = +1
    elif direction == "right":
        x0 = (x_anchor if align == "left" else x_anchor + total_length_m)
        if align == "right":
            x0 = x_anchor - total_length_m
        xdir = +1
    else:
        raise ValueError("direction must be 'left' or 'right'")

    # Convert bar height (points) to data units using axes pixel height
    bbox = ax.get_window_extent()
    axpix_h = bbox.height
    y_min, y_max = ax.get_ylim()
    pt_to_data_y = (y_max - y_min) / axpix_h
    half_h = 0.5 * segment_height_pt * pt_to_data_y
    yb, yt = y_anchor - half_h, y_anchor + half_h

    colors = (segment_colors * ((n_segments + len(segment_colors) - 1) // len(segment_colors)))[:n_segments]

    patches = []
    for i in range(n_segments):
        xa = x0 + xdir * (i * seg_len)
        xb = x0 + xdir * ((i + 1) * seg_len)
        p = plt.Rectangle(
            (min(xa, xb), yb),
            abs(xb - xa),
            yt - yb,
            facecolor=colors[i],
            edgecolor=edgecolor,
            linewidth=edgewidth,
            zorder=5
        )
        ax.add_patch(p)
        patches.append(p)

    x_center = x0 + xdir * (total_length_m / 2.0)
    txt = None
    if label:
        txt = ax.text(x_center, y_anchor, f"{int(total_length_m)} m", **label_kwargs)
        dy = pad_text_pt if label_above else -pad_text_pt
        txt.set_transform(offset_copy(ax.transData, fig=fig, x=0, y=dy, units="points"))
        txt.set_zorder(6)

    if return_info:
        return {
            "center_data": (x_center, y_anchor),
            "y_anchor_data": y_anchor,
            "segment_height_pt": segment_height_pt,
            "offset_pt": offset_pt,
            "ax_xy": ax_xy,
            "total_length_m": total_length_m,
            "patches": patches,
            "text": txt,
        }
    return None

def add_compass(
    ax,
    ax_xy=(0.92, 0.18),
    offset_pt=(0, -95),
    arrow_len_pt=36,
    head_width_pt=10,
    head_length_pt=12,
    tail_width_pt=2.1,
    color="#f2f2f2",
    edgecolor="#f2f2f2",
    edgewidth=1.0,
    alpha=1.0,
    draw_N=True,
    N_fontsize=10,
    N_offset_pt=(0, 3)
):
    """
    North arrow drawn in AXES coordinates so it stays upright and consistent size.
    """
    fig = ax.figure
    if fig.canvas is not None:
        fig.canvas.draw()

    base = offset_copy(ax.transAxes, fig=fig, x=offset_pt[0], y=offset_pt[1], units="points")

    bbox = ax.get_window_extent()
    axpix_h = bbox.height
    dy_axes = (arrow_len_pt * fig.dpi / 72.0) / axpix_h

    x_axes, y_axes = ax_xy
    start = (x_axes, y_axes)
    end = (x_axes, y_axes + dy_axes)

    style = ArrowStyle.Simple(head_length=head_length_pt, head_width=head_width_pt, tail_width=tail_width_pt)
    patch = FancyArrowPatch(
        start, end,
        transform=ax.transAxes,
        arrowstyle=style,
        mutation_scale=1.0,
        linewidth=edgewidth,
        edgecolor=edgecolor,
        facecolor=color,
        alpha=alpha,
        joinstyle="miter",
        capstyle="butt",
        zorder=6
    )
    patch.set_transform(base)
    ax.add_patch(patch)

    if draw_N:
        tx = ax.text(
            x_axes, y_axes + dy_axes, "N",
            transform=ax.transAxes,
            ha="center",
            va="bottom",
            fontsize=N_fontsize,
            color=color,
            zorder=6,
            fontname="Arial"
        )
        tx.set_transform(offset_copy(
            ax.transAxes, fig=fig,
            x=N_offset_pt[0] + offset_pt[0],
            y=N_offset_pt[1] + offset_pt[1],
            units="points"
        ))

def _compact_destination_legend(*, show_dropout, gap_linestyle="--", gap_color="black"):
    """Return the notebook's map key for the lake, roost, releases, and gaps."""
    handles = [
        Patch(facecolor=LAKE_FILL, edgecolor=LAKE_EDGE, linewidth=.7,
              label=LAKE_LEGEND_LABEL),
        Line2D([0], [0], marker="*", color="none",
               markerfacecolor="white", markeredgecolor="black",
               markeredgewidth=0.8, markersize=7.2, label="Roost"),
        Line2D([0], [0], marker="X", color="none",
               markerfacecolor="white", markeredgecolor="black",
               markeredgewidth=0.8, markersize=6.2, label="Translocation"),
    ]
    if show_dropout:
        handles.append(Line2D([0, 1], [0, 0], color=gap_color, lw=1.0,
                              linestyle=gap_linestyle, alpha=0.95, label="Signal dropout"))
    return handles


def lake_outer_polygon_largest(geom):
    """
    Return a Polygon using the EXTERIOR ring of the largest polygon in `geom`.
    This is used ONLY for mask/field calculations (stable outer boundary).
    """
    if geom is None:
        return None

    if isinstance(geom, Polygon):
        main = geom
    elif isinstance(geom, MultiPolygon):
        main = max(list(geom.geoms), key=lambda p: float(p.area))
    else:
        try:
            return lake_outer_polygon_largest(geom.buffer(0))
        except Exception:
            return None

    return Polygon(main.exterior.coords)  # drop interiors/holes
