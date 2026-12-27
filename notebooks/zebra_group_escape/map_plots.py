"""Maps of the steps, one per drone flight."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import ArrowStyle, FancyArrowPatch
from matplotlib.transforms import offset_copy

from . import data
from .plot_common import POST_COLOR, PRE_COLOR, _save

#: Ground covered by one inch of a notebook map (m), the same for every flight.
MAP_METERS_PER_INCH = 52.0
#: Neighbors' steps on the aerial image, and on a map without one.
NEIGHBOR_COLOR = "white"
NEIGHBOR_COLOR_PLAIN = "0.6"
#: Where the legend, and the scale bar with the north arrow above it, fit
#: beside the steps of each flight (axes fractions of the right end of the bar).
MAP_LAYOUT = {
    "observation066": dict(legend_loc="upper left", scale_xy=(0.97, 0.07)),
    "observation074": dict(legend_loc="upper left", scale_xy=(0.70, 0.16)),
    "observation083": dict(legend_loc="lower right", scale_xy=(0.97, 0.45)),
    "observation088": dict(legend_loc="center left", scale_xy=(0.97, 0.05)),
}


def add_scale_bar_dual(
    ax,
    total_length_m=20.0,
    n_segments=2,
    segment_colors=("white", "black"),
    segment_height_pt=8,
    edgecolor="black",
    edgewidth=0.8,
    label=True,
    label_above=False,
    label_kwargs=None,
    ax_xy=(0.95, 0.08),
    offset_pt=(0, -41),
    align="right",
    direction="left",
    pad_text_pt=4,
):
    """Two-tone horizontal scale bar with a length in METERS (data units).

    Placement uses axes coords plus a point offset; the bar is drawn as
    rectangles in data coordinates.
    """
    if label_kwargs is None:
        label_kwargs = dict(color="black", fontsize=10, ha="center", va="top")

    base = offset_copy(ax.transAxes, fig=ax.figure, x=offset_pt[0],
                       y=offset_pt[1], units="points")
    x_disp, y_disp = base.transform(ax_xy)
    x_anchor, y_anchor = ax.transData.inverted().transform((x_disp, y_disp))

    seg_len = total_length_m / float(max(n_segments, 1))
    if direction == "left":
        x0 = x_anchor if align == "left" else x_anchor - total_length_m
    elif direction == "right":
        if align == "right":
            x0 = x_anchor - total_length_m
        else:
            x0 = x_anchor
    else:
        raise ValueError("direction must be 'left' or 'right'")
    xdir = +1

    # height in points -> data units
    fig_dpi = ax.figure.dpi
    _, axpix_h = ax.figure.get_size_inches() * fig_dpi
    y_min, y_max = ax.get_ylim()
    pt_to_data_y = (y_max - y_min) / axpix_h
    half_h = 0.5 * segment_height_pt * pt_to_data_y
    yb, yt = y_anchor - half_h, y_anchor + half_h

    colors = (segment_colors *
              ((n_segments + len(segment_colors) - 1) // len(segment_colors))
              )[:n_segments]
    for i in range(n_segments):
        xa = x0 + xdir * (i * seg_len)
        xb = x0 + xdir * ((i + 1) * seg_len)
        ax.add_patch(plt.Rectangle(
            (min(xa, xb), yb), abs(xb - xa), yt - yb,
            facecolor=colors[i], edgecolor=edgecolor, linewidth=edgewidth,
            zorder=5))

    if label:
        x_center = x0 + xdir * (total_length_m / 2.0)
        txt = ax.text(x_center, y_anchor, f"{int(total_length_m)} m",
                      **label_kwargs)
        dy = pad_text_pt if label_above else -pad_text_pt
        txt.set_transform(offset_copy(ax.transData, fig=ax.figure, x=0,
                                      y=dy, units="points"))


def add_compass(
    ax,
    ax_xy=(0.92, 0.18),
    offset_pt=(0, -95),
    arrow_len_pt=42,
    head_width_pt=12,
    head_length_pt=14,
    tail_width_pt=2.5,
    color="black",
    edgecolor="black",
    edgewidth=1.0,
    alpha=1.0,
    draw_N=True,
    N_fontsize=12,
    N_offset_pt=(0, 4),
):
    """North arrow drawn in AXES coordinates (stays upright, fixed size)."""
    base = offset_copy(ax.transAxes, fig=ax.figure, x=offset_pt[0],
                       y=offset_pt[1], units="points")
    fig_dpi = ax.figure.dpi
    _, axpix_h = ax.figure.get_size_inches() * fig_dpi
    dy_axes = arrow_len_pt / axpix_h

    x_axes, y_axes = ax_xy
    style = ArrowStyle.Simple(head_length=head_length_pt,
                              head_width=head_width_pt,
                              tail_width=tail_width_pt)
    patch = FancyArrowPatch((x_axes, y_axes), (x_axes, y_axes + dy_axes),
                            arrowstyle=style, mutation_scale=1.0,
                            linewidth=edgewidth, edgecolor=edgecolor,
                            facecolor=color, alpha=alpha, joinstyle="miter",
                            capstyle="butt", zorder=6)
    patch.set_transform(base)
    ax.add_patch(patch)

    if draw_N:
        tx = ax.text(x_axes, y_axes + dy_axes, "N", transform=ax.transAxes,
                     ha="center", va="bottom", fontsize=N_fontsize,
                     color=color, zorder=6)
        tx.set_transform(offset_copy(
            ax.transAxes, fig=ax.figure,
            x=N_offset_pt[0] + offset_pt[0], y=N_offset_pt[1] + offset_pt[1],
            units="points"))


def step_ends(steps, step_length=data.STEP_LENGTH_M):
    """Start and end of every step, ``(n, 2)`` each (m, UTM 37N): the end is
    ``X``, ``Y``, and the start is one step length back along ``Heading``
    (compass radians)."""
    end = steps[["X", "Y"]].to_numpy(float)
    heading = steps["Heading"].to_numpy(float)
    return end - step_length * np.column_stack([np.sin(heading), np.cos(heading)]), end


def draw_step_map(ax, steps, focal, *, img=None, extent=None,
                  neighbor_color=NEIGHBOR_COLOR, neighbor_lw=0.8, neighbor_alpha=0.8,
                  head_length=5.5, head_width=5.5, tail_width=1.3, edge_lw=0.5):
    """Draw the steps of one flight on a map, in the units of the step table.

    Parameters
    ----------
    ax
        The axes to draw on.
    steps
        The rows of one flight of :func:`zebra_group_escape.data.build_step_table`.
    focal
        ``Track`` of the zebra whose steps are arrows, from the start to the
        end of each step, in the color of the period (before or after the
        approach). The steps of all other zebras are thin lines.
    img, extent
        Aerial image and its ``(left, right, bottom, top)`` in UTM 37N meters
        (:func:`unwrap.datasets.load_zebra_group_escape_mosaic`), if any.
    head_length, head_width, tail_width, edge_lw
        Size of the arrows and width of their outline (pt).
    """
    if img is not None:
        ax.imshow(img, extent=extent, origin="upper")
    start, end = step_ends(steps)
    is_focal = (steps["Track"] == focal).to_numpy()
    ax.add_collection(LineCollection(
        np.stack([start, end], axis=1)[~is_focal], colors=neighbor_color,
        linewidths=neighbor_lw, alpha=neighbor_alpha, zorder=2))
    style = ArrowStyle.Simple(head_length=head_length, head_width=head_width,
                              tail_width=tail_width)
    for a, b, after in zip(start[is_focal], end[is_focal], steps["Approach"][is_focal]):
        ax.add_patch(FancyArrowPatch(
            a, b, arrowstyle=style, mutation_scale=1.0, shrinkA=0, shrinkB=0,
            facecolor=POST_COLOR if after else PRE_COLOR, edgecolor="black",
            linewidth=edge_lw, joinstyle="miter", capstyle="butt", zorder=4))


def step_map_legend(ax, neighbor_color=NEIGHBOR_COLOR, *, arrow_size=7, edge_lw=0.5,
                    **options):
    """The key of :func:`draw_step_map`. ``options`` go to ``ax.legend``."""
    def arrow(color, label):
        return Line2D([], [], color=color, marker=">", lw=0, ms=arrow_size, mec="black",
                      mew=edge_lw, label=label)
    options = dict(dict(frameon=True, framealpha=0.9, facecolor="lightgrey",
                        fancybox=False), **options)
    ax.legend(handles=[arrow(PRE_COLOR, "Focal, pre-approach"),
                       arrow(POST_COLOR, "Focal, post-approach"),
                       Line2D([], [], color=neighbor_color, lw=2, label="Neighbors")],
              **options)


def finish_step_map(ax, xlim, ylim):
    """Equal scales on both axes, the limits, and no ticks or frame."""
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)


def plot_step_map(df_steps, observation, *, focal=None, img=None, extent=None,
                  save=True, save_path=None):
    """Map of the 5 m steps of one flight (:func:`draw_step_map`), with a key, a
    scale bar and a north arrow. All flights have the same scale.

    ``focal`` is the zebra drawn with arrows (default
    :data:`zebra_group_escape.data.FOCAL_INDIVIDUALS`). ``img`` and ``extent``
    are the aerial image, which there is for flight 088 only."""
    steps = df_steps[df_steps["Observation"] == observation]
    focal = data.FOCAL_INDIVIDUALS[observation] if focal is None else focal
    flight = observation.removeprefix("observation")
    xlim, ylim = data.map_window(steps, observation)
    size = np.array([np.ptp(xlim), np.ptp(ylim)]) / MAP_METERS_PER_INCH
    fig = plt.figure(figsize=(size[0], size[1] + 0.25))
    ax = fig.add_axes([0, 0, 1, size[1] / (size[1] + 0.25)])
    plain = img is None
    if not plain:
        # An aerial photograph is too large as an inline SVG; show a JPEG.
        fig.unwrap_raster = "jpeg"
    ax.set_facecolor("0.96")
    neighbor_color = NEIGHBOR_COLOR_PLAIN if plain else NEIGHBOR_COLOR
    draw_step_map(ax, steps, focal, img=img, extent=extent, neighbor_color=neighbor_color)
    finish_step_map(ax, xlim, ylim)
    ax.set_title(f"Flight {flight}", fontsize=10, pad=4)
    layout = MAP_LAYOUT[observation]
    step_map_legend(ax, neighbor_color, loc=layout["legend_loc"], fontsize=8,
                    facecolor="white" if plain else "lightgrey")
    x, y = layout["scale_xy"]
    add_scale_bar_dual(ax, total_length_m=20, segment_height_pt=5, edgewidth=0.6,
                       ax_xy=(x, y), offset_pt=(0, 0), align="right", direction="right",
                       label_kwargs=dict(color="black", fontsize=8, ha="center", va="top"))
    add_compass(ax, ax_xy=(x - 10.0 / np.ptp(xlim), y), offset_pt=(0, 8), arrow_len_pt=22,
                head_width_pt=8, head_length_pt=9, tail_width_pt=2, edgewidth=0.5,
                N_fontsize=9, N_offset_pt=(0, 1))
    _save(fig, save, save_path or f"figures/zebra/zebra_step_map_{flight}.pdf")
    return fig
