"""The causal diagram and the speed time series."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from .plot_common import (
    ESTIMATE_COLOR, OBS_COLOR, POST_COLOR, PRE_COLOR, despine, restore_ticks,
    _save,
)


def dag_icon(ax, key, color):
    """A small vector glyph for one DAG node, drawn in ``[-1, 1]^2`` on ``ax``."""
    from matplotlib.patches import Circle, FancyArrowPatch, Polygon

    lw = 0.9

    def arrow(p, q, *, both=False, scale=5.0):
        ax.add_patch(FancyArrowPatch(p, q, arrowstyle="<|-|>" if both else "-|>",
                                     mutation_scale=scale, color=color, lw=lw,
                                     shrinkA=0, shrinkB=0))

    if key == "approach":        # something closing in on a group
        arrow((-0.95, 0.0), (0.05, 0.0), scale=6.0)
        for x, y in ((0.55, 0.45), (0.8, -0.05), (0.45, -0.45)):
            ax.add_patch(Circle((x, y), 0.17, color=color, lw=0))
    elif key in ("speed", "nspeed"):   # an arrowhead with motion lines behind it
        # (neighbor speed: three small ones, the group on the move)
        for cx, cy, k in (((0.0, 0.0, 1.0),) if key == "speed" else
                          ((-0.42, 0.5, 0.56), (0.42, 0.0, 0.56), (-0.42, -0.5, 0.56))):
            ax.add_patch(Polygon([(cx + k * x, cy + k * y) for x, y in
                                  ((0.95, 0.0), (0.15, 0.55), (0.15, -0.55))],
                                 closed=True, color=color, lw=0))
            for y, x0 in ((0.4, -0.55), (0.0, -0.95), (-0.4, -0.55)):
                ax.plot([cx + k * x0, cx], [cy + k * y] * 2, color=color,
                        lw=lw * (1.0 if k == 1.0 else 0.7), solid_capstyle="round")
    elif key == "spacing":       # two animals and the gap between them
        # The animals above, the double-headed gap across the full width
        # below, so the glyph fills its box like the other icons.
        for x in (-0.72, 0.72):
            ax.add_patch(Circle((x, 0.42), 0.24, color=color, lw=0))
        ax.plot([-0.6, 0.6], [-0.38, -0.38], color=color, lw=lw * 1.3)
        for sgn in (-1, 1):      # arrowheads at both ends of the gap
            ax.add_patch(Polygon([(sgn * 0.95, -0.38), (sgn * 0.5, -0.06),
                                  (sgn * 0.5, -0.70)],
                                 closed=True, color=color, lw=0))
    elif key == "align":         # three headings pointing the same way
        for dx, dy in ((-0.55, 0.15), (0.0, -0.15), (0.55, 0.15)):
            arrow((dx - 0.22, dy - 0.7), (dx + 0.22, dy + 0.7), scale=7.0)
    elif key == "previous":      # a path of two steps: the previous one, then the next
        ax.plot([-0.75, -0.15], [-0.8, -0.1], color=color, lw=lw * 1.6, solid_capstyle="round")
        ax.add_patch(Circle((-0.15, -0.1), 0.13, color=color, lw=0))
        ax.plot([-0.15, 0.55], [-0.1, 0.8], color=color, lw=lw, ls=(0, (1.5, 1.2)))
    elif key == "shared":        # one direction for a whole group
        arrow((-0.9, 0.35), (0.95, 0.35), scale=8.0)
        for x in (-0.55, 0.0, 0.55):
            ax.add_patch(Circle((x, -0.4), 0.18, color=color, lw=0))
    elif key == "kappa":         # a peaked von Mises density on a ring
        th = np.linspace(0.0, 2 * np.pi, 361)
        c, r0 = -0.25, 0.42
        r = r0 + 0.62 * np.exp(6.0 * (np.cos(th) - 1.0))
        # zero (the neighbour direction) at the top, density outward
        ax.fill(r * np.sin(th), r * np.cos(th) + c, color=color, alpha=0.2, lw=0)
        ax.add_patch(Circle((0.0, c), r0, fill=False, ec="0.55", lw=0.6))
        ax.plot(r * np.sin(th), r * np.cos(th) + c, color=color, lw=lw)
    ax.set_xlim(-1, 1)
    ax.set_ylim(-1, 1)
    ax.set_aspect("equal")
    ax.axis("off")


#: The nodes of :func:`draw_dag`: center (fraction of the axes), label and icon.
DAG_NODES = {"approach": (0.115, 0.74, "Approach", "approach"),
             "heading": (0.115, 0.18, "Heading", "kappa"),
             "speed": (0.43, 0.78, "Speed (focal\n& neighbors)", "speed"),
             "distance": (0.43, 0.18, "Neighbor\ndistance", "spacing"),
             "neighbors": (0.655, 0.48, "Neighbors'\nheadings", "align"),
             "shared": (0.88, 0.78, "Shared\ndirection", "shared"),
             "previous": (0.88, 0.18, "Previous\nheading", "previous")}
#: The arrows between the mediators.
DAG_ARROWS = (("speed", "neighbors"), ("distance", "neighbors"), ("shared", "neighbors"),
              ("shared", "previous"))


def draw_dag(ax, *, fontsize=7.5, icon_pt=18.0):
    """The causal diagram of a zebra's heading on ``ax``.

    The approach can change the heading directly and through the mediators in the shaded box.
    Each mediator can affect the heading, so the box has one arrow for all of them: the speed of
    the zebra and its neighbors (moved as one, because the data cannot separate them), the
    neighbor distance, the directions that the neighbors face (their mean and their alignment),
    the zebra's own previous heading, and a direction that all zebras of the flight share, such
    as away from the observer. The shared direction also affects the neighbors' headings and the
    previous heading: without it in the model, zebras that all move one way look as if they
    follow each other.
    """
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

    fig = ax.figure
    renderer = fig.canvas.get_renderer()
    bb = ax.get_window_extent(renderer)
    pt = fig.dpi / 72.0
    width, height = bb.width / pt, bb.height / pt      # size of the axes in points
    pad, gap = 0.35 * fontsize, 3.0

    def box_patch(x0, y0, x1, y1, radius, **style):
        patch = FancyBboxPatch((x0, y0), x1 - x0, y1 - y0, transform=ax.transAxes, clip_on=False,
                               boxstyle=f"round,pad=0,rounding_size={radius / width:g}",
                               mutation_aspect=width / height, **style)
        ax.add_patch(patch)
        return patch

    boxes, centers = {}, {}
    for key, (x, y, text, icon) in DAG_NODES.items():
        color = ESTIMATE_COLOR if key == "heading" else "k"
        t = ax.text(x + (icon_pt + gap) / width / 2, y, text, ha="center", va="center",
                    fontsize=fontsize, color=color, zorder=3, linespacing=1.05)
        (x0, y0), (x1, y1) = ax.transAxes.inverted().transform(
            t.get_window_extent(renderer).get_points())
        half = max(y1 - y0, icon_pt / height) / 2 + pad / height
        left = x0 - (icon_pt + gap) / width
        boxes[key] = box_patch(left - pad / width, y - half, x1 + pad / width, y + half, pad,
                               fc="white", ec=ESTIMATE_COLOR if key == "heading" else "0.3", lw=0.8,
                               zorder=2.5)
        centers[key] = (x, y)
        dag_icon(ax.inset_axes([left, y - icon_pt / height / 2, icon_pt / width, icon_pt / height],
                               zorder=3.5, clip_on=False), icon,
                 ESTIMATE_COLOR if key == "heading" else OBS_COLOR)
    inside = [b for k, b in boxes.items() if k not in ("approach", "heading")]
    x0 = min(b.get_x() for b in inside) - 6 / width
    x1 = max(b.get_x() + b.get_width() for b in inside) + 6 / width
    group = box_patch(x0, 0.0, x1, 1.0, 6, fc="0.95", ec="0.7", lw=0.6, zorder=2)
    ax.text((x0 + x1) / 2, 0.96, "Mediators", ha="center", va="top", fontsize=fontsize, color="0.35",
            zorder=3)

    def arrow(a, b, patch_a=None, patch_b=None):
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=fontsize * 1.3, color="k",
                                     lw=0.9, patchA=patch_a, patchB=patch_b, shrinkA=2, shrinkB=2,
                                     transform=ax.transAxes, zorder=4))

    for a, b in DAG_ARROWS:
        arrow(centers[a], centers[b], boxes[a], boxes[b])
    arrow(centers["approach"], centers["heading"], boxes["approach"], boxes["heading"])
    (xa, ya), (xh, yh) = centers["approach"], centers["heading"]
    arrow((xa, ya), (x0 + 0.1, ya), boxes["approach"], group)
    arrow((x0 + 0.1, yh), (xh, yh), group, boxes["heading"])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")


def draw_time_series(ax_s, ax_a, speeds, group, *, ax_d=None, ax_f=None, lw_individual=0.4,
                     lw_median=1.6, xlabel=True, approach_label=False, following=True):
    """Draw the speed (``ax_s``), neighbor distance (``ax_d``, optional) and
    neighbor alignment (``ax_a``) time series.

    With ``ax_f`` the heading alignment (following) gets its own axes,
    and ``ax_a`` also shows each zebra's neighbor alignment (thin lines);
    without it, following is drawn on ``ax_a``.
    """
    med = speeds.groupby("time_s")["speed"].median()
    axes = [ax for ax in (ax_s, ax_d, ax_a, ax_f) if ax is not None]
    for ax in axes:
        ax.axvline(0.0, color="k", lw=0.8, ls="--", zorder=0)
    if ax_d is not None:
        med_d = speeds.groupby("time_s")["distance"].median()
    for k, sel, color in (("pre", lambda t: t < 0, PRE_COLOR),
                          ("post", lambda t: t >= 0, POST_COLOR)):
        for _, g in speeds.groupby("Track"):
            g = g[sel(g["time_s"].to_numpy())]
            ax_s.plot(g["time_s"] / 60, g["speed"], color=color, lw=lw_individual, alpha=0.35)
        m = med[sel(med.index.to_numpy())]
        ax_s.plot(m.index / 60, m.to_numpy(), color=color, lw=lw_median)
        if ax_d is not None:
            for _, g in speeds.groupby("Track"):
                g = g[sel(g["time_s"].to_numpy())]
                ax_d.plot(g["time_s"] / 60, g["distance"], color=color,
                          lw=lw_individual, alpha=0.35)
            m = med_d[sel(med_d.index.to_numpy())]
            ax_d.plot(m.index / 60, m.to_numpy(), color=color, lw=lw_median)
        if ax_f is not None and "alignment" in speeds:
            for _, g in speeds.groupby("Track"):
                g = g[sel(g["time_s"].to_numpy())]
                ax_a.plot(g["time_s"] / 60, g["alignment"], color=color,
                          lw=lw_individual, alpha=0.35)
        a = group[sel(group["time_s"].to_numpy())]
        ax_a.plot(a["time_s"] / 60, a["alignment"], color=color, lw=lw_median * 0.9,
                  zorder=4)
    if following and "following" in group:
        # Following: mean cosine of relative headings (spatial steps taken
        # at regular times), each zebra (thin) and pooled (thick).
        ax_fol = ax_a if ax_f is None else ax_f
        for _, g in speeds.groupby("Track"):
            ax_fol.plot(g["time_s"] / 60, g["following"], color=ESTIMATE_COLOR,
                        lw=lw_individual * 0.8, alpha=0.15 if ax_f is None else 0.35, zorder=1)
        ax_fol.plot(group["time_s"] / 60, group["following"], color=ESTIMATE_COLOR,
                    lw=lw_median * 0.8, zorder=5)
    # Show the whole median curve; single zebras may run off the top.
    top = max(float(np.nanquantile(speeds["speed"], 0.995)), 1.08 * float(med.max()), 0.5)
    ax_s.set_ylim(0, top)
    ax_s.set_ylabel("Speed (m/s)")
    if ax_d is not None:
        ax_d.set_ylim(0, max(float(np.nanquantile(speeds["distance"], 0.995)),
                             1.08 * float(med_d.max())))
        ax_d.set_ylabel("Neighbor\ndistance (m)")
        ax_d.tick_params(labelbottom=False)
    ax_a.set_ylim(0, 1)
    ax_a.set_yticks([0, 0.5, 1], ["0", "0.5", "1.0"])
    ax_a.set_ylabel("Resultant length" if following and "following" in group
                    and ax_f is None else "Neighbor alignment")
    if ax_f is not None:
        ax_f.set_ylim(-0.5, 1)
        ax_f.axhline(0.0, color="0.6", lw=0.6, ls=(0, (3, 2)), zorder=0)
        ax_f.set_yticks([-0.5, 0, 0.5, 1], ["\u22120.5", "0", "0.5", "1.0"])
        ax_f.set_ylabel("Heading\nalignment")
    if xlabel:
        (ax_a if ax_f is None else ax_f).set_xlabel("Time from approach (min)")
    if approach_label:
        ax_s.text(0.0, 1.0, " approach", transform=ax_s.get_xaxis_transform(),
                  ha="left", va="top", fontsize=plt.rcParams["font.size"] * 0.9)
    for ax in axes:
        despine(ax)
        restore_ticks(ax)
    for ax in axes[:-1]:
        ax.tick_params(labelbottom=False)


def plot_time_series(speeds, group, *, observation="observation088", save=True,
                     save_path="figures/zebra/zebra_time_series.pdf"):
    """Speed, neighbor distance, neighbor alignment and heading alignment over one flight.

    The same four rows as panel d of the publication figure
    (``figures.py``). ``speeds`` and ``group`` come from
    :func:`data.flight_time_series`; with ``neighbor_k=data.NEIGHBOR_K``, as
    in the notebook, the neighbor quantities come from each zebra's 3
    nearest neighbors, as the models' predictors do. Thin lines are single
    zebras and thick lines the median (speed, distance, neighbor alignment)
    or the pooled heading alignment, the mean cosine of headings measured
    from the neighbor direction. Time is in minutes from the approach
    (dashed line); orange before and purple after.
    """
    fig, (ax_s, ax_d, ax_a, ax_f) = plt.subplots(
        4, 1, figsize=(7.2, 5.4), sharex=True, gridspec_kw={"hspace": 0.25})
    draw_time_series(ax_s, ax_a, speeds, group, ax_d=ax_d, ax_f=ax_f)
    for ax, label in ((ax_s, "Speed\n(m/s)"), (ax_d, "Neighbor\ndistance (m)"),
                      (ax_a, "Neighbor\nalignment"), (ax_f, "Heading\nalignment")):
        ax.set_ylabel(label)
    for x, text, color in ((-20.0, "Pre-approach", PRE_COLOR), (5.0, "Post-approach", POST_COLOR)):
        ax_s.text(x, 1.04, text, color=color, ha="center", va="bottom", weight="bold",
                  transform=ax_s.get_xaxis_transform())
    # Speed and distance: three ticks (0, a middle one and the top), like the
    # alignment rows, at the largest round step that fits twice.
    for ax in (ax_s, ax_d):
        hi = ax.get_ylim()[1]
        step = max(t for t in (0.5, 1.0, 2.0, 2.5, 5.0, 10.0, 20.0, 25.0, 50.0)
                   if 2 * t <= hi or t == 0.5)
        ax.set_yticks([0.0, step, 2 * step], [f"{v:g}" for v in (0.0, step, 2 * step)])
    ax_a.set_ylim(0.0, 1.05)
    ax_a.set_yticks([0.0, 0.5, 1.0], ["0", "0.5", "1.0"])
    ax_f.set_ylim(-0.5, 1.05)
    ax_f.set_yticks([0.0, 0.5, 1.0], ["0", "0.5", "1.0"])
    handles = [Line2D([0], [0], color=PRE_COLOR, lw=1.6, label="Pre-approach"),
               Line2D([0], [0], color=POST_COLOR, lw=1.6, label="Post-approach"),
               Line2D([0], [0], color="0.4", lw=0.5, label="Individuals"),
               Line2D([0], [0], color="0.4", lw=1.6, label="Median or pooled")]
    fig.legend(handles=handles, loc="lower center", frameon=False, ncol=len(handles),
               bbox_to_anchor=(0.5, -0.01), handlelength=1.6, columnspacing=1.2)
    fig.subplots_adjust(left=0.12, right=0.98, top=0.94, bottom=0.15)
    fig.align_ylabels([ax_s, ax_d, ax_a, ax_f])
    for ax, letter in ((ax_s, "a."), (ax_d, "b."), (ax_a, "c."), (ax_f, "d.")):
        p = ax.get_position()
        fig.text(0.015, p.y1 + 0.005, letter, fontsize=10, fontweight="bold",
                 ha="left", va="bottom")
    _save(fig, save, save_path)
    return fig
