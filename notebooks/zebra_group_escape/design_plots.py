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


def draw_dag(ax, *, fontsize=7.5, target_color="k", icons=False, icon_pt=18.0,
             response_color=None, stack_speeds=False):
    """Causal diagram of the alignment question on ``ax``.

    The approach can change speed (the zebra's own and its neighbors'),
    neighbor distance, neighbor alignment and how closely a zebra follows the group (its
    concentration ``kappa`` around the neighbor direction). The two speeds
    are joined by a dashed, double-headed edge (shared causes, no claim that
    either drives the other) inside a shaded box, which takes their common
    arrows: the data cannot separate them, so the analysis moves them as one
    mediator. The zebra's own
    speed and its neighbors' speed are common causes of alignment and
    ``kappa`` (moving animals travel straighter, and moving groups are
    aligned), and so is neighbor distance (the geometric-mean distance to the
    group mates: tighter groups align, and crowding constrains a heading),
    so the model adjusts for all three. All arrows are drawn alike. If
    alignment instead drives speed or neighbor distance (an aligned group gets moving, or
    tightens up), they are partly mediators, and adjusting for them
    understates the total effect of alignment.

    With ``icons`` each node gets a small vector glyph (``icon_pt`` points
    square) to the left of its label, inside its box. ``response_color``
    colours the heading-concentration node (box, label and glyph).
    With ``stack_speeds`` the two speeds are stacked in a column at the left
    (focal above, neighbors below, joined vertically) instead of side by side.
    """
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

    # The mediators in a row around the direct approach -> kappa arrow, with
    # alignment below it, so no arrow crosses a node.
    nodes = {"approach": (0.5, 0.94, "Approach"),
             "speed": (0.08, 0.6, "Focal\nspeed"),
             "nspeed": (0.335, 0.6, "Neighbor\nspeed"),
             "spacing": (0.915, 0.6, "Neighbor\ndistance"),
             "align": (0.67, 0.42, "Neighbor\nalignment"),
             "kappa": (0.5, 0.05, "Heading\nconcentration (κ)")}
    if stack_speeds:
        nodes["speed"] = (0.14, 0.74, "Focal\nspeed")
        nodes["nspeed"] = (0.14, 0.38, "Neighbor\nspeed")
        nodes["align"] = (0.64, 0.40, "Neighbor\nalignment")
        nodes["spacing"] = (0.915, 0.73, "Neighbor\ndistance")
    boxes = {}
    if icons:
        fig = ax.figure
        renderer = fig.canvas.get_renderer()
        bb = ax.get_window_extent(renderer)
        pt = fig.dpi / 72.0
        gap = 3.0                                 # icon-to-label gap (pt)
        pad = 0.35 * fontsize                     # box padding (pt), as round,pad=0.35
        to_ax = ax.transAxes.inverted()
    for key, (x, y, text) in nodes.items():
        color = response_color if (key == "kappa" and response_color) else "k"
        edge = response_color if (key == "kappa" and response_color) else "0.3"
        if not icons:
            t = ax.text(x, y, text, ha="center", va="center", fontsize=fontsize,
                        color=color,
                        bbox=dict(boxstyle="round,pad=0.35", fc="white",
                                  ec=edge, lw=0.8), zorder=3)
            boxes[key] = t.get_bbox_patch()
            continue
        # Label shifted right by half the icon, icon to its left, one box
        # around both (sizes in points, converted to axes fractions).
        w_icon = (icon_pt + gap) / (bb.width / pt)
        t = ax.text(x + w_icon / 2, y, text, ha="center", va="center",
                    fontsize=fontsize, color=color, zorder=3)
        tb = t.get_window_extent(renderer)
        (x0, y0), (x1, y1) = to_ax.transform([(tb.x0, tb.y0), (tb.x1, tb.y1)])
        px, py = pad / (bb.width / pt), pad / (bb.height / pt)
        ih, iw = icon_pt / (bb.height / pt), icon_pt / (bb.width / pt)
        left = x0 - w_icon
        box = FancyBboxPatch((left - px, min(y0, y - ih / 2) - py),
                             (x1 - left) + 2 * px, max(y1 - y0, ih) + 2 * py,
                             boxstyle="round,pad=0,rounding_size=%g" % (pad / (bb.width / pt)),
                             transform=ax.transAxes, fc="white", ec=edge, lw=0.8,
                             zorder=2.5, mutation_aspect=bb.width / bb.height,
                             clip_on=False)
        ax.add_patch(box)
        boxes[key] = box
        dag_icon(ax.inset_axes([left, y - ih / 2, iw, ih], zorder=3.5, clip_on=False),
                 key, ESTIMATE_COLOR if key == "kappa" and not response_color
                 else (response_color if key == "kappa" else OBS_COLOR))

    # The shaded box around the two speeds, a node of its own for the arrows.
    ax_pt = ax.get_position().size * ax.figure.get_size_inches() * 72.0
    renderer = ax.figure.canvas.get_renderer()
    if not icons:
        ax.figure.canvas.draw()       # lays out the text boxes
    corners = np.array([ax.transAxes.inverted().transform(
        boxes[k].get_window_extent(renderer).get_points()) for k in ("speed", "nspeed")])
    (x0, y0), (x1, y1) = corners.min(axis=(0, 1)), corners.max(axis=(0, 1))
    px, py = 0.5 * fontsize / ax_pt
    nodes["speeds"] = ((x0 + x1) / 2, (y0 + y1) / 2, "")
    boxes["speeds"] = FancyBboxPatch(
        (x0 - px, y0 - py), x1 - x0 + 2 * px, y1 - y0 + 2 * py,
        boxstyle=f"round,pad=0,rounding_size={px * 1.2:g}", transform=ax.transAxes,
        fc="0.93", ec="0.7", lw=0.6, zorder=2, mutation_aspect=ax_pt[0] / ax_pt[1],
        clip_on=False)
    ax.add_patch(boxes["speeds"])

    def arrow(a, b, *, color="k", lw=0.9, ls="-", rad=0.0):
        # Clip each arrow at the two node boxes so heads land on the edges
        # (drawn above the boxes, after their outlines are laid out).
        (x0, y0, _), (x1, y1, _) = nodes[a], nodes[b]
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>",
                                     mutation_scale=fontsize * 1.3, color=color,
                                     lw=lw, ls=ls, patchA=boxes[a], patchB=boxes[b],
                                     shrinkA=2, shrinkB=2,
                                     connectionstyle=f"arc3,rad={rad}", zorder=4))

    for a, b in (("approach", "speeds"), ("approach", "spacing"), ("approach", "align"),
                 ("approach", "kappa"), ("speeds", "kappa"), ("speeds", "align"),
                 ("spacing", "align")):
        arrow(a, b)
    arrow("align", "kappa", color=target_color)
    arrow("spacing", "kappa", rad=-0.25)      # around the right of alignment
    # The two speeds: a straight dashed line, with solid heads drawn separately (a
    # dashed arrow patch dashes its heads too).
    arc = FancyArrowPatch(nodes["speed"][:2], nodes["nspeed"][:2], arrowstyle="-",
                          lw=0.9, ls=(0, (2.5, 1.5)), capstyle="butt",
                          patchA=boxes["speed"], patchB=boxes["nspeed"],
                          shrinkA=2, shrinkB=2, connectionstyle="arc3,rad=0.0", zorder=4)
    ax.add_patch(arc)
    p0, p1, p2 = arc.get_path().vertices[:3]
    for tip, ctrl in ((p0, p1), (p2, p1)):
        ax.add_patch(FancyArrowPatch(tip + 0.3 * (ctrl - tip), tip, arrowstyle="-|>",
                                     mutation_scale=fontsize * 0.9, color="k", lw=0.0,
                                     shrinkA=0, shrinkB=0, zorder=4))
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
