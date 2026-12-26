"""Regenerate the small figures for the visual glossary (docs/glossary.md).

Run from the repository root with Arial installed (see AGENTS.md):

    python website/diagrams/draw_glossary.py

Each glossary term has one thumbnail, ``docs/assets/glossary/<term>.svg``
(and ``-dark``), drawn at the same size so the page reads as a grid. The
thumbnails are schematic: the data are simulated with fixed seeds and only
illustrate what a term means. Angles on the dials are Cartesian (zero at the
right, anticlockwise) as on the circular data basics page; ring plots of
densities use compass bearings (zero at the top, clockwise) as elsewhere in
the docs.
"""

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Arc, Circle, FancyBboxPatch, Wedge
from scipy.special import i0, i1, i0e, i1e
from scipy.stats import norm, vonmises

import matplotlib.pyplot as plt
from docs_figure_style import (
    AMBER, AMBER_TEXT, ASSETS, BLUE, DATA, FAINT, GREY, INK, MUTED, PAPER, RULE, THETA,
    figure_style, hdi_arc, ring_axes, ring_curve, rim_points, save,
)

SIZE = (2.6, 1.95)
SUB = "glossary"
(ASSETS / SUB).mkdir(exist_ok=True)


def out(fig, name, title, description):
    save(fig, f"{SUB}/{name}", title, description)


def blank(size=SIZE):
    fig = plt.figure(figsize=size)
    ax = fig.add_axes([0, 0, 1, 1])
    return fig, ax


def dial(ax, limit=1.3, cross=True):
    ax.set(aspect="equal", xlim=(-limit, limit), ylim=(-limit, limit))
    ax.axis("off")
    if cross:
        ax.plot([-1, 1], [0, 0], color=FAINT, lw=0.8, zorder=0)
        ax.plot([0, 0], [-1, 1], color=FAINT, lw=0.8, zorder=0)
    ax.add_patch(Circle((0, 0), 1, edgecolor=RULE, facecolor="none", lw=0.9, zorder=0))


def arrow(ax, end, color, lw=2.0, start=(0, 0), zorder=3, scale=10):
    ax.annotate("", xy=end, xytext=start, zorder=zorder,
                arrowprops=dict(arrowstyle="-|>", color=color, lw=lw, mutation_scale=scale,
                                shrinkA=0, shrinkB=0))


def unit(a_deg):
    a = np.deg2rad(a_deg)
    return np.cos(a), np.sin(a)


def dots_on_circle(ax, degrees, color=DATA, r=1.0, s=16):
    a = np.deg2rad(np.asarray(degrees))
    ax.scatter(r * np.cos(a), r * np.sin(a), s=s, color=color, edgecolor=PAPER, lw=0.5,
               zorder=4)


def two_panels(size=SIZE):
    fig, axes = plt.subplots(1, 2, figsize=size)
    fig.subplots_adjust(left=0.02, right=0.98, top=0.84, bottom=0.05, wspace=0.08)
    return fig, axes


def small_axes(fig=None, rect=(0.2, 0.24, 0.74, 0.68)):
    fig = fig or plt.figure(figsize=SIZE)
    ax = fig.add_axes(rect)
    ax.tick_params(labelsize=7.5, length=2.5)
    return fig, ax


def ring(size=SIZE, rim=1.9, left=0.02):
    fig = plt.figure(figsize=size)
    gs = fig.add_gridspec(1, 1, left=left, right=0.98, top=0.98, bottom=0.02)
    ax = ring_axes(fig, gs[0], rim=rim, labels=None, cross=False)
    return fig, ax


def vm(mu_deg, kappa):
    return vonmises.pdf(THETA, kappa, loc=np.deg2rad(mu_deg))


# --------------------------------------------------------------------------
# Angles and circular summaries


def circular_data():
    fig, ax = blank()
    dial(ax)
    rng = np.random.default_rng(3)
    dots_on_circle(ax, np.rad2deg(vonmises.rvs(3, size=14, random_state=rng)) + 75)
    ax.add_patch(Arc((0, 0), 2.32, 2.32, theta1=20, theta2=340, color=MUTED, lw=1))
    arrow(ax, unit(-18) * np.array(1.16), MUTED, lw=1, start=unit(-14) * np.array(1.16), scale=8)
    ax.text(1.06, 0.0, "0° = 360°", ha="left", va="center", size=8, color=INK,
            bbox=dict(fc=PAPER, ec="none", pad=0.4))
    out(fig, "circular-data", "Circular data",
        "Headings plotted as dots on a circle. Going once around the circle returns to the "
        "start, so 0° and 360° are the same direction.")


def radian():
    fig, ax = blank()
    dial(ax, cross=False)
    ax.plot([0, 1], [0, 0], color=MUTED, lw=1.2)
    x, y = unit(np.rad2deg(1.0))
    ax.plot([0, x], [0, y], color=MUTED, lw=1.2)
    t = np.linspace(0, 1, 60)
    ax.plot(np.cos(t), np.sin(t), color=AMBER, lw=3, solid_capstyle="butt")
    ax.add_patch(Arc((0, 0), 0.5, 0.5, theta1=0, theta2=np.rad2deg(1), color=BLUE, lw=1.3))
    ax.text(0.34, 0.16, "1 rad", size=7.5, color=BLUE)
    ax.text(0.5, -0.1, "r", size=8, color=MUTED, ha="center", va="top")
    ax.text(1.1, 0.55, "arc = r", size=7.5, color=AMBER_TEXT, ha="left")
    for a, label in ((90, "π/2"), (180, "π"), (270, "−π/2")):
        px, py = unit(a)
        ax.text(1.16 * px, 1.16 * py, label, size=7.5, color=MUTED, ha="center", va="center")
    out(fig, "radian", "One radian",
        "An arc as long as the radius subtends one radian, about 57.3 degrees. A quarter "
        "turn is pi over 2 and a half turn is pi.")


def heading_and_bearing():
    fig, ax = blank()
    ax.set(aspect="equal", xlim=(-0.2, 3.3), ylim=(-0.75, 1.85))
    ax.axis("off")
    rng = np.random.default_rng(11)
    steps = 0.16 * np.exp(1j * (0.35 + np.cumsum(rng.normal(0, 0.25, 10)) - 0.1 * np.arange(10)))
    path = np.concatenate([[0], np.cumsum(steps)])
    ax.plot(path.real, path.imag, color=GREY, lw=1.3)
    ax.scatter(path.real, path.imag, s=7, color=GREY, zorder=3)
    p, q = path[-2], path[-1]
    d = (q - p) / abs(q - p) * 0.75
    arrow(ax, (q.real + d.real, q.imag + d.imag), BLUE, start=(q.real, q.imag))
    goal = 3.0 + 1.05j
    ax.plot([q.real, goal.real], [q.imag, goal.imag], color=AMBER, lw=1.2, ls=(0, (3, 2)))
    ax.scatter(goal.real, goal.imag, marker="*", s=80, color=AMBER, zorder=4)
    ax.text(0.05, -0.32, "track", size=8, color=MUTED)
    ax.text(q.real + d.real, q.imag + d.imag - 0.12, "heading", size=8, color=BLUE,
            ha="center", va="top")
    ax.text(goal.real - 0.1, goal.imag + 0.02, "goal\nbearing", size=8, color=AMBER_TEXT,
            ha="right", va="bottom")
    out(fig, "heading-bearing-track", "Track, heading and goal bearing",
        "A gray track of tracked positions. The last step has a blue heading arrow, and a "
        "dashed amber line points from the animal to a goal star, the goal bearing.")


def unit_vector():
    fig, ax = blank()
    dial(ax, 1.35)
    x, y = unit(55)
    ax.plot([x, x], [0, y], color=MUTED, ls=":", lw=1)
    ax.plot([0, x], [0, 0], color=AMBER, lw=2.6)
    ax.plot([0, 0], [0, y], color=BLUE, lw=2.6)
    arrow(ax, (x, y), DATA)
    ax.add_patch(Arc((0, 0), 0.45, 0.45, theta1=0, theta2=55, color=INK, lw=0.9))
    ax.text(0.28, 0.12, "θ", size=9)
    ax.text(x / 2, -0.08, "cos θ", ha="center", va="top", color=AMBER_TEXT, size=8)
    ax.text(-0.06, y / 2, "sin θ", ha="right", va="center", color=BLUE, size=8)
    ax.text(x + 0.05, y + 0.05, "length 1", ha="left", va="bottom", color=DATA, size=8)
    out(fig, "unit-vector", "A heading as a unit vector",
        "An arrow of length one at angle theta, with horizontal component cos theta and "
        "vertical component sin theta.")


def _sample_dial(ax, degrees, label=None):
    dial(ax, 1.3)
    dots_on_circle(ax, degrees, s=13)
    a = np.deg2rad(degrees)
    c, s = np.cos(a).mean(), np.sin(a).mean()
    arrow(ax, (c, s), BLUE, 2.2, zorder=5)
    if label:
        ax.set_title(label, size=8, color=BLUE, pad=2)
    return c, s


def mean_direction():
    fig, ax = blank()
    rng = np.random.default_rng(5)
    deg_ = np.rad2deg(vonmises.rvs(2.2, size=16, random_state=rng)) + 40
    c, s = _sample_dial(ax, deg_)
    m = np.arctan2(s, c)
    ax.plot([0, 1.18 * np.cos(m)], [0, 1.18 * np.sin(m)], color=BLUE, lw=0.9,
            ls=(0, (2, 2)), zorder=2)
    ax.text(1.22 * np.cos(m), 1.22 * np.sin(m), "mean\ndirection", size=7.5, color=BLUE,
            ha="left", va="bottom")
    out(fig, "mean-direction", "Mean direction",
        "Sixteen headings on a circle and their mean unit vector. The mean direction is "
        "where the mean vector points.")


def mean_resultant_length():
    fig, axes = two_panels()
    rng = np.random.default_rng(8)
    for ax, kappa in zip(axes, (12, 0.8)):
        deg_ = np.rad2deg(vonmises.rvs(kappa, size=14, random_state=rng)) + 30
        a = np.deg2rad(deg_)
        r = np.hypot(np.cos(a).mean(), np.sin(a).mean())
        _sample_dial(ax, deg_, f"MRL = {r:.2f}")
    out(fig, "mean-resultant-length", "Mean resultant length",
        "Left: tightly clustered headings give a long mean vector, mean resultant length "
        "near one. Right: spread headings give a short mean vector.")


def circular_variance():
    fig, ax = small_axes()
    k = np.linspace(0, 10, 300)
    r = i1e(k) / i0e(k)
    ax.plot(k, r, color=BLUE, lw=1.6)
    ax.plot(k, 1 - r, color=AMBER, lw=1.6)
    ax.text(6, 0.8, "MRL  R", color=BLUE, size=8, ha="center", va="top")
    ax.text(6, 0.2, "variance  1 − R", color=AMBER_TEXT, size=8, ha="center", va="bottom")
    ax.set(xlim=(0, 10), ylim=(0, 1.02), xticks=[0, 5, 10], yticks=[0, 0.5, 1])
    ax.set_xlabel("concentration κ", size=8, labelpad=1)
    out(fig, "circular-variance", "Circular variance",
        "As concentration kappa rises, the mean resultant length R rises toward one and the "
        "circular variance, one minus R, falls toward zero.")


def wrapping():
    fig, ax = small_axes()
    eta = np.linspace(-3 * np.pi, 3 * np.pi, 2000)
    w = (eta + np.pi) % (2 * np.pi) - np.pi
    w[np.abs(np.diff(w, append=w[-1])) > np.pi] = np.nan
    ax.plot(eta, eta, color=GREY, lw=1, ls=(0, (3, 2)))
    ax.plot(eta, w, color=BLUE, lw=1.6)
    ax.set(xlim=(-3 * np.pi, 3 * np.pi), ylim=(-3 * np.pi, 3 * np.pi))
    ticks = [-2 * np.pi, 0, 2 * np.pi]
    ax.set_xticks(ticks, ["−2π", "0", "2π"])
    ax.set_yticks([-np.pi, 0, np.pi], ["−π", "0", "π"])
    ax.set_xlabel("unwrapped value", size=8, labelpad=1)
    ax.text(-2.6 * np.pi, 2.1 * np.pi, "wrapped", color=BLUE, size=8)
    out(fig, "wrapping", "Wrapping with the circular modulo",
        "A sawtooth: the unwrapped value on the horizontal axis grows without bound, and "
        "its wrapped value restarts at minus pi every time it passes pi.")


def modality():
    fig = plt.figure(figsize=SIZE)
    shapes = (
        ("unimodal", vm(0, 4)),
        ("bimodal", 0.6 * vm(-50, 6) + 0.4 * vm(120, 6)),
        ("axial", 0.5 * vm(0, 6) + 0.5 * vm(180, 6)),
    )
    gs = fig.add_gridspec(1, 3, left=0.0, right=1.0, top=0.82, bottom=0.12, wspace=0.0)
    for spec, (name, density) in zip(gs, shapes):
        ax = ring_axes(fig, spec, rim=2.0, labels=None, cross=False)
        ring_curve(ax, density, BLUE, scale=1.0, lw=1.2)
        ax.set_title(name, size=8, pad=1)
    out(fig, "modality", "Unimodal, bimodal and axial distributions",
        "Three ring plots: one peak; two peaks in unrelated directions; two equal peaks in "
        "opposite directions.")


def _path(seed=2, n=400):
    rng = np.random.default_rng(seed)
    turn = np.cumsum(rng.normal(0, 0.06, n))
    speed = 0.01 * (1 + 0.5 * rng.random(n))
    z = np.concatenate([[0], np.cumsum(speed * np.exp(1j * turn))])
    return z + rng.normal(0, 0.003, z.size) + 1j * rng.normal(0, 0.003, z.size)


def _rediscretize(z, step):
    out_ = [z[0]]
    for p in z[1:]:
        if abs(p - out_[-1]) >= step:
            out_.append(p)
    return np.array(out_)


def rediscretization():
    fig, ax = blank()
    z = _path()
    z = (z - z.min().real - 1j * z.imag.mean())
    eq = _rediscretize(z, 0.55)
    ax.set(aspect="equal")
    ax.axis("off")
    ax.plot(z.real, z.imag, color=GREY, lw=0.6)
    ax.scatter(z.real[::3], z.imag[::3], s=2, color=GREY, zorder=2)
    ax.plot(eq.real, eq.imag, color=BLUE, lw=1.3, zorder=3)
    ax.scatter(eq.real, eq.imag, s=16, color=BLUE, edgecolor=PAPER, lw=0.5, zorder=4)
    for p in eq[:-1]:
        ax.add_patch(Circle((p.real, p.imag), 0.55, fill=False, ec=BLUE, lw=0.5, alpha=0.35))
    pad = 0.35
    ax.set(xlim=(z.real.min() - pad, z.real.max() + pad),
           ylim=(z.imag.min() - 0.75, z.imag.max() + 0.75))
    ax.text(z.real.min(), z.imag.max() + 0.55, "every fix", color=MUTED, size=8, va="top")
    ax.text(z.real.max(), z.imag.min() - 0.55, "equal steps", color=BLUE, size=8,
            ha="right", va="bottom")
    out(fig, "rediscretization", "Rediscretizing a track",
        "A gray track with many closely spaced tracking fixes, and the same path resampled "
        "into blue steps of equal length.")


def autocorrelation():
    fig, ax = small_axes()
    lag = np.arange(0, 16)
    acf = 0.8 ** lag
    ax.vlines(lag, 0, acf, color=BLUE, lw=1.6)
    ax.scatter(lag, acf, s=10, color=BLUE, zorder=3)
    ax.axhline(0.1, color=AMBER, lw=1, ls=(0, (3, 2)))
    ax.set(xlim=(-0.6, 15.6), ylim=(0, 1.05), xticks=[0, 5, 10, 15], yticks=[0, 0.5, 1])
    ax.set_xlabel("lag (steps apart)", size=8, labelpad=1)
    ax.set_ylabel("correlation", size=8, labelpad=1)
    out(fig, "autocorrelation", "Autocorrelation between steps",
        "Correlation between headings falls as steps get further apart, crossing a low "
        "threshold after about ten steps.")


def alignment():
    fig, axes = two_panels()
    rng = np.random.default_rng(4)
    for ax, kappa in zip(axes, (14, 0.3)):
        ax.set(aspect="equal", xlim=(-1.2, 1.2), ylim=(-1.2, 1.2))
        ax.axis("off")
        pos = rng.uniform(-0.9, 0.9, (11, 2))
        ang = vonmises.rvs(kappa, size=11, random_state=rng) + 0.6
        for (x, y), a in zip(pos, ang):
            arrow(ax, (x + 0.3 * np.cos(a), y + 0.3 * np.sin(a)), DATA, lw=1.2,
                  start=(x, y), scale=7)
        r = np.hypot(np.cos(ang).mean(), np.sin(ang).mean())
        ax.set_title(f"polarization {r:.2f}", size=7, pad=2, color=BLUE)
    out(fig, "alignment", "Alignment of a group",
        "Left: a group whose members all head the same way, polarization near one. Right: "
        "members heading in all directions, polarization near zero.")


def goalward():
    fig, ax = blank()
    dial(ax, 1.3, cross=False)
    ax.add_patch(Wedge((0, 0), 1, -90, 90, fc=AMBER, alpha=0.15, ec="none"))
    ax.plot([0, 1.15], [0, 0], color=AMBER, lw=1, ls=(0, (3, 2)))
    ax.scatter(1.15, 0, marker="*", s=70, color=AMBER, zorder=5)
    x, y = unit(55)
    arrow(ax, (x, y), BLUE)
    ax.plot([x, x], [0, y], color=MUTED, ls=":", lw=1)
    ax.plot([0, x], [0, 0], color=AMBER, lw=3)
    ax.text(x / 2, -0.1, "goalward", ha="center", va="top", size=7.5, color=AMBER_TEXT)
    ax.text(-0.95, 0.0, "away", ha="center", va="center", size=7.5, color=MUTED)
    out(fig, "goalward", "Goalward component",
        "A heading 55 degrees from the goal direction. Its projection on the goal direction "
        "is the goalward component. Headings in the shaded half of the circle, within 90 "
        "degrees of the goal, have a positive goalward component.")


# --------------------------------------------------------------------------
# The von Mises distribution


def von_mises():
    fig, ax = ring()
    ring_curve(ax, vm(30, 3), BLUE, scale=1.3)
    a = np.deg2rad(30)
    ax.plot([a, a], [0, 1.9], color=BLUE, lw=0.9, ls=(0, (2, 2)))
    ax.text(a, 2.08, "μ", color=BLUE, size=9, ha="center", va="center")
    out(fig, "von-mises", "A von Mises density",
        "A ring plot of a von Mises density with one peak at its mean direction mu.")


def concentration():
    fig, ax = ring(left=0.3)
    for kappa, color, ls in ((0.5, GREY, (0, (3, 2))), (2, AMBER, "-"), (8, BLUE, "-")):
        ring_curve(ax, vm(0, kappa), color, scale=0.75, fill=False, lw=1.3, ls=ls)
    handles = [Line2D([], [], color=c, ls=s, lw=1.3, label=f"κ = {k}")
               for k, c, s in ((0.5, GREY, (0, (3, 2))), (2, AMBER, "-"), (8, BLUE, "-"))]
    fig.legend(handles=handles, loc="lower left", fontsize=7, handlelength=1.4,
               borderaxespad=0.2, labelspacing=0.2)
    out(fig, "concentration", "Concentration kappa",
        "Three von Mises densities with the same mean. Kappa one half is almost flat, kappa "
        "two has a broad peak and kappa eight a narrow one.")


def bessel():
    fig, ax = small_axes()
    k = np.linspace(0, 3, 200)
    ax.plot(k, i0(k), color=GREY, lw=1.5)
    ax.plot(k, i1(k), color=AMBER, lw=1.5)
    ax.plot(k, i1(k) / i0(k), color=BLUE, lw=1.6)
    ax.text(2.2, i0(2.2) + 0.3, r"$I_0(\kappa)$", color=MUTED, size=8, ha="right")
    ax.text(2.95, i1(2.95) - 0.5, r"$I_1(\kappa)$", color=AMBER_TEXT, size=8, ha="right")
    ax.text(2.95, 1.05, r"$I_1/I_0$", color=BLUE, size=8, ha="right")
    ax.set(xlim=(0, 3), ylim=(0, 5), xticks=[0, 1, 2, 3], yticks=[0, 1, 2, 4])
    ax.set_xlabel("concentration κ", size=8, labelpad=1)
    out(fig, "bessel", "Modified Bessel functions",
        "The modified Bessel functions I zero and I one grow with kappa. Their ratio, the "
        "mean resultant length of a von Mises distribution, rises from zero toward one.")


def uniform():
    fig, ax = ring()
    ring_curve(ax, np.full_like(THETA, 1 / (2 * np.pi)), GREY, scale=1.3)
    rng = np.random.default_rng(1)
    rim_points(ax, rng.uniform(0, 360, 18), s=12)
    out(fig, "uniform", "Circular uniform distribution",
        "A flat ring: every direction is equally likely, and the headings on the rim are "
        "spread all around.")


def mixture():
    fig, ax = ring(left=0.34)
    w = 0.6
    von_mises = w * vm(0, 5)
    flat = (1 - w) * np.full_like(THETA, 1 / (2 * np.pi))
    ring_curve(ax, flat, GREY, scale=1.1, fill=False, lw=1.1, ls=(0, (3, 2)))
    ring_curve(ax, von_mises, AMBER, scale=1.1, fill=False, lw=1.1)
    ring_curve(ax, von_mises + flat, BLUE, scale=1.1, lw=1.6)
    handles = [Line2D([], [], color=BLUE, lw=1.5, label="mixture"),
               Line2D([], [], color=AMBER, lw=1.1, label="0.6 × von Mises"),
               Line2D([], [], color=GREY, lw=1.1, ls=(0, (3, 2)), label="0.4 × uniform")]
    fig.legend(handles=handles, loc="lower left", fontsize=6.5, handlelength=1.3,
               borderaxespad=0.1, labelspacing=0.15)
    out(fig, "mixture", "A von Mises–uniform mixture",
        "The mixture density is the sum of a von Mises component with mixture weight 0.6 "
        "and a flat uniform component with mixture weight 0.4.")


def label_switching():
    fig, ax = small_axes()
    rng = np.random.default_rng(9)
    it = np.arange(400)
    a = np.where(it < 200, -60, 70) + rng.normal(0, 6, it.size)
    b = np.where(it < 200, 70, -60) + rng.normal(0, 6, it.size)
    ax.plot(it, a, color=BLUE, lw=0.7)
    ax.plot(it, b, color=AMBER, lw=0.7)
    ax.set(xlim=(0, 400), ylim=(-110, 120), xticks=[0, 200, 400], yticks=[-60, 0, 70])
    ax.set_yticklabels(["−60°", "0°", "70°"])
    ax.set_xlabel("draw", size=8, labelpad=1)
    ax.text(100, 100, "component 1", color=BLUE, size=7.5, ha="center")
    ax.text(300, 100, "component 1", color=AMBER_TEXT, size=7.5, ha="center")
    out(fig, "label-switching", "Label switching in a mixture",
        "Draws of two component means. Halfway through, the two components swap labels: the "
        "same two directions are found, but under each other's names.")


# --------------------------------------------------------------------------
# Regression and multilevel models


def glm():
    fig, ax = blank()
    ax.set(xlim=(0, 10), ylim=(0, 4))
    ax.axis("off")
    boxes = (
        (0.2, "predictors\nx", MUTED),
        (2.6, "linear\npredictor η", INK),
        (5.2, "inverse\nlink", INK),
        (7.6, "μ, κ of the\nvon Mises", BLUE),
    )
    for x, text, color in boxes:
        ax.add_patch(FancyBboxPatch((x, 1.3), 2.1, 1.4, boxstyle="round,pad=0.05,rounding_size=0.25",
                                    fc="none", ec=RULE, lw=0.9))
        ax.text(x + 1.05, 2.0, text, ha="center", va="center", size=7, color=color)
    for x in (2.3, 4.7, 7.3):
        arrow(ax, (x + 0.3, 2.0), MUTED, lw=1, start=(x, 2.0), scale=7)
    ax.text(5.0, 0.7, r"$\eta = \beta_0 + \beta_1 x$", ha="center", va="center", size=8, color=INK)
    ax.text(5.0, 3.35, "headings ~ von Mises(μ, κ)", ha="center", va="center", size=7.5,
            color=BLUE)
    out(fig, "glm", "Generalized linear model",
        "A flow from predictors to a linear predictor, through an inverse link, to the mean "
        "direction and concentration of a von Mises distribution for the headings.")


def linear_predictor():
    fig, ax = small_axes()
    x = np.linspace(-2, 2, 50)
    ax.plot(x, 0.5 + 2.2 * x, color=BLUE, lw=1.6)
    for lvl in (-np.pi, np.pi):
        ax.axhline(lvl, color=RULE, lw=0.8, ls=(0, (2, 2)))
    ax.set(xlim=(-2, 2), ylim=(-5.5, 5.5), xticks=[-2, 0, 2])
    ax.set_yticks([-np.pi, 0, np.pi], ["−π", "0", "π"])
    ax.set_xlabel("predictor x", size=8, labelpad=1)
    ax.set_ylabel("η", size=9, labelpad=1)
    ax.text(-1.9, 4.3, "no bounds", color=MUTED, size=7.5)
    out(fig, "linear-predictor", "Linear predictor",
        "A straight line of eta against a predictor. The line continues past minus pi and "
        "pi; eta itself has no bounds.")


def intercept_slope():
    fig, ax = small_axes()
    x = np.linspace(-0.3, 2.3, 50)
    b0, b1 = 0.6, 0.9
    ax.plot(x, b0 + b1 * x, color=BLUE, lw=1.6)
    ax.scatter(0, b0, s=22, color=AMBER, zorder=4)
    ax.annotate(r"intercept $\beta_0$", (0, b0), xytext=(0.15, 2.2), size=7.5, color=AMBER_TEXT,
                arrowprops=dict(arrowstyle="-", color=AMBER, lw=0.8))
    ax.plot([1, 2, 2], [b0 + b1, b0 + b1, b0 + 2 * b1], color=INK, lw=0.9)
    ax.text(1.5, b0 + b1 - 0.1, "1", size=7.5, ha="center", va="top")
    ax.text(2.06, b0 + 1.5 * b1, r"slope $\beta_1$", size=7.5, va="center")
    ax.axvline(0, color=FAINT, lw=0.8, zorder=0)
    ax.set(xlim=(-0.3, 2.9), ylim=(0, 3), xticks=[0, 1, 2], yticks=[0, 1, 2, 3])
    ax.set_xlabel("predictor x", size=8, labelpad=1)
    out(fig, "intercept-slope", "Intercept and slope",
        "A line whose intercept is its value at x equals zero and whose slope is its rise for "
        "a one-unit increase in x.")


def link_function():
    fig, axes = plt.subplots(1, 2, figsize=SIZE)
    fig.subplots_adjust(left=0.12, right=0.98, top=0.82, bottom=0.22, wspace=0.42)
    eta = np.linspace(-4, 4, 200)
    ax = axes[0]
    ax.plot(eta, eta, color=BLUE, lw=1.6)
    ax.set_title("μ: identity", size=7.5, pad=2)
    ax.set(xticks=[-4, 0, 4], yticks=[-4, 0, 4])
    ax.set_xlabel("η", size=8, labelpad=0)
    ax.set_ylabel("μ", size=8, labelpad=0)
    ax = axes[1]
    ax.plot(eta, np.log1p(np.exp(eta)), color=BLUE, lw=1.6)
    ax.axhline(0, color=RULE, lw=0.8, ls=(0, (2, 2)))
    ax.set_title("κ: softplus", size=7.5, pad=2)
    ax.set(xticks=[-4, 0, 4], yticks=[0, 2, 4], ylim=(-0.4, 4.5))
    ax.set_xlabel("η", size=8, labelpad=0)
    ax.set_ylabel("κ", size=8, labelpad=0)
    for a in axes:
        a.tick_params(labelsize=7, length=2.5)
    out(fig, "link-function", "Inverse link functions",
        "Left: the identity inverse link passes eta through unchanged to the mean direction. "
        "Right: the softplus inverse link maps any eta to a positive concentration.")


def softplus():
    fig, ax = small_axes()
    eta = np.linspace(-4, 3, 300)
    ax.plot(eta, np.exp(eta), color=GREY, lw=1.3, ls=(0, (3, 2)))
    ax.plot(eta, np.log1p(np.exp(eta)), color=BLUE, lw=1.7)
    ax.plot(eta, np.maximum(eta, 0), color=RULE, lw=0.8, zorder=0)
    ax.set(xlim=(-4, 3), ylim=(0, 5), xticks=[-4, -2, 0, 2], yticks=[0, 2, 4])
    ax.set_xlabel("η", size=8, labelpad=1)
    ax.text(1.0, 4.4, "exp", color=MUTED, size=8, ha="right")
    ax.text(2.9, 3.4, "softplus", color=BLUE, size=8, ha="right")
    out(fig, "softplus", "Softplus compared with exp",
        "Both curves map any value to a positive number. Exp grows ever more steeply, "
        "while softplus straightens out and grows like eta itself.")


def interaction():
    fig, ax = small_axes()
    x = np.linspace(0, 1, 20)
    ax.plot(x, 0.2 + 0.4 * x, color=GREY, lw=1.6)
    ax.plot(x, 0.5 + 1.6 * x, color=AMBER, lw=1.6)
    ax.text(1.0, 0.6, "control", color=MUTED, size=8, ha="right", va="bottom")
    ax.text(0.55, 1.6, "treatment", color=AMBER_TEXT, size=8, ha="right")
    ax.set(xlim=(0, 1), ylim=(0, 2.2), xticks=[0, 0.5, 1], yticks=[0, 1, 2])
    ax.set_xlabel("predictor x", size=8, labelpad=1)
    ax.set_ylabel("η", size=9, labelpad=1)
    out(fig, "interaction", "An interaction",
        "Two lines with different slopes: the effect of the predictor depends on the "
        "condition, which is what an interaction term estimates.")


def contrast():
    fig = plt.figure(figsize=SIZE)
    top = fig.add_axes([0.1, 0.55, 0.85, 0.38])
    bot = fig.add_axes([0.1, 0.2, 0.85, 0.22])
    x = np.linspace(-40, 80, 400)
    for m, c in ((0, GREY), (35, AMBER)):
        d = norm.pdf(x, m, 8)
        top.fill_between(x, d, color=c, alpha=0.35, lw=0)
        top.plot(x, d, color=c, lw=1.3)
    d = norm.pdf(x, 35, np.hypot(8, 8))
    bot.fill_between(x, d, color=BLUE, alpha=0.3, lw=0)
    bot.plot(x, d, color=BLUE, lw=1.3)
    bot.axvline(0, color=INK, lw=0.7)
    for a in (top, bot):
        a.set(yticks=[], xlim=(-40, 80))
        a.spines["left"].set_visible(False)
        a.tick_params(labelsize=7, length=2.5)
    top.set_xticks([])
    bot.set_xticks([0, 35], ["0°", "35°"])
    top.text(0, 0.055, "control", color=MUTED, size=7.5, ha="center")
    top.text(35, 0.055, "treatment", color=AMBER_TEXT, size=7.5, ha="center")
    bot.text(-38, 0.022, "difference", color=BLUE, size=7.5)
    out(fig, "contrast", "A contrast between conditions",
        "Posterior distributions of the mean direction in two conditions, and below them the "
        "posterior of their difference, centered near 35 degrees and away from zero.")


def multilevel():
    fig, ax = ring()
    ring_curve(ax, vm(20, 6), GREY, scale=1.1)
    rng = np.random.default_rng(12)
    means = 20 + np.rad2deg(vonmises.rvs(6, size=9, random_state=rng))
    for m in means:
        a = np.deg2rad(m)
        ax.plot([a, a], [1.0, 1.9], color=BLUE, lw=0.9)
    rim_points(ax, means, color=BLUE, s=16)
    a = np.deg2rad(20)
    ax.plot([a, a], [0, 1.0], color=INK, lw=1.4)
    out(fig, "multilevel", "Individuals around a population",
        "Each blue spoke is one individual's mean direction. They scatter around the "
        "population mean, and the gray ring curve is the population distribution of "
        "individual means.")


def partial_pooling():
    fig, ax = small_axes(rect=(0.1, 0.2, 0.86, 0.72))
    raw = np.array([-38, -12, 4, 18, 30, 52])
    n = np.array([3, 20, 8, 25, 5, 2])
    pop = 8
    pooled = pop + (raw - pop) * n / (n + 6)
    x = np.arange(raw.size)
    ax.axhline(pop, color=GREY, lw=1.1, ls=(0, (3, 2)))
    for xi, r, p in zip(x, raw, pooled):
        ax.annotate("", xy=(xi, p), xytext=(xi, r),
                    arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.8, mutation_scale=7,
                                    shrinkA=3, shrinkB=3))
    ax.scatter(x, raw, s=22, facecolor="none", edgecolor=DATA, lw=1, zorder=3)
    ax.scatter(x, pooled, s=22, color=BLUE, zorder=4)
    for xi, ni in zip(x, n):
        ax.text(xi, -58, f"n={ni}", size=6.5, ha="center", color=MUTED)
    ax.set(xlim=(-0.6, 5.6), ylim=(-62, 62), xticks=[], yticks=[-40, 0, 40])
    ax.set_yticklabels(["−40°", "0°", "40°"])
    ax.set_xlabel("individual", size=8, labelpad=1)
    out(fig, "partial-pooling", "Partial pooling",
        "Open circles are each individual's own mean direction; filled circles are the "
        "multilevel estimates, pulled toward the population mean (dashed line), most for "
        "individuals with few observations.")


# --------------------------------------------------------------------------
# Bayesian inference


def prior_posterior():
    fig, ax = small_axes(rect=(0.06, 0.2, 0.9, 0.72))
    x = np.linspace(-90, 90, 400)
    prior = norm.pdf(x, 0, 45)
    like = norm.pdf(x, 30, 12)
    post = prior * like
    post /= np.trapezoid(post, x)
    ax.plot(x, prior, color=GREY, lw=1.3, ls=(0, (3, 2)))
    ax.plot(x, like / np.trapezoid(like, x), color=AMBER, lw=1.3)
    ax.fill_between(x, post, color=BLUE, alpha=0.25, lw=0)
    ax.plot(x, post, color=BLUE, lw=1.6)
    ax.spines["left"].set_visible(False)
    ax.set(yticks=[], xlim=(-90, 90), xticks=[-90, 0, 90])
    ax.set_xticklabels(["−90°", "0°", "90°"])
    ax.set_xlabel("mean direction μ", size=8, labelpad=1)
    ax.text(-85, 0.0105, "prior", color=MUTED, size=7.5)
    ax.text(50, 0.03, "likelihood", color=AMBER_TEXT, size=7.5)
    ax.text(14, 0.036, "posterior", color=BLUE, size=7.5, ha="right")
    out(fig, "prior-posterior", "Prior, likelihood and posterior",
        "A broad gray prior and an amber likelihood combine into a narrower blue posterior "
        "that lies between them, close to the likelihood.")


def posterior_predictive_check():
    fig, ax = small_axes(rect=(0.06, 0.24, 0.9, 0.68))
    rng = np.random.default_rng(2)
    reps = rng.beta(40, 20, 2000)
    ax.hist(reps, bins=30, color=BLUE, alpha=0.45, lw=0)
    ax.axvline(0.69, color=DATA, lw=1.6)
    ax.text(0.695, ax.get_ylim()[1] * 0.92, "observed", size=7.5, color=DATA, va="top")
    ax.spines["left"].set_visible(False)
    ax.set(yticks=[], xlim=(0.4, 0.9), xticks=[0.5, 0.7, 0.9])
    ax.set_xlabel("MRL of simulated data sets", size=8, labelpad=1)
    out(fig, "posterior-predictive-check", "Posterior predictive check",
        "A histogram of a summary, here the mean resultant length, in data sets simulated "
        "from the fitted model. The observed value falls inside it.")


def hierarchical_bootstrap():
    fig, ax = blank()
    ax.set(xlim=(0, 10), ylim=(0, 6))
    ax.axis("off")
    colors = (BLUE, AMBER, GREY, DATA)
    rng = np.random.default_rng(6)
    pts = [rng.uniform(-0.4, 0.4, 4) for _ in range(4)]
    ax.text(0.2, 5.5, "data", size=7.5, color=MUTED, va="center")
    ax.text(0.2, 2.2, "resample", size=7.5, color=MUTED, va="center")
    for i, (c, p) in enumerate(zip(colors, pts)):
        x0 = 2.2 + 2.0 * i
        ax.scatter(x0 + p, np.full(4, 4.6) + rng.uniform(-0.25, 0.25, 4), s=14, color=c)
        ax.text(x0, 5.5, "ABCD"[i], ha="center", va="center", size=8)
    picks = (1, 1, 3, 0)
    for j, i in enumerate(picks):
        x0 = 2.2 + 2.0 * j
        sub = rng.choice(pts[i], 4)
        ax.scatter(x0 + sub, np.full(4, 1.3) + rng.uniform(-0.25, 0.25, 4), s=14,
                   color=colors[i])
        ax.text(x0, 2.2, "ABCD"[i], ha="center", va="center", size=8)
        arrow(ax, (x0, 2.6), RULE, lw=0.8, start=(2.2 + 2.0 * i, 4.1), scale=6)
    out(fig, "hierarchical-bootstrap", "Hierarchical bootstrap",
        "Four individuals A to D with their observations. A bootstrap sample first draws "
        "individuals with replacement (B, B, D, A), then draws observations within each.")


def hdi():
    fig, ax = small_axes(rect=(0.06, 0.24, 0.9, 0.68))
    x = np.linspace(0, 12, 500)
    from scipy.stats import gamma
    d = gamma.pdf(x, 3, scale=1.2)
    step = x[1] - x[0]
    order = np.argsort(d)[::-1]
    keep = np.zeros_like(d, bool)
    keep[order[: np.searchsorted(np.cumsum(d[order]) * step, 0.9) + 1]] = True
    lo, hi = x[keep].min(), x[keep].max()
    ax.fill_between(x, d, where=keep, color=BLUE, alpha=0.3, lw=0)
    ax.plot(x, d, color=BLUE, lw=1.5)
    ax.plot([lo, hi], [-0.012, -0.012], color=INK, lw=1.4, solid_capstyle="butt",
            clip_on=False)
    for e in (lo, hi):
        ax.plot([e, e], [-0.022, -0.002], color=INK, lw=1.4, clip_on=False)
    ax.text((lo + hi) / 2, 0.06, "90% HDI", ha="center", size=8, color=BLUE)
    ax.spines["left"].set_visible(False)
    ax.set(yticks=[], xlim=(0, 12), ylim=(-0.03, 0.25), xticks=[0, 4, 8, 12])
    ax.set_xlabel("concentration κ", size=8, labelpad=1)
    out(fig, "hdi", "Highest density interval",
        "A skewed posterior with its 90 percent highest density interval shaded: the "
        "narrowest interval holding 90 percent of the probability, so every value inside "
        "is more probable than every value outside.")


def predictive_density():
    fig, ax = ring()
    density = 0.7 * vm(0, 4) + 0.3 / (2 * np.pi)
    ring_curve(ax, np.full_like(THETA, 1 / (2 * np.pi)), GREY, scale=1.4, fill=False,
               lw=1, ls=(0, (3, 2)))
    ring_curve(ax, density, BLUE, scale=1.4, fill=False, lw=1.5)
    sector = np.abs(THETA) <= np.deg2rad(30)
    t = THETA[sector]
    ax.fill_between(t, 1.0, 1 + 1.4 * density[sector], color=AMBER, alpha=0.4, lw=0)
    ax.scatter(0, 1.95, marker="*", s=60, color=AMBER, zorder=6, clip_on=False)
    out(fig, "predictive-density", "Predictive density and predictive mass",
        "A predicted heading density (blue) against a uniform reference (gray, dashed). "
        "Its height at the goal is the predictive density; the shaded area within 30 "
        "degrees of the goal is the predictive mass, a probability.")


def _ar(rng, n, rho, sd=1.0):
    x = np.empty(n)
    x[0] = rng.normal(0, sd)
    e = rng.normal(0, sd * np.sqrt(1 - rho**2), n)
    for t in range(1, n):
        x[t] = rho * x[t - 1] + e[t]
    return x


def mcmc():
    fig, ax = small_axes(rect=(0.08, 0.24, 0.88, 0.68))
    rng = np.random.default_rng(1)
    for c, start in zip((BLUE, AMBER, GREY), (-4, 4, 0)):
        x = _ar(rng, 300, 0.6)
        x[:20] += start * np.exp(-np.arange(20) / 4)
        ax.plot(x, color=c, lw=0.7)
    ax.axvspan(0, 25, color=FAINT, lw=0, zorder=0)
    ax.text(12, 4.0, "warm-up", size=7, ha="center", color=MUTED)
    ax.spines["left"].set_visible(False)
    ax.set(yticks=[], xlim=(0, 300), ylim=(-4.5, 4.8), xticks=[0, 150, 300])
    ax.set_xlabel("draw", size=8, labelpad=1)
    out(fig, "mcmc", "MCMC chains",
        "Three chains start apart, move into the same region during warm-up, and then "
        "wander over the same values.")


def rhat():
    fig, axes = plt.subplots(1, 2, figsize=SIZE)
    fig.subplots_adjust(left=0.03, right=0.97, top=0.8, bottom=0.12, wspace=0.12)
    rng = np.random.default_rng(4)
    a = 40 + 10 * _ar(rng, 200, 0.3)
    b = 40 + 10 * _ar(rng, 200, 0.3)
    axes[0].plot(a, color=BLUE, lw=0.6)
    axes[0].plot(b + 360, color=AMBER, lw=0.6)
    axes[0].set_title("as a line: fails", size=7.5, pad=2)
    axes[1].plot(a, color=BLUE, lw=0.6)
    axes[1].plot(b, color=AMBER, lw=0.6, alpha=0.8)
    axes[1].set_title("on the circle: 1.00", size=7.5, pad=2)
    axes[1].set_ylim(-100, 500)
    axes[0].set_ylim(-100, 500)
    for ax in axes:
        ax.set(xticks=[], yticks=[])
        ax.spines["left"].set_visible(False)
    axes[0].text(100, 330, "+360°", size=7, color=AMBER_TEXT, ha="center", va="top")
    out(fig, "rhat", "R-hat for an angle",
        "Two chains sample the same direction, one of them a full turn higher. Read as a "
        "line, R-hat reports a failure; on the circle the chains agree and R-hat is 1.00.")


def ess():
    fig, axes = plt.subplots(2, 1, figsize=SIZE)
    fig.subplots_adjust(left=0.05, right=0.97, top=0.9, bottom=0.08, hspace=0.6)
    rng = np.random.default_rng(3)
    for ax, rho, title in zip(axes, (0.97, 0.1), ("sticky: low ESS", "well mixed: high ESS")):
        ax.plot(_ar(rng, 400, rho), color=BLUE, lw=0.6)
        ax.set(xticks=[], yticks=[], xlim=(0, 400))
        ax.spines["left"].set_visible(False)
        ax.set_title(title, size=7.5, pad=2)
    out(fig, "ess", "Effective sample size",
        "Two traces of 400 draws. The top one moves slowly, so its draws repeat each other "
        "and carry the information of few independent draws. The bottom one is well mixed.")


def divergence():
    fig, ax = small_axes(rect=(0.14, 0.24, 0.82, 0.68))
    rng = np.random.default_rng(0)
    v = rng.normal(0, 1.5, 900)
    x = rng.normal(0, np.exp(v / 2))
    ok = v > -2.2
    ax.scatter(x[ok], v[ok], s=2, color=BLUE, alpha=0.5, lw=0)
    bad = rng.normal(0, 0.05, 25), rng.uniform(-3.8, -2.4, 25)
    ax.scatter(*bad, s=12, color=AMBER, zorder=3)
    ax.text(0.5, -3.6, "divergent", size=7.5, color=AMBER_TEXT)
    ax.set(xlim=(-6, 6), ylim=(-4.2, 4.2), xticks=[], yticks=[])
    ax.set_xlabel("individual offset", size=8, labelpad=2)
    ax.set_ylabel("log spread", size=8, labelpad=2)
    out(fig, "divergence", "Divergent transitions",
        "A funnel-shaped posterior: narrow at small spread between individuals. The "
        "sampler cannot follow the narrow neck, and divergent transitions (amber) pile up "
        "there.")


# --------------------------------------------------------------------------
# Model comparison


def elpd():
    fig, ax = small_axes(rect=(0.36, 0.24, 0.6, 0.68))
    names = ("full", "direction only", "null")
    diff = np.array([0, -18, -60])
    se = np.array([0, 9, 14])
    y = np.arange(3)[::-1]
    ax.axvline(0, color=GREY, lw=0.9, ls=(0, (3, 2)))
    ax.errorbar(diff, y, xerr=se, fmt="o", color=BLUE, ms=4, lw=1.2, capsize=0)
    ax.set(yticks=y, xlim=(-85, 10), ylim=(-0.6, 2.6), xticks=[-80, -40, 0])
    ax.set_yticklabels(names, size=7.5)
    ax.set_xlabel("ELPD difference", size=8, labelpad=1)
    out(fig, "elpd", "ELPD differences",
        "Three models compared by ELPD difference from the best model, with standard "
        "errors. The null model is far below the best; the direction-only model is two "
        "standard errors below.")


def _scatter_fit(ax, held):
    rng = np.random.default_rng(7)
    x = np.linspace(0, 1, 14)
    y = 0.3 + 1.2 * x + rng.normal(0, 0.15, x.size)
    keep = np.ones(x.size, bool)
    keep[held] = False
    b = np.polyfit(x[keep], y[keep], 1)
    ax.plot(x, np.polyval(b, x), color=BLUE, lw=1.4)
    ax.scatter(x[keep], y[keep], s=12, color=DATA, zorder=3)
    return x, y


def loo():
    fig, ax = small_axes(rect=(0.1, 0.22, 0.86, 0.7))
    held = [9]
    x, y = _scatter_fit(ax, held)
    ax.scatter(x[held], y[held], s=30, facecolor="none", edgecolor=AMBER, lw=1.5, zorder=4)
    ax.annotate("left out", (x[9], y[9]), xytext=(0.25, 1.45), size=7.5, color=AMBER_TEXT,
                arrowprops=dict(arrowstyle="-", color=AMBER, lw=0.8))
    ax.set(xticks=[], yticks=[])
    ax.set_xlabel("predictor", size=8, labelpad=2)
    ax.set_ylabel("outcome", size=8, labelpad=2)
    out(fig, "loo", "Leave-one-out cross-validation",
        "The model is fitted without one observation (amber ring), and the fit is scored by "
        "how well it predicts that observation. Repeating this for every observation gives "
        "the leave-one-out score.")


def pareto_k():
    fig, ax = small_axes(rect=(0.18, 0.24, 0.78, 0.66))
    rng = np.random.default_rng(10)
    k = np.clip(rng.normal(0.15, 0.17, 80), -0.3, 0.65)
    k[[17, 52]] = [0.82, 0.95]
    bad = k > 0.7
    ax.scatter(np.flatnonzero(~bad), k[~bad], s=8, color=BLUE)
    ax.scatter(np.flatnonzero(bad), k[bad], s=16, color=AMBER, zorder=3)
    ax.axhline(0.7, color=AMBER, lw=0.9, ls=(0, (3, 2)))
    ax.text(79, 0.73, "0.7", color=AMBER_TEXT, size=7.5, ha="right", va="bottom")
    ax.set(xlim=(-2, 81), ylim=(-0.4, 1.1), xticks=[], yticks=[0, 0.5, 1])
    ax.set_xlabel("observation", size=8, labelpad=2)
    ax.set_ylabel(r"Pareto $\hat{k}$", size=8, labelpad=1)
    out(fig, "pareto-k", "Pareto k-hat",
        "One Pareto k-hat per observation. Most are well below 0.7; the two above the line "
        "are observations whose leave-one-out estimate is unreliable.")


def group_loo():
    fig, ax = small_axes(rect=(0.1, 0.22, 0.86, 0.7))
    rng = np.random.default_rng(13)
    for i in range(6):
        held = i == 3
        y = rng.normal(0.2 * i, 0.35, 7)
        ax.scatter(np.full(7, i) + rng.uniform(-0.15, 0.15, 7), y, s=12,
                   color=AMBER if held else DATA, facecolor="none" if held else None,
                   lw=1.1 if held else 0, zorder=3)
    ax.axvspan(2.6, 3.4, color=AMBER, alpha=0.12, lw=0)
    ax.text(3, 2.2, "held out", ha="center", size=7.5, color=AMBER_TEXT)
    ax.set(xlim=(-0.6, 5.6), ylim=(-1, 2.5), xticks=range(6), yticks=[])
    ax.set_xticklabels("ABCDEF", size=7.5)
    ax.set_xlabel("individual", size=8, labelpad=1)
    out(fig, "loio", "Leave-one-individual-out",
        "Observations grouped by individual. All of individual D's observations are held "
        "out together, so the score measures prediction for a new individual.")


FIGURES = (
    circular_data, radian, heading_and_bearing, unit_vector, mean_direction,
    mean_resultant_length, circular_variance, wrapping, modality, rediscretization,
    autocorrelation, alignment, goalward, von_mises, concentration, bessel, uniform, mixture,
    label_switching, glm, linear_predictor, intercept_slope, link_function, softplus,
    interaction, contrast, multilevel, partial_pooling, prior_posterior,
    posterior_predictive_check, hierarchical_bootstrap, hdi, predictive_density, mcmc, rhat,
    ess, divergence, elpd, loo, pareto_k, group_loo,
)


def main():
    with figure_style({"font.size": 8}):
        for draw in FIGURES:
            draw()


if __name__ == "__main__":
    main()
