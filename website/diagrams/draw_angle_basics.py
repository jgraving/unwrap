"""Regenerate the figures for docs/circular-data-basics.md and docs/math/von-mises.md.

Run from the repository root with Arial installed (see AGENTS.md):

    python website/diagrams/draw_angle_basics.py

Angle basics uses Cartesian angles (zero to the right, positive
anticlockwise) except in the conventions figure, which sets a compass
bearing beside the same direction in Cartesian form.
"""

import numpy as np
from matplotlib.patches import Arc, Circle
from scipy.special import i0e, i1e
from scipy.stats import vonmises

import matplotlib.pyplot as plt
from docs_figure_style import (
    AMBER, AMBER_TEXT, BLUE, DATA, FAINT, GREY, INK, MUTED, PAPER, RULE, THETA, deg,
    degree_ticks, figure_style, ring_axes, ring_curve, ring_legend, save,
)

TEAL = DATA  # headings
RUST = AMBER_TEXT  # arithmetic means and mean vectors' labels
VIOLET = BLUE  # circular means


def dial(ax, limit=1.32):
    """Unit circle with faint axes; Cartesian angles, zero at the right."""
    ax.set(aspect="equal", xlim=(-limit, limit), ylim=(-limit, limit))
    ax.axis("off")
    ax.plot([-1.0, 1.0], [0, 0], color=FAINT, lw=0.8, zorder=0)
    ax.plot([0, 0], [-1.0, 1.0], color=FAINT, lw=0.8, zorder=0)
    ax.add_patch(Circle((0, 0), 1, edgecolor=RULE, facecolor="none", lw=0.9, zorder=0))


def arrow(ax, end, color, lw=2.2, start=(0, 0), zorder=3):
    ax.annotate(
        "", xy=end, xytext=start,
        arrowprops=dict(arrowstyle="-|>", color=color, lw=lw, mutation_scale=12,
                        shrinkA=0, shrinkB=0),
        zorder=zorder,
    )


def unit(angle_deg):
    a = np.deg2rad(angle_deg)
    return np.cos(a), np.sin(a)


def angle_views():
    """Two cuts of the same ring, and why the arithmetic mean fails."""
    fig = plt.figure(figsize=(7.6, 3.1), layout="constrained")
    strips, circle = fig.subplots(1, 2, width_ratios=[1.6, 1])
    strips.set(xlim=(-0.1, 1.1), ylim=(-0.55, 1.55))
    strips.axis("off")
    for y, heading, ticks, values, arith in (
        (1.0, "Cut the ring at 0°", ("0°", "180°", "360°"), (10, 350), 180),
        (0.0, "Cut the ring at −180°", ("−180°", "0°", "180°"), (-10, 10), 0),
    ):
        lo = 0 if y else -180
        pos = [(v - lo) / 360 for v in values]
        strips.text(-0.05, y + 0.33, heading, weight="bold", size=11)
        strips.plot([0, 1], [y, y], lw=1.6, color=RULE)
        for x, label in zip((0, 0.5, 1), ticks):
            strips.plot([x, x], [y - 0.05, y + 0.05], lw=1.1, color=MUTED)
            strips.text(x, y - 0.12, label, ha="center", va="top", size=10)
        strips.scatter(pos, [y, y], color=TEAL, s=46, zorder=3)
        a = (arith - lo) / 360
        strips.scatter(a, y, marker="x", color=RUST, s=60, lw=2, zorder=4)
        strips.annotate(
            f"arithmetic mean {deg(arith)}", (a, y), xytext=(0, 13),
            textcoords="offset points", ha="center", va="bottom", color=RUST, size=9.5,
        )
    dial(circle)
    circle.set_title("Same two headings on the circle", size=11, loc="center")
    for angle, label, dy in ((10, "10°", 0.16), (350, "350°", -0.2)):
        x, y = unit(angle)
        circle.plot([0, x], [0, y], color=TEAL, lw=1.6)
        circle.scatter(x, y, color=TEAL, s=40, zorder=3)
        circle.text(x + 0.06, y + dy, label, ha="left", va="center", color=TEAL,
                    weight="bold", size=10)
    circle.add_patch(Arc((0, 0), 0.9, 0.9, theta1=-10, theta2=10, color=INK, lw=1.2))
    circle.text(0.5, 0.0, "20°", ha="left", va="center", size=9.5,
                bbox=dict(fc=PAPER, ec="none", pad=0.6))
    circle.scatter(1.0, 0, marker="+", color=VIOLET, s=90, lw=2, zorder=5)
    circle.text(0, 1.18, "90°", ha="center", va="bottom", size=9.5, color=MUTED)
    circle.text(-1.16, 0, "180°", ha="right", va="center", size=9.5, color=MUTED)
    circle.scatter(-0.62, -1.3, marker="+", color=VIOLET, s=70, lw=2, clip_on=False)
    circle.text(-0.5, -1.3, "circular mean 0°", ha="left", va="center", size=9.5,
                color=VIOLET)
    save(fig, "angle-basics", "Two headings on two number lines and on the circle",
         "Headings at 350° and 10° sit at opposite ends of a strip cut at 0°, where their "
         "arithmetic mean is 180°, and side by side on a strip cut at −180°, where it is 0°. "
         "On the circle they are 20° apart and their circular mean is 0°.")


def angle_conventions():
    """Cartesian versus compass conventions for one direction."""
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.9), layout="constrained",
                             width_ratios=[1, 1, 1])
    cart = 60
    for ax in axes:
        dial(ax, 1.5)
    # Unit vector components.
    ax = axes[0]
    ax.set_title("A heading is a unit vector", size=11, loc="center")
    x, y = unit(cart)
    ax.plot([x, x], [0, y], color=MUTED, ls=":", lw=1.2)
    ax.plot([0, x], [y, y], color=MUTED, ls=":", lw=1.2)
    ax.plot([0, x], [0, 0], color=AMBER, lw=3)
    ax.plot([0, 0], [0, y], color=VIOLET, lw=3)
    arrow(ax, (x, y), TEAL)
    ax.add_patch(Arc((0, 0), 0.55, 0.55, theta1=0, theta2=cart, color=INK, lw=1))
    ax.text(0.34, 0.2, "θ", size=11)
    ax.text(x / 2, -0.1, "cos θ = 0.50", ha="center", va="top", color=RUST, size=9.5)
    ax.text(-0.06, y / 2, "sin θ\n= 0.87", ha="right", va="center", color=VIOLET, size=9.5)
    ax.text(x + 0.05, y + 0.05, "(0.50, 0.87)", ha="left", va="bottom", color=TEAL, size=9.5)
    # Cartesian convention.
    ax = axes[1]
    ax.set_title("Cartesian: 60°", size=11, loc="center")
    arrow(ax, unit(cart), TEAL)
    ax.add_patch(Arc((0, 0), 0.7, 0.7, theta1=0, theta2=cart, color=INK, lw=1.1))
    ax.text(1.14, 0, "0°", ha="left", va="center", size=9.5, color=MUTED)
    ax.text(0, 1.14, "90°", ha="center", va="bottom", size=9.5, color=MUTED)
    ax.text(0, -1.2, "zero at the right,\nanticlockwise", ha="center", va="top", size=9.5)
    # Compass convention.
    ax = axes[2]
    ax.set_title("Compass: 30°", size=11, loc="center")
    arrow(ax, unit(cart), TEAL)
    ax.add_patch(Arc((0, 0), 0.7, 0.7, theta1=cart, theta2=90, color=INK, lw=1.1))
    ax.text(0, 1.14, "0° (N)", ha="center", va="bottom", size=9.5, color=MUTED)
    ax.text(1.14, 0, "90° (E)", ha="left", va="center", size=9.5, color=MUTED)
    ax.text(0, -1.2, "zero at the top,\nclockwise", ha="center", va="top", size=9.5)
    save(fig, "angle-conventions", "One heading as a unit vector, in Cartesian and compass form",
         "A heading of 60° in Cartesian angles has coordinates cos 60° = 0.50 and "
         "sin 60° = 0.87. The same arrow is 60° anticlockwise from the right, or 30° "
         "clockwise from north as a compass bearing.")


def resultant_lengths():
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.75), layout="constrained")
    for ax, spread in zip(axes, (10, 60, 90)):
        dial(ax, 1.25)
        vectors = np.array([unit(-spread), unit(spread)])
        for v in vectors:
            ax.plot([0, v[0]], [0, v[1]], lw=1.6, color=TEAL)
            ax.scatter(*v, s=36, color=TEAL, zorder=3)
        mean = vectors.mean(axis=0)
        length = np.linalg.norm(mean)
        if length > 1e-12:
            arrow(ax, tuple(mean), BLUE, 2.4, zorder=4)
        else:
            ax.scatter(0, 0, s=30, color=BLUE, zorder=4)
        ax.set_title(f"Headings at ±{spread}°", size=11, loc="center")
        ax.text(0, -1.2, f"MRL = {length:.2f}", ha="center", va="top", color=BLUE,
                weight="bold", size=10)
    save(fig, "mean-resultant", "Mean unit vectors for three pairs of headings",
         "Pairs of headings at plus and minus 10°, 60° and 90° have mean vectors of "
         "length 0.98, 0.50 and zero. The last pair cancels exactly, so its mean "
         "direction is undefined.")


def same_mrl():
    """Low MRL from scatter and from two opposite clusters; high MRL for contrast."""
    rng = np.random.default_rng(20261204)
    tight = vonmises.rvs(8, size=10, random_state=rng)
    samples = {
        "One cluster": np.rad2deg(vonmises.rvs(8, size=20, random_state=rng)),
        "Scattered": np.linspace(-180, 180, 20, endpoint=False) + rng.uniform(-8, 8, 20),
        "Two opposite clusters": np.rad2deg(np.concatenate([tight, tight[::-1] + np.pi])),
    }
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.85), layout="constrained")
    for ax, (title, degrees) in zip(axes, samples.items()):
        dial(ax, 1.3)
        a = np.deg2rad(degrees)
        ax.scatter(np.cos(a) * 1.0, np.sin(a) * 1.0, s=26, color=TEAL, alpha=0.85, zorder=3,
                   edgecolor=PAPER, lw=0.5)
        c, s = np.cos(a).mean(), np.sin(a).mean()
        r = np.hypot(c, s)
        if r > 0.03:
            arrow(ax, (c, s), BLUE, 2.4, zorder=4)
        ax.scatter(0, 0, s=14, color=BLUE, zorder=4)
        ax.set_title(title, size=11, loc="center")
        ax.text(0, -1.2, f"MRL = {r:.2f}", ha="center", va="top", color=BLUE,
                weight="bold", size=10)
    save(fig, "angle-same-mrl", "Different patterns of headings and their mean resultant lengths",
         "Twenty headings in one cluster give a long mean vector. Twenty headings spread "
         "around the circle and twenty headings in two opposite clusters both give a mean "
         "vector close to zero length, although the patterns differ.")


def density_curves():
    """Ring plot: zero density on the inner ring, compass bearings."""
    fig = plt.figure(figsize=(4.6, 4.2))
    gs = fig.add_gridspec(1, 1, left=0.04, right=0.96, top=0.95, bottom=0.2)
    ax = ring_axes(fig, gs[0], rim=2.0)
    from matplotlib.lines import Line2D
    handles = []
    for mean, concentration, color, style, fill in (
        (0, 1, GREY, (0, (3, 2)), False),
        (0, 4, BLUE, "-", True),
        (90, 4, AMBER, "-", True),
    ):
        density = vonmises.pdf(THETA, concentration, loc=np.deg2rad(mean))
        ring_curve(ax, density, color, scale=1.2, fill=fill, ls=style,
                   lw=1.3 if not fill else 1.8)
        handles.append(Line2D([], [], color=color, ls=style, lw=1.8,
                              label=f"μ = {mean}°, κ = {concentration}"))
    ring_legend(fig, handles, ncol=3, y=0.02)
    save(fig, "von-mises-density", "Rotation and concentration of a von Mises density",
         "A ring plot with zero density on the inner ring. Two curves peak at 0°: raising "
         "kappa from one to four makes the peak narrower and taller. Changing the mean to 90° "
         "turns that same narrow peak a quarter turn clockwise.")


def concentration_curve(phone=False):
    fig, ax = plt.subplots(figsize=(3.5, 2.9) if phone else (6.4, 3.0), layout="constrained")
    kappa = np.linspace(0, 10, 401)
    ax.plot(kappa, i1e(kappa) / i0e(kappa), color=BLUE, lw=2.0)
    for k in (1, 2, 4, 8):
        r = i1e(k) / i0e(k)
        ax.vlines(k, 0, r, color=RULE, ls=":", lw=1)
        ax.scatter(k, r, color=BLUE, s=28, zorder=3)
        ax.annotate(f"{r:.2f}", (k, r), xytext=(5, -9), textcoords="offset points",
                    va="top", color=BLUE, size=9.5)
    ax.set(xlim=(0, 10), ylim=(0, 1.02), xticks=[0, 1, 2, 4, 6, 8, 10],
           yticks=[0, 0.25, 0.5, 0.75, 1], xlabel="Concentration κ",
           ylabel="Population MRL")
    save(fig, "von-mises-mrl", "Concentration mapped to the population mean resultant length",
         "The curve starts at zero and approaches one. Kappa values one, two, four, "
         "and eight correspond to mean resultant lengths 0.45, 0.70, 0.86, and 0.94.",
         phone=phone)


def main():
    with figure_style():
        angle_views()
        angle_conventions()
        resultant_lengths()
        same_mrl()
        density_curves()
        concentration_curve()
        concentration_curve(phone=True)


if __name__ == "__main__":
    main()
