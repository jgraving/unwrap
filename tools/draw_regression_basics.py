"""Regenerate the figures for docs/regression-basics.md.

Run from the repository root with Arial installed (see AGENTS.md):

    python tools/draw_regression_basics.py

All angles are compass bearings (zero at the top, clockwise) and densities
are ring plots (zero density at radius 1). The partial pooling examples are
exact conditional updates: the population direction and both concentrations
are held fixed, so each animal's posterior mean direction is von Mises and
its 90% highest density interval (HDI) is symmetric.
"""

import numpy as np
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.stats import vonmises

from unwrap.plots import plot_wrapped_band, wrap_into

import matplotlib.pyplot as plt
from docs_figure_style import (
    AMBER, BASE, BLUE, DATA, FAINT, FILL_ALPHA, GREY, HDI_PROB, INK, MUTED, RULE, THETA, deg,
    figure_style, hdi_arc, radial_tick, ring_axes, ring_curve, ring_legend, rim_points, save,
)

AMBER_TEXT = "#b77a00"
SIGNED = ("0°", "90°", "±180°", "−90°")


def softplus(x):
    return np.logaddexp(0, x)


def vm_half_width(kappa, prob=HDI_PROB):
    """Half-width (radians) of the central = highest density interval of a von Mises."""
    return vonmises.ppf(0.5 + prob / 2, kappa)


def caption(ax, text, color=INK, y=-0.06):
    ax.text(0.5, y, text, transform=ax.transAxes, ha="center", va="top", size=9.5,
            color=color, linespacing=1.4)


def turn_arrow(ax, start_deg, end_deg, r):
    arc = np.deg2rad(np.linspace(start_deg, end_deg, 80))
    ax.plot(arc[:-2], np.full(arc.size - 2, r), color=INK, lw=1.0, zorder=8)
    ax.annotate("", xy=(arc[-1], r), xytext=(arc[-3], r), zorder=8,
                arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.0, mutation_scale=9,
                                shrinkA=0, shrinkB=0))


def cue_effects():
    off_mu, off_kappa = -45, 2
    off = vonmises.pdf(THETA, off_kappa, loc=np.deg2rad(off_mu))
    cases = [("Shift in mean direction", 45, 2), ("Higher concentration", -45, 6),
             ("Both", 45, 6)]
    scale, rim = 0.85, 2.1
    fig = plt.figure(figsize=(7.8, 3.45))
    gs = GridSpec(1, 3, figure=fig, left=0.02, right=0.98, top=0.84, bottom=0.27, wspace=0.3)
    for i, (title, mu_deg, kappa) in enumerate(cases):
        ax = ring_axes(fig, gs[i], rim=rim, labels=SIGNED)
        on = vonmises.pdf(THETA, kappa, loc=np.deg2rad(mu_deg))
        ring_curve(ax, off, GREY, scale=scale)
        ring_curve(ax, on, AMBER, scale=scale, zorder=4)
        radial_tick(ax, off_mu, BASE, BASE + scale * off.max(), GREY, lw=1.0)
        radial_tick(ax, mu_deg, BASE, BASE + scale * on.max(), AMBER_TEXT, lw=1.0, zorder=6)
        if mu_deg != off_mu:
            turn_arrow(ax, off_mu, mu_deg, 1.96)
        ax.set_title(title, y=1.1)
        caption(ax, f"light on: μ = {deg(mu_deg)}, κ = {kappa}", color=AMBER_TEXT)
    ring_legend(fig, [
        Patch(facecolor=GREY, alpha=0.5, edgecolor=GREY, label="Light off: μ = −45°, κ = 2"),
        Patch(facecolor=AMBER, alpha=0.5, edgecolor=AMBER, label="Light on"),
    ], y=0.0)
    save(fig, "regression-cue-effects", "Three ways a cue can change a heading distribution",
         "Three ring plots share a grey light-off density centred at −45° with concentration "
         "2. Shifting the mean direction moves the amber light-on peak to +45° with the same "
         "shape. Increasing the concentration keeps the peak at −45° and raises κ to 6. The "
         "third panel does both.")


def continuous():
    """Heading against a continuous predictor: predictor on x, wrapped heading on y."""
    beta0, beta1 = np.deg2rad(-20), np.deg2rad(50)
    alpha0, alpha1 = 1.0, 1.3
    rng = np.random.default_rng(11)
    x = np.sort(rng.uniform(-1.5, 1.5, 90))
    mu = beta0 + beta1 * x
    kappa = softplus(alpha0 + alpha1 * x)
    y = np.rad2deg(np.angle(np.exp(1j * vonmises.rvs(kappa, loc=mu, random_state=rng))))
    grid = np.linspace(-1.5, 1.5, 301)
    mu_g = beta0 + beta1 * grid  # continuous (unwrapped) along the grid, radians
    kappa_g = softplus(alpha0 + alpha1 * grid)
    half = vm_half_width(kappa_g)

    fig = plt.figure(figsize=(6.4, 4.6))
    gs = GridSpec(2, 1, figure=fig, left=0.13, right=0.97, top=0.92, bottom=0.2,
                  height_ratios=[2.3, 1], hspace=0.15)
    top = fig.add_subplot(gs[0])
    bottom = fig.add_subplot(gs[1], sharex=top)
    # The heading axis wraps (its top and bottom edges are one direction):
    # plot_wrapped_band draws the band again a full turn away wherever it
    # leaves the window, so it crosses the seam without a jump.
    plot_wrapped_band(top, grid, mu_g, mu_g - half, mu_g + half, lower=-180,
                      color=BLUE, alpha=FILL_ALPHA - 0.06, lw=1.8)
    top.scatter(x, wrap_into(y, lower=-180), s=12, color=DATA, lw=0, alpha=0.85, zorder=3)
    top.set_ylabel("Heading")
    top.set_yticks([-180, -90, 0, 90, 180], ["±180°", "−90°", "0°", "90°", "±180°"])
    top.tick_params(labelbottom=False)
    top.set_title("Mean direction shifts and concentration increases with x", loc="center")
    bottom.plot(grid, kappa_g, color=BLUE, lw=1.8)
    bottom.set(xlim=(-1.5, 1.5), ylim=(0, 3.3), xlabel="Predictor x (standardized)",
               ylabel="κ(x)")
    ring_legend(fig, [
        Line2D([], [], marker="o", ls="none", color=DATA, markersize=4, label="Simulated heading"),
        Line2D([], [], color=BLUE, lw=1.8, label=r"True $\mu(x)$ and $\kappa(x)$"),
        Patch(facecolor=BLUE, alpha=0.25, label="Where 90% of headings fall"),
    ], y=0.0)
    save(fig, "regression-continuous", "A circular GLM with a continuous predictor",
         "Top: ninety simulated headings against a standardized predictor, with the wrapped "
         "heading on the vertical axis (its top and bottom edges are the same direction). "
         "The curves are the true values used to simulate the data, not a fit. "
         "The mean direction line rises from about −95° to +55°, and the band holding 90% of "
         "headings wraps through ±180° at low predictor values and narrows to about ±60° at "
         "high values. Bottom: the concentration rises from about 0.3 to 3.")


POPULATION = 165
KAPPA_BETWEEN, KAPPA_WITHIN = 5, 2


def pooled(headings_deg):
    data = KAPPA_WITHIN * np.exp(1j * np.deg2rad(headings_deg)).sum()
    post = KAPPA_BETWEEN * np.exp(1j * np.deg2rad(POPULATION)) + data
    return np.angle(post, deg=True), np.rad2deg(vm_half_width(abs(post))), abs(post)


def partial_pooling():
    samples = [[-30, 30], [-45, -35, -25, -20, -15, -5, 5, 15, 20, 25, 35, 45]]
    scale, rim = 0.42, 2.1
    population = vonmises.pdf(THETA, KAPPA_BETWEEN, loc=np.deg2rad(POPULATION))
    fig = plt.figure(figsize=(6.4, 3.9))
    gs = GridSpec(1, 2, figure=fig, left=0.03, right=0.97, top=0.85, bottom=0.27, wspace=0.3)
    for i, offsets in enumerate(samples):
        y = -135 + np.array(offsets)
        center, half, kappa_post = pooled(y)
        raw = np.angle(np.exp(1j * np.deg2rad(y)).mean(), deg=True)
        ax = ring_axes(fig, gs[i], rim=rim, labels=SIGNED)
        post = vonmises.pdf(THETA, kappa_post, loc=np.deg2rad(center))
        ring_curve(ax, population, GREY, scale=scale, fill=False, lw=1.2, ls=(0, (3, 2)))
        ring_curve(ax, post, BLUE, scale=scale, zorder=4)
        radial_tick(ax, raw, BASE, rim, AMBER_TEXT, lw=1.2, ls=(0, (2, 1.5)))
        radial_tick(ax, center, BASE, BASE + scale * post.max(), BLUE, lw=1.0, zorder=6)
        hdi_arc(ax, center - half, center + half, 1.97, BLUE)
        rim_points(ax, y)
        ax.set_title(f"{len(y)} headings", y=1.1)
        caption(ax, f"estimate {deg(center)}, 90% HDI ±{half:.0f}°", color=BLUE)
    ring_legend(fig, [
        Line2D([], [], marker="o", ls="none", color=DATA, markersize=5, label="Headings"),
        Line2D([], [], color=AMBER_TEXT, lw=1.2, ls=(0, (2, 1.5)), label="Animal's own mean"),
        Line2D([], [], color=GREY, lw=1.2, ls=(0, (3, 2)), label="Population (165°)"),
        Patch(facecolor=BLUE, alpha=0.5, edgecolor=BLUE, label="Pooled estimate, 90% HDI"),
    ], ncol=2, y=0.0)
    save(fig, "regression-partial-pooling", "Partial pooling with two and twelve headings",
         "Two ring plots. Both animals' own headings average −135°, and the population of "
         "animal means is centred on 165°. With two headings the posterior for the animal's "
         "mean is shrunk across the ±180° seam to about −171°, with a 90% highest density "
         "interval of ±36°. With twelve headings it stays near −145°, with an interval of ±19°.")


def shrinkage():
    """Raw and pooled means for six animals, as points with 90% HDI error bars."""
    rng = np.random.default_rng(7)
    counts = np.array([2, 3, 5, 8, 15, 30])
    # Animals' own preferred directions, spread on both sides of the population mean.
    animal_means = POPULATION + np.array([-70, 65, -60, 55, -50, 45])
    rows = []
    for n, m in zip(counts, animal_means):
        y = m + np.rad2deg(vonmises.rvs(KAPPA_WITHIN, size=n, random_state=rng))
        raw = np.angle(np.exp(1j * np.deg2rad(y)).mean(), deg=True)
        center, half, _ = pooled(y)
        rows.append((n, raw, center, half))

    def offset(a):  # signed turn from the population mean, within ±180°
        return (np.asarray(a) - POPULATION + 180) % 360 - 180

    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    fig.subplots_adjust(left=0.14, right=0.97, top=0.9, bottom=0.3)
    ax.axhline(0, color=GREY, lw=1.0, ls=(0, (3, 2)), zorder=1)
    for i, (n, raw, center, half) in enumerate(rows):
        r, c = offset(raw), offset(center)
        ax.errorbar(i + 0.12, c, yerr=half, fmt="o", color=BLUE, ms=5, elinewidth=1.3,
                    capsize=3, capthick=1.3, zorder=4)
        ax.plot(i - 0.12, r, "o", ms=5.5, mfc="white", mec=AMBER_TEXT, mew=1.3, zorder=5)
        ax.annotate("", xy=(i + 0.06, c), xytext=(i - 0.08, r), zorder=3,
                    arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.8, mutation_scale=7,
                                    shrinkA=3, shrinkB=3))
    ax.set_xticks(range(len(rows)), [str(n) for n, *_ in rows])
    ax.set(xlim=(-0.6, len(rows) - 0.4), ylim=(-95, 95),
           xlabel="Headings recorded for the animal", ylabel="Offset from population mean")
    ax.set_yticks([-90, -45, 0, 45, 90], ["−90°", "−45°", "0°", "45°", "90°"])
    ax.set_title("Shrinkage toward the population mean direction", loc="center")
    ring_legend(fig, [
        Line2D([], [], marker="o", ls="none", markerfacecolor="white",
               markeredgecolor=AMBER_TEXT, markeredgewidth=1.3, label="Animal's own mean"),
        Line2D([], [], marker="o", color=BLUE, lw=1.3, label="Pooled estimate, 90% HDI"),
        Line2D([], [], color=GREY, lw=1.0, ls=(0, (3, 2)), label="Population mean 165°"),
    ], y=0.0)
    save(fig, "regression-shrinkage", "Shrinkage toward the population mean for six animals",
         "Six animals recorded with 2 to 30 headings, plotted as the offset from the "
         "population mean direction of 165°. Arrows run from each animal's own circular mean "
         "to its partially pooled estimate. Animals with few headings move furthest toward the "
         "population mean and have wide 90% intervals, while animals with many headings barely "
         "move.")
    return rows


def main():
    with figure_style():
        cue_effects()
        continuous()
        partial_pooling()
        rows = shrinkage()
    for samples in ([-165, -105], list(-135 + np.array([-45, -35, -25, -20, -15, -5, 5, 15,
                                                         20, 25, 35, 45]))):
        print("pooled", [round(float(v), 1) for v in pooled(samples)])
    for n, raw, center, half in rows:
        print(n, round(raw), round(center), round(half))


if __name__ == "__main__":
    main()
