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
    cases = [("Turn", 45, 2), ("Tighten", -45, 6), ("Turn and tighten", 45, 6)]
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
         "2. Turning moves the amber light-on peak to +45° with the same shape. Tightening "
         "keeps the peak at −45° and raises the concentration to 6. The combined effect does "
         "both.")


def band_polygon(radius, lo, hi):
    """Closed polygon between two angle curves over a radius range, with arc ends."""
    top = np.linspace(lo[-1], hi[-1], 120)
    bottom = np.linspace(hi[0], lo[0], 120)
    theta = np.concatenate([lo, top, hi[::-1], bottom])
    r = np.concatenate([radius, np.full(top.size, radius[-1]), radius[::-1],
                        np.full(bottom.size, radius[0])])
    return theta, r


def continuous():
    """Simulated headings against a continuous predictor, drawn as a polar spiral."""
    beta0, beta1 = np.deg2rad(-20), np.deg2rad(50)
    alpha0, alpha1 = 1.0, 1.3
    rng = np.random.default_rng(11)
    x = np.sort(rng.uniform(-1.5, 1.5, 90))
    mu = beta0 + beta1 * x
    kappa = softplus(alpha0 + alpha1 * x)
    y = vonmises.rvs(kappa, loc=mu, random_state=rng)
    grid = np.linspace(-1.5, 1.5, 301)
    mu_g = beta0 + beta1 * grid
    kappa_g = softplus(alpha0 + alpha1 * grid)
    half = vm_half_width(kappa_g)

    def radius(v):  # predictor -1.5 .. 1.5 -> radius 1 .. 2
        return 1 + (np.asarray(v) + 1.5) / 3

    fig = plt.figure(figsize=(7.8, 4.1))
    gs = GridSpec(1, 2, figure=fig, left=0.02, right=0.96, top=0.84, bottom=0.2, wspace=0.22,
                  width_ratios=[1.8, 1])
    ax = ring_axes(fig, gs[0], rim=2.0, labels=SIGNED, cross=True)
    for v in (-0.75, 0, 0.75):
        t = np.linspace(0, 2 * np.pi, 361)
        ax.plot(t, np.full_like(t, radius(v)), color=FAINT, lw=0.8, zorder=0)
    theta_poly, r_poly = band_polygon(radius(grid), mu_g - half, mu_g + half)
    ax.fill(theta_poly, r_poly, color=BLUE, alpha=0.16, lw=0, zorder=1)
    ax.plot(mu_g, radius(grid), color=BLUE, lw=2.0, zorder=4)
    ax.scatter(y, radius(x), s=11, color=DATA, lw=0, alpha=0.8, zorder=5)
    for v, label in ((-1.5, "−1.5"), (0, "0"), (1.5, "x = 1.5")):
        ax.text(np.deg2rad(135), radius(v), label, size=7.5, color=MUTED, ha="left",
                va="center", zorder=9, bbox=dict(fc="white", ec="none", pad=0.5, alpha=0.8))
    ax.set_title("Heading (angle) against predictor x (radius)", y=1.12)

    k_ax = fig.add_subplot(gs[1])
    k_ax.set_box_aspect(0.9)
    k_ax.plot(grid, kappa_g, color=BLUE, lw=2.0)
    k_ax.set(xlim=(-1.5, 1.5), ylim=(0, 3.2), xlabel="Predictor x", ylabel="Concentration κ")
    k_ax.set_xticks([-1.5, 0, 1.5], ["−1.5", "0", "1.5"])
    k_ax.set_title("Consistency rises with x", loc="center")
    ring_legend(fig, [
        Line2D([], [], marker="o", ls="none", color=DATA, markersize=4, label="Simulated heading"),
        Line2D([], [], color=BLUE, lw=2, label=r"$\mu(x)=\mathrm{wrap}(\beta_0+\beta_1 x)$"),
        Patch(facecolor=BLUE, alpha=0.3, label="90% of headings"),
        Line2D([], [], color=BLUE, lw=2,
               label=r"$\kappa(x)=\mathrm{softplus}(\alpha_0+\alpha_1 x)$"),
    ], ncol=2, y=0.0)
    save(fig, "regression-continuous", "A circular GLM with a continuous predictor",
         "Left: ninety simulated headings on a polar plot whose radius is the predictor, from "
         "−1.5 at the inner ring to 1.5 at the rim. The mean direction spirals clockwise from "
         "about −95° to +55° as the predictor increases, and the band holding 90% of headings "
         "narrows from almost the whole circle to about ±60°. Right: the concentration rises "
         "from about 0.3 to 3 across the same range.")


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
         "mean is pulled across the ±180° seam to about −171°, with a 90% highest density "
         "interval of ±36°. With twelve headings it stays near −145°, with an interval of ±19°.")


def shrinkage():
    """Raw and pooled means for eight animals, one ring per animal."""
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

    def near_pop(a):  # express within ±180° of the population so arcs take the short way
        return POPULATION + (np.asarray(a) - POPULATION + 180) % 360 - 180

    rim = 2.1
    fig = plt.figure(figsize=(5.6, 4.7))
    gs = GridSpec(1, 1, figure=fig, left=0.02, right=0.98, top=0.86, bottom=0.17)
    ax = ring_axes(fig, gs[0], rim=rim, labels=SIGNED)
    radii = np.linspace(1.2, 1.95, len(rows))
    t = np.linspace(0, 2 * np.pi, 361)
    radial_tick(ax, POPULATION, BASE, rim, GREY, lw=1.2, ls=(0, (3, 2)), zorder=2)
    for r, (n, raw, center, half) in zip(radii, rows):
        raw_p, c = near_pop(raw), near_pop(center)
        ax.plot(t, np.full_like(t, r), color=FAINT, lw=0.7, zorder=0)
        hdi_arc(ax, c - half, c + half, r, BLUE, lw=1.1, cap=0.035)
        if abs(c - raw_p) > 3:
            arc = np.deg2rad(np.linspace(raw_p, c, 40))
            ax.annotate("", xy=(arc[-1], r), xytext=(arc[-4], r), zorder=8,
                        arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.8,
                                        mutation_scale=7, shrinkA=0, shrinkB=3))
        ax.scatter(np.deg2rad(raw_p), r, s=30, facecolor="white", edgecolor=AMBER_TEXT, lw=1.3,
                   zorder=9)
        ax.scatter(np.deg2rad(c), r, s=26, color=BLUE, zorder=10)
        ax.text(0, r, str(n), size=7.5, color=MUTED, ha="center", va="center",
                bbox=dict(fc="white", ec="none", pad=0.4), zorder=9)
    ax.text(0.5, 1.0, "One ring per animal; numbers give its headings recorded",
            transform=ax.transAxes, ha="center", va="bottom", size=8.5, color=MUTED)
    ax.set_title("Few headings: estimates borrow from the population", y=1.08)
    ring_legend(fig, [
        Line2D([], [], marker="o", ls="none", markerfacecolor="white",
               markeredgecolor=AMBER_TEXT, markeredgewidth=1.3, label="Animal's own mean"),
        Line2D([], [], marker="o", ls="none", color=BLUE, label="Pooled estimate"),
        Line2D([], [], color=BLUE, lw=1.1, label="90% HDI"),
        Line2D([], [], color=GREY, lw=1.2, ls=(0, (3, 2)), label="Population mean 165°"),
    ], ncol=2, y=0.0)
    save(fig, "regression-shrinkage", "Shrinkage toward the population mean for six animals",
         "A polar plot with one ring per animal, from 2 headings on the innermost ring to 30 "
         "on the outermost. Arrows run from each animal's own circular mean to its partially "
         "pooled estimate. Animals with few headings move furthest toward the population mean "
         "of 165° and have wide 90% intervals; animals with many headings barely move and have "
         "narrow intervals.")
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
