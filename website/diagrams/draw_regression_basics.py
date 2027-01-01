"""Regenerate the figures for docs/regression-basics.md.

Run from the repository root with Arial installed (see AGENTS.md):

    python website/diagrams/draw_regression_basics.py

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
    AMBER, AMBER_TEXT, BASE, BLUE, DATA, FAINT, FILL_ALPHA, GREY, HDI_PROB, INK, MUTED,
    PAPER, RULE, THETA, deg, figure_style, hdi_arc, radial_tick, rim_points, ring_axes,
    ring_curve, ring_legend, save,
)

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
    cases = [("Rotate", 45, 2), ("Concentrate", -45, 6), ("Rotate and concentrate", 45, 6)]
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
         "Three ring plots share a gray light-off density centered at −45° with concentration "
         "2. Rotating moves the amber light-on peak to +45° with the same shape. Increasing "
         "the concentration keeps the peak at −45° and raises it to 6. The combined effect does "
         "both.")


def continuous(phone=False):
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

    fig = plt.figure(figsize=(3.6, 4.9) if phone else (6.4, 4.6))
    gs = GridSpec(2, 1, figure=fig, left=0.2 if phone else 0.13, right=0.97,
                  top=0.89 if phone else 0.92, bottom=0.25 if phone else 0.2,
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
    top.set_title("True mean direction rotates and"
                  + ("\n" if phone else " ") + "the spread of headings narrows", loc="center")
    bottom.plot(grid, kappa_g, color=BLUE, lw=1.8)
    bottom.set(xlim=(-1.5, 1.5), ylim=(0, 3.3), xlabel="Predictor x (standardized)",
               ylabel="κ(x)")
    ring_legend(fig, [
        Line2D([], [], marker="o", ls="none", color=DATA, markersize=4, label="Simulated heading"),
        Line2D([], [], color=BLUE, lw=1.8, label=r"True $\mu(x)$ and $\kappa(x)$"),
        Patch(facecolor=BLUE, alpha=0.25, label="Where 90% of headings fall"),
    ], ncol=1 if phone else None, y=0.0)
    save(fig, "regression-continuous", "A circular GLM with a continuous predictor",
         "Top: ninety simulated headings against a standardized predictor, with the wrapped "
         "heading on the vertical axis (its top and bottom edges are the same direction). "
         "The curves are the true values used to simulate the data, not a fit. "
         "The mean direction line rises from about −95° to +55°, and the band holding 90% of "
         "headings wraps through ±180° at low predictor values and narrows to about ±60° at "
         "high values. Bottom: the concentration rises from about 0.3 to 3.", phone=phone)


# Treatment by continuous predictor: control (grey) and shaded (amber) beetles
# against standardized wind speed. Control mu = -30 deg + 20 deg per SD.
WIND = np.linspace(-2, 2, 201)
CONTROL_B0, CONTROL_B1 = -30, 20


def turn_marker(ax, x, y0, y1, color=INK):
    """Vertical arrow from the control line to the treated line at ``x``."""
    ax.annotate("", xy=(x, y1), xytext=(x, y0), zorder=6,
                arrowprops=dict(arrowstyle="-|>", color=color, lw=0.9, mutation_scale=8,
                                shrinkA=1.5, shrinkB=1.5))


def treatment_interaction():
    """Mean direction against wind for two groups: change the intercept, slope or both."""
    cases = [
        ("Different intercept", 90, 0, "wind + sky"),
        ("Different slope", 0, 50, "wind + wind:sky"),
        ("Different intercept and slope", 90, 50, "wind * sky"),
    ]
    fig = plt.figure(figsize=(7.8, 3.7))
    gs = GridSpec(1, 3, figure=fig, left=0.085, right=0.985, top=0.87, bottom=0.37, wspace=0.12)
    axes = []
    for i, (title, b2, b3, formula) in enumerate(cases):
        ax = fig.add_subplot(gs[i], sharey=axes[0] if axes else None)
        axes.append(ax)
        control = np.deg2rad(CONTROL_B0 + CONTROL_B1 * WIND)
        treated = np.deg2rad(CONTROL_B0 + b2 + (CONTROL_B1 + b3) * WIND)
        ax.axvline(0, color=RULE, lw=0.6, ls=(0, (2, 2)), zorder=0)
        plot_wrapped_band(ax, WIND, control, lower=-180, color=GREY, lw=1.8)
        plot_wrapped_band(ax, WIND, treated, lower=-180, color=AMBER, lw=1.8)
        if b2:
            turn_marker(ax, 0, CONTROL_B0, CONTROL_B0 + b2)
        if b3:  # the treated line rotates faster: show the gap at the right edge
            x = 1.5
            turn_marker(ax, x, CONTROL_B0 + CONTROL_B1 * x,
                        CONTROL_B0 + b2 + (CONTROL_B1 + b3) * x, color=MUTED)
        ax.set_title(title, loc="center")
        ax.set_xlim(-2, 2)
        ax.set_xticks([-2, -1, 0, 1, 2])
        caption(ax, f"$\\beta_2$ = {deg(b2)}, $\\beta_3$ = {deg(b3)} per SD\n{formula}", y=-0.27)
        if i == 0:
            ax.set_ylabel("Mean direction μ")
            ax.set_yticks([-180, -90, 0, 90, 180], ["±180°", "−90°", "0°", "90°", "±180°"])
        else:
            ax.tick_params(labelleft=False)
        ax.set_xlabel("Wind (standardized)")
    ring_legend(fig, [
        Line2D([], [], color=GREY, lw=1.8, label="Open sky (reference): μ = −30° + 20° per SD"),
        Line2D([], [], color=AMBER, lw=1.8, label="Sky shaded"),
    ], y=0.0)
    save(fig, "regression-treatment-interaction",
         "A treatment can change the intercept, the slope, or both",
         "Three panels of mean direction against standardized wind speed from −2 to 2. "
         "The gray reference line for beetles with an open sky rises from −70° to +10°. "
         "Left: the amber line for shaded beetles is parallel and 90° higher, a change in "
         "intercept only. Middle: the amber line crosses the gray one at average wind and "
         "rises more steeply, from −170° to +110°, a change in slope only. Right: the amber "
         "line is 90° higher at average wind and also steeper, so it rises from −80° and "
         "passes the ±180° seam near 1.7 standard deviations.")


def treatment_concentration():
    """An additive treatment on the concentration predictor is not additive in kappa."""
    alpha0, alpha1, alpha2 = 0.5, 0.8, 1.0
    eta_c = alpha0 + alpha1 * WIND
    eta_t = eta_c + alpha2
    fig = plt.figure(figsize=(6.4, 3.0))
    gs = GridSpec(1, 2, figure=fig, left=0.1, right=0.97, top=0.88, bottom=0.3, wspace=0.32)
    left, right = fig.add_subplot(gs[0]), fig.add_subplot(gs[1], sharex=None)
    left.plot(WIND, eta_c, color=GREY, lw=1.8)
    left.plot(WIND, eta_t, color=AMBER, lw=1.8)
    for x in (-1.5, 1.5):
        turn_marker(left, x, alpha0 + alpha1 * x, alpha0 + alpha1 * x + alpha2)
    left.set(xlim=(-2, 2), ylim=(-1.5, 3.5), ylabel=r"$\eta_\kappa$ (before softplus)",
             title="Parallel lines before softplus")
    right.plot(WIND, softplus(eta_c), color=GREY, lw=1.8)
    right.plot(WIND, softplus(eta_t), color=AMBER, lw=1.8)
    for x in (-1.5, 1.5):
        turn_marker(right, x, softplus(alpha0 + alpha1 * x),
                    softplus(alpha0 + alpha1 * x + alpha2))
    right.set(xlim=(-2, 2), ylim=(0, 3.5), ylabel="Concentration κ",
              title="A gap that grows with wind in κ")
    for ax in (left, right):
        ax.set_xticks([-2, -1, 0, 1, 2])
        ax.set_xlabel("Wind (standardized)")
    ring_legend(fig, [
        Line2D([], [], color=GREY, lw=1.8, label=r"Open sky: $\alpha_0$ = 0.5, $\alpha_1$ = 0.8"),
        Line2D([], [], color=AMBER, lw=1.8, label=r"Sky shaded: $\alpha_2$ = 1, no interaction"),
    ], y=0.0)
    save(fig, "regression-treatment-concentration",
         "An additive treatment effect on concentration, before and after softplus",
         "Two panels against standardized wind speed. Left: the concentration linear "
         "predictors of the two groups are parallel lines one unit apart. Right: after "
         "softplus the concentrations are not parallel. The shaded group's concentration "
         "is about 0.4 higher at −1.5 standard deviations and about 0.9 higher at +1.5.")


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
         "animal means is centered on 165°. With two headings the posterior for the animal's "
         "mean is pulled across the ±180° seam to about −171°, with a 90% highest density "
         "interval of ±36°. With twelve headings it stays near −145°, with an interval of ±19°.")


def shrinkage(phone=False):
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

    def offset(a):  # signed difference from the population mean, within ±180°
        return (np.asarray(a) - POPULATION + 180) % 360 - 180

    fig, ax = plt.subplots(figsize=(3.6, 4.0) if phone else (5.6, 3.6))
    fig.subplots_adjust(left=0.2 if phone else 0.14, right=0.97, top=0.87 if phone else 0.9,
                        bottom=0.32 if phone else 0.3)
    ax.axhline(0, color=GREY, lw=1.0, ls=(0, (3, 2)), zorder=1)
    for i, (n, raw, center, half) in enumerate(rows):
        r, c = offset(raw), offset(center)
        ax.errorbar(i + 0.12, c, yerr=half, fmt="o", color=BLUE, ms=5, elinewidth=1.3,
                    capsize=3, capthick=1.3, zorder=4)
        ax.plot(i - 0.12, r, "o", ms=5.5, mfc=PAPER, mec=AMBER_TEXT, mew=1.3, zorder=5)
        ax.annotate("", xy=(i + 0.06, c), xytext=(i - 0.08, r), zorder=3,
                    arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.8, mutation_scale=7,
                                    shrinkA=3, shrinkB=3))
    ax.set_xticks(range(len(rows)), [str(n) for n, *_ in rows])
    ax.set(xlim=(-0.6, len(rows) - 0.4), ylim=(-95, 95),
           xlabel="Headings recorded for the animal", ylabel="Difference from population mean")
    ax.set_yticks([-90, -45, 0, 45, 90], ["−90°", "−45°", "0°", "45°", "90°"])
    ax.set_title("Few headings: estimates borrow" + ("\n" if phone else " ")
                 + "from the population", loc="center")
    ring_legend(fig, [
        Line2D([], [], marker="o", ls="none", markerfacecolor=PAPER,
               markeredgecolor=AMBER_TEXT, markeredgewidth=1.3, label="Animal's own mean"),
        Line2D([], [], marker="o", color=BLUE, lw=1.3, label="Pooled estimate, 90% HDI"),
        Line2D([], [], color=GREY, lw=1.0, ls=(0, (3, 2)), label="Population mean 165°"),
    ], ncol=1 if phone else None, y=0.0)
    save(fig, "regression-shrinkage", "Shrinkage toward the population mean for six animals",
         "Six animals recorded with 2 to 30 headings, plotted as the difference from the population "
         "mean of 165°. Arrows run from each animal's own circular mean to its partially "
         "pooled estimate. Animals with few headings move furthest toward the population mean "
         "and have wide 90% intervals; animals with many headings barely move and have narrow "
         "intervals.", phone=phone)
    return rows


def within_between():
    """One cue acting on each individual's concentration, on the between-individual
    concentration, or on both."""
    low, high = (1.5, 0.8), (8.0, 12.0)  # (within, between) without and with an effect
    cases = [("No cue", low[0], low[1], GREY),
             ("Higher within-individual\nconcentration", high[0], low[1], AMBER),
             ("Higher between-individual\nconcentration", low[0], high[1], AMBER),
             ("Both", high[0], high[1], AMBER)]
    n = 7
    scale, rim = 0.75, 1.92
    fig = plt.figure(figsize=(8.2, 3.1))
    gs = GridSpec(1, 4, figure=fig, left=0.02, right=0.98, top=0.76, bottom=0.16, wspace=0.28)
    for i, (title, k_in, k_mu, color) in enumerate(cases):
        ax = ring_axes(fig, gs[i], rim=rim, labels=SIGNED, label_size=8)
        means = vonmises.ppf((np.arange(n) + 0.5) / n, k_mu)
        for m in means:
            ring_curve(ax, vonmises.pdf(THETA, k_in, loc=m), color, scale=scale, fill=False,
                       lw=1.0, zorder=3)
        rim_points(ax, np.rad2deg(means), r=0.86, s=9)
        ax.set_title(title, y=1.1, size=10)
    ring_legend(fig, [
        Line2D([], [], color=GREY, lw=1.2, label="Each individual's headings, no cue"),
        Line2D([], [], color=AMBER, lw=1.2, label="With the cue"),
        Line2D([], [], marker="o", ls="none", color=DATA, markersize=3.5,
               label="Individual mean directions"),
    ], y=0.0)
    save(fig, "regression-within-between",
         "A cue can act within individuals, between them, or both",
         "Four ring plots of the headings of seven individuals, with their mean directions as "
         "dots inside the ring. No cue: broad curves with widely spread means. Higher "
         "within-individual concentration: narrow curves with the same spread of means. Higher "
         "between-individual concentration: broad curves whose means sit close together near 0°. "
         "Both: narrow curves close together near 0°.")


def main():
    with figure_style():
        cue_effects()
        within_between()
        continuous()
        continuous(phone=True)
        treatment_interaction()
        treatment_concentration()
        partial_pooling()
        rows = shrinkage()
        shrinkage(phone=True)
    for samples in ([-165, -105], list(-135 + np.array([-45, -35, -25, -20, -15, -5, 5, 15,
                                                         20, 25, 35, 45]))):
        print("pooled", [round(float(v), 1) for v in pooled(samples)])
    for n, raw, center, half in rows:
        print(n, round(raw), round(center), round(half))


if __name__ == "__main__":
    main()
