"""Regenerate the figures for docs/regression-basics.md.

Run from the repository root with Arial installed (see AGENTS.md):

    python tools/draw_regression_basics.py

All angles are compass bearings (zero at the top, clockwise). The partial
pooling examples are exact conditional updates: the population direction and
both concentrations are held fixed, so each animal's posterior mean direction
is von Mises and its 90% highest density interval (HDI) is symmetric.
"""

import numpy as np
from matplotlib.lines import Line2D
from scipy.stats import vonmises

import matplotlib.pyplot as plt
from docs_figure_style import (
    HDI_PROB, INK, MUTED, PRIOR, RULE, RUST, SHADE_ALPHA, TEAL, VIOLET, deg, degree_ticks,
    figure_style, save,
)

THETA = np.linspace(-np.pi, np.pi, 721)


def softplus(x):
    return np.logaddexp(0, x)


def vm_half_width(kappa, prob=HDI_PROB):
    """Half-width (radians) of the central = highest density interval of a von Mises."""
    return vonmises.ppf(0.5 + prob / 2, kappa)


def compass(ax, radius, labels=True):
    ax.set_theta_direction(-1)
    ax.set_theta_zero_location("N")
    ax.set_xticks(np.deg2rad([0, 90, 180, 270]),
                  ["0°", "90°", "±180°", "−90°"] if labels else [])
    ax.tick_params(axis="x", pad=-1, labelsize=9.5, labelcolor=MUTED)
    ax.set_ylim(0, radius)
    ax.grid(color=RULE, lw=0.7)
    ax.spines["polar"].set_color(RULE)
    ax.set_axisbelow(True)


def cue_effects():
    baseline_mu, baseline_kappa = -45, 2
    baseline = vonmises.pdf(THETA, baseline_kappa, loc=np.deg2rad(baseline_mu))
    cases = [("Turn", 45, 2), ("Tighten", -45, 6), ("Turn and tighten", 45, 6)]
    fig, axes = plt.subplots(1, 3, figsize=(7.8, 3.3), subplot_kw={"projection": "polar"},
                             layout="constrained")
    for ax, (title, mu_deg, kappa) in zip(axes, cases, strict=True):
        compass(ax, 1.0)
        ax.set_yticks([0.5, 1.0], ["", ""])
        density = vonmises.pdf(THETA, kappa, loc=np.deg2rad(mu_deg))
        ax.fill(THETA, density, color=TEAL, alpha=SHADE_ALPHA, lw=0)
        ax.plot(THETA, density, color=TEAL, lw=2.3, label="Light on")
        ax.plot(THETA, baseline, color=RUST, ls="--", lw=1.7, label="Light off")
        for mu, color in ((baseline_mu, RUST), (mu_deg, TEAL)):
            ax.plot([np.deg2rad(mu)] * 2, [0, 1.0], color=color, lw=0.9, ls=":")
        if mu_deg != baseline_mu:
            arc = np.deg2rad(np.linspace(baseline_mu, mu_deg, 60))
            ax.annotate("", xy=(arc[-1], 0.92), xytext=(arc[-4], 0.92),
                        arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.2, mutation_scale=10))
            ax.plot(arc[:-3], np.full(arc.size - 3, 0.92), color=INK, lw=1.2)
        ax.set_title(title, loc="center", size=11, pad=14)
        ax.text(0.5, -0.13, f"on: μ = {deg(mu_deg)}, κ = {kappa}", transform=ax.transAxes,
                ha="center", va="top", size=9.5)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles[::-1], labels[::-1], loc="outside lower center", ncol=2,
               handlelength=2.6, fontsize=10)
    save(fig, "regression-cue-effects", "Three ways a cue can change a heading distribution",
         "Three compass plots share a dashed light-off density centred at −45° with "
         "concentration 2. Turning moves the peak to +45°. Tightening keeps the peak at −45° "
         "and raises the concentration to 6. The combined effect does both.")


def continuous():
    """Simulated headings against a continuous predictor, with both regressions."""
    beta0, beta1 = np.deg2rad(-20), np.deg2rad(50)
    alpha0, alpha1 = 1.0, 1.3
    rng = np.random.default_rng(11)
    x = np.sort(rng.uniform(-1.5, 1.5, 90))
    mu = beta0 + beta1 * x
    kappa = softplus(alpha0 + alpha1 * x)
    y = np.rad2deg(np.angle(np.exp(1j * vonmises.rvs(kappa, loc=mu, random_state=rng))))
    grid = np.linspace(-1.5, 1.5, 301)
    mu_g = np.rad2deg(beta0 + beta1 * grid)
    kappa_g = softplus(alpha0 + alpha1 * grid)
    half = np.rad2deg(vm_half_width(kappa_g))

    fig, (top, bottom) = plt.subplots(2, 1, figsize=(6.6, 4.9), height_ratios=[2.4, 1],
                                      sharex=True, layout="constrained")
    for shift in (-360, 0, 360):  # the band wraps through ±180°
        top.fill_between(grid, mu_g - half + shift, mu_g + half + shift, color=TEAL,
                         alpha=SHADE_ALPHA, lw=0)
        top.plot(grid, mu_g + shift, color=TEAL, lw=2.4)
    top.scatter(x, y, s=16, color=INK, alpha=0.75, lw=0, zorder=3)
    top.set(ylim=(-180, 180), ylabel="Heading")
    degree_ticks(top, axis="y")
    top.grid(axis="y", color=RULE, lw=0.6)
    top.set_title("Mean direction μ(x) turns; the 90% band narrows as κ(x) grows", size=11)
    top.legend(handles=[
        Line2D([], [], marker="o", ls="none", color=INK, markersize=4, label="Simulated heading"),
        Line2D([], [], color=TEAL, lw=2.4, label=r"$\mu(x) = \mathrm{wrap}(\beta_0 + \beta_1 x)$"),
        plt.Rectangle((0, 0), 1, 1, color=TEAL, alpha=0.3, label="90% of headings (HDI)"),
    ], loc="lower right", fontsize=9)
    bottom.plot(grid, kappa_g, color=VIOLET, lw=2.4)
    bottom.set(ylabel="κ(x)", xlabel="Predictor x (standardized)", ylim=(0, None),
               xlim=(-1.5, 1.5))
    bottom.grid(axis="y", color=RULE, lw=0.6)
    bottom.text(-1.45, kappa_g.max() * 0.9, r"$\kappa(x) = \mathrm{softplus}(\alpha_0 + \alpha_1 x)$", color=VIOLET, size=9.5,
                va="top")
    save(fig, "regression-continuous", "A circular GLM with a continuous predictor",
         "Ninety simulated headings plotted against a standardized predictor. The mean "
         "direction line rises from about −95° to +55° across the predictor range. The band "
         "containing 90% of headings wraps around ±180° at low predictor values, where "
         "concentration is about 0.3, and narrows to about ±60° where concentration reaches 3.")


POPULATION = 165
KAPPA_BETWEEN, KAPPA_WITHIN = 5, 2


def pooled(headings_deg):
    data = KAPPA_WITHIN * np.exp(1j * np.deg2rad(headings_deg)).sum()
    post = KAPPA_BETWEEN * np.exp(1j * np.deg2rad(POPULATION)) + data
    return np.angle(post, deg=True), np.rad2deg(vm_half_width(abs(post)))


def partial_pooling():
    samples = [[-30, 30], [-45, -35, -25, -20, -15, -5, 5, 15, 20, 25, 35, 45]]
    fig, axes = plt.subplots(1, 2, figsize=(6.6, 3.9), subplot_kw={"projection": "polar"},
                             layout="constrained")
    for ax, offsets in zip(axes, samples, strict=True):
        y = -135 + np.array(offsets)
        center, half = pooled(y)
        raw = np.angle(np.exp(1j * np.deg2rad(y)).mean(), deg=True)
        compass(ax, 1.08)
        ax.set_yticks([])
        pop = np.deg2rad(POPULATION)
        ax.plot([pop, pop], [0, 0.9], color=PRIOR, ls="--", lw=1.8)
        ax.plot([np.deg2rad(raw)] * 2, [0, 0.9], color=RUST, ls=":", lw=1.6)
        arc = np.deg2rad(np.linspace(center - half, center + half, 181))
        ax.plot(arc, np.full_like(arc, 0.74), color=VIOLET, lw=5, solid_capstyle="butt")
        ax.annotate("", xy=(np.deg2rad(center), 0.74), xytext=(0, 0),
                    arrowprops=dict(arrowstyle="-|>", color=VIOLET, lw=2.2, mutation_scale=11,
                                    shrinkA=0, shrinkB=0))
        ax.scatter(np.deg2rad(y), np.full(y.size, 1.0), s=24, color=TEAL, zorder=4,
                   edgecolor="white", lw=0.5)
        ax.set_title(f"{len(y)} headings", loc="center", size=11, pad=14)
        ax.text(0.5, -0.1, f"estimate {deg(center)}, 90% HDI ±{half:.0f}°",
                transform=ax.transAxes, ha="center", va="top", color=VIOLET, size=9.5)
    handles = [
        Line2D([], [], marker="o", color=TEAL, ls="none", label="Observed heading"),
        Line2D([], [], color=RUST, ls=":", lw=1.6, label="Animal's own mean −135°"),
        Line2D([], [], color=PRIOR, ls="--", lw=1.8, label="Population mean 165°"),
        Line2D([], [], color=VIOLET, lw=3, label="Pooled estimate and 90% HDI"),
    ]
    fig.legend(handles=handles, loc="outside lower center", ncol=2, fontsize=9.5)
    save(fig, "regression-partial-pooling", "Partial pooling with two and twelve headings",
         "Two animals have the same observed mean of −135°, and the population mean is 165°. "
         "With two headings the pooled estimate is pulled across the ±180° seam to about "
         "−171°. With twelve headings it stays near −145° and its 90% interval is narrower.")


def shrinkage():
    """Raw and pooled means for eight animals with different numbers of trials."""
    rng = np.random.default_rng(7)
    counts = np.array([2, 3, 4, 6, 8, 12, 20, 30])
    # Animals' own preferred directions, spread on both sides of the population mean.
    animal_means = POPULATION + np.array([-70, 65, -60, 55, -55, 50, -50, 45])
    rows = []
    for n, m in zip(counts, animal_means):
        y = m + np.rad2deg(vonmises.rvs(KAPPA_WITHIN, size=n, random_state=rng))
        raw = np.angle(np.exp(1j * np.deg2rad(y)).mean(), deg=True)
        center, half = pooled(y)
        rows.append((n, raw, center, half))

    def unwrap_to_pop(a):  # signed offset from the population mean, within ±180°
        return (np.asarray(a) - POPULATION + 180) % 360 - 180

    fig, ax = plt.subplots(figsize=(6.6, 3.6), layout="constrained")
    ax.axhline(0, color=PRIOR, ls="--", lw=1.6)
    for i, (n, raw, center, half) in enumerate(rows):
        r, c = unwrap_to_pop(raw), unwrap_to_pop(center)
        ax.plot([i, i], [c - half, c + half], color=VIOLET, lw=4, alpha=0.45,
                solid_capstyle="butt")
        ax.annotate("", xy=(i, c), xytext=(i, r),
                    arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1, mutation_scale=9,
                                    shrinkA=4, shrinkB=4))
        ax.scatter(i, r, s=44, facecolor="white", edgecolor=RUST, lw=1.8, zorder=4)
        ax.scatter(i, c, s=44, color=VIOLET, zorder=5)
    ax.set_xticks(range(len(rows)), [str(n) for n, *_ in rows])
    ax.set(xlabel="Headings recorded for the animal",
           ylabel="Turn from population mean", ylim=(-100, 100), xlim=(-0.6, len(rows) - 0.4))
    degree_ticks(ax, axis="y", ticks=(-90, -45, 0, 45, 90))
    ax.grid(axis="y", color=RULE, lw=0.6)
    fig.legend(handles=[
        Line2D([], [], marker="o", ls="none", markerfacecolor="white", markeredgecolor=RUST,
               markeredgewidth=1.8, label="Animal's own circular mean"),
        Line2D([], [], marker="o", ls="none", color=VIOLET, label="Partially pooled estimate"),
        Line2D([], [], color=VIOLET, lw=4, alpha=0.45, label="90% HDI"),
        Line2D([], [], color=PRIOR, ls="--", label="Population mean 165°"),
    ], loc="outside lower center", ncol=2, fontsize=9)
    ax.set_title("Few headings: estimates borrow from the population", size=11)
    save(fig, "regression-shrinkage", "Shrinkage toward the population mean for eight animals",
         "Eight animals recorded with 2 to 30 headings each. Arrows run from each animal's "
         "own circular mean to its partially pooled estimate. Animals with few headings move "
         "furthest toward the population mean of 165° and have wide 90% intervals; "
         "animals with many headings barely move and have narrow intervals.")
    return rows


def main():
    with figure_style():
        cue_effects()
        continuous()
        partial_pooling()
        rows = shrinkage()
    for samples in ([-165, -105], list(-135 + np.array([-45, -35, -25, -20, -15, -5, 5, 15,
                                                         20, 25, 35, 45]))):
        print("pooled", [round(v, 1) for v in pooled(samples)])
    for n, raw, center, half in rows:
        print(n, round(raw), round(center), round(half))


if __name__ == "__main__":
    main()
