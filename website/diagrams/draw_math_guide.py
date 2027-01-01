"""Regenerate the figures for the mathematical guide and the circular links page.

Run from the repository root with Arial installed (see AGENTS.md):

    python website/diagrams/draw_math_guide.py

Pages: docs/links.md, docs/math/circular-glms.md, docs/math/multilevel-circular-glms.md and
docs/math/mixtures.md. Densities over a direction are ring plots (compass
bearings, zero density at radius 1). Functions of a linear predictor or of
a heading are drawn on ordinary axes; a direction on a linear axis is drawn
with ``unwrap.plots.plot_wrapped_band`` so it crosses the seam without a jump.
The link curves are computed with the package's own NumPy links.
"""

import numpy as np
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.stats import vonmises

from unwrap.vonmises import resultant_length_from_concentration
from unwrap.link.numpy import circular_modulo, modulo, rectifier, softplus
from unwrap.plots import plot_wrapped_band

import matplotlib.pyplot as plt
from docs_figure_style import (
    AMBER, BASE, BLUE, DARK, DATA, GREY, INK, MUTED, PAPER, RULE, THETA, deg, figure_style,
    hdi_arc, hdi_grid, radial_tick, rim_points, ring_axes, ring_curve, ring_legend, save,
)

SIGNED = ("0°", "90°", "±180°", "−90°")


def vm(mu_deg, kappa):
    return vonmises.pdf(THETA, kappa, loc=np.deg2rad(mu_deg))


def degree_axis(ax, lower=-180, axis="y"):
    ticks = np.arange(lower, lower + 361, 90)
    labels = [deg(t) for t in ticks]
    if lower == -180:
        labels[0] = labels[-1] = "±180°"
    (ax.set_yticks if axis == "y" else ax.set_xticks)(ticks, labels)


# --------------------------------------------------------------------------
# Circular links page


def link_circular():
    eta_deg = np.linspace(-540, 540, 1081)
    eta = np.deg2rad(eta_deg)
    same = np.array([-300.0, 60.0, 420.0])  # one direction, three linear predictors
    fig = plt.figure(figsize=(7.4, 3.3))
    gs = GridSpec(1, 2, figure=fig, left=0.1, right=0.98, top=0.86, bottom=0.18, wspace=0.32)
    panels = [("circular_modulo: [−180°, 180°)", -180, circular_modulo),
              ("modulo: [0°, 360°)", 0, modulo)]
    for i, (title, lower, fn) in enumerate(panels):
        ax = fig.add_subplot(gs[i])
        # The line is the identity in unwrapped angle; plot_wrapped_band
        # clips it to -180 to 180 degrees, which is exactly the wrap used for reporting.
        plot_wrapped_band(ax, eta_deg, eta, lower=lower, color=BLUE, lw=1.8)
        mapped = np.rad2deg(fn(np.deg2rad(same)))
        for e, m in zip(same, mapped):
            ax.plot([e, e], [lower, m], color=RULE, lw=0.8, ls=(0, (2, 2)), zorder=1)
        ax.axhline(mapped[0], color=RULE, lw=0.8, ls=(0, (2, 2)), zorder=1)
        ax.scatter(same, mapped, s=26, color=AMBER, edgecolor=PAPER, lw=0.6, zorder=5)
        ax.set_xlim(-540, 540)
        ax.set_xticks([-540, -360, -180, 0, 180, 360, 540],
                      [deg(t) for t in (-540, -360, -180, 0, 180, 360, 540)])
        degree_axis(ax, lower)
        ax.set_xlabel(r"Linear predictor $\eta_\mu$")
        ax.set_ylabel(r"Mean direction $\mu$")
        ax.set_title(title, loc="left", size=10)
    save(fig, "link-circular", "Wrap functions report an unwrapped angle in −180° to 180°",
         "Two panels plot the mean direction against the linear predictor from −540° to "
         "540°. On the left, circular_modulo wraps it into −180° to 180°; on the right, "
         "modulo wraps it into 0° to 360°. Each is a rising line that leaves the top of the "
         "window and re-enters at the bottom every full turn. Three linear predictors, "
         "−300°, 60° and 420°, all give the same direction, 60°.")


def link_positive():
    eta = np.linspace(-5, 5, 801)
    fig = plt.figure(figsize=(7.4, 3.3))
    gs = GridSpec(1, 2, figure=fig, left=0.09, right=0.98, top=0.86, bottom=0.18, wspace=0.3)

    ax = fig.add_subplot(gs[0])
    ax.plot(eta, rectifier(eta), color=GREY, lw=1.4, ls=(0, (4, 2)), label="rectifier")
    ax.plot(eta, np.exp(eta), color=AMBER, lw=1.6, label="exponential")
    ax.plot(eta, softplus(eta), color=BLUE, lw=1.9, label="softplus", zorder=4)
    for a in (0.0, 3.0):  # equal steps in eta, unequal steps in kappa
        k0, k1 = softplus(a), softplus(a + 1)
        ax.plot([a, a + 1], [k0, k0], color=INK, lw=0.8, zorder=5)
        ax.plot([a + 1, a + 1], [k0, k1], color=INK, lw=0.8, zorder=5)
        ax.text(a + 1.12, (k0 + k1) / 2, f"+{k1 - k0:.2f}", size=8.5, color=INK,
                va="center")
    ax.set(xlim=(-5, 5), ylim=(0, 5.2), xlabel=r"Linear predictor $\eta_\kappa$",
           ylabel=r"Concentration $\kappa$")
    ax.set_title("Positive inverse links", loc="left", size=10)
    ax.legend(loc="upper left", handlelength=1.8)

    ax = fig.add_subplot(gs[1])
    wide = np.linspace(-5, 9, 801)
    r = np.array([resultant_length_from_concentration(k) for k in softplus(wide)])
    ax.plot(wide, r, color=BLUE, lw=1.9)
    for k in (1, 2, 4, 8):
        e = float(np.log(np.expm1(k)))
        rk = resultant_length_from_concentration(k)
        ax.plot([e], [rk], "o", color=BLUE, ms=4, mec=PAPER, mew=0.6)
        ax.text(e + 0.18, rk - 0.035, f"κ = {k}", size=8.5, color=MUTED, va="top")
    ax.set(xlim=(-5, 9), ylim=(0, 1), xlabel=r"Linear predictor $\eta_\kappa$",
           ylabel="Mean resultant length")
    ax.set_xticks([-4, -2, 0, 2, 4, 6, 8], ["−4", "−2", "0", "2", "4", "6", "8"])
    ax.set_title("Softplus, then concentration to R", loc="left", size=10)
    save(fig, "link-positive", "Positive inverse links for the concentration",
         "Left: softplus, the exponential and the rectifier plotted against the "
         "linear predictor from −5 to 5. The exponential follows softplus for very "
         "negative predictors and climbs steeply above zero. Softplus is smooth and positive, close to zero for "
         "negative predictors and close to the identity for large ones; one unit from 0 to "
         "1 raises the concentration by 0.62, and one unit from 3 to 4 by 0.97. Right: "
         "the population mean "
         "resultant length implied by the softplus concentration rises along an S-shaped "
         "curve, passing 0.45, 0.70, 0.86 and 0.94 at concentrations 1, 2, 4 and 8.")


# --------------------------------------------------------------------------
# Circular GLMs


def glm_linear_predictors():
    x = np.linspace(-2, 2, 401)
    beta0, beta1 = np.deg2rad(150), np.deg2rad(60)
    alpha0, alpha1 = 0.5, 0.9
    eta_mu = beta0 + beta1 * x
    eta_kappa = alpha0 + alpha1 * x
    fig = plt.figure(figsize=(7.2, 5.0))
    gs = GridSpec(2, 2, figure=fig, left=0.11, right=0.98, top=0.9, bottom=0.1,
                  hspace=0.55, wspace=0.3)
    axes = [[fig.add_subplot(gs[r, c]) for c in range(2)] for r in range(2)]

    ax = axes[0][0]
    ax.plot(x, np.rad2deg(eta_mu), color=GREY, lw=1.8)
    ax.set_yticks([0, 90, 180, 270, 360], [deg(t) for t in (0, 90, 180, 270, 360)])
    ax.set(ylim=(0, 360), ylabel=r"$\eta_\mu$ (unwrapped)")
    ax.set_title(r"Linear predictor $\eta_\mu = \beta_0 + \beta_1 x$", loc="left", size=10)

    ax = axes[0][1]
    plot_wrapped_band(ax, x, eta_mu, lower=-180, color=BLUE, lw=1.9)
    degree_axis(ax)
    ax.set_ylabel(r"$\mu$")
    ax.set_title(r"Mean direction $\mu = \eta_\mu$, shown wrapped", loc="left", size=10)

    ax = axes[1][0]
    ax.plot(x, eta_kappa, color=GREY, lw=1.8)
    ax.axhline(0, color=RULE, lw=0.8, zorder=0)
    ax.set(ylim=(-1.5, 2.5), ylabel=r"$\eta_\kappa$")
    ax.set_title(r"Linear predictor $\eta_\kappa = \alpha_0 + \alpha_1 x$", loc="left", size=10)

    ax = axes[1][1]
    ax.plot(x, softplus(eta_kappa), color=BLUE, lw=1.9)
    ax.set(ylim=(0, 2.5), ylabel=r"$\kappa$")
    ax.set_title(r"Concentration $\kappa$ = softplus($\eta_\kappa$)", loc="left", size=10)

    for row in axes:
        for ax in row:
            ax.set_xlim(-2, 2)
            ax.set_xlabel("Predictor x")
    save(fig, "glm-linear-predictors", "Linear predictors become a direction and a concentration",
         "A two-by-two grid against a predictor x from −2 to 2. Top row: the mean-direction "
         "linear predictor is a straight line from 30° to 270°. The mean direction uses the "
         "identity link and, shown wrapped with circular_modulo, rises from 30° to 180°, leaves the top of the axis and continues "
         "from −180° to −90°. Bottom row: the concentration linear predictor is a straight "
         "line from −1.3 to 2.3; after softplus the concentration curves upward from about "
         "0.24 to 2.4 and stays positive.")


# --------------------------------------------------------------------------
# Multilevel GLMs


def animal_means(kappa_mu, n=6, centre=0.0):
    q = (np.arange(n) + 0.5) / n
    return centre + np.rad2deg(vonmises.ppf(q, kappa_mu))


def glmm_within_between():
    rng = np.random.default_rng(4)
    cases = [("Consistent within animals,\nvariable between them", 8.0, 0.5),
             ("Variable within animals,\nconsistent between them", 2.0, 15.0)]
    scale, rim = 0.75, 2.1
    fig = plt.figure(figsize=(7.2, 4.2))
    gs = GridSpec(1, 2, figure=fig, left=0.03, right=0.97, top=0.8, bottom=0.19, wspace=0.25)
    for i, (title, k_in, k_mu) in enumerate(cases):
        ax = ring_axes(fig, gs[i], rim=rim, labels=SIGNED)
        for m in animal_means(k_mu):
            dens = vm(m, k_in)
            ring_curve(ax, dens, BLUE, scale=scale, fill=False, lw=1.0, zorder=3)
            radial_tick(ax, m, BASE - 0.22, BASE - 0.04, GREY, lw=1.6)
            y = np.rad2deg(vonmises.rvs(k_in, loc=np.deg2rad(m), size=5, random_state=rng))
            rim_points(ax, y, s=16)
        ax.set_title(title, y=1.1)
        ax.text(0.5, -0.05, rf"$\kappa_{{in}}$ = {k_in:g},  $\kappa_\mu$ = {k_mu:g}",
                transform=ax.transAxes, ha="center", va="top", size=9.5)
    ring_legend(fig, [
        Line2D([], [], color=GREY, lw=1.6, label=r"Animal mean directions ($\kappa_\mu$)"),
        Line2D([], [], color=BLUE, lw=1.2, label=r"Each animal's headings ($\kappa_{in}$)"),
        Line2D([], [], marker="o", ls="none", color=DATA, markersize=4,
               label="Five headings per animal"),
    ], y=0.0)
    save(fig, "glmm-within-between", "Within- and between-animal concentration",
         "Two ring plots, each with six animals. Left: each animal's heading density is "
         "narrow (within-animal concentration 8), but the animals move in very different directions "
         "because their mean directions, marked by short gray ticks inside the ring, are "
         "spread widely (between-animal concentration 0.5). Right: each animal's headings "
         "are broad (within-animal concentration 2), but all six animals share almost the same mean direction "
         "(between-animal concentration 15). Simulated headings sit on the outer rim.")


def glmm_two_concentrations():
    """A predictor that acts strongly on kappa_mu and weakly on kappa."""
    x = np.linspace(-2, 2, 201)
    panels = [("Between individuals", r"mean directions ($\kappa_\mu$)",
               lambda v: softplus(0.8 + 1.7 * np.asarray(v))),
              ("Within individuals", r"headings ($\kappa$)",
               lambda v: np.exp(0.9 + 0.12 * np.asarray(v)))]
    left, width, gap = 0.1, 0.4, 0.09
    fig = plt.figure(figsize=(7.4, 4.3))
    for i, (title, what, kappa) in enumerate(panels):
        x0 = left + i * (width + gap)
        ax = fig.add_axes([x0, 0.13, width, 0.44], facecolor="none")
        ax.plot(x, vonmises.pdf(0, kappa(x)), color=BLUE)
        ax.axhline(1 / (2 * np.pi), color=MUTED, lw=0.8, ls=(0, (4, 3)))
        ax.set(xlim=(-2.05, 2.05), ylim=(0, 1), xlabel="Predictor (standardized)")
        ax.set_xticks(range(-2, 3), [str(t).replace("-", "−") for t in range(-2, 3)])
        if i == 0:
            ax.set_ylabel(r"Density at the mean direction (rad$^{-1}$)", y=0.55)
            ax.text(-2, 1 / (2 * np.pi) - 0.03, "Uniform", color=MUTED, size=8.5, va="top")
        fig.text(x0 + width / 2, 0.955, title, ha="center", va="center", size=11, weight="bold")
        fig.text(x0 + width / 2, 0.9, what, ha="center", va="center", size=9.5)
        for value in (-2, 0, 2):
            center = x0 + width * (0.5 + value / 4.1 * 0.78)
            ring = ring_axes(fig, [center - 0.08, 0.59, 0.16, 0.16 * 7.4 / 4.3], rim=1.75,
                             labels=None, cross=False)
            ring.patch.set_visible(False)  # the line below reaches the ring
            ring.lines[0].remove()  # no outer rim: there are no observations on it
            ring_curve(ring, vm(0, kappa(value)), BLUE, scale=1.0, lw=1.3)
            at = x0 + width * (value + 2.05) / 4.1
            peak = vonmises.pdf(0, kappa(value))
            fig.add_artist(Line2D([center, at], [0.655, 0.13 + 0.44 * peak], color=RULE,
                                  lw=0.8, zorder=-1))
            ax.plot(value, peak, "o", color=BLUE, ms=4, clip_on=False)
    save(fig, "glmm-two-concentrations", "One predictor, two concentrations",
         "Two panels plot the density at the mean direction against a standardized "
         "predictor from −2 to 2, with ring plots of the whole distribution at −2, 0 and 2. "
         "Between individuals, the density of the individuals' mean directions rises steeply "
         "from near the uniform value. Within individuals, the density of an individual's "
         "own headings rises only slightly.")


def glmm_before_after():
    """The same individuals before and after an event."""
    n = 8
    before = dict(mu=-60.0, k_mu=1.5, k=1.8, color=GREY, r=0.88)
    after = dict(mu=70.0, k_mu=9.0, k=5.0, color=AMBER, r=0.76)
    scale, rim = 0.75, 2.05
    fig = plt.figure(figsize=(6.6, 3.7))
    gs = GridSpec(1, 2, figure=fig, left=0.03, right=0.97, top=0.82, bottom=0.17, wspace=0.25)
    ax = ring_axes(fig, gs[0], rim=rim, labels=SIGNED)
    for state in (before, after):
        ring_curve(ax, vm(state["mu"], state["k_mu"]), state["color"], scale=scale)
        spread = np.rad2deg(vonmises.ppf((np.arange(n) + 0.5) / n, state["k_mu"]))
        rim_points(ax, state["mu"] + spread, state["color"], r=state["r"], s=13)
    ax.set_title("Between individuals", y=1.1)
    ax = ring_axes(fig, gs[1], rim=rim, labels=SIGNED)
    for state in (before, after):
        ring_curve(ax, vm(state["mu"], state["k"]), state["color"], scale=scale)
    ax.set_title("Within a typical individual", y=1.1)
    ring_legend(fig, [
        Patch(facecolor=GREY, alpha=0.5, edgecolor=GREY, label="Before"),
        Patch(facecolor=AMBER, alpha=0.5, edgecolor=AMBER, label="After"),
        Line2D([], [], marker="o", ls="none", color=MUTED, markersize=5,
               label="Individual mean directions"),
    ], y=0.0)
    save(fig, "glmm-before-after", "Before and after an event",
         "Two ring plots compare the same eight individuals before (gray) and after (amber) an "
         "event. Between individuals: the density of mean directions rotates from −60° to 70° "
         "and becomes narrower, and the dots for the individuals' mean directions move closer "
         "together. Within a typical individual: the density of its headings rotates the same "
         "way and becomes narrower.")


def glmm_prediction_levels():
    k_in, k_mu = 4.0, 2.0
    reference = vm(0, k_in)
    # A new animal: average the animal density over offsets from M(0, k_mu).
    step = THETA[1] - THETA[0]
    offsets = THETA[:-1]
    weights = vonmises.pdf(offsets, k_mu) * step
    new = sum(w * vonmises.pdf(THETA, k_in, loc=o) for o, w in zip(offsets, weights))
    scale, rim = 0.95, 2.15
    fig = plt.figure(figsize=(4.2, 4.3))
    gs = GridSpec(1, 1, figure=fig, left=0.05, right=0.95, top=0.92, bottom=0.2)
    ax = ring_axes(fig, gs[0], rim=rim, labels=SIGNED)
    ring_curve(ax, new, GREY, scale=scale, zorder=2)
    ring_curve(ax, reference, BLUE, scale=scale, zorder=3)
    for dens, color, r in ((reference, BLUE, 1.93), (new, GREY, 2.03)):
        lo, hi = hdi_grid(dens)
        hdi_arc(ax, lo, hi, r, color)
    radial_tick(ax, 0, BASE, BASE + scale * reference.max(), BLUE, lw=1.0)
    ring_legend(fig, [
        Patch(facecolor=BLUE, alpha=0.5, edgecolor=BLUE, label="Reference animal (offsets 0)"),
        Patch(facecolor=GREY, alpha=0.5, edgecolor=GREY, label="New animal (offsets drawn)"),
    ], ncol=1, y=0.0)
    lo_r, hi_r = hdi_grid(reference)
    lo_n, hi_n = hdi_grid(new)
    save(fig, "glmm-prediction-levels", "Prediction for a reference animal and a new animal",
         f"One ring plot with the same population direction, 0°. The blue reference-animal "
         f"density uses zero offsets and a within-animal concentration of {k_in:g}; its 90% highest density arc "
         f"spans about ±{(hi_r - lo_r) / 2:.0f}°. The gray new-animal density averages over "
         f"offsets between animals with concentration {k_mu:g}: it is lower and broader, with a "
         f"90% arc of about ±{(hi_n - lo_n) / 2:.0f}°.")


# --------------------------------------------------------------------------
# Mixtures


def mixture_vmu():
    omega, mu_deg, kappa = 0.6, 30, 6.0
    von_mises = omega * vm(mu_deg, kappa)
    uniform = np.full_like(THETA, (1 - omega) / (2 * np.pi))
    total = von_mises + uniform
    rng = np.random.default_rng(7)
    n = 40
    from_von_mises = rng.uniform(size=n) < omega
    y = np.where(from_von_mises, vonmises.rvs(kappa, loc=np.deg2rad(mu_deg), size=n, random_state=rng),
                 rng.uniform(-np.pi, np.pi, n))
    y_deg = np.rad2deg(np.angle(np.exp(1j * y)))

    fig = plt.figure(figsize=(7.4, 3.8))
    gs = GridSpec(1, 2, figure=fig, left=0.03, right=0.97, top=0.86, bottom=0.22,
                  wspace=0.3, width_ratios=[1, 1.15])
    scale, rim = 1.3, 2.1
    ax = ring_axes(fig, gs[0], rim=rim, labels=SIGNED)
    # Stacked: the uniform band sits on the base ring, the weighted von Mises
    # component on top of it, and their outer edge is the mixture density.
    ring_curve(ax, uniform, GREY, scale=scale, lw=1.0, zorder=2)
    ax.fill_between(THETA, BASE + scale * uniform, BASE + scale * total, color=BLUE,
                    alpha=0.22, lw=0, zorder=2)
    ring_curve(ax, total, INK, scale=scale, fill=False, lw=1.4, zorder=4)
    rim_points(ax, y_deg, s=18)
    ax.set_title("Mixture density", y=1.1)

    ax = fig.add_subplot(gs[1])
    grid = np.rad2deg(THETA)
    resp = von_mises / total
    ax.plot(grid, resp, color=BLUE, lw=1.9, zorder=3)
    d = omega * vonmises.pdf(y, kappa, loc=np.deg2rad(mu_deg))
    ax.scatter(y_deg, d / (d + (1 - omega) / (2 * np.pi)), s=16, color=DATA,
               edgecolor=PAPER, lw=0.5, zorder=4)
    ax.axhline(0.5, color=RULE, lw=0.8, zorder=0)
    ax.set(xlim=(-180, 180), ylim=(0, 1.02), xlabel="Heading",
           ylabel="P(von Mises | heading)")
    degree_axis(ax, axis="x")
    ax.set_title("Posterior component probability", loc="left", size=10)
    ax.set_position([ax.get_position().x0 + 0.03, 0.3, ax.get_position().width - 0.03, 0.5])
    ring_legend(fig, [
        Patch(facecolor=BLUE, alpha=0.5, edgecolor=BLUE, label=f"von Mises component, ω = {omega:g}"),
        Patch(facecolor=GREY, alpha=0.5, edgecolor=GREY, label=f"Uniform component, 1 − ω = {1 - omega:g}"),
        Line2D([], [], color=INK, lw=1.2, label="Mixture"),
        Line2D([], [], marker="o", ls="none", color=DATA, markersize=4, label="Simulated heading"),
    ], y=0.0)
    save(fig, "mixture-vmu", "A von Mises–uniform mixture and its posterior component probability",
         f"Left: a ring plot of a von Mises–uniform mixture. The blue von Mises component has "
         f"mixture weight {omega:g}, mean direction {mu_deg}° and concentration {kappa:g}, stacked on the gray "
         f"uniform component, a constant band with mixture weight {1 - omega:g}; the "
         f"{'light' if DARK else 'black'} outline is "
         "the mixture density. "
         "Forty simulated headings sit on the rim. Right: the posterior "
         "component probability of the von Mises component, plotted against heading. It is near 0.9 around "
         "30° and falls to almost zero beyond about 90° away.")


def mixture_two_component():
    cases = [("Separated components", (-60, 6.0), (90, 6.0), 0.55),
             ("Overlapping components", (-25, 3.0), (25, 3.0), 0.5)]
    scale, rim = 1.4, 2.15
    fig = plt.figure(figsize=(7.2, 3.9))
    gs = GridSpec(1, 2, figure=fig, left=0.03, right=0.97, top=0.84, bottom=0.2, wspace=0.25)
    for i, (title, (m1, k1), (m2, k2), w) in enumerate(cases):
        ax = ring_axes(fig, gs[i], rim=rim, labels=SIGNED)
        c1, c2 = w * vm(m1, k1), (1 - w) * vm(m2, k2)
        ring_curve(ax, c1 + c2, GREY, scale=scale, lw=1.2, zorder=2)
        ring_curve(ax, c1, BLUE, scale=scale, fill=False, lw=1.4, ls=(0, (4, 2)), zorder=3)
        ring_curve(ax, c2, AMBER, scale=scale, fill=False, lw=1.4, ls=(0, (4, 2)), zorder=3)
        ax.set_title(title, y=1.1)
        ax.text(0.5, -0.05, f"μ = {deg(m1)} and {deg(m2)}, κ = {k1:g}, ω = {w:g}",
                transform=ax.transAxes, ha="center", va="top", size=9.5)
    ring_legend(fig, [
        Line2D([], [], color=BLUE, lw=1.4, ls=(0, (4, 2)), label=r"Component 1 $\times\ \omega$"),
        Line2D([], [], color=AMBER, lw=1.4, ls=(0, (4, 2)),
               label=r"Component 2 $\times\ (1-\omega)$"),
        Patch(facecolor=GREY, alpha=0.5, edgecolor=GREY, label="Mixture"),
    ], y=0.0)
    save(fig, "mixture-two-component", "Two-component von Mises mixtures",
         "Two ring plots of two-component von Mises mixtures. Left: components at −60° and "
         "90° with concentration 6 give a mixture with two clear peaks. Right: components at "
         "−25° and 25° with concentration 3 overlap, and the mixture has a single broad peak "
         "at 0°.")


def main():
    with figure_style():
        link_circular()
        link_positive()
        glm_linear_predictors()
        glmm_within_between()
        glmm_two_concentrations()
        glmm_before_after()
        glmm_prediction_levels()
        mixture_vmu()
        mixture_two_component()


if __name__ == "__main__":
    main()
