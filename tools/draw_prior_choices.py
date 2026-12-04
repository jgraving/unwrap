"""Regenerate the figures for docs/priors.md using NumPy, SciPy and Matplotlib.

Source: jgraving/circstats, elife-template.tex at 9bef710, sections
"Priors for Circular GLMs" and "Mixture weights — priors and identifiability".
"""

from pathlib import Path

import numpy as np
from scipy.special import expit
from scipy.stats import halfnorm, lognorm, norm, vonmises

import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from docs_figure_style import (
    AMBER, BLUE, FAINT, INK, MUTED, THETA, figure_style, ring_axes, ring_curve, ring_legend,
)
from docs_figure_style import save as save_figure


ASSETS = Path(__file__).resolve().parents[1] / "docs" / "assets"
STYLES = ((BLUE, "-"), (AMBER, (0, (4, 2))), (MUTED, (0, (1.5, 1.5))))
DEGREES = np.linspace(-180, 180, 721)
RADIANS = np.deg2rad(DEGREES)


def panels(left_title, right_title, *, left_polar=False, right_polar=True, size=(7.8, 3.5)):
    """Two panels; angular quantities go on ring plots (zero at radius 1)."""
    fig = plt.figure(figsize=size)
    gs = GridSpec(1, 2, figure=fig, left=0.08, right=0.97, top=0.84, bottom=0.27, wspace=0.3)
    axes = []
    for spec, title, polar in ((gs[0], left_title, left_polar), (gs[1], right_title, right_polar)):
        if polar:
            ax = ring_axes(fig, spec, rim=2.1, labels=("0°", "90°", "±180°", "−90°"))
            ax.set_title(title, y=1.1)
        else:
            ax = fig.add_subplot(spec)
            ax.set_box_aspect(0.8)
            ax.set_title(title, loc="center")
        axes.append(ax)
    return fig, axes


def save(fig, name, title):
    save_figure(fig, f"prior-{name}", title, title)


def handle(color, style, label):
    return Line2D([], [], color=color, ls=style, lw=1.8, label=label)


def directions():
    fig, (left, right) = panels("Which baseline direction?", "How many turns across the design?",
                                left_polar=True)
    for kappa, center, label, (color, style) in zip(
        (np.finfo(float).eps, 4.0), (0, np.pi / 4), ("Any direction", "Cue at 45°"), STYLES
    ):
        ring_curve(left, vonmises.pdf(THETA, kappa, loc=center), color, scale=1.2, ls=style,
                   fill=color == BLUE)
    left.text(0.5, -0.05, "candidate mean direction", transform=left.transAxes, ha="center",
              va="top", size=9, color=MUTED)
    # Radius = predictor from 0 (inner ring) to 1 (rim); angle = mean direction.
    x = np.linspace(0, 1, 401)
    t = np.linspace(0, 2 * np.pi, 361)
    right.plot(t, np.full_like(t, 1.55), color=FAINT, lw=0.8, zorder=0)
    for rate, (color, style) in zip((90, 450), STYLES):
        right.plot(np.deg2rad(rate * x), 1 + 1.1 * x, color=color, ls=style, lw=1.8, zorder=3)
        right.scatter(np.deg2rad(rate), 2.1, s=24, color=color, zorder=5, clip_on=False)
    for v, r in ((0, 1.0), (1, 2.1)):
        right.text(np.deg2rad(200), r, f"x = {v}", size=7.5, color=MUTED, ha="center",
                   va="center", bbox=dict(fc="white", ec="none", pad=0.4), zorder=9)
    right.text(0.5, -0.05, "radius: predictor x from 0 to 1", transform=right.transAxes,
               ha="center", va="top", size=9, color=MUTED)
    for ax, labels in ((left, ("Any direction", "Cue at 45°")),
                       (right, ("Slope 90° per unit", "Slope 450° per unit"))):
        ax.legend(handles=[handle(*STYLES[0], labels[0]), handle(*STYLES[1], labels[1])],
                  loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, fontsize=8.5)
    save(fig, "angles", "Baseline directions and rotations over a predictor")


def concentrations():
    fig, (left, right) = panels("A prior before the link", "What spread does it predict?")
    handles = []
    # Inverse softplus of the desired median concentration, with Normal SD 1.
    center = np.log(np.expm1(2.0))
    eta = np.linspace(-3.2, 5.5, 300)
    left.plot(eta, np.logaddexp(0, eta), color=INK, lw=1.5)
    quantiles = norm.ppf([0.05, 0.5, 0.95], loc=center, scale=1)
    kappas = np.logaddexp(0, quantiles)
    left.axvspan(quantiles[0], quantiles[-1], color=BLUE, alpha=0.08, lw=0)
    for q, k, pct, (color, style) in zip(quantiles, kappas, [5, 50, 95], STYLES, strict=True):
        left.plot(q, k, "o", color=color)
        left.annotate(f"{pct}%", (q, k), xytext=(-6, 12), textcoords="offset points",
                      ha="right", color=color)
        ring_curve(right, vonmises.pdf(THETA, k), color, scale=1.3, ls=style,
                   fill=color == BLUE)
        handles.append(handle(color, style, f"{pct}th percentile, κ = {k:.1f}"))
    left.set(xlabel="Concentration intercept before softplus",
             ylabel="Observation concentration κ", ylim=(0, None))
    right.text(0.5, -0.05, "heading relative to the mean direction", transform=right.transAxes,
               ha="center", va="top", size=9, color=MUTED)
    ring_legend(fig, handles, y=0.0)
    save(fig, "concentration", "A pre-softplus Normal prior and its implied heading spreads")


def alignment():
    fig, (left, right) = panels("Plausible between-animal alignment",
                                "Where could an animal mean point?", size=(7.8, 3.8))
    width = np.log(100 / 10) / (2 * norm.ppf(0.975))
    hyperpriors = (
        (halfnorm(scale=2), "Half-Normal (scale 2)"),
        (lognorm(s=width, scale=np.sqrt(10 * 100)), "LogNormal (95% from 10 to 100)"),
        (lognorm(s=0.1, scale=30), "LogNormal (log SD 0.1)"),
    )
    kappa = np.geomspace(0.1, 200)
    # Integrate the conditional offset density over each hyperprior by its quantiles.
    probabilities = (np.arange(1024) + 0.5) / 1024
    for (prior, label), (color, style) in zip(hyperpriors, STYLES, strict=True):
        left.plot(kappa, prior.cdf(kappa), color=color, ls=style, label=label)
        draws = prior.ppf(probabilities)
        offsets = vonmises.pdf(RADIANS[:, None], draws).mean(axis=1)
        ring_curve(right, np.interp(THETA, RADIANS, offsets), color, scale=0.45, ls=style,
                   fill=False, lw=1.6)
    left.set(xscale="log", xlim=(0.1, 200), ylim=(0, 1.03),
             xlabel="Between-animal concentration $\\kappa_\\mu$ (log scale)",
             ylabel="Prior cumulative probability")
    right.text(0.5, -0.05, "offset from the population direction", transform=right.transAxes,
               ha="center", va="top", size=9, color=MUTED)
    ring_legend(fig, [handle(c, st, lab) for (_, lab), (c, st) in zip(hyperpriors, STYLES)],
                ncol=2, y=0.0)
    save(fig, "alignment", "Hyperpriors for between-animal concentration and angular offsets")


def mixture_weights():
    fig, (left, right) = panels("How much of each mode?", "What could one animal generate?")
    scales = [0.5, 1, 2]
    for row, scale in enumerate(scales):
        low, high = expit(norm.ppf([0.025, 0.975], scale=scale))
        left.plot([low, high], [row, row], color=BLUE, lw=2, marker="|", ms=9)
        left.plot(0.5, row, "o", color=BLUE, ms=5)
        left.text(0.5, row + 0.12, f"{low:.2f} to {high:.2f}", ha="center", fontsize=9)
    left.set(yticks=range(3), yticklabels=["0.5", "1", "2"], ylim=(-0.35, 2.42),
             xlim=(0, 1), xticks=(0, 0.25, 0.5, 0.75, 1), ylabel="SD on the logit scale",
             xlabel="Probability of choosing +90° mode")
    positive = vonmises.pdf(RADIANS, 6, loc=np.pi / 2)
    negative = vonmises.pdf(RADIANS, 6, loc=-np.pi / 2)
    positive = np.interp(THETA, RADIANS, positive)
    negative = np.interp(THETA, RADIANS, negative)
    for weight, (color, style) in zip((0.50, 0.98), STYLES):
        density = weight * positive + (1 - weight) * negative
        ring_curve(right, density, color, scale=1.0, ls=style, fill=color == BLUE)
    right.text(0.5, -0.05, "heading", transform=right.transAxes, ha="center", va="top",
               size=9, color=MUTED)
    ring_legend(fig, [handle(*STYLES[0], "Weight 0.50"), handle(*STYLES[1], "Weight 0.98")],
                y=0.0)
    save(fig, "mixture", "A prior on animal mixture weights and its consequences for headings")


if __name__ == "__main__":
    with figure_style():
        directions()
        concentrations()
        alignment()
        mixture_weights()
