"""Regenerate the cartoon figures for docs/heading-toward-a-goal.md and the paper.

Run from the repository root with Arial installed (see AGENTS.md):

    python website/diagrams/draw_goal_probability.py

The figures are schematic: every curve is a von Mises density with stated
parameters, not a fit. They explain the ideas the worked examples rely on:

* ``goal-aim-scatter``: aim (mean direction) and scatter (concentration)
  together set the probability of a heading within a sector around a goal,
  and a turn away from the goal costs more when headings are concentrated.
* ``goal-sector-width``: the treatment difference in that probability is
  zero for an empty sector and for the whole circle, so it peaks at an
  intermediate half-width.
* ``goal-point-density``: the density at the goal direction, as a ratio to
  the uniform density, against concentration, next to the same ratio for
  a narrow and a wide sector. Only the point density keeps growing with
  concentration, and it punishes an aim error most.
* ``goal-individuals``: consistent individuals can disagree with each other
  or agree, which the mean resultant length R between them measures.

The light run also writes the combined paper figure,
``assets/paper_figures/interpretation_cartoons/interpretation_cartoons.pdf`` and ``.png``,
with Arial embedded as TrueType so ``pdffonts`` can confirm the face, and
``interpretation_cartoons.json`` with the numbers the panels show.

``tools/reproduce_paper.py`` calls it as

    python website/diagrams/draw_goal_probability.py --output-dir OUT [--font-dir DIR]

which writes only the paper figure and its JSON into ``OUT``.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.stats import vonmises

from unwrap.vonmises import sector_probability as unwrap_sector_probability, vonmises_pdf

import matplotlib.pyplot as plt
from docs_figure_style import (
    AMBER, AMBER_TEXT, BASE, BLUE, DARK, DATA, FILL_ALPHA, GREY, INK, MUTED, PAPER, ROOT,
    RULE, THETA, figure_style, radial_tick, rim_points, ring_axes, ring_curve, save,
)

GOAL_HALF = 30  # degrees: the sector used in the aim and scatter panels
SIGNED = ("goal", "90°", "±180°", "−90°")
PAPER_DIR = ROOT / "assets" / "paper_figures" / "interpretation_cartoons"


def sector_probability(mu_deg, kappa, half_deg):
    """Probability within ±half of a goal at 0, in degrees, as 1-D arrays."""
    return np.atleast_1d(unwrap_sector_probability(
        np.deg2rad(mu_deg), np.asarray(kappa, float), np.deg2rad(half_deg)))


def pct(p):
    return f"{100 * float(np.squeeze(p)):.0f}%"


def sector_fill(ax, density, color, half_deg, scale, alpha=0.55):
    """Shade the density between the base ring and the curve inside ±half."""
    inside = np.abs(np.rad2deg(THETA)) <= half_deg
    r = BASE + scale * np.asarray(density)
    ax.fill_between(THETA[inside], BASE, r[inside], color=color, alpha=alpha, lw=0, zorder=2)


def sector_edges(ax, half_deg, r1):
    for a in (-half_deg, half_deg):
        radial_tick(ax, a, BASE, r1, MUTED, lw=0.8, ls=(0, (2, 2)), zorder=2)


def goal_marker(ax, r):
    ax.scatter([0], [r], marker="v", s=46, color=INK, zorder=9, clip_on=False)


LETTERS = []


def label(ax, letter, x=None, y=None):
    """Queue a panel letter; ``place_letters`` puts it at the panel's top left."""
    LETTERS.append((ax, letter))


def place_letters(fig, top_pad=0.035, left_pad=0.045):
    fig.canvas.draw()
    for ax, letter in LETTERS:
        box = ax.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())
        fig.text(max(box.x0 - 0.005, 0.003), box.y1 + 0.004, letter, size=12, weight="bold",
                 ha="left", va="bottom", color=INK)
    LETTERS.clear()


# --------------------------------------------------------------------------
# Aim and scatter


AIM_CASES = (
    ("On target,\nconsistent", 0, 4),
    ("Aim 40° off,\nconsistent", 40, 4),
    ("On target,\nscattered", 0, 1),
    ("Aim 40° off,\nscattered", 40, 1),
)


def row_specs(spec, ratios, wspace):
    """Split ``spec`` into one row of panels with the given width ratios."""
    gs = GridSpecFromSubplotSpec(1, len(ratios), subplot_spec=spec, width_ratios=ratios,
                                 wspace=wspace)
    return [gs[i] for i in range(len(ratios))]


def draw_aim_scatter(fig, gs, letters=None):
    """``gs``: five subplot specs, four rings then the line chart."""
    scale, rim = 0.9, 2.0
    probs = []
    for i, (title, mu, kappa) in enumerate(AIM_CASES):
        ax = ring_axes(fig, gs[i], rim=rim, labels=None, cross=False)
        dens = vonmises.pdf(THETA, kappa, loc=np.deg2rad(mu))
        color = BLUE if kappa == 4 else GREY
        sector_edges(ax, GOAL_HALF, rim)
        ring_curve(ax, dens, color, scale=scale, alpha=FILL_ALPHA * 0.6)
        sector_fill(ax, dens, color, GOAL_HALF, scale)
        radial_tick(ax, mu, BASE * 0.55, BASE * 0.95, INK, lw=1.4)
        goal_marker(ax, rim * 1.1)
        p = sector_probability(mu, kappa, GOAL_HALF)
        probs.append(float(p[0]))
        ax.set_title(title, size=9.5, weight="normal", y=1.12, linespacing=1.25)
        ax.text(0.5, -0.06, pct(p), transform=ax.transAxes, ha="center", va="top",
                size=12, weight="bold", color=AMBER_TEXT)
        if letters and i == 0:
            label(ax, letters[0], x=-0.12, y=1.12)

    ax = fig.add_subplot(gs[4])
    off = np.linspace(0, 180, 361)
    for kappa, color, name in ((4, BLUE, "consistent (κ = 4)"), (1, GREY, "scattered (κ = 1)")):
        ax.plot(off, sector_probability(off, kappa, GOAL_HALF), color=color, lw=2, label=name)
        for mu in (0, 40):
            ax.scatter([mu], sector_probability(mu, kappa, GOAL_HALF), s=26, color=color,
                       edgecolor=PAPER, lw=0.6, zorder=5)
    ax.axhline(GOAL_HALF / 180, color=MUTED, lw=0.9, ls=(0, (3, 2)))
    ax.text(180, GOAL_HALF / 180 + 0.015, "uniform", ha="right", va="bottom", size=8.5,
            color=MUTED)
    ax.set_xlim(0, 180)
    ax.set_ylim(0, 0.72)
    ax.set_xticks([0, 40, 90, 180], ["0°", "40°", "90°", "180°"])
    ax.set_yticks([0, 0.2, 0.4, 0.6], ["0", "0.2", "0.4", "0.6"])
    ax.set_xlabel("Aim away from the goal")
    ax.set_ylabel(f"P(heading within ±{GOAL_HALF}°)")
    ax.legend(loc="upper right", fontsize=8.5, handlelength=1.2)
    if letters:
        label(ax, letters[1], x=-0.32, y=1.04)
    return probs


def aim_scatter(phone=False):
    # Docs layout: the rings in a row, the line chart under them, so the
    # text stays readable at the page's content width.
    if phone:
        fig = plt.figure(figsize=(3.6, 7.2))
        gs = GridSpec(2, 1, figure=fig, left=0.06, right=0.94, top=0.905, bottom=0.42, hspace=0.75)
        rings = [spec for row in gs for spec in row_specs(row, [1, 1], 0.3)]
        chart = GridSpec(1, 1, figure=fig, left=0.17, right=0.95, top=0.32, bottom=0.07)[0]
    else:
        fig = plt.figure(figsize=(7.0, 5.6))
        gs = GridSpec(2, 1, figure=fig, left=0.02, right=0.98, top=0.9, bottom=0.1,
                      hspace=0.55, height_ratios=[1, 1.15])
        rings = row_specs(gs[0], [1, 1, 1, 1], 0.3)
        chart = row_specs(gs[1], [0.5, 2.2, 0.5], 0.1)[1]
    probs = draw_aim_scatter(fig, [*rings, chart])
    LETTERS.clear()
    save(fig, "goal-aim-scatter", "Aim and scatter together set the goal probability",
         "Four ring plots with the goal at the top and a ±30° sector shaded under each "
         "density. On target and consistent (κ = 4): "
         f"{pct(probs[0])}. Aimed 40° off and consistent: {pct(probs[1])}. On target and "
         f"scattered (κ = 1): {pct(probs[2])}. Aimed 40° off and scattered: {pct(probs[3])}. "
         "A line chart shows the probability against the aim away from the goal for both "
         "concentrations: the consistent curve falls steeply from "
         f"{probs[0]:.2f}, the scattered curve falls gently from {probs[2]:.2f}, and both approach or cross the uniform level "
         "of 0.17.", phone=phone)
    return probs


# --------------------------------------------------------------------------
# Sector width


WIDTH_CASES = ((6, GREY, "Control (κ = 6)"), (2, AMBER, "Treatment (κ = 2)"))


def draw_sector_width(fig, gs, letters=None):
    """``gs``: three subplot specs, the ring then the two charts."""
    ax = ring_axes(fig, gs[0], rim=2.0, labels=None, cross=False)
    for kappa, color, _ in WIDTH_CASES:
        ring_curve(ax, vonmises.pdf(THETA, kappa), color, scale=0.75,
                   zorder=4 if kappa == 2 else 3)
    sector_edges(ax, 30, 2.0)
    goal_marker(ax, 2.2)
    ax.text(np.deg2rad(36), 2.25, "±30°", ha="left", va="center", size=8.5, color=MUTED)
    ax.set_title("Same aim, less consistent", size=9.5, weight="normal", y=1.12)
    if letters:
        label(ax, letters[0], x=-0.12, y=1.12)

    half = np.linspace(0, 180, 361)
    curves = {k: sector_probability(np.zeros(1), k, 0)[0] * 0 for k, _, _ in WIDTH_CASES}
    for kappa, _, _ in WIDTH_CASES:
        curves[kappa] = np.array([sector_probability(0, kappa, h)[0] for h in half])
    ax1 = fig.add_subplot(gs[1])
    for kappa, color, name in WIDTH_CASES:
        ax1.plot(half, curves[kappa], color=color, lw=2, label=name)
    ax1.plot(half, half / 180, color=MUTED, lw=0.9, ls=(0, (3, 2)), label="Uniform")
    ax1.set_xlim(0, 180)
    ax1.set_ylim(0, 1)
    ax1.set_xticks([0, 30, 90, 180], ["0°", "±30°", "±90°", "±180°"])
    ax1.set_yticks([0, 0.5, 1], ["0", "0.5", "1"])
    ax1.set_xlabel("Sector half-width")
    ax1.set_ylabel("P(heading within sector)")
    ax1.legend(loc="lower right", fontsize=8.5, handlelength=1.2)
    if letters:
        label(ax1, letters[1], x=-0.3, y=1.04)

    ax2 = fig.add_subplot(gs[2])
    diff = curves[2] - curves[6]
    ax2.axhline(0, color=MUTED, lw=0.9, ls=(0, (3, 2)))
    ax2.plot(half, diff, color=AMBER, lw=2)
    peak = int(np.argmin(diff))
    ax2.scatter([half[peak]], [diff[peak]], s=26, color=AMBER, edgecolor=PAPER, lw=0.6, zorder=5)
    ax2.annotate(f"largest near ±{half[peak]:.0f}°", (half[peak], diff[peak]),
                 xytext=(half[peak] + 22, diff[peak] - 0.005), size=8.5, color=AMBER_TEXT,
                 va="center")
    ax2.text(2, 0.012, "empty sector:\nno difference", size=8, color=MUTED, va="bottom")
    ax2.text(178, 0.012, "whole circle:\nno difference", size=8, color=MUTED, va="bottom",
             ha="right")
    ax2.set_xlim(0, 180)
    ax2.set_ylim(diff.min() * 1.35, -diff.min() * 0.45)
    ax2.set_xticks([0, 30, 90, 180], ["0°", "±30°", "±90°", "±180°"])
    ax2.set_xlabel("Sector half-width")
    ax2.set_ylabel("Treatment − control")
    if letters:
        label(ax2, letters[2], x=-0.34, y=1.04)
    return half[peak], float(diff[peak]), float(np.interp(90, half, diff))


def sector_width(phone=False):
    if phone:
        fig = plt.figure(figsize=(3.6, 8.0))
        ring = GridSpec(1, 1, figure=fig, left=0.2, right=0.8, top=0.93, bottom=0.68)
        charts = GridSpec(2, 1, figure=fig, left=0.19, right=0.94, top=0.63, bottom=0.06,
                          hspace=0.35)
        specs = [ring[0], charts[0], charts[1]]
    else:
        fig = plt.figure(figsize=(7.0, 5.6))
        gs = GridSpec(2, 1, figure=fig, left=0.02, right=0.97, top=0.92, bottom=0.1,
                      hspace=0.5)
        specs = [*row_specs(gs[0], [1, 1.3], 0.35), row_specs(gs[1], [0.45, 2.2, 0.35], 0.1)[1]]
    peak, depth, at90 = draw_sector_width(fig, specs)
    LETTERS.clear()
    save(fig, "goal-sector-width", "The sector width decides what the comparison asks",
         "A ring plot shows a control density (κ = 6) and a broader treatment density (κ = 2), "
         "both aimed at the goal, with ±30° and ±90° sectors marked. A line chart shows the "
         "probability within the sector against its half-width for both, with the uniform "
         "line. A second chart shows the treatment minus control difference: zero at 0°, most "
         f"negative near ±{peak:.0f}° ({depth:.2f}), {at90:.2f} at ±90°, and zero again at "
         "±180°.", phone=phone)
    return peak, depth, at90


# --------------------------------------------------------------------------
# Point density at the goal against sectors

POINT_CASES = ((0, "Aimed at the goal"), (40, "Aimed 40° off"))
POINT_SECTORS = ((30, AMBER, "±30° sector"), (90, GREY, "±90° sector"))


def point_density_ratios(mu_deg, kappa):
    """Point density and sector probabilities at ``kappa``, each over its uniform value."""
    out = {"point": 2 * np.pi * vonmises_pdf(0.0, np.deg2rad(mu_deg), kappa)}
    for half, _, _ in POINT_SECTORS:
        out[half] = sector_probability(mu_deg, kappa, half) / (half / 180)
    return out


def point_density():
    kappa = np.geomspace(0.1, 50, 300)
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.1), sharey=True)
    fig.subplots_adjust(left=0.09, right=0.98, top=0.86, bottom=0.17, wspace=0.12)
    rows = {}
    for ax, (mu, title) in zip(axes, POINT_CASES):
        r = {k: np.array([point_density_ratios(mu, k_)[key] for k_ in kappa]).ravel()
             for key in ("point", 30, 90) for k in [key]}
        ax.axhline(1, color=MUTED, lw=0.9, ls=(0, (3, 2)))
        for half, color, name in POINT_SECTORS:
            ax.plot(kappa, r[half], color=color, lw=2, label=name)
        ax.plot(kappa, r["point"], color=BLUE, lw=2, label="Density at the goal")
        ax.set_xscale("log")
        ax.set_xlim(0.1, 50)
        ax.set_xticks([0.1, 1, 10, 50], ["0.1", "1", "10", "50"])
        ax.set_ylim(0, 18)
        ax.set_xlabel("Concentration κ")
        ax.set_title(title, size=9.5, weight="normal")
        rows[mu] = {key: {k: float(np.interp(k, kappa, r[key])) for k in (2, 8, 32)}
                    for key in ("point", 30, 90)}
        rows[mu]["point_peak"] = (float(r["point"].max()), float(kappa[np.argmax(r["point"])]))
    axes[0].set_ylabel("Times the uniform value")
    axes[0].text(0.11, 1.25, "uniform", size=8, color=MUTED, va="bottom")
    axes[0].legend(loc="upper left", fontsize=8.5, handlelength=1.2, frameon=False)
    LETTERS.clear()
    on, off = rows[0], rows[40]
    save(fig, "goal-point-density", "The density at the goal against sector probabilities",
         "Two line charts plot, against concentration on a log axis from 0.1 to 50, the density "
         "at the goal and the probability within ±30° and ±90° sectors, each divided by its "
         "value under uniform headings. Aimed at the goal, the density keeps rising "
         f"({on['point'][8]:.1f} times uniform at κ = 8, {on['point'][32]:.1f} at κ = 32) while "
         f"the ±30° sector levels off near 6 and the ±90° sector near 2. Aimed 40° off, the "
         f"density peaks at {off['point_peak'][0]:.1f} times uniform near κ = "
         f"{off['point_peak'][1]:.1f} and falls toward "
         f"zero ({off['point'][32]:.2f} at κ = 32), the ±30° sector also falls, and the ±90° "
         "sector keeps rising toward 2.")
    return rows


# --------------------------------------------------------------------------
# Within and between individuals


def individual_bearings(spread_kappa, n=6, seed=4):
    rng = np.random.default_rng(seed)
    base = np.rad2deg(vonmises.rvs(spread_kappa, size=n, random_state=rng)) if spread_kappa \
        else np.linspace(-150, 150, n) + rng.normal(0, 12, n)
    return base


def draw_individual_ring(fig, spec, means_deg, title, colors, letter=None, rng_seed=2):
    rng = np.random.default_rng(rng_seed)
    ax = ring_axes(fig, spec, rim=2.0, labels=None, cross=False)
    for m, c in zip(means_deg, colors):
        heads = m + np.rad2deg(vonmises.rvs(12, size=5, random_state=rng))
        rim_points(ax, heads, color=c, s=18)
        a = np.deg2rad(m)
        ax.annotate("", xy=(a, 1.72), xytext=(a, 0.0), zorder=7,
                    arrowprops=dict(arrowstyle="-|>", color=c, lw=1.3, mutation_scale=8,
                                    shrinkA=0, shrinkB=0))
    agree = np.abs(np.mean(np.exp(1j * np.deg2rad(means_deg))))
    ax.set_title(title, size=9.5, weight="normal", y=1.1, linespacing=1.25)
    ax.text(0.5, -0.05, f"R between animals = {agree:.2f}", transform=ax.transAxes, ha="center",
            va="top", size=9.5, color=INK)
    if letter:
        label(ax, letter, x=-0.12, y=1.1)
    return float(agree)


PALETTE_LIGHT = ("#2f64ad", "#f4a300", "#3a3a3a", "#6f9de0", "#b77a00", "#9e9e9e")
PALETTE_DARK = ("#6f9de0", "#f4a300", "#d2d5db", "#a9c4ee", "#ffbf47", "#9e9e9e")


def draw_individuals(fig, spec, letters=None, summary=False):
    gs = GridSpecFromSubplotSpec(1, 3 if summary else 2, subplot_spec=spec, wspace=0.5,
                                 width_ratios=[1, 1, 1.15] if summary else None)
    colors = PALETTE_DARK if DARK else PALETTE_LIGHT
    spread = np.array([-150, -95, -20, 40, 100, 165], float)
    tight = np.array([-28, -12, -4, 6, 15, 30], float)
    a1 = draw_individual_ring(fig, gs[0], spread,
                              "Each animal consistent,\nanimals disagree", colors,
                              letters[0] if letters else None)
    a2 = draw_individual_ring(fig, gs[1], tight,
                              "Each animal consistent,\nanimals agree", colors,
                              letters[1] if letters else None)
    if summary:
        draw_levels(fig, gs[2], a1, a2, letters[2] if letters else None)
    return a1, a2


def draw_levels(fig, spec, between_off, between_on, letter=None):
    """R within animals stays high while R between animals rises."""
    ax = fig.add_subplot(spec)
    from scipy.special import i0e, i1e  # noqa: PLC0415
    within = float(i1e(12) / i0e(12))
    x = np.array([0, 1])
    ax.plot(x, [within, within], color=BLUE, lw=2, marker="o", ms=5,
            label="within each animal")
    ax.plot(x, [between_off, between_on], color=GREY, lw=2, marker="o", ms=5,
            label="between animals")
    ax.set_xlim(-0.35, 1.35)
    ax.set_ylim(0, 1.05)
    ax.set_xticks(x, ["disagree", "agree"])
    ax.set_yticks([0, 0.5, 1], ["0", "0.5", "1"])
    ax.set_ylabel("Mean resultant length")
    ax.legend(loc="lower right", fontsize=8.5, handlelength=1.2)
    if letter:
        label(ax, letter)


def individuals():
    fig = plt.figure(figsize=(6.0, 3.2))
    gs = GridSpec(1, 1, figure=fig, left=0.04, right=0.96, top=0.8, bottom=0.12)
    a1, a2 = draw_individuals(fig, gs[0])
    LETTERS.clear()
    save(fig, "goal-individuals", "Consistent individuals can disagree or agree",
         "Two ring plots each show six animals as colored arrows to their mean bearings, "
         "with five tightly clustered headings per animal on the rim. On the left the means "
         f"point all around the circle (mean resultant length between animals R = {a1:.2f}). "
         f"On the right the same consistent animals point within about 30° of the top (R = {a2:.2f}).")
    return a1, a2


# --------------------------------------------------------------------------
# Combined paper figure (light theme only)


def paper_figure(out_dir=PAPER_DIR):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    with plt.rc_context({"pdf.fonttype": 42}):
        fig = plt.figure(figsize=(9.2, 9.0))
        gs = GridSpec(3, 1, figure=fig, left=0.03, right=0.97, top=0.955, bottom=0.05,
                      hspace=0.62, height_ratios=[1, 1, 1.05])
        probs = draw_aim_scatter(fig, row_specs(gs[0], [1, 1, 1, 1, 1.55], 0.28), letters="ab")
        peak, depth, at90 = draw_sector_width(fig, row_specs(gs[1], [1, 1.35, 1.35], 0.42),
                                              letters="cde")
        between = draw_individuals(fig, gs[2], letters="fgh", summary=True)
        place_letters(fig)
        fig.savefig(out_dir / "interpretation_cartoons.pdf", metadata={"CreationDate": None})
        fig.savefig(out_dir / "interpretation_cartoons.png", dpi=200,
                    metadata={"Software": None})
        plt.close(fig)
    numbers = {
        "sector_half_width_degrees": GOAL_HALF,
        "aim_scatter": [
            {"case": title.replace("\n", " "), "mu_degrees": mu, "kappa": kappa,
             "probability": round(p, 6)}
            for (title, mu, kappa), p in zip(AIM_CASES, probs)],
        "sector_width": {"kappa_control": WIDTH_CASES[0][0], "kappa_treatment": WIDTH_CASES[1][0],
                         "peak_half_width_degrees": float(peak),
                         "peak_difference": round(depth, 6),
                         "difference_at_90_degrees": round(at90, 6)},
        "between_individual_mean_resultant_length": {"disagree": round(between[0], 6),
                                         "agree": round(between[1], 6)},
    }
    (out_dir / "interpretation_cartoons.json").write_text(json.dumps(numbers, indent=2) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--output-dir", type=Path, default=None,
                    help="write only the paper figure and its JSON here")
    ap.add_argument("--font-dir", type=Path, default=None,
                    help="register the Arial .ttf files in this folder first")
    args = ap.parse_args()
    if args.font_dir:
        from matplotlib import font_manager  # noqa: PLC0415
        for path in sorted(args.font_dir.glob("*.[tT][tT][fF]")):
            font_manager.fontManager.addfont(str(path))
    with figure_style():
        if args.output_dir:
            paper_figure(args.output_dir)
            return
        print("aim/scatter probabilities", [round(p, 3) for p in aim_scatter()])
        print("sector width peak, depth, at 90", sector_width())
        aim_scatter(phone=True)
        sector_width(phone=True)
        print("point density ratios", point_density())
        print("R between animals", individuals())
        if not DARK:
            paper_figure()


if __name__ == "__main__":
    main()
