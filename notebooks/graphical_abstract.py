"""Draw the paper's workflow figure (graphical abstract).

Every plot shows the same simulated experiment and its multilevel von
Mises fit, sampled by ``graphical_abstract_model``. Positions are in page
points from the top left corner.
"""
from __future__ import annotations

import argparse
import base64
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
from pathlib import Path
import re
import sys

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.font_manager import (FontProperties, findfont, findSystemFonts,
                                     fontManager)  # noqa: E402
from matplotlib.patches import FancyBboxPatch, PathPatch, Polygon, Rectangle  # noqa: E402
from matplotlib.path import Path as MplPath  # noqa: E402
from matplotlib.transforms import Affine2D  # noqa: E402
from scipy.special import ive  # noqa: E402
from scipy.stats import gaussian_kde  # noqa: E402

import graphical_abstract_model as model  # noqa: E402
from unwrap.circular import sector_probability  # noqa: E402
from unwrap.link.numpy import softplus  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
LOCUST_PATH = Path(__file__).resolve().parent / "assets/graphical_abstract/locust.json"
FIGURE_NAME = "graphical_abstract"
PAGE_W, PAGE_H = 599.0, 392.0
CAPTION = (
    "Overview of a modern Bayesian workflow for circular GLMs, shown with one "
    "simulated experiment (six control and six treatment individuals, 18 headings "
    "each). (a) Tracks give headings per individual (dots, one circle each); each "
    "locust faces its mean direction. "
    "(b) A multilevel von Mises model, written in code, gives a joint posterior for "
    "the mean direction μ (angle) and concentration κ (radius), and each draw (dot "
    "inside the circle) gives one predictive density (curve outside it), vM(μ, κ). (c) On a line, chains that sit a full "
    "turn apart fail the standard R̂, while on the circle they agree. Predictive "
    "checks compare the observed mean vectors (arrows) with 90% regions of the "
    "vectors predicted for new individuals (shading), and the outer curves are "
    "predictive densities of the headings. Models are compared by the leave-one-individual-out "
    "difference in expected log predictive density (ELPD; bars, one standard "
    "error). (d) Each hypothesis (H₁, H₂) is a ±45° range of directions. The "
    "predictive probability of heading into it, for the population and for each "
    "individual (medians and 90% HDIs), is compared with uniform headings (H₀, dashed)."
)

INK, MUTED, GUIDE, REFERENCE = "#262626", "#6b6b6b", "#cfd2d4", "#9e9e9e"
CONDITION_COLORS = ("#0072b2", "#029e73")
CHAIN_COLORS = ("#1f1f1f", "#7d7d7d", "#c0c0c0")
PASS_COLOR, FAIL_COLOR = "#2e7d32", "#c0392b"
HYPOTHESES = (  # centre, label, colour, fill
    (0.0, "$H_1$", "#7b3fa0", "#ddcbe8"),
    (np.pi / 2, "$H_2$", "#d17a00", "#f9d7a4"),
)
HALF_WIDTH = np.pi / 4
MODEL_LABELS = {"both": r"$\mu$ and $\kappa$ differ",
                "direction": r"only $\mu$ differs", "none": "no difference"}
LETTER, TITLE, HYPOTHESIS, LABEL, TICK = 17, 11, 10, 8.5, 8
DASH = (0, (3, 2))
THETA = np.linspace(-np.pi, np.pi, 361)
MEMBERS = [np.flatnonzero(model.CONDITION == c) for c in (0, 1)]

CODE_FONT = "DejaVu Sans Mono"  # ships with matplotlib
CODE = '''import bambi as bmb

formula = bmb.Formula(
  "heading ~ condition + (1|id)",
  "kappa ~ condition + (1|id)")

model = bmb.Model(
  formula, data,
  family="vonmises", link=links)

fit = model.fit()'''
TOKENS = re.compile(r'(?P<string>"[^"]*")|(?P<keyword>\b(?:import|as)\b)'
                    r'|(?P<call>\b\w+(?=\())|(?P<argument>\b(?:family|link)(?==))')
TOKEN_STYLE = {  # GitHub Light
    "string": ("#0a5fb4", "normal"), "keyword": ("#cf222e", "italic"),
    "call": ("#8250df", "normal"), "argument": ("#953800", "italic"),
    None: ("#1f2328", "normal")}


# ---------------------------------------------------------------- statistics
def density(mu, kappa):
    """Von Mises density on THETA for each (mu, kappa)."""
    mu, kappa = np.asarray(mu)[..., None], np.asarray(kappa)[..., None]
    return np.exp(kappa * (np.cos(THETA - mu) - 1)) / (2 * np.pi * ive(0, kappa))


def hdi(values, mass=0.9):
    values = np.sort(values)
    n = int(mass * len(values))
    start = np.argmin(values[n:] - values[:len(values) - n])
    return values[start], values[start + n]


def mean_direction(angles):
    return float(np.angle(np.exp(1j * angles).mean()))


def individual_density(rng, j, n=400):
    """Posterior mean density of one individual's headings."""
    result = model.fit()
    phi, eta = result.flat("phi"), result.flat("eta_individual")
    pick = rng.choice(len(phi), n, replace=False)
    return density(phi[pick, j], softplus(eta[pick, j])).mean(0)


def new_individual_densities(rng, c, n):
    """Heading densities of ``n`` new individuals of condition ``c``."""
    result = model.fit()
    pick = rng.choice(len(result.flat("mu")), n, replace=False)
    direction = result.flat("mu")[pick, c] + (
        result.flat("direction_sd")[pick] * rng.normal(size=n))
    eta = result.flat("eta")[pick, c] + result.flat("eta_sd")[pick] * rng.normal(size=n)
    return density(direction, softplus(eta))


def predicted_region(vectors, mass=0.9, size=121):
    """Grid, density and level of the region holding ``mass`` of the vectors."""
    grid = np.linspace(-1, 1, size)
    x, y = np.meshgrid(grid, grid)
    z = gaussian_kde([vectors.imag, vectors.real], bw_method=0.32)(
        [x.ravel(), y.ravel()]).reshape(x.shape)
    z[x ** 2 + y ** 2 > 1] = 0
    ordered = np.sort(z.ravel())[::-1]
    level = ordered[np.searchsorted(np.cumsum(ordered) / ordered.sum(), mass)]
    return grid, z, level


# ------------------------------------------------------------ drawing helpers
def polar(angle, radius):
    """Zero at the top, clockwise."""
    return radius * np.sin(angle), radius * np.cos(angle)


def circle(ax, radius, **style):
    ax.plot(*polar(THETA, radius), **style)


def spoke(ax, angle, r0, r1, **style):
    ax.plot(*np.transpose([polar(angle, r0), polar(angle, r1)]), **style)


def vector(ax, z, color, lw, head):
    ax.annotate("", polar(np.angle(z), abs(z)), (0, 0), zorder=6, arrowprops=dict(
        arrowstyle="-|>", color=color, lw=lw, mutation_scale=head, shrinkA=0, shrinkB=0))


class Page:
    """A figure addressed in points from the top left corner."""

    def __init__(self):
        self.fig = plt.figure(figsize=(PAGE_W / 72, PAGE_H / 72), facecolor="white")

    @staticmethod
    def at(x, y):
        return x / PAGE_W, 1 - y / PAGE_H

    def axes(self, x, y, w, h, spines=()):
        ax = self.fig.add_axes([x / PAGE_W, 1 - (y + h) / PAGE_H, w / PAGE_W, h / PAGE_H])
        if not spines:
            ax.set_axis_off()
        for name, spine in ax.spines.items():
            spine.set_visible(name in spines)
            spine.set_color(INK)
        ax.tick_params(length=2.5, width=0.6, labelsize=TICK, pad=2, colors=INK)
        return ax

    def ring(self, x, y, radius, limit):
        """Square axes centred on (x, y) where one unit is ``radius`` points."""
        ax = self.axes(x - radius * limit, y - radius * limit,
                       2 * radius * limit, 2 * radius * limit)
        ax.set(xlim=(-limit, limit), ylim=(-limit, limit))
        return ax

    def text(self, x, y, string, size=LABEL, **style):
        style = {"color": INK, "va": "baseline", **style}
        return self.fig.text(*self.at(x, y), string, fontsize=size, **style)

    def heading(self, x, y, string):
        return self.text(x, y, string, ha="center", weight="bold")

    def row_label(self, x, y, string):
        return self.text(x, y, string, rotation=90, ha="center", va="center")

    def title(self, letter, x, y, centre, *lines):
        self.text(x, y + 13, letter, LETTER, weight="bold")
        for i, line in enumerate(lines):
            self.text(centre, y + 11 + 13 * i, line, TITLE, ha="center")

    def marker(self, x, y, size, edge="none", width=0.6):
        self.fig.add_artist(plt.Line2D(*np.transpose([self.at(x, y)]), marker="o", ms=size,
                                       color=REFERENCE, mec=edge, mew=width, lw=0))

    def arrow(self, x0, y0, x1, y1, shaft=3.6, head=11.5, length=9.5, rounding=1.1):
        """Arrow with a round-ended shaft and a head with rounded corners."""
        start, end = np.array([x0, y0], float), np.array([x1, y1], float)
        along = (end - start) / np.hypot(*(end - start))
        across = np.array([-along[1], along[0]]) * (head / 2 - rounding)
        base = end - along * (length - rounding)
        self.fig.add_artist(plt.Line2D(
            *np.transpose([self.at(*(start + along * shaft / 2)), self.at(*(base + along * 2))]),
            color=INK, lw=shaft, solid_capstyle="round"))
        corners = [end - along * rounding * 1.6, base + across, base - across]
        self.fig.add_artist(Polygon([self.at(*c) for c in corners], closed=True,
                                    transform=self.fig.transFigure, fc=INK, ec=INK,
                                    lw=2 * rounding, joinstyle="round"))

    def small_arrow(self, x0, y0, x1, y1):
        self.arrow(x0, y0, x1, y1, shaft=1.5, head=6.8, length=5.8, rounding=0.6)

    def rhat(self, x, y, value):
        """R-hat with a drawn hat: a typed caret is too tall and wide over the R."""
        color = PASS_COLOR if value < model.RHAT_PASS else FAIL_COLOR
        size = LABEL
        self.text(x, y, "R", color=color, style="italic", gid=f"rhat-{value:.2f}")
        middle, bottom = x + 0.455 * size, y - 0.80 * size
        hat = [(middle - 0.19 * size, bottom), (middle, bottom - 0.17 * size),
               (middle + 0.19 * size, bottom)]
        self.fig.add_artist(plt.Line2D(*np.transpose([self.at(*p) for p in hat]), color=color,
                                       lw=0.075 * size, solid_joinstyle="miter",
                                       solid_capstyle="butt"))
        self.text(x + 0.98 * size, y, f"= {value:.2f}", color=color)


def interval(ax, values, y, color, lw, dot, **dot_style):
    """Median and 90% HDI."""
    ax.plot(hdi(values), [y, y], color=color, lw=lw, solid_capstyle="butt",
            alpha=1 if lw > 1 else 0.8)
    ax.plot(np.median(values), y, "o", ms=dot, color=color, **dot_style)


# --------------------------------------------------------------------- panels
def draw_data(page):
    page.title("a.", 4, 4, 133, "Experimental design, data collection,", "and preprocessing")
    y = model.simulate()
    rng = np.random.default_rng(3)
    ax = page.axes(4, 34, 98, 126)
    ax.set_aspect("equal")
    for j, headings in enumerate(y):
        color = CONDITION_COLORS[model.CONDITION[j]]
        track = np.vstack([[0, 0], np.cumsum(np.transpose(polar(headings, 1)), axis=0)])
        # The raw track: the same path with measurement noise between the steps.
        steps = np.arange(len(track))
        fine = np.linspace(0, len(headings), len(headings) * 14 + 1)
        noise = rng.normal(0, 0.17, (len(fine), 2))
        noise[::14] = 0
        raw = np.column_stack([np.interp(fine, steps, track[:, k]) for k in (0, 1)]) + noise
        ax.plot(*raw.T, color=color, lw=0.4, alpha=0.35, zorder=1)
        ax.plot(*track.T, color=color, lw=0.7, zorder=2)
        ax.scatter(*track[1:].T, s=2.2, color=color, lw=0, zorder=3)
    ax.scatter([0], [0], s=14, color=INK, lw=0, zorder=5)

    shape = json.loads(LOCUST_PATH.read_text())
    locust = MplPath(shape["vertices"], shape["codes"])
    bins = 40
    for c, (x0, label) in enumerate(((112, "Control"), (188, "Treatment"))):
        for n, j in enumerate(MEMBERS[c]):
            ax = page.ring(x0 + 14 + n % 2 * 35, 57 + n // 2 * 36, 11.5, 1.75)
            circle(ax, 1, color=REFERENCE, lw=0.6)
            for b, count in zip(*np.unique(np.round(y[j] * bins / (2 * np.pi)) % bins,
                                           return_counts=True)):
                ax.scatter(*polar(np.full(count, b * 2 * np.pi / bins),
                                  1 + 0.12 * (np.arange(count) + 0.6)),
                           s=2.7, color=CONDITION_COLORS[c], lw=0, clip_on=False)
            turn = Affine2D().scale(1.45).rotate(-mean_direction(y[j]))
            ax.add_patch(PathPatch(locust.transformed(turn), fc=CONDITION_COLORS[c], lw=0))
        page.text(x0 + 31.5, 157, label, color=CONDITION_COLORS[c], ha="center")


def draw_code_window(page, x, y, w, h, size=6.7, bar=14):
    pad = 8
    ax = page.axes(x - pad, y - pad, w + 2 * pad, h + 2 * pad)
    ax.set(xlim=(-pad, w + pad), ylim=(h + pad, -pad))
    shape = dict(boxstyle="round,pad=0,rounding_size=6")
    body = ax.add_patch(FancyBboxPatch((0, 0), w, h, fc="#ffffff", ec="none", **shape))
    ax.add_patch(Rectangle((0, 0), w, bar, fc="#f0f2f5", ec="none")).set_clip_path(body)
    ax.plot([0, w], [bar, bar], color="#dde1e6", lw=0.6)
    ax.add_patch(FancyBboxPatch((0, 0), w, h, fc="none", ec="#c5cad1", lw=0.7, **shape))
    for i, (face, edge) in enumerate((("#ff5f57", "#e0443e"), ("#febc2e", "#dea123"),
                                      ("#28c840", "#1aab29"))):
        ax.scatter(9.5 + i * 8, bar / 2, s=17, color=face, ec=edge, lw=0.4)
    ax.text(w / 2, bar / 2 + 0.3, "model.py", fontsize=TICK, color="#57606a",
            ha="center", va="center")
    advance = size * 1233 / 2048  # character width of the code font
    baseline = bar + 10
    for line in CODE.split("\n"):
        if not line:
            baseline += 3.6
            continue
        kinds = [None] * len(line)
        for token in TOKENS.finditer(line):
            kinds[token.start():token.end()] = [token.lastgroup] * len(token.group())
        start = 0
        while start < len(line):
            stop = start
            while stop < len(line) and kinds[stop] == kinds[start]:
                stop += 1
            run = line[start:stop]
            if run.strip():
                color, style = TOKEN_STYLE[kinds[start]]
                lead = len(run) - len(run.lstrip())
                ax.text(7 + (start + lead) * advance, baseline, run.strip(" "), color=color,
                        style=style, family=CODE_FONT, fontsize=size, va="baseline")
            start = stop
        baseline += 9.5


def draw_predictive_draws(ax, mu, radius, color, kappa_max=10):
    """Each draw as a dot inside the circle and as its von Mises density outside."""
    ax.scatter(*polar(mu, radius), s=2.6, color=color, lw=0, alpha=0.75, zorder=4)
    for d in density(mu, radius * kappa_max):
        ax.plot(*polar(THETA, 1 + 0.75 * d), color=color, lw=0.45, alpha=0.45, zorder=3)


def draw_model(page):
    page.title("b.", 282, 4, 447, "Model specification and parameter inference")
    draw_code_window(page, 297, 43.7, 144, 108)
    result = model.fit()
    mu, eta = result.flat("mu"), result.flat("eta")
    phi, eta_individual = result.flat("phi"), result.flat("eta_individual")
    y, kappa_max = 103, 10
    page.text(489, 48, "Posterior", ha="center")
    page.text(489, 60, r"$\mu$, $\kappa$", ha="center")
    page.text(564, 48, "Predictive density", ha="center")
    page.text(564, 60, r"vM($\mu$, $\kappa$)", ha="center")
    joint, curves = page.ring(489, y, 32, 1.1), page.ring(564, y, 17, 1.9)
    for value in (5, 10):
        circle(joint, value / kappa_max, color=GUIDE, lw=0.5)
        joint.text(*polar(np.deg2rad(135), value / kappa_max), str(value), fontsize=TICK,
                   color=MUTED, ha="center", va="center",
                   bbox=dict(fc="white", ec="none", pad=0.4))
    circle(curves, 5 / kappa_max, color=GUIDE, lw=0.4)
    for quarter in range(4):
        spoke(joint, quarter * np.pi / 2, 0, 1, color=GUIDE, lw=0.5)
        spoke(curves, quarter * np.pi / 2, 0, 1, color=GUIDE, lw=0.4)
    circle(curves, 1, color=REFERENCE, lw=0.6)

    rng = np.random.default_rng(0)
    pick = rng.choice(len(mu), 400, replace=False)
    prior_mu = rng.uniform(-np.pi, np.pi, 200)
    prior_kappa = softplus(rng.normal(*model.ETA_PRIOR, 200))
    joint.scatter(*polar(prior_mu, prior_kappa / kappa_max), s=1.5, color=REFERENCE,
                  lw=0, alpha=0.6)
    draw_predictive_draws(curves, prior_mu[:24], prior_kappa[:24] / kappa_max, REFERENCE)
    for c, color in enumerate(CONDITION_COLORS):
        kappa = softplus(eta[:, c])
        joint.scatter(*polar(mu[pick, c], kappa[pick] / kappa_max), s=1.8, color=color,
                      lw=0, alpha=0.35)
        joint.scatter(*polar(mean_direction(mu[:, c]), np.median(kappa) / kappa_max), s=26,
                      color=color, ec=INK, lw=0.8, zorder=6)
        for j in MEMBERS[c]:
            joint.scatter(*polar(mean_direction(phi[:, j]),
                                 np.median(softplus(eta_individual[:, j])) / kappa_max),
                          s=6, color=color, ec=INK, lw=0.5, zorder=7)
        draw_predictive_draws(curves, mu[pick[:30], c], kappa[pick[:30]] / kappa_max, color)
    page.small_arrow(523, y, 535, y)
    for x, size, label, edge, width in ((460, 3, "Prior", "none", 0.6),
                                        (492, 5.5, "Population", INK, 0.8),
                                        (549, 2.8, "Individual", INK, 0.6)):
        page.marker(x, 150, size, edge, width)
        page.text(x + (6 if size > 5 else 5), 153, label, color=MUTED)


def draw_convergence(page, top):
    chains = model.fit().mu[..., 0]
    page.heading(330, top, "Convergence")
    ax = page.axes(321, top + 11, 42, 50, spines=("left", "bottom"))
    for chain, color in zip(chains, CHAIN_COLORS):
        trace = np.rad2deg(chain[:500:2])
        ax.plot(trace, color=color, lw=0.45)
        marks = np.arange(8, len(trace), 26)
        ax.scatter(marks, trace[marks], s=6, color=color, alpha=0.6, lw=0, zorder=3)
    ax.set_xticks([])
    ax.set_yticks([-360, 0, 360], ["−360°", "0°", "360°"])
    ax.set_ylim(-440, 440)
    diagnostics = model.diagnostics()
    page.text(302, top + 75, "linear", color=MUTED)
    page.rhat(326, top + 75, diagnostics["direction_rhat_linear"])
    ax = page.ring(332, top + 107, 22, 1.12)
    for chain, color, radius in zip(chains, CHAIN_COLORS, (0.52, 0.76, 1.0)):
        circle(ax, radius, color=GUIDE, lw=0.8, zorder=1)
        ax.scatter(*polar(chain[::50], radius), s=7, color=color, alpha=0.45, lw=0, zorder=3)
        ax.scatter(*polar(mean_direction(chain), radius), s=15, color=color, ec="white",
                   lw=0.7, zorder=4)
    page.text(297, top + 143, "circular", color=MUTED)
    page.rhat(328, top + 143, diagnostics["direction_rhat_circular"])


def draw_predictive_check(page, top):
    y = model.simulate()
    rng = np.random.default_rng(4)
    page.heading(449, top, "Predictive check")
    for row, (centre, label) in enumerate(((277, "Population"), (335, "Individual"))):
        page.row_label(385, centre, label)
        for c, color in enumerate(CONDITION_COLORS):
            ax = page.ring(422 + c * 53, centre, 18.5, 1.7)
            circle(ax, 1, color=REFERENCE, lw=0.6)
            grid, z, level = predicted_region(model.replicated_mean_vectors()[row][c])
            ax.contourf(grid, grid, z, levels=[level, 2 * z.max()], colors=[color],
                        alpha=0.28, zorder=1)
            if row == 0:
                densities = new_individual_densities(rng, c, 1500)
                for d in densities[:30]:
                    ax.plot(*polar(THETA, 1 + 0.5 * d), color=color, lw=0.35, alpha=0.22)
                ax.plot(*polar(THETA, 1 + 0.5 * densities.mean(0)), color=color, lw=1.2)
                vector(ax, np.exp(1j * y[MEMBERS[c]]).mean(), color, 1.6, 9)
            else:
                for j in MEMBERS[c]:
                    ax.plot(*polar(THETA, 1 + 0.5 * individual_density(rng, j)), color=color,
                            lw=0.8, alpha=0.8)
                    vector(ax, np.exp(1j * y[j]).mean(), color, 0.8, 4.6)
    page.small_arrow(406, 370.5, 419, 370.5)
    page.text(424, 373.5, "Data summary", color=MUTED)
    page.fig.add_artist(Rectangle(page.at(406, 387), 13 / PAGE_W, 7 / PAGE_H,
                                  transform=page.fig.transFigure, fc=REFERENCE, alpha=0.45,
                                  lw=0))
    page.text(424, 387, "Posterior predictive", color=MUTED)


def draw_comparison(page, top):
    page.heading(556, top, "Model comparison")
    ax = page.axes(520, top + 14, 74, 112, spines=("bottom",))
    for position, (name, row) in zip((2, 1, 0), model.model_comparison().items()):
        ax.errorbar(row["elpd_difference"], position, xerr=row["se"] or None, fmt="o", ms=4,
                    color=INK, elinewidth=1, capsize=2.2)
        ax.text(-24, position + 0.25, MODEL_LABELS[name], fontsize=TICK)
    ax.axvline(0, color=REFERENCE, lw=0.7, ls=DASH, zorder=0)
    ax.set(xlim=(-24, 2.8), ylim=(-0.45, 2.6), yticks=[])
    ax.set_xticks([-20, -10, 0], ["−20", "−10", "0"])
    page.text(556, 387, "ELPD difference", ha="center")


def draw_inference(page):
    page.title("d.", 4, 206, 140, "Model summaries, scientific inference,", "and interpretation")
    result = model.fit()
    mu, eta = result.flat("mu"), result.flat("eta")
    phi, eta_individual = result.flat("phi"), result.flat("eta_individual")
    rng = np.random.default_rng(5)
    outer, scale = 2.32, 1.25
    page.heading(64, 247, "Predictive density")
    for row, (centre, label) in enumerate(((290, "Population"), (348, "Individual"))):
        page.row_label(9, centre - 4, label)
        ax = page.ring(58, centre, 12.5, 2.65)
        circle(ax, 1, color=REFERENCE, lw=0.6)
        circle(ax, 1 + scale / (2 * np.pi), color=MUTED, lw=0.7, ls=DASH, zorder=4)
        for middle, _, _, fill in HYPOTHESES:
            arc = np.linspace(middle - HALF_WIDTH, middle + HALF_WIDTH, 60)
            ax.fill(*np.hstack([polar(arc, outer), polar(arc[::-1], 1)]), color=fill, lw=0,
                    zorder=0)
            spoke(ax, middle + HALF_WIDTH, 1, outer, color="white", lw=1.2, zorder=0.5)
        for c, color in enumerate(CONDITION_COLORS):
            if row == 0:
                pick = rng.choice(len(mu), 1500, replace=False)
                mean = density(mu[pick, c], softplus(eta[pick, c])).mean(0)
                ax.plot(*polar(THETA, 1 + scale * mean), color=color, lw=1.3)
            else:
                for j in MEMBERS[c]:
                    ax.plot(*polar(THETA, 1 + scale * individual_density(rng, j)), color=color,
                            lw=0.7, alpha=0.8)
    for (_, label, color, _), (x, y) in zip(HYPOTHESES, ((80, 265), (90, 293))):
        page.text(x, y, label, HYPOTHESIS, color=color)

    page.heading(196, 247, "Predictive probability")
    blocks, height, limits = ((16, 42), (61.5, 114.5)), 114.5, (-0.05, 1.03)
    for k, (middle, label, color, fill) in enumerate(HYPOTHESES):
        ax = page.axes(118 + k * 84, 256, 68, height, spines=("bottom",))
        ax.set(xlim=limits, ylim=(height, 0), yticks=[])
        ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"])
        ax.text(0.49, 10.5, label, fontsize=HYPOTHESIS, ha="center", color=color)
        for block in blocks:
            ax.fill_between(limits, *block, color=fill, alpha=0.38, lw=0, zorder=0)
            ax.plot([HALF_WIDTH / np.pi] * 2, block, color=REFERENCE, lw=0.8, ls=DASH, zorder=0.6)
        for c, condition_color in enumerate(CONDITION_COLORS):
            interval(ax, sector_probability(mu[:, c], softplus(eta[:, c]), HALF_WIDTH,
                                            center=middle),
                     (23, 35)[c], condition_color, 2.4, 5, mec="white", mew=0.6)
            for n, j in enumerate(MEMBERS[c]):
                interval(ax, sector_probability(phi[:, j], softplus(eta_individual[:, j]),
                                                HALF_WIDTH, center=middle),
                         66.5 + c * 23.5 + n * 3.9, condition_color, 0.7, 2.3, mew=0)
        if k == 1:
            ax.text(0.29, 78, "$H_0$: uniform", fontsize=TICK, color=MUTED)


def draw_figure(family="Arial"):
    style = {
        "font.family": family, "font.size": LABEL, "axes.linewidth": 0.6,
        "mathtext.fontset": "custom", "mathtext.rm": family,
        "mathtext.it": f"{family}:italic", "mathtext.bf": f"{family}:bold",
        "pdf.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": FIGURE_NAME,
    }
    with mpl.rc_context(style):
        page = Page()
        draw_data(page)
        draw_model(page)
        page.title("c.", 292, 206, 447, "Model diagnostics, evaluation, and selection")
        draw_convergence(page, 238)
        draw_predictive_check(page, 238)
        draw_comparison(page, 238)
        draw_inference(page)
        page.arrow(259, 96, 285, 96)            # a to b
        page.arrow(439, 175, 439, 201)          # b to c
        page.arrow(456.5, 201, 456.5, 175)      # c back to b
        page.arrow(285, 216, 259, 216)          # c to d
        page.arrow(133, 201, 133, 175)          # d back to a
    return page.fig, style


# -------------------------------------------------------------------- exports
def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def font_report(family):
    return {name: Path(findfont(FontProperties(**spec), fallback_to_default=False)).name
            for name, spec in {
                "text": dict(family=family), "bold": dict(family=family, weight="bold"),
                "italic": dict(family=family, style="italic"),
                "code": dict(family=CODE_FONT)}.items()}


def _html_page(svg: bytes) -> str:
    return (
        '<!DOCTYPE html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
        "<title>graphical abstract</title>\n<style>\n"
        "body{margin:0;background:#fff;display:flex;flex-direction:column;"
        "align-items:center;justify-content:center;min-height:100vh}\n"
        "figure{margin:2rem auto}\nimg{max-width:95vw;height:auto}\n"
        "figcaption{max-width:900px;margin-top:1rem;color:#262626;"
        "font:14px/1.5 Arial,sans-serif}\n</style>\n</head>\n<body>\n<figure>\n"
        f'<img src="data:image/svg+xml;base64,{base64.b64encode(svg).decode()}" '
        'alt="Overview of a modern Bayesian workflow for circular GLMs.">\n'
        f"<figcaption>{CAPTION}</figcaption>\n</figure>\n</body>\n</html>\n")


def render(output_dir: Path, *, family="Arial") -> dict:
    """Write the SVG, PDF, PNG, HTML and JSON exports; returns the JSON record."""
    import pymupdf

    fonts = font_report(family)  # fails if the font is missing
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    paths = {ext: output_dir / f"{FIGURE_NAME}.{ext}" for ext in ("svg", "pdf", "png", "html")}
    fig, style = draw_figure(family)
    with mpl.rc_context(style):
        fig.savefig(paths["svg"], metadata={"Date": None})
        fig.savefig(paths["pdf"], metadata={
            "CreationDate": datetime(2000, 1, 1, tzinfo=timezone.utc)})
    plt.close(fig)
    with pymupdf.open(stream=paths["pdf"].read_bytes(), filetype="pdf") as doc:
        doc[0].get_pixmap(matrix=pymupdf.Matrix(3, 3)).save(str(paths["png"]))
    paths["html"].write_text(_html_page(paths["svg"].read_bytes()), encoding="utf-8")

    rounded = {k: round(v, 4) for k, v in model.diagnostics().items()}
    record = {
        "figure": FIGURE_NAME,
        "caption": CAPTION,
        "page_pt": [PAGE_W, PAGE_H],
        "fonts": fonts,
        "simulated_example": {
            "data_seed": model.DATA_SEED,
            "fit_seed": model.FIT_SEED,
            "individuals_per_condition": model.PER_CONDITION,
            "headings_per_individual": model.HEADINGS,
            "method": "Metropolis within Gibbs on the unconstrained scale",
            "chains": len(model.START_TURNS),
            "start_turns": model.START_TURNS,
            "warmup": model.WARMUP,
            "draws_per_chain": model.DRAWS,
            "thinning": model.THIN,
            "diagnostics": rounded,
            "model_comparison": {
                name: {**row, "elpd_difference": round(row["elpd_difference"], 2),
                       "se": round(row["se"], 2)}
                for name, row in model.model_comparison().items()},
        },
        "env": {"python": sys.version.split()[0],
                **{name: importlib.metadata.version(name) for name in ("matplotlib", "numpy")}},
        "exports": {f"{ext}_sha256": sha256(path) for ext, path in paths.items()},
    }
    (output_dir / f"{FIGURE_NAME}.json").write_text(
        json.dumps(record, indent=2) + "\n", encoding="utf-8")
    return record


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-dir", type=Path,
                        default=ROOT / "assets" / "graphical-abstract")
    parser.add_argument("--font-family", default="Arial",
                        help="text font (CI uses 'Liberation Sans')")
    parser.add_argument("--font-dir", type=Path, help="register the fonts in this folder")
    args = parser.parse_args(argv)
    if args.font_dir is not None:
        for path in findSystemFonts(fontpaths=[str(args.font_dir)]):
            fontManager.addfont(path)
    for name, digest in render(args.output_dir, family=args.font_family)["exports"].items():
        print(f"{name}  {digest[:16]}…")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
