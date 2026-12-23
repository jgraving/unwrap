"""Figure of the before/after model (:mod:`before_after`).

Compass directions differ between flights, so each flight's headings are
turned until its mean direction before the approach is at the top: the
direction after the approach then shows the shift. The flights stay separate.
"""
from __future__ import annotations

import numpy as np

from unwrap.circular import circ_mean, linear_hdi, wrap_pi

from . import before_after as ba
from .plot_common import AX_LW, POST_COLOR, POST_MARK, PRE_COLOR, PRE_MARK

COLORS = {"pre": PRE_COLOR, "post": POST_COLOR}
MARKS = {"pre": PRE_MARK, "post": POST_MARK}


def _population_curve(kappa, theta):
    """Von Mises density at ``theta`` (from the mean direction), averaged over
    the draws ``kappa``."""
    z = np.cos(theta)[:, None] - 1.0
    return np.concatenate([(np.exp(np.outer(t, kappa)) * ba.peak_density(kappa)).mean(axis=1)
                           for t in np.array_split(z[:, 0], 8)])


def draw_flight(ax, q, flight, *, height=0.32, ms=3.4):
    """One flight before and after the approach, turned so that the population
    mean direction before the approach is at the top. Outside the ring, the
    population distribution of the zebras' mean directions, a von Mises with
    ``mu`` and ``kappa_mu`` (averaged over the posterior of ``kappa_mu`` and
    centered on the posterior mean of ``mu``), drawn as the square root of the
    density because the densities differ up to 36-fold). Inside, each zebra's mean direction (posterior mean)."""
    i = 2 * ba.FLIGHTS.index(flight)
    zero = float(circ_mean(q["mu"][:, i]))
    t = np.linspace(-np.pi, np.pi, 361)
    ax.plot(t, np.ones_like(t), color="0.6", lw=AX_LW, zorder=1)
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_ylim(0, 2.05)
    ax.set_yticks([])
    ax.set_xticks([])
    ax.spines["polar"].set_visible(False)
    ax.grid(False)
    theta = np.linspace(-np.pi, np.pi, 1441)
    for j, p in enumerate(ba.PERIODS):
        center = float(wrap_pi(circ_mean(q["mu"][:, i + j]) - zero))
        y = _population_curve(q["kappa_mu"][:, i + j], theta)
        r = 1 + height * np.sqrt(y)
        ax.fill_between(theta + center, 1, r, color=COLORS[p], alpha=0.3, lw=0, zorder=2)
        ax.plot(theta + center, r, color=COLORS[p], lw=0.9, zorder=3)
        x = [float(wrap_pi(circ_mean(z) - zero)) for z in q["direction"][f"{flight}_{p}"][1].T]
        ax.plot(x, np.full(len(x), 0.86 - 0.17 * j), ls="", marker=MARKS[p], ms=ms,
                mfc=COLORS[p], mec="white", mew=0.3, alpha=0.75, zorder=4)


def draw_concentration(ax, q, name, *, ms=5.0, lw=1.4, gap=0.17):
    """Predictive density at the mean direction before and after the approach
    in each flight (posterior mean, 90% HDI): of the zebras' mean directions
    around the population mean (``kappa_mu``), or of a typical zebra's
    headings around its own mean (``kappa``). Dashed: the uniform density."""
    y = ba.peak_density(q[name])
    ax.axhline(1 / (2 * np.pi), color="0.5", lw=0.8, ls=(0, (3, 2)), zorder=0)
    for i, f in enumerate(ba.FLIGHTS):
        ax.plot([i - gap, i + gap], y[:, 2 * i:2 * i + 2].mean(axis=0), color="0.6", lw=0.8,
                zorder=1)
        for j, p in enumerate(ba.PERIODS):
            x, k = i + gap * (2 * j - 1), 2 * i + j
            lo, hi = linear_hdi(y[:, k], ba.HDI_PROB)
            ax.plot([x, x], [lo, hi], color=COLORS[p], lw=lw, zorder=3)
            ax.plot(x, y[:, k].mean(), marker=MARKS[p], ms=ms, color=COLORS[p], zorder=4)
    ax.set_xlim(-0.5, len(ba.FLIGHTS) - 0.5)
    ax.set_xticks(range(len(ba.FLIGHTS)), ba.FLIGHTS)
    ax.set_yscale("log")
    ax.set_ylim(0.13, 25)
    ax.set_yticks([0.3, 1, 3, 10], ["0.3", "1", "3", "10"])
    ax.minorticks_off()


def draw_composite_row(fig, before_after, sizes, *, ring, ring_x, axes, figure_rect, style_bar):
    """Panel b of the main figure: each flight's headings turned so that its
    mean direction before the approach is at the top, and the predictive
    densities at the mean direction between and within zebras. The layout and the two
    functions come from ``figures.py``, which may run as a script: importing
    it here would load a second copy with another page size."""
    _, q = before_after
    small = sizes["tick"] * 0.85
    top, side = ring
    for f, x in zip(ba.FLIGHTS, ring_x):
        ax = fig.add_axes(figure_rect((x - side / 2, top, x + side / 2, top + side)),
                          projection="polar", zorder=5)
        draw_flight(ax, q, f)
        i = 2 * ba.FLIGHTS.index(f)
        x = wrap_pi(q["mu"][:, i + 1] - q["mu"][:, i])
        c = float(wrap_pi(circ_mean(x)))
        lo, hi = linear_hdi(wrap_pi(x - c), ba.HDI_PROB)
        text = "{:+.0f}\u00b0\n[{:.0f}, {:.0f}]".format(
            *np.degrees([c, c + lo, c + hi])).replace("-", "\u2212")
        ax.set_title(f"Flight {f}", fontsize=small, pad=0)
        ax.text(0.5, 0.03, text, transform=ax.transAxes, ha="center", va="top",
                fontsize=sizes["tick"] * 0.75, linespacing=1.05)
    for rect, name, title in zip(axes, ("kappa_mu", "kappa"),
                                 ("Between\nindividuals", "Within\nindividuals")):
        ax = fig.add_axes(figure_rect(rect), zorder=5)
        style_bar(ax, tick_color="0.22", tick_lw=1.0)
        draw_concentration(ax, q, name)
        ax.tick_params(labelsize=small)
        ax.tick_params(axis="x", labelsize=small * 0.85)
        ax.set_xlabel("Flight", fontsize=small, labelpad=2)
        ax.set_title(title, fontsize=small, pad=4, linespacing=1.0)
        if name == "kappa_mu":
            ax.set_ylabel("Predictive density\n(rad$^{-1}$)", fontsize=small, labelpad=2,
                          linespacing=1.15)
