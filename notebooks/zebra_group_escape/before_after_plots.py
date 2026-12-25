"""Figures of the before/after model (:mod:`before_after`).

Directions are compass directions, north at the top and clockwise, as on the
map. The flights stay separate.
"""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from unwrap.circular import circular_mean
from unwrap.intervals import linear_hdi
from unwrap.vonmises import resultant_length_from_concentration

from . import before_after as ba
from .plot_common import AX_LW, POST_COLOR, POST_MARK, PRE_COLOR, PRE_MARK, _save, despine

COLORS = {"pre": PRE_COLOR, "post": POST_COLOR}
MARKS = {"pre": PRE_MARK, "post": POST_MARK}


def _population_curve(kappa, theta):
    """Von Mises density at ``theta`` (from the mean direction), averaged over
    the draws ``kappa``."""
    z = np.cos(theta)[:, None] - 1.0
    return np.concatenate([(np.exp(np.outer(t, kappa)) * ba.peak_density(kappa)).mean(axis=1)
                           for t in np.array_split(z[:, 0], 8)])


def draw_flight(ax, q, flight, *, height=0.32, ms=3.4, fontsize=7.0):
    """One flight before and after the approach, in compass directions (north at
    the top, clockwise). Outside the ring, the
    population distribution of the zebras' mean directions, a von Mises with
    ``mu`` and ``kappa_mu`` (averaged over the posterior of ``kappa_mu`` and
    centered on the posterior mean of ``mu``), drawn as the square root of the
    density because the densities differ up to 36-fold). Inside, each zebra's mean direction (posterior mean)."""
    i = 2 * ba.FLIGHTS.index(flight)
    t = np.linspace(-np.pi, np.pi, 361)
    ax.plot(t, np.ones_like(t), color="0.6", lw=AX_LW, zorder=1)
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_ylim(0, 2.05)
    ax.set_yticks([])
    ax.set_xticks([])
    ax.spines["polar"].set_visible(False)
    ax.patch.set_visible(False)
    ax.grid(False)
    for angle in np.arange(4) * np.pi / 2:
        ax.plot([angle, angle], [0.93, 1.0], color="0.35", lw=AX_LW, zorder=1)
    ax.text(0, 0.6, "N", ha="center", va="center", fontsize=fontsize, color="0.35", zorder=1)
    theta = np.linspace(-np.pi, np.pi, 1441)
    for j, p in enumerate(ba.PERIODS):
        center = float(circular_mean(q["mu"][:, i + j]))
        y = _population_curve(q["kappa_mu"][:, i + j], theta)
        r = 1 + height * np.sqrt(y)
        ax.fill_between(theta + center, 1, r, color=COLORS[p], alpha=0.3, lw=0, zorder=2)
        ax.plot(theta + center, r, color=COLORS[p], lw=0.9, zorder=3)
        x = [float(circular_mean(z)) for z in q["direction"][f"{flight}_{p}"][1].T]
        ax.plot(x, np.full(len(x), 0.87 - 0.13 * j), ls="", marker=MARKS[p], ms=ms,
                mfc=COLORS[p], mec="white", mew=0.3, alpha=0.75, zorder=4)


def _draw_periods(ax, y, *, log=False, ms=5.0, lw=1.4, gap=0.17):
    """The draws ``y`` (draws by ``CELLS``) before and after the approach in
    each flight: posterior mean and 90% HDI, or with ``log`` the median and
    the 90% HDI of ``log(y)``."""
    points = np.median(y, axis=0) if log else y.mean(axis=0)
    hdi = [ba.log_hdi(v) if log else linear_hdi(v, ba.HDI_PROB) for v in y.T]
    for i in range(len(ba.FLIGHTS)):
        ax.plot([i - gap, i + gap], points[2 * i:2 * i + 2], color="0.6", lw=0.8, zorder=1)
        for j, p in enumerate(ba.PERIODS):
            x, k = i + gap * (2 * j - 1), 2 * i + j
            ax.plot([x, x], hdi[k], color=COLORS[p], lw=lw, zorder=3)
            ax.plot(x, points[k], marker=MARKS[p], ms=ms, color=COLORS[p], zorder=4)
    ax.set_xlim(-0.5, len(ba.FLIGHTS) - 0.5)
    ax.set_xticks(range(len(ba.FLIGHTS)), ba.FLIGHTS)


def draw_concentration(ax, q, name, *, ms=5.0, lw=1.4, gap=0.17):
    """Predictive density at the mean direction before and after the approach
    in each flight (posterior mean, 90% HDI): of the zebras' mean directions
    around the population mean (``kappa_mu``), or of a typical zebra's
    headings around its own mean (``kappa``). The first spans about a
    hundredfold and has a log axis. Dashed: the uniform density."""
    ax.axhline(1 / (2 * np.pi), color="0.5", lw=0.8, ls=(0, (3, 2)), zorder=0)
    _draw_periods(ax, ba.peak_density(q[name]), ms=ms, lw=lw, gap=gap)
    if name == "kappa_mu":
        ax.set_yscale("log")
        ax.set_ylim(0.13, 25)
        ax.set_yticks([0.3, 1, 3, 10], ["0.3", "1", "3", "10"])
        ax.minorticks_off()
    else:
        ax.set_ylim(0, 1.5)
        ax.set_yticks([0, 0.5, 1.0, 1.5], ["0", "0.5", "1.0", "1.5"])


def draw_composite_row(fig, before_after, sizes, *, ring, ring_x, axes, figure_rect, style_bar):
    """Panel b of the main figure: each flight's directions, and the predictive
    densities at the mean direction between and within zebras. The layout and the two
    functions come from ``figures.py``, which may run as a script: importing
    it here would load a second copy with another page size."""
    _, q = before_after
    small = sizes["tick"] * 0.85
    top, side = ring
    for f, x in zip(ba.FLIGHTS, ring_x):
        ax = fig.add_axes(figure_rect((x - side / 2, top, x + side / 2, top + side)),
                          projection="polar", zorder=5)
        draw_flight(ax, q, f, fontsize=sizes["tick"] * 0.65)
        ax.set_title(f"Flight {f}", fontsize=small, y=0.88, pad=0)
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


def plot_concentrations(idata, d, *, save=True,
                        save_path="figures/zebra/zebra_before_after_concentrations.pdf"):
    """``kappa_mu`` (between zebras, left) and ``kappa`` (within a typical
    zebra, right) before and after the approach in each flight, on log axes
    (posterior median, 90% HDI on the log scale), and below them their mean
    resultant lengths (posterior mean, 90% HDI). Intervals are cut at 0.1."""
    q = ba.quantities(idata, d)
    fig, axes = plt.subplots(2, 2, figsize=(4.6, 3.6), sharex=True, sharey="row")
    for (top, bottom), name, title in zip(
            axes.T, ("kappa_mu", "kappa"), (r"Between zebras ($\kappa_\mu$)", r"Within zebras ($\kappa$)")):
        top.set_yscale("log")
        top.set_ylim(0.1, 4000)
        _draw_periods(top, q[name], log=True)
        _draw_periods(bottom, resultant_length_from_concentration(q[name]))
        bottom.set_ylim(0, 1.05)
        bottom.set_xlabel("Flight")
        top.set_title(title)
        for ax in (top, bottom):
            despine(ax)
    axes[0, 0].set_yticks([0.1, 1, 10, 100, 1000], ["0.1", "1", "10", "100", "1000"])
    axes[0, 0].minorticks_off()
    axes[0, 1].minorticks_off()
    axes[1, 0].set_yticks([0, 0.5, 1], ["0", "0.5", "1.0"])
    axes[0, 0].set_ylabel("Concentration")
    axes[1, 0].set_ylabel("Mean resultant length")
    handles = [plt.Line2D([], [], color=COLORS[p], marker=MARKS[p], ms=4, lw=1.4, label=label)
               for p, label in zip(ba.PERIODS, ("Before the approach", "After the approach"))]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    _save(fig, save, save_path)
    return fig
