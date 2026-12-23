"""Figure of the before/after model (:mod:`before_after`).

Compass directions differ between flights, so each flight's headings are
turned until its mean direction before the approach is at the top: the
direction after the approach then shows the shift. The flights stay separate.
"""
from __future__ import annotations

import numpy as np

from unwrap.circular import A_of_kappa, circ_mean, linear_hdi, wrap_pi

from . import before_after as ba
from .plot_common import AX_LW, POST_COLOR, POST_MARK, PRE_COLOR, PRE_MARK

COLORS = {"pre": PRE_COLOR, "post": POST_COLOR}
MARKS = {"pre": PRE_MARK, "post": POST_MARK}
RIM = 2.12


def zebra_means(d, cell):
    """Each zebra's observed mean direction in one flight and period."""
    return (d[d["Cell"] == cell].groupby("Track")["Heading"]
            .apply(lambda h: float(np.angle(np.exp(1j * h).mean()))).to_numpy())


def _density(h, theta, bandwidth=25.0):
    """Von Mises kernel density of the headings ``h`` on ``theta``."""
    k = np.exp(bandwidth * (np.cos(theta[:, None] - np.asarray(h)[None]) - 1.0))
    k = k.mean(axis=1)
    return k / (k.mean() * 2 * np.pi)


def _ring(ax, radius=1.0):
    t = np.linspace(-np.pi, np.pi, 361)
    ax.plot(t, np.full_like(t, radius), color="0.6", lw=AX_LW, zorder=1)
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_ylim(0, 2.35)
    ax.set_yticks([])
    ax.set_xticks([])
    ax.spines["polar"].set_visible(False)
    ax.grid(False)


def draw_flight(ax, d, flight, q=None, scale=None):
    """One flight's headings: the density of the steps outward from the ring,
    each zebra's mean direction as dots on the rim and, with the posterior
    ``q`` (:func:`before_after.quantities`), the mean directions with their 90% HDI."""
    i = 2 * ba.FLIGHTS.index(flight)
    if q is None:
        zero = float(np.angle(np.exp(1j * zebra_means(d, f"{flight}_pre")).mean()))
    else:
        zero = float(circ_mean(q["mu"][:, i]))
    _ring(ax)
    theta = np.linspace(-np.pi, np.pi, 721)
    for j, p in enumerate(ba.PERIODS):
        cell = f"{flight}_{p}"
        h = d.loc[d["Cell"] == cell, "Heading"].to_numpy()
        r = 1 + _density(wrap_pi(h - zero), theta) * scale
        ax.fill_between(theta, 1, r, color=COLORS[p], alpha=0.3, lw=0, zorder=2)
        ax.plot(theta, r, color=COLORS[p], lw=0.9, zorder=3)
        m = wrap_pi(zebra_means(d, cell) - zero)
        ax.plot(m, np.full(m.size, RIM + 0.12 * j), ls="", marker=MARKS[p], ms=2.4,
                mfc=COLORS[p], mec="white", mew=0.2, alpha=0.8, zorder=4, clip_on=False)
        if q is not None:
            x = wrap_pi(q["mu"][:, i + j] - zero)
            c = float(wrap_pi(circ_mean(x)))
            lo, hi = linear_hdi(wrap_pi(x - c), ba.HDI_PROB)
            rad = 0.62 - 0.2 * j
            ax.plot(np.linspace(c + lo, c + hi, 60), np.full(60, rad), color=COLORS[p], lw=1.4,
                    zorder=5)
            ax.plot([c, c], [0, rad], color=COLORS[p], lw=1.4, zorder=5)
            ax.plot(c, rad, marker=MARKS[p], ms=3, color=COLORS[p], zorder=6)


def draw_concentration(ax, q, by_flight, name, *, ms=6.0, lw=1.6):
    """Mean resultant length before and after the approach, as the posterior
    mean and 90% HDI: ``kappa_mu``, the agreement between zebras, or ``kappa``,
    the concentration within a zebra. Thin lines: each flight's own agreement
    (the ``by_flight`` fit), or each zebra's concentration."""
    r = A_of_kappa(q[name][:, :2])
    if name == "kappa_mu":
        own = A_of_kappa(by_flight["kappa_mu"]).mean(axis=0)
        for i in range(len(ba.FLIGHTS)):
            ax.plot([0, 1], own[2 * i:2 * i + 2], color="0.75", lw=0.8, zorder=1)
    else:
        for f in ba.FLIGHTS:
            z0, k0 = q["kappa_zebra"][f"{f}_pre"]
            z1, k1 = q["kappa_zebra"][f"{f}_post"]
            for z in set(z0) & set(z1):
                ax.plot([0, 1], [A_of_kappa(k0[:, z0.index(z)]).mean(),
                                 A_of_kappa(k1[:, z1.index(z)]).mean()],
                        color="0.75", lw=0.5, zorder=1)
    ax.plot([0, 1], r.mean(axis=0), color="0.35", lw=0.8, zorder=2)
    for j, p in enumerate(ba.PERIODS):
        lo, hi = linear_hdi(r[:, j], ba.HDI_PROB)
        ax.plot([j, j], [lo, hi], color=COLORS[p], lw=lw, zorder=3)
        ax.plot(j, r[:, j].mean(), marker=MARKS[p], ms=ms, color=COLORS[p], zorder=4)
    ax.set_xlim(-0.4, 1.4)
    ax.set_xticks([0, 1], ["Pre", "Post"])
    ax.set_ylim(0, 1.03)
    ax.set_yticks([0, 0.5, 1.0], ["0", "0.5", "1.0"])


def draw_composite_row(fig, before_after, sizes, *, ring, ring_x, axes, figure_rect, style_bar):
    """Panel b of the main figure: each flight's headings turned so that its
    mean direction before the approach is at the top, and the agreement
    between zebras and the concentration within them. The layout and the two
    functions come from ``figures.py``, which may run as a script: importing
    it here would load a second copy with another page size."""
    d, q, by_flight = before_after
    small = sizes["tick"] * 0.85
    top, side = ring
    for f, x in zip(ba.FLIGHTS, ring_x):
        ax = fig.add_axes(figure_rect((x - side / 2, top, x + side / 2, top + side)),
                          projection="polar", zorder=5)
        draw_flight(ax, d, f, q, scale=0.9)
        i = 2 * ba.FLIGHTS.index(f)
        x = wrap_pi(q["mu"][:, i + 1] - q["mu"][:, i])
        c = float(wrap_pi(circ_mean(x)))
        lo, hi = linear_hdi(wrap_pi(x - c), ba.HDI_PROB)
        text = "{:+.0f}\u00b0\n[{:.0f}, {:.0f}]".format(
            *np.degrees([c, c + lo, c + hi])).replace("-", "\u2212")
        ax.set_title(f"Flight {f}", fontsize=small, pad=0)
        ax.text(0.5, -0.03, text, transform=ax.transAxes, ha="center", va="top",
                fontsize=sizes["tick"] * 0.75, linespacing=1.05)
    for rect, name, title in zip(axes, ("kappa_mu", "kappa"),
                                 ("Between\nindividuals", "Within\nindividuals")):
        ax = fig.add_axes(figure_rect(rect), zorder=5)
        style_bar(ax, tick_color="0.22", tick_lw=1.0)
        draw_concentration(ax, q, by_flight, name)
        ax.tick_params(labelsize=small)
        ax.set_title(title, fontsize=small, pad=4, linespacing=1.0)
        if name == "kappa_mu":
            ax.set_ylabel("Mean resultant\nlength", fontsize=small, labelpad=3, linespacing=1.15)
