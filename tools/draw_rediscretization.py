"""Regenerate the figures for docs/rediscretization.md.

Run from the repository root with Arial installed (see AGENTS.md):

    python tools/draw_rediscretization.py

Every track here is simulated, in body lengths, so the figures show the
idea without depending on a study dataset. The resampling itself is the
package's own ``unwrap.preprocess.rediscretize_trajectory``; the
along-path variant mirrors the bat preprocessing in planar form.

Headings are drawn as compass bearings (zero up the page, clockwise), so a
track that runs up the page has headings near 0°.
"""

import warnings

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Circle

import matplotlib.pyplot as plt
from scipy.special import i0e

from docs_figure_style import (
    AMBER, BLUE, DARK, DATA, GREY, INK, MUTED, PAPER, RULE, THETA, figure_style, ring_axes,
    ring_curve, save,
)
from unwrap.preprocess import rediscretize_trajectory

STEP = 6.0  # step length in body lengths, as in the locust studies


# --------------------------------------------------------------------------
# Simulation and resampling helpers


def true_path(n=4000, ds=0.02, persistence=0.35, pull=0.15, seed=3):
    """A smooth path with a heading that wanders around 'up the page'.

    The heading (Cartesian, radians) follows a mean-reverting random walk in
    distance travelled: ``pull`` per body length draws it back towards
    straight up, and ``persistence`` sets its diffusion per square root of a
    body length. The path is directed but curves.
    """
    rng = np.random.default_rng(seed)
    theta = np.empty(n)
    theta[0] = np.pi / 2
    kicks = rng.normal(0, persistence * np.sqrt(ds), n)
    for i in range(1, n):
        theta[i] = theta[i - 1] + pull * ds * (np.pi / 2 - theta[i - 1]) + kicks[i]
    x = np.concatenate([[0], np.cumsum(ds * np.cos(theta[:-1]))])
    y = np.concatenate([[0], np.cumsum(ds * np.sin(theta[:-1]))])
    s = np.arange(n) * ds
    return x, y, s


def sample_in_time(x, y, s, speed, dt, noise, seed=0):
    """Fixes at a constant time interval: the distance between fixes follows speed."""
    rng = np.random.default_rng(seed)
    pos = np.concatenate([[0], np.cumsum(speed * dt)])
    pos = pos[pos <= s[-1]]
    xt = np.interp(pos, s, x) + rng.normal(0, noise, pos.size)
    yt = np.interp(pos, s, y) + rng.normal(0, noise, pos.size)
    return xt, yt


def resample(x, y, step):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return rediscretize_trajectory(x, y, step, tolerance=step / 2000)


def along_path(x, y, step):
    """Points every ``step`` of distance travelled along the polyline."""
    cum = np.concatenate([[0], np.cumsum(np.hypot(np.diff(x), np.diff(y)))])
    targets = np.arange(0, cum[-1] + 1e-9, step)
    return np.interp(targets, cum, x), np.interp(targets, cum, y)


def bearings(x, y):
    """Compass bearings in degrees of consecutive displacements."""
    return np.rad2deg(np.arctan2(np.diff(x), np.diff(y)))


def mrl(deg_values):
    a = np.deg2rad(deg_values)
    return np.hypot(np.cos(a).mean(), np.sin(a).mean())


# --------------------------------------------------------------------------
# Drawing helpers


def track_axes(ax):
    ax.set_aspect("equal")
    ax.axis("off")


def stacked_rim(ax, values_deg, color, *, bin_deg=6, r0=None, dr=0.085, s=9):
    """Headings as dots on the rim, stacked outward within each bin."""
    r0 = ax._rim if r0 is None else r0
    bins = np.round(np.asarray(values_deg) / bin_deg) * bin_deg
    centres, counts = np.unique(bins, return_counts=True)
    for c, k in zip(centres, counts):
        r = r0 + dr * np.arange(k)
        ax.scatter(np.full(k, np.deg2rad(c)), r, s=s, color=color, lw=0,
                   zorder=6, clip_on=False)


def step_arrows(ax, x, y, color, lw=1.4, zorder=4):
    for i in range(len(x) - 1):
        ax.annotate("", xy=(x[i + 1], y[i + 1]), xytext=(x[i], y[i]),
                    arrowprops=dict(arrowstyle="-|>", color=color, lw=lw,
                                    mutation_scale=9, shrinkA=0, shrinkB=0),
                    zorder=zorder)


def panel_label(ax, letter, title, x=0.0, y=1.02):
    ax.annotate(letter, (x, y), xycoords="axes fraction", weight="bold", size=11,
                ha="left", va="bottom")
    ax.annotate(title, (x, y), xycoords="axes fraction", xytext=(11, 0),
                textcoords="offset points", size=10, ha="left", va="bottom")


def circular_kde(values_deg, kappa=20.0, theta=THETA):
    """Von Mises kernel density of headings (compass degrees) on ``theta``."""
    a = np.deg2rad(np.asarray(values_deg))[:, None]
    k = np.exp(kappa * (np.cos(theta[None, :] - a) - 1))
    return k.mean(0) / (2 * np.pi * i0e(kappa))


# --------------------------------------------------------------------------
# Figures


def why_figure():
    """Time sampling versus space sampling of one track with a pause."""
    x, y, s = true_path(n=8000, seed=11)
    dt = 0.1
    # Speed in body lengths per second: walking, a slow stretch, a pause, walking.
    speed = np.concatenate([np.full(150, 4.0), np.full(100, 1.0), np.zeros(120),
                            np.full(400, 4.0)])
    xt, yt = sample_in_time(x, y, s, speed, dt, noise=0.08, seed=4)
    xr, yr = resample(xt, yt, STEP)

    b_time = bearings(xt, yt)
    b_space = bearings(xr, yr)

    fig = plt.figure(figsize=(7.8, 3.7), layout="constrained")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1, 1])
    ax = fig.add_subplot(gs[0])
    track_axes(ax)
    shift = 14.0  # draw the resampled copy beside the raw fixes
    ax.plot(xt, yt, color=RULE, lw=0.8, zorder=1)
    ax.scatter(xt, yt, s=5, color=DATA, lw=0, zorder=2)
    ax.plot(xr + shift, yr, color=BLUE, lw=1.2, zorder=3)
    ax.scatter(xr + shift, yr, s=20, color=BLUE, edgecolor=PAPER, lw=0.6, zorder=4)
    pause_start = 251  # first stationary fix
    px, py = xt[pause_start:pause_start + 120].mean(), yt[pause_start:pause_start + 120].mean()
    ax.annotate("pause:\n120 fixes", (px - 1.2, py), xytext=(-14, 0),
                textcoords="offset points", ha="right", va="center", size=9, color=MUTED,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.7))
    ax.scatter(px, py, s=90, facecolor="none", edgecolor=AMBER, lw=1.2, zorder=5)
    ax.text(xt[0] + 1, yt[0] - 3, "fix every\n0.1 s", ha="right", va="top", size=9,
            color=DATA)
    ax.text(xr[0] + shift - 1, yr[0] - 3, f"every {STEP:g}\nbody lengths", ha="left",
            va="top", size=9, color=BLUE)
    ax.set_xlim(min(xt.min(), xr.min()) - 9, max(xt.max(), xr.max()) + shift + 3)
    ax.set_ylim(yt.min() - 14, yt.max() + 3)
    panel_label(ax, "a", "One track, two samplings")

    dens = [circular_kde(b_time), circular_kde(b_space)]
    scale = 1.2 / max(d.max() for d in dens)
    for k, (vals, d, color, title, letter) in enumerate((
        (b_time, dens[0], DATA, "Heading of every fix", "b"),
        (b_space, dens[1], BLUE, "Heading of every step", "c"),
    )):
        pax = ring_axes(fig, gs[k + 1], rim=2.4)
        ring_curve(pax, d, color, scale=scale)
        pax.annotate(letter, (0.02, 1.04), xycoords="axes fraction", weight="bold",
                     size=11, ha="left", va="bottom")
        pax.annotate(title, (0.02, 1.04), xycoords="axes fraction", xytext=(11, 0),
                     textcoords="offset points", size=10, ha="left", va="bottom")
        pax.text(0.5, -0.04, f"n = {len(vals)} headings\nMRL = {mrl(vals):.2f}",
                 transform=pax.transAxes, ha="center", va="top", size=9, color=color)
    save(fig, "rediscretization-why",
         "Headings from every fix versus headings from equal steps",
         "A simulated track sampled every 0.1 seconds, with a slow stretch and a pause. "
         "The fixes crowd together where the animal is slow or stopped. Headings taken "
         f"between consecutive fixes number {len(b_time)} and scatter around the whole "
         f"circle, with a mean resultant length of {mrl(b_time):.2f}, because during "
         "the pause tracking noise alone sets the heading. Resampling the same track "
         f"every {STEP:g} body lengths gives {len(b_space)} headings clustered near 0 "
         f"degrees, with a mean resultant length of {mrl(b_space):.2f}.")
    return len(b_time), mrl(b_time), len(b_space), mrl(b_space)


def how_figure():
    """The walk: dense interpolation, a circle of one step, the crossing."""
    rng = np.random.default_rng(7)
    # A short curved track with irregularly spaced raw fixes.
    u = np.linspace(0, 1, 9)
    u[1:-1] += rng.uniform(-0.05, 0.05, 7)
    xs = 9 * np.sin(2.2 * u) - 2 * u
    ys = 20 * u
    step = 5.0
    xr, yr = resample(xs, ys, step)

    fig, axes = plt.subplots(1, 3, figsize=(7.8, 3.8), layout="constrained",
                             sharex=True, sharey=True)
    for ax in axes:
        track_axes(ax)
        ax.plot(xs, ys, color=RULE, lw=1.0, zorder=1)
        ax.scatter(xs, ys, s=16, color=DATA, lw=0, zorder=3)
    ax = axes[0]
    # Dense interpolation drawn coarser than the real tolerance so it is visible.
    for i in range(len(xs) - 1):
        n = max(int(np.hypot(xs[i + 1] - xs[i], ys[i + 1] - ys[i]) / 0.35), 2)
        ax.scatter(np.linspace(xs[i], xs[i + 1], n), np.linspace(ys[i], ys[i + 1], n),
                   s=3, color=AMBER, lw=0, zorder=2)
    panel_label(ax, "a", "Fill in the track")
    ax.text(0.5, -0.04, f"Raw fixes ({'light' if DARK else 'dark'}) are joined by\n"
            "straight lines and filled with\n"
            "closely spaced points (amber).", transform=ax.transAxes, ha="center",
            va="top", size=8.5, color=MUTED)

    ax = axes[1]
    for i in range(len(xr) - 1):
        ax.add_patch(Circle((xr[i], yr[i]), step, edgecolor=GREY, facecolor="none",
                            lw=0.9, ls=(0, (3, 2)), zorder=2, clip_on=False))
        ax.plot([xr[i], xr[i + 1]], [yr[i], yr[i + 1]], color=GREY, lw=0.8, zorder=2)
    ax.scatter(xr, yr, s=30, color=BLUE, edgecolor=PAPER, lw=0.7, zorder=5)
    ax.annotate("L", ((xr[0] + xr[1]) / 2, (yr[0] + yr[1]) / 2), xytext=(4, -4),
                textcoords="offset points", size=10, style="italic", color=INK)
    panel_label(ax, "b", "Step to the circle")
    ax.text(0.5, -0.04, "From each kept point, the next is\nwhere the track crosses a circle\n"
            "of radius L, the step length.", transform=ax.transAxes, ha="center",
            va="top", size=8.5, color=MUTED)

    ax = axes[2]
    step_arrows(ax, xr, yr, BLUE)
    ax.scatter(xr, yr, s=30, color=BLUE, edgecolor=PAPER, lw=0.7, zorder=5)
    # Heading of the second step as a compass angle from north.
    i = 1
    ax.plot([xr[i], xr[i]], [yr[i], yr[i] + 3.2], color=MUTED, lw=0.8, ls=(0, (2, 2)))
    ang = np.rad2deg(np.arctan2(xr[i + 1] - xr[i], yr[i + 1] - yr[i]))
    t = np.deg2rad(np.linspace(0, ang, 40))
    ax.plot(xr[i] + 2.2 * np.sin(t), yr[i] + 2.2 * np.cos(t), color=AMBER, lw=1.4)
    ax.text(xr[i] + 2.8 * np.sin(np.deg2rad(ang / 2)) + 0.3,
            yr[i] + 2.8 * np.cos(np.deg2rad(ang / 2)) + 0.3,
            "θ", color=AMBER, size=11, ha="left", va="bottom")
    panel_label(ax, "c", "One heading per step")
    ax.text(0.5, -0.04, "The direction of each step,\nmeasured from the kept points,\n"
            "is one heading for the model.", transform=ax.transAxes, ha="center", va="top", size=8.5,
            color=MUTED)
    pad = 2.5
    axes[0].set_xlim(xs.min() - pad, xs.max() + pad)
    axes[0].set_ylim(ys.min() - step - 0.5, ys.max() + pad)
    save(fig, "rediscretization-how",
         "How a track is resampled to equal steps",
         "Three panels on one curved track. First, the irregular raw fixes are joined by "
         "straight lines and filled with closely spaced points. Second, starting from the "
         "first fix, a circle with radius equal to the step length is drawn, and the next "
         "kept point is where the track crosses it; this repeats from each new point. "
         "Third, the kept points are joined by equal-length arrows, and the compass "
         "angle of each arrow is one heading.")


def chord_arc_figure():
    """Straight-line separation versus distance along the path on a curvy track."""
    tt = np.linspace(0, 1, 800)
    xs = 6 * np.sin(3 * np.pi * tt)
    ys = 40 * tt
    step = 6.0
    xc, yc = resample(xs, ys, step)
    xa, ya = along_path(xs, ys, step)
    path_len = np.hypot(np.diff(xs), np.diff(ys)).sum()

    fig, axes = plt.subplots(1, 2, figsize=(6.6, 4.0), layout="constrained",
                             sharex=True, sharey=True)
    for ax, (px, py, title, letter, note) in zip(axes, (
        (xc, yc, "Straight-line separation", "a",
         f"{len(xc) - 1} steps, each {step:g} apart in a straight line.\n"
         "On bends, more path lies between\nthe points (locust studies)."),
        (xa, ya, "Distance along the path", "b",
         f"{len(xa) - 1} steps, each {step:g} of travel.\n"
         f"On bends, the points sit closer\nthan {step:g} (bat study)."),
    )):
        track_axes(ax)
        ax.plot(xs, ys, color=RULE, lw=1.2, zorder=1)
        step_arrows(ax, px, py, BLUE, lw=1.2)
        ax.scatter(px, py, s=22, color=BLUE, edgecolor=PAPER, lw=0.6, zorder=5)
        panel_label(ax, letter, title, x=0.08)
        ax.text(0.5, -0.03, note, transform=ax.transAxes, ha="center", va="top", size=8.5,
                color=MUTED)
    save(fig, "rediscretization-chord-arc",
         "Two ways to measure a step on a curving track",
         f"The same winding track, {path_len:.0f} body lengths long, resampled with a step "
         f"of {step:g}. Measured as straight-line separation it gives {len(xc) - 1} "
         "steps whose arrows cut across the bends. Measured as distance along the path it "
         f"gives {len(xa) - 1} steps; on the bends the arrows are shorter than the step "
         "because the path between the points is curved.")


def step_length_figure():
    """Trade-offs when choosing the step length, from many simulated tracks."""
    steps = np.array([0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 16, 24])
    noise = 0.15
    err, persist, count = [], [], []
    tracks = []
    for seed in range(40):
        x, y, s = true_path(n=6000, ds=0.02, seed=100 + seed)
        speed = np.full(5000, 3.0)
        rng_t = sample_in_time(x, y, s, speed, 0.05, noise=0.0, seed=seed)
        noisy = (rng_t[0] + np.random.default_rng(1000 + seed).normal(0, noise, rng_t[0].size),
                 rng_t[1] + np.random.default_rng(2000 + seed).normal(0, noise, rng_t[1].size))
        tracks.append((rng_t, noisy))
    for L in steps:
        e_all, p_all, c_all = [], [], []
        for (tx, ty), (nx, ny) in tracks:
            # Heading error: same along-path targets on the true and the noisy track.
            xa, ya = along_path(tx, ty, L)
            cum = np.concatenate([[0], np.cumsum(np.hypot(np.diff(tx), np.diff(ty)))])
            targets = np.arange(0, cum[-1] + 1e-9, L)
            idx = np.clip(np.searchsorted(cum, targets), 0, len(tx) - 1)
            bt = np.deg2rad(bearings(tx[idx], ty[idx]))
            bn = np.deg2rad(bearings(nx[idx], ny[idx]))
            e_all.append(np.angle(np.exp(1j * (bn - bt))))
            # Dependence: lag-one correlation of the true headings' sines
            # (deviations from the track's preferred direction, 0 degrees).
            p_all.append(np.sin(bt))
            c_all.append(len(bt))
        e = np.concatenate(e_all)
        err.append(np.rad2deg(np.sqrt(-2 * np.log(np.hypot(np.cos(e).mean(),
                                                            np.sin(e).mean())))))
        num = sum((p[:-1] * p[1:]).sum() for p in p_all)
        den = sum((p[:-1] ** 2).sum() for p in p_all)
        persist.append(num / den)
        count.append(np.mean(c_all))
    err, persist, count = map(np.asarray, (err, persist, count))

    fig, axes = plt.subplots(1, 3, figsize=(7.8, 2.8), layout="constrained")
    specs = (
        (err, "Heading error from\ntracking noise (circ. SD)", "a", AMBER,
         lambda v: f"{v:.0f}°"),
        (persist, "Correlation between\nsuccessive headings", "b", GREY,
         lambda v: f"{v:.2f}"),
        (count, "Headings per track", "c", BLUE, lambda v: f"{v:.0f}"),
    )
    for ax, (vals, ylabel, letter, color, fmt) in zip(axes, specs):
        ax.plot(steps, vals, color=color, lw=1.8)
        ax.scatter(steps, vals, color=color, s=12, zorder=3)
        ax.set_xscale("log")
        ax.set_xticks([0.25, 1, 4, 16], ["0.25", "1", "4", "16"])
        ax.minorticks_off()
        ax.axvline(STEP, color=RULE, lw=1, ls=(0, (3, 2)), zorder=0)
        ax.set_xlabel("Step length (body lengths)")
        ax.set_title(ylabel, size=9.5, weight="normal", loc="left")
        ax.text(-0.02, 1.2, letter, transform=ax.transAxes, weight="bold", size=11,
                ha="right", va="bottom")
        k = int(np.flatnonzero(steps == STEP)[0])
        ax.annotate(fmt(vals[k]), (STEP, vals[k]), xytext=(5, 5), textcoords="offset points",
                    size=8.5, color=color)
    axes[0].set_ylim(0, None)
    axes[1].set_ylim(min(0, persist.min() - 0.05), 1.02)
    axes[1].axhline(0, color=RULE, lw=0.6, zorder=0)
    axes[2].set_ylim(0, None)
    save(fig, "rediscretization-step-length",
         "What the step length trades off",
         "Three curves against step length on a log scale, from forty simulated tracks "
         f"with {noise} body lengths of tracking noise. The heading error caused by "
         f"tracking noise falls from {err[0]:.0f} degrees at a quarter body length to "
         f"{err[steps == STEP][0]:.0f} degrees at {STEP:g} body lengths. The correlation "
         f"between successive headings falls from {persist[0]:.2f} to "
         f"{persist[steps == STEP][0]:.2f} at {STEP:g} body lengths and keeps falling. "
         f"The number of headings per track falls in proportion, from {count[0]:.0f} to "
         f"{count[steps == STEP][0]:.0f}. A dashed line marks {STEP:g} body lengths.")
    return dict(zip(steps, zip(err, persist, count)))


def main():
    with figure_style():
        print("why:", why_figure())
        how_figure()
        chord_arc_figure()
        print("step length:", step_length_figure())


if __name__ == "__main__":
    main()
