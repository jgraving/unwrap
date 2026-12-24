"""Regenerate the figures for docs/rediscretization.md.

Run from the repository root with Arial installed (see AGENTS.md):

    python website/diagrams/draw_rediscretization.py

Every track here is simulated, in body lengths, so the figures show the
idea without depending on a study dataset. The resampling itself is the
package's own ``unwrap.trajectory.rediscretize_trajectory``, which measures
the step as straight-line distance between kept points.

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
from unwrap.trajectory import rediscretize_trajectory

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
        return rediscretize_trajectory(x, y, step, tolerance=step / 2000, method="nearest")


def bearings(x, y):
    """Compass bearings in degrees of consecutive displacements."""
    return np.rad2deg(np.arctan2(np.diff(x), np.diff(y)))


def mrl(deg_values):
    a = np.deg2rad(deg_values)
    return np.hypot(np.cos(a).mean(), np.sin(a).mean())


# --------------------------------------------------------------------------
# Measures of the correlation between steps, pooled over animals
#
# ``tracks`` is a list of arrays of headings in radians, one per animal.


def heading_correlation(tracks):
    """Mean cosine of the difference between successive headings."""
    num = sum(np.cos(np.diff(h)).sum() for h in tracks)
    return num / sum(len(h) - 1 for h in tracks)


def centred_correlation(tracks):
    """Lag-one autocorrelation of the unit heading vectors after subtracting
    each animal's mean resultant vector."""
    num = den = 0.0
    for h in tracks:
        e = np.exp(1j * h)
        e = e - e.mean()
        num += (e[:-1] * np.conj(e[1:])).real.sum()
        den += (np.abs(e) ** 2).sum()
    return num / den


def turning_correlation(tracks):
    """Pearson correlation between the sines of successive turns."""
    x, y = [], []
    for h in tracks:
        t = np.sin(np.angle(np.exp(1j * np.diff(h))))
        x.append(t[:-1])
        y.append(t[1:])
    return float(np.corrcoef(np.concatenate(x), np.concatenate(y))[0, 1])


def shuffle_headings(tracks, rng):
    """Each animal's headings permuted among its own steps."""
    return [rng.permutation(h) for h in tracks]


def shuffle_turns(tracks, rng):
    """Each animal's turns permuted, and its headings rebuilt from them."""
    out = []
    for h in tracks:
        t = rng.permutation(np.angle(np.exp(1j * np.diff(h))))
        out.append(h[0] + np.concatenate([[0.0], np.cumsum(t)]))
    return out


def null_band(stat, tracks, shuffle, n=200, seed=0, prob=0.9):
    """Mean and central ``prob`` range of ``stat`` over ``n`` shuffles."""
    rng = np.random.default_rng(seed)
    v = np.array([stat(shuffle(tracks, rng)) for _ in range(n)])
    lo, hi = np.quantile(v, [(1 - prob) / 2, (1 + prob) / 2])
    return v.mean(), lo, hi


def simulated_headings(resultant, rho, n_animals=30, n_steps=40, seed=0):
    """Headings of animals heading up the page (0 rad) with mean resultant
    length ``resultant``: a wrapped Gaussian AR(1) with lag-one correlation
    ``rho`` (0 gives independent steps)."""
    rng = np.random.default_rng(seed)
    sd = np.sqrt(-2 * np.log(resultant))
    tracks = []
    for _ in range(n_animals):
        x = np.empty(n_steps)
        x[0] = rng.normal(0, sd)
        for t in range(1, n_steps):
            x[t] = rho * x[t - 1] + np.sqrt(1 - rho ** 2) * rng.normal(0, sd)
        tracks.append(x)
    return tracks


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


def correlation_measures_figure():
    """What three measures of correlation between steps read on animals
    whose steps are independent or correlated, as directedness rises."""
    levels = np.linspace(0.1, 0.95, 12)
    series = {0.0: BLUE, 0.5: AMBER}
    stats = (heading_correlation, centred_correlation, turning_correlation)
    obs = {rho: np.zeros((len(stats), len(levels))) for rho in series}
    nulls = {rho: np.zeros((len(stats), len(levels), 3)) for rho in series}
    turns = {rho: np.zeros((len(levels), 3)) for rho in series}
    for rho in series:
        for k, R in enumerate(levels):
            tr = simulated_headings(R, rho, seed=10 + k)
            for m, f in enumerate(stats):
                obs[rho][m, k] = f(tr)
                nulls[rho][m, k] = null_band(f, tr, shuffle_headings, seed=k)
            turns[rho][k] = null_band(turning_correlation, tr, shuffle_turns, seed=k)

    fig = plt.figure(figsize=(7.8, 5.4), layout="constrained")
    gs = fig.add_gridspec(2, 3, height_ratios=[1.05, 1])
    # a: one example animal of each kind, at the same directedness
    ax = fig.add_subplot(gs[0, :])
    track_axes(ax)
    R_ex = 0.8
    for off, (rho, label) in zip((0.0, 30.0), ((0.0, "independent steps"),
                                               (0.5, "correlated steps"))):
        h = simulated_headings(R_ex, rho, n_animals=1, n_steps=40, seed=7)[0]
        x = np.concatenate([[0], np.cumsum(np.cos(h))])   # across the page
        y = np.concatenate([[0], np.cumsum(np.sin(h))])
        x, y = y + off, x  # heading 0 runs up the page
        ax.plot(x, y, color=series[rho], lw=1.4, zorder=2)
        ax.scatter(x, y, s=10, color=series[rho], lw=0, zorder=3)
        ax.text(x[0], y[0] - 2.5, f"{label}\ndirectedness {mrl(np.rad2deg(h)):.2f}",
                ha="center", va="top", size=9, color=series[rho])
    ax.set_ylim(-10, None)
    panel_label(ax, "a", "Two animals heading up the page, 40 steps each")

    titles = ("Heading correlation", "Heading correlation\ncentered per animal",
              "Turning-angle correlation")
    for m, (letter, title) in enumerate(zip("bcd", titles)):
        ax = fig.add_subplot(gs[1, m])
        for rho, color in series.items():
            n = nulls[rho][m]
            ax.fill_between(levels, n[:, 1], n[:, 2], color=GREY, alpha=0.35, lw=0,
                            zorder=1)
            ax.plot(levels, n[:, 0], color=GREY, lw=0.9, ls=(0, (1, 1.5)), zorder=1)
            if m == 2:
                t = turns[rho]
                ax.fill_between(levels, t[:, 1], t[:, 2], color=GREY, alpha=0.18, lw=0,
                                zorder=1)
                ax.plot(levels, t[:, 0], color=GREY, lw=0.9, ls=(0, (4, 2)), zorder=1)
            ax.plot(levels, obs[rho][m], color=color, lw=1.8, zorder=3)
            ax.scatter(levels, obs[rho][m], color=color, s=10, zorder=4)
        ax.axhline(0, color=RULE, lw=0.6, zorder=0)
        ax.set_ylim(-0.6, 1.0)
        ax.set_xlim(0, 1)
        ax.set_xlabel("Directedness")
        ax.set_title(title, size=9.5, weight="normal", loc="left")
        ax.text(-0.02, 1.2 if "\n" in title else 1.1, letter, transform=ax.transAxes,
                weight="bold", size=11, ha="right", va="bottom")
    axes = fig.axes
    axes[1].text(0.97, 0.03, "gray band: headings\nshuffled within animal",
                 transform=axes[1].transAxes, ha="right", va="bottom", size=8.5,
                 color=MUTED)
    axes[3].text(0.03, 0.97, "dashed: turns shuffled\ndotted: headings shuffled",
                 transform=axes[3].transAxes, ha="left", va="top", size=8.5, color=MUTED)
    hi = int(np.argmin(np.abs(levels - 0.8)))
    save(fig, "rediscretization-correlation-measures",
         "Which measure of correlation between steps to use",
         "a: two simulated animals heading up the page with directedness near 0.8, "
         "one whose steps are independent and zig-zag about a straight line, one whose "
         "successive steps are correlated and wander smoothly. b to d: three measures "
         "against directedness for 30 such animals of each kind, with gray 90% bands "
         "for each animal's headings shuffled among its own steps. b: the heading "
         "correlation of independent steps rises from near 0 to "
         f"{obs[0.0][0, -1]:.2f} and lies on its shuffled null, so it measures "
         "directedness; correlated steps sit only a little above it. c: the centered "
         "heading correlation stays at zero for independent steps and at "
         f"{obs[0.5][1, hi]:.2f} for correlated steps at directedness 0.8, with the "
         "null at zero throughout. d: the turning-angle correlation of independent "
         f"steps falls to {obs[0.0][2, -1]:.2f}, along its headings-shuffled null, "
         "while the turns-shuffled null stays at zero.")
    return {rho: obs[rho].round(2) for rho in series}


def step_length_figure():
    """Trade-offs when choosing the step length, from many simulated tracks."""
    steps = np.array([0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 16, 24])
    noise = 0.15
    err, persist, count, band = [], [], [], []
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
            # Heading error: resample the true track at straight-line step L,
            # then read the true and the noisy track at the same samples.
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                _, _, idx = rediscretize_trajectory(tx, ty, L, tolerance=L / 50, method="nearest",
                                                    return_index=True)
            bt = np.deg2rad(bearings(tx[idx], ty[idx]))
            bn = np.deg2rad(bearings(nx[idx], ny[idx]))
            e_all.append(np.angle(np.exp(1j * (bn - bt))))
            # Dependence: headings of the true track, for the turning-angle
            # correlation and its turns-shuffled null.
            p_all.append(bt)
            c_all.append(len(bt))
        e = np.concatenate(e_all)
        err.append(np.rad2deg(np.sqrt(-2 * np.log(np.hypot(np.cos(e).mean(),
                                                            np.sin(e).mean())))))
        persist.append(turning_correlation(p_all))
        band.append(null_band(turning_correlation, p_all, shuffle_turns))
        count.append(np.mean(c_all))
    err, persist, count, band = map(np.asarray, (err, persist, count, band))
    # the shortest step whose turning-angle correlation is inside the null
    chosen = steps[np.flatnonzero(persist <= band[:, 2])[0]]

    fig, axes = plt.subplots(1, 3, figsize=(7.8, 2.8), layout="constrained")
    specs = (
        (err, "Heading error from\ntracking noise (circ. SD)", "a", AMBER,
         lambda v: f"{v:.0f}°"),
        (persist, "Turning-angle\ncorrelation", "b", BLUE,
         lambda v: f"{v:.2f}"),
        (count, "Headings per track", "c", DATA, lambda v: f"{v:.0f}"),
    )
    ax = axes[1]
    ax.fill_between(steps, band[:, 1], band[:, 2], color=GREY, alpha=0.35, lw=0, zorder=1)
    ax.plot(steps, band[:, 0], color=GREY, lw=0.9, ls=(0, (4, 2)), zorder=1)
    ax.text(steps[0], -0.06, "turns shuffled", ha="left", va="top", size=8.5, color=MUTED)
    ax.annotate(f"shortest step inside\nthe null: {chosen:g}", (chosen, persist[steps == chosen][0]),
                xytext=(0, 34), textcoords="offset points", ha="center", size=8.5,
                color=BLUE, arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.7))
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
        if letter != "b":
            k = int(np.flatnonzero(steps == STEP)[0])
            ax.annotate(fmt(vals[k]), (STEP, vals[k]), xytext=(5, 5),
                        textcoords="offset points", size=8.5, color=color)
    axes[0].set_ylim(0, None)
    axes[1].set_ylim(min(-0.2, persist.min() - 0.05), 1.02)
    axes[1].axhline(0, color=RULE, lw=0.6, zorder=0)
    axes[2].set_ylim(0, None)
    save(fig, "rediscretization-step-length",
         "What the step length trades off",
         "Three curves against step length on a log scale, from forty simulated tracks "
         f"with {noise} body lengths of tracking noise. The heading error caused by "
         f"tracking noise falls from {err[0]:.0f} degrees at a quarter body length to "
         f"{err[steps == STEP][0]:.0f} degrees at {STEP:g} body lengths. The correlation "
         f"between successive turning angles falls from {persist[0]:.2f} to inside a gray "
         "90% band for the same turns shuffled within each track, first at "
         f"{chosen:g} body lengths. "
         f"The number of headings per track falls in proportion, from {count[0]:.0f} to "
         f"{count[steps == STEP][0]:.0f}. A dashed line marks {STEP:g} body lengths.")
    return chosen, dict(zip(steps, zip(err.round(1), persist.round(2), band[:, 2].round(2),
                                       count.round(0))))


def main():
    with figure_style():
        print("why:", why_figure())
        how_figure()
        print("step length:", step_length_figure())
        print("measures:", correlation_measures_figure())


if __name__ == "__main__":
    main()
