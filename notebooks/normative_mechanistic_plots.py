"""Figure helpers for the normative_mechanistic example notebook.

The notebook defines the models and runs every simulation (the von Mises
steering policy, the circular Kalman filter, the ring attractor, the spin
model and the two-goal heading posterior); the simulations *are* the
analysis, so they stay inline. This module only draws the figures from
their results and exports them.

Style and saving follow the shared house convention from ``unwrap.plots``:
figures render at display resolution (100 dpi) in the notebook cell and are
saved as 300 dpi vector files under ``<repo>/figures/normative_mechanistic/``.
Every public figure function accepts a ``save`` flag (on by default) and an
explicit repo-relative ``save_path`` (the notebook always passes it); the
written files are gitignored.
"""
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib import colormaps
from scipy.stats import vonmises

from unwrap import plots as _plots

#: Colours by role (house style): reference grey, treatment amber, estimate
#: blue, observations dark grey.
GREY = "#9e9e9e"
AMBER = "#f4a300"
BLUE = "#2f64ad"
DARK = "#3a3a3a"

#: Publication figures for this study live in
#: <repo>/figures/normative_mechanistic/, anchored on this file's location so
#: the output does not depend on the kernel cwd (the notebook may run from
#: notebooks/ or from the repository root).
FIG_DIR = Path(__file__).resolve().parent.parent / "figures" / "normative_mechanistic"

FONT_SIZE = 7
AX_LW = 0.8
LINE_LW = 1.0
TICK_LW = 0.8
TICK_LEN = 2.5

#: Study-specific rcParams on top of the house style (the house style
#: already sets Arial, the 100/300 dpi tiers, the type-42 PDF outlines
#: and white figures).
_EXTRA_RC = {
    "mathtext.fontset": "stix",
    "mathtext.default": "it",
    "font.size": FONT_SIZE,
    "axes.labelsize": FONT_SIZE,
    "axes.titlesize": FONT_SIZE,
    "legend.fontsize": FONT_SIZE,
    "xtick.labelsize": FONT_SIZE,
    "ytick.labelsize": FONT_SIZE,
    "axes.linewidth": AX_LW,
    "lines.linewidth": LINE_LW,
    "xtick.major.width": TICK_LW,
    "ytick.major.width": TICK_LW,
    "xtick.major.size": TICK_LEN,
    "ytick.major.size": TICK_LEN,
    "svg.fonttype": "path",
}


def set_style():
    """Consistent figure style across the notebook (house style + the
    study's small type/line additions; figures under ``FIG_DIR``)."""
    _plots.set_style(FIG_DIR, _EXTRA_RC)


def _save(fig, save, save_path):
    """Write ``fig`` to ``save_path`` (a repo-relative path such as
    ``figures/normative_mechanistic/x.svg``) through the house two-res saver.
    The file format follows the path's suffix."""
    if not save:
        return
    _plots.save_by_path(fig, FIG_DIR, save_path)


def _clean_axis(ax):
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)


def plot_navigation(x_start, target, kappas, theta_grid, radials, trajectories,
                    R_policy=1.75, amp=1.0, *, save=True,
                    save_path="figures/normative_mechanistic/vonmises_navigation.pdf"):
    """Two-row figure: the exact von Mises density as a radial modulation
    (top) and 10 stepwise Monte-Carlo trajectories (bottom), one column per
    concentration in ``kappas``.

    Parameters
    ----------
    x_start, target : array of shape (2,)
        Policy origin and goal.
    kappas : array of shape (K,)
        Concentrations, one column each.
    theta_grid : array of shape (T,)
        Angles on which the radial profile was evaluated.
    radials : list of K arrays of shape (T,)
        Radii of the density modulation at each ``theta_grid`` value.
    trajectories : list of K arrays of shape (T_steps + 1, M, 2)
        Simulated trajectories for each concentration.
    """
    n = len(kappas)
    mu0 = np.arctan2(target[1] - x_start[1], target[0] - x_start[0])
    Rmax = R_policy + amp
    goal_dir = np.array([np.cos(mu0), np.sin(mu0)], dtype=np.float32)
    target_top = x_start + (Rmax + 0.22) * goal_dir  # marker just outside the curve

    fig, axes = plt.subplots(2, n, figsize=(1.10 * n, 2.20), squeeze=False)

    # --- Row 0: exact von Mises PDF as a radial modulation ---
    for i, kappa in enumerate(kappas):
        ax = axes[0, i]
        xs = x_start[0] + radials[i] * np.cos(theta_grid)
        ys = x_start[1] + radials[i] * np.sin(theta_grid)
        ax.plot(xs, ys, color="k", lw=1.1, zorder=3)
        ax.add_patch(Circle(xy=x_start, radius=R_policy, fill=False, lw=AX_LW,
                            ec="k", alpha=0.95))
        ax.plot(x_start[0], x_start[1], "o", ms=2.2, c="k", zorder=5)
        ax.plot(target_top[0], target_top[1], "^", ms=3.5, c="k", zorder=5)
        ax.set_title(rf"$\kappa={float(kappa):g}$", pad=2)
        ax.set_aspect("equal", adjustable="box")
        _clean_axis(ax)
        pad = 0.30
        ax.set_xlim(x_start[0] - Rmax - pad, x_start[0] + Rmax + pad)
        ax.set_ylim(x_start[1] - Rmax - pad, x_start[1] + Rmax + pad)

    # --- Row 1: trajectories by stepwise von Mises sampling ---
    label_idx = 1
    for i, kappa in enumerate(kappas):
        ax = axes[1, i]
        pos = trajectories[i]
        M = pos.shape[1]
        # matplotlib.cm.get_cmap(name, lut) was removed in matplotlib 3.9;
        # colormaps[name].resampled(lut) is the same colormap.
        cmap = colormaps["tab10" if M <= 10 else "tab20"].resampled(M)
        for j in range(M):
            ax.plot(pos[:, j, 0], pos[:, j, 1], lw=0.55, alpha=0.95,
                    color=cmap(j), zorder=2)
        ax.plot(x_start[0], x_start[1], "o", ms=3.4, c="k", zorder=5)
        ax.plot(target[0], target[1], "^", ms=4.0, c="k", zorder=5)
        if i == label_idx:
            ax.annotate(r"Start $\mathbf{x}$", xy=(x_start[0], x_start[1]),
                        xytext=(8, 0), textcoords="offset points", ha="left",
                        va="center")
            ax.annotate(r"Target $\mathbf{g}$", xy=(target[0], target[1]),
                        xytext=(8, 0), textcoords="offset points", ha="left",
                        va="center")
        ax.set_aspect("equal", adjustable="box")
        _clean_axis(ax)
        ax.set_xlim(-7.5, 7.5)
        ax.set_ylim(-3.5, 10.8)

    axes[0, 0].set_ylabel("Policy density", labelpad=4)
    axes[1, 0].set_ylabel("Trajectories", labelpad=4)
    fig.subplots_adjust(left=0.10, right=0.995, bottom=0.06, top=0.93,
                        wspace=0.22, hspace=0.10)

    _save(fig, save, save_path)
    return fig


def _spines(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(direction="out")


def _shade_dark(ax, t, lit):
    """Grey spans where no landmark cue is available."""
    dark = ~np.asarray(lit, bool)
    edges = np.flatnonzero(np.diff(np.r_[0, dark.astype(int), 0]))
    for a, b in zip(edges[::2], edges[1::2]):
        ax.axvspan(t[a], t[min(b, len(t) - 1)], color="#ececec", lw=0, zorder=0)


def plot_belief(t, phi, lit, mu_filter, kappa_filter, pref, rates, x_net, *,
                prob=0.9, save=True,
                save_path="figures/normative_mechanistic/heading_belief.pdf"):
    """Three rows on a shared time axis.

    (a) True heading (dark grey), the circular Kalman filter's belief (blue
    line, with the central ``prob`` interval of the von Mises belief) and the
    ring attractor's population-vector angle (amber, dashed).
    (b) Ring activity, neurons ordered by preferred direction.
    (c) Certainty: the filter's kappa and the length of the ring's
    population vector.
    Grey spans mark darkness (no landmark cue).
    """
    t = np.asarray(t)
    half = vonmises.ppf(0.5 + prob / 2, np.maximum(kappa_filter, 1e-6))
    centre = np.unwrap(mu_filter)
    mu_net = np.arctan2(x_net[:, 1], x_net[:, 0])
    k_net = np.hypot(x_net[:, 0], x_net[:, 1])

    fig, axes = plt.subplots(3, 1, figsize=(4.6, 3.9), sharex=True,
                             gridspec_kw=dict(height_ratios=[1.2, 1.0, 0.8]))
    ax = axes[0]
    _shade_dark(ax, t, lit)
    _plots.plot_wrapped_band(ax, t, centre, centre - half, centre + half,
                             color=BLUE, lw=1.0, alpha=0.22,
                             label="Filter belief", band_label=f"{int(prob * 100)}% interval")
    _plots.plot_wrapped_band(ax, t, np.unwrap(mu_net), color=AMBER, lw=0.9,
                             ls=(0, (3, 1.5)), label="Ring readout")
    ax.plot(t, _plots.wrap_into(np.degrees(phi)), ".", ms=1.0, color=DARK,
            label="True heading", zorder=4)
    ax.set_yticks([-180, -90, 0, 90, 180])
    ax.set_ylabel("Heading (°)")
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False,
              handlelength=1.6, borderaxespad=0)
    _spines(ax)

    ax = axes[1]
    deg = np.degrees(pref)
    ax.pcolormesh(t, deg, rates.T, cmap="Greys", shading="nearest",
                  rasterized=True)
    ax.plot(t, _plots.wrap_into(np.degrees(mu_net), lower=0.0), ".", ms=0.6,
            color=AMBER)
    ax.set_ylim(0, 360)
    ax.set_yticks([0, 90, 180, 270, 360])
    ax.set_ylabel("Preferred\ndirection (°)")
    _spines(ax)

    ax = axes[2]
    _shade_dark(ax, t, lit)
    ax.plot(t, kappa_filter, color=BLUE, lw=1.0, label=r"Filter $\kappa$")
    ax.plot(t, k_net, color=AMBER, lw=0.9, ls=(0, (3, 1.5)),
            label="Ring bump amplitude")
    ax.set_ylim(0, None)
    ax.set_ylabel("Certainty")
    ax.set_xlabel("Time")
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False,
              handlelength=1.6, borderaxespad=0)
    _spines(ax)
    for a, lab in zip(axes, "abc"):
        a.text(-0.16, 1.0, lab, transform=a.transAxes, fontweight="bold",
               va="top")
    fig.subplots_adjust(left=0.14, right=0.70, bottom=0.10, top=0.98,
                        hspace=0.18)
    _save(fig, save, save_path)
    return fig


def _subtended_angle(X, Y, targets):
    d0 = np.stack([targets[0, 0] - X, targets[0, 1] - Y])
    d1 = np.stack([targets[1, 0] - X, targets[1, 1] - Y])
    c = (d0 * d1).sum(0) / (np.hypot(*d0) * np.hypot(*d1))
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def plot_spin_paths(targets, start, results, *, save=True,
                    save_path="figures/normative_mechanistic/spin_paths.pdf"):
    """One panel per kernel exponent: paths of the spin-model agent toward
    two targets. The dashed grey curve is where the targets subtend the angle
    at which the coupling kernel changes sign; the solid blue curve is where
    they subtend the median split angle of the simulated paths.

    ``results`` is a list of dicts with keys ``nu``, ``paths`` (list of
    arrays of shape (n, 2)), ``kernel_zero`` and ``split`` (degrees).
    """
    targets = np.asarray(targets, float)
    n = len(results)
    fig, axes = plt.subplots(1, n, figsize=(1.75 * n, 2.3), squeeze=False)
    xs = np.linspace(-1.6, 1.6, 321)
    ys = np.linspace(start[1] - 0.3, targets[:, 1].max() + 0.3, 401)
    X, Y = np.meshgrid(xs, ys)
    ang = _subtended_angle(X, Y, targets)
    for ax, res in zip(axes[0], results):
        ax.contour(X, Y, ang, levels=[res["kernel_zero"]], colors=GREY,
                   linewidths=0.8, linestyles="--")
        if np.isfinite(res["split"]):
            ax.contour(X, Y, ang, levels=[res["split"]], colors=BLUE,
                       linewidths=0.8)
        for p in res["paths"]:
            ax.plot(p[:, 0], p[:, 1], color=DARK, lw=0.45, alpha=0.6)
        ax.plot(*start, "o", ms=3.0, c="k", zorder=5)
        ax.plot(targets[:, 0], targets[:, 1], "^", ms=4.0, c="k", zorder=5)
        ax.set_title(rf"$\nu={res['nu']:g}$: kernel sign change "
                     rf"{res['kernel_zero']:.0f}°" "\n"
                     rf"median split {res['split']:.0f}°", pad=3)
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlim(xs[0], xs[-1])
        ax.set_ylim(ys[0], ys[-1])
        _clean_axis(ax)
    fig.subplots_adjust(left=0.02, right=0.98, bottom=0.02, top=0.84,
                        wspace=0.1)
    _save(fig, save, save_path)
    return fig


def _ring(ax, grid, density, scale, **kw):
    """Density drawn outward from a ring at radius 1, zero at the top and
    clockwise (house ring-plot convention)."""
    r = 1.0 + scale * density
    return ax.plot(r * np.sin(grid), r * np.cos(grid), **kw)


def plot_goal_mixture(grid, k, seps, mixtures, fits, sep_curve, kappa_curve,
                      threshold, *, save=True,
                      save_path="figures/normative_mechanistic/goal_mixture.pdf"):
    """Left: the heading posterior with an unknown goal (two-component von
    Mises mixture, dark grey) and the single von Mises fitted to it by
    maximum likelihood (blue, dashed), for a few goal separations. Right:
    the fitted concentration against separation, with the separation at
    which the posterior becomes bimodal.

    ``fits`` is a list of (mu, kappa) pairs, one per separation.
    """
    n = len(seps)
    fig = plt.figure(figsize=(1.15 * n + 1.9, 1.75))
    gs = fig.add_gridspec(1, n + 1, width_ratios=[1] * n + [1.55],
                          left=0.01, right=0.98, bottom=0.22, top=0.86,
                          wspace=0.15)
    peak = max(m.max() for m in mixtures)
    scale = 0.9 / peak
    circle = np.linspace(0, 2 * np.pi, 361)
    for i, (sep, mix, (mu, kap)) in enumerate(zip(seps, mixtures, fits)):
        ax = fig.add_subplot(gs[0, i])
        ax.plot(np.sin(circle), np.cos(circle), color=GREY, lw=0.6)
        _ring(ax, grid, mix, scale, color=DARK, lw=1.0)
        fit = np.exp(kap * (np.cos(grid - mu) - 1)) / (2 * np.pi * np.i0(kap) * np.exp(-kap))
        _ring(ax, grid, fit, scale, color=BLUE, lw=0.9, ls=(0, (3, 1.5)))
        for g in (-sep / 2, sep / 2):
            ax.plot(2.05 * np.sin(g), 2.05 * np.cos(g), "^", ms=3.0, c="k")
        ax.set_title(f"Goals {np.degrees(sep):.0f}° apart\n"
                     rf"fitted $\kappa$ = {kap:.1f}", pad=2)
        ax.set_aspect("equal")
        ax.set_xlim(-2.2, 2.2)
        ax.set_ylim(-2.2, 2.3)
        _clean_axis(ax)
    ax = fig.add_subplot(gs[0, n])
    ax.plot(np.degrees(sep_curve), kappa_curve, color=BLUE, lw=1.0)
    ax.axhline(k, color=GREY, lw=0.8, ls="--")
    ax.axvline(np.degrees(threshold), color=DARK, lw=0.6, ls=":")
    ax.text(np.degrees(threshold) + 3, k * 0.97, "bimodal\nfrom here",
            va="top", ha="left")
    ax.text(178, k * 1.02, rf"each goal: $k$ = {k:g}", va="bottom", ha="right",
            color=GREY)
    ax.set_xlim(0, 180)
    ax.set_xticks([0, 45, 90, 135, 180])
    ax.set_ylim(0, k * 1.15)
    ax.set_xlabel("Goal separation (°)")
    ax.set_ylabel(r"Fitted $\kappa$")
    _spines(ax)
    _save(fig, save, save_path)
    return fig
