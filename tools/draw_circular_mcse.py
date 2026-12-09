"""Regenerate the circular MCSE figure for docs/math/diagnostics.md.

Run from the repository root with Arial installed (see AGENTS.md):

    python tools/draw_circular_mcse.py

The figure compares two estimates of the Monte Carlo standard error of the
circular mean of independent draws with the actual spread of that mean over
repeated samples. "Circular SD / sqrt(ESS)" is the earlier estimate;
"MCSE of sin / rho" is unwrap.circular.circular_mcse. Every number is
simulated here (n = 1024 draws per sample, fixed seed).
"""

import numpy as np
from matplotlib.patches import Circle
from scipy import stats
from scipy.special import i0e, i1e, ive

import matplotlib.pyplot as plt
from docs_figure_style import PAPER, AMBER, BLUE, DATA, GREY, INK, MUTED, RULE, figure_style, save

N = 1024
REPS = 4000
rng = np.random.default_rng(20261207)


def cmean(a, axis=-1):
    return np.arctan2(np.sin(a).mean(axis=axis), np.cos(a).mean(axis=axis))


def old_se(a):
    """Circular SD over sqrt(n), for each row of independent draws."""
    return stats.circstd(a, high=np.pi, low=-np.pi, axis=-1) / np.sqrt(a.shape[-1])


def new_se(a):
    """SD of sin(d) over sqrt(n), divided by rho, for each row."""
    d = np.angle(np.exp(1j * (a - cmean(a)[..., None])))
    return np.std(np.sin(d), axis=-1, ddof=1) / np.sqrt(a.shape[-1]) / np.cos(d).mean(axis=-1)


def two_directions(half_gap_deg, reps=REPS):
    h = np.deg2rad(half_gap_deg)
    return rng.choice([-h, h], size=(reps, N))


def von_mises(kappa, reps=REPS):
    return rng.vonmises(0.0, kappa, size=(reps, N))


def compare(draws):
    actual = np.std(np.angle(np.exp(1j * cmean(draws))))
    return actual, np.median(old_se(draws)), np.median(new_se(draws))


def dial(ax):
    ax.set(aspect="equal", xlim=(-1.45, 1.45), ylim=(-1.25, 1.45))
    ax.axis("off")
    ax.add_patch(Circle((0, 0), 1, edgecolor=RULE, facecolor="none", lw=0.9))


def panel_draws(ax):
    dial(ax)
    # Compass convention: zero at the top, clockwise.
    for sign in (-1, 1):
        x, y = np.sin(sign * np.pi / 3), np.cos(sign * np.pi / 3)
        ax.plot([0, x], [0, y], color=RULE, lw=0.8, zorder=1)
        ax.scatter(x, y, s=140, color=DATA, zorder=3)
        ax.text(x, y + 0.16, f"{'+' if sign > 0 else '−'}60°: half the draws",
                ha="center", va="bottom", size=8.5, color=DATA)
    ax.annotate("", xy=(0, 0.5), xytext=(0, 0),
                arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=2.2, mutation_scale=12,
                                shrinkA=0, shrinkB=0), zorder=4)
    ax.text(0.06, 0.25, "mean direction 0°\nresultant length ρ = 0.5",
            ha="left", va="center", size=8.5, color=BLUE)
    ax.text(0, -1.17, "each draw is sin 60° = 0.87\nto the side of the mean",
            ha="center", va="center", size=8.5, color=MUTED)
    ax.set_title("A Each draw is at −60° or +60°", loc="left", size=10, weight="bold")


def panel_histogram(ax, draws):
    means = np.rad2deg(np.angle(np.exp(1j * cmean(draws))))
    actual, old, new = (np.rad2deg(v) for v in compare(draws))
    ax.hist(means, bins=np.linspace(-14, 14, 29), color=GREY, alpha=0.6, density=True,
            edgecolor="none")
    top = ax.get_ylim()[1]
    rows = (
        ("actual spread", actual, DATA),
        ("MCSE of sin / ρ (new)", new, BLUE),
        ("circular SD / √n (old)", old, AMBER),
    )
    for k, (label, sd, color) in enumerate(rows):
        y = top * (1.10 + 0.12 * k)
        ax.errorbar(0, y, xerr=sd, color=color, capsize=3, lw=1.6, capthick=1.4,
                    marker="o", ms=3)
        ax.text(sd + 0.6, y, f"{label}  ±{sd:.1f}°", va="center", size=8.5, color=color)
    ax.set_ylim(0, top * 1.48)
    ax.set_xlim(-14, 14)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Sample mean direction (degrees)")
    ax.set_title(f"B Mean of {N:,} draws, {REPS:,} repeats", loc="left", size=10,
                 weight="bold")


def panel_sweep(ax):
    # Analytic large-sample curves for the old estimate's ratio to the truth.
    h = np.deg2rad(np.linspace(2, 85, 200))
    rho_two = np.cos(h)
    ax.plot(rho_two, np.sqrt(-2 * np.log(np.cos(h))) / np.tan(h), color=AMBER, lw=1.6,
            label="circular SD / √n, two directions")
    kappa = np.geomspace(0.05, 200, 300)
    a1 = i1e(kappa) / i0e(kappa)
    a2 = ive(2, kappa) / i0e(kappa)
    ax.plot(a1, np.sqrt(-2 * np.log(a1)) / (np.sqrt((1 - a2) / 2) / a1), color=AMBER,
            lw=1.6, ls="--", label="circular SD / √n, von Mises")
    # Simulated checks of both estimates.
    for half_gap in (20, 40, 60, 75):
        actual, old, new = compare(two_directions(half_gap, reps=1500))
        rho = np.cos(np.deg2rad(half_gap))
        ax.scatter(rho, old / actual, s=22, color=AMBER, zorder=3)
        ax.scatter(rho, new / actual, s=22, color=BLUE, zorder=3)
    for kappa_ in (0.5, 1, 2, 8):
        actual, old, new = compare(von_mises(kappa_, reps=1500))
        rho = i1e(kappa_) / i0e(kappa_)
        ax.scatter(rho, old / actual, s=22, marker="s", facecolor=PAPER, edgecolor=AMBER,
                   zorder=3)
        ax.scatter(rho, new / actual, s=22, marker="s", facecolor=PAPER, edgecolor=BLUE,
                   zorder=3)
    ax.axhline(1, color=BLUE, lw=1.6, label="MCSE of sin / ρ (both)")
    ax.scatter([], [], s=22, color=MUTED, label="simulated, two directions")
    ax.scatter([], [], s=22, marker="s", facecolor=PAPER, edgecolor=MUTED,
               label="simulated, von Mises")
    ax.set(xlim=(0, 1), ylim=(0.4, 1.4), xlabel="Mean resultant length ρ of the draws",
           ylabel="Estimate / actual spread")
    ax.legend(frameon=False, fontsize=7.5, loc="lower right")
    ax.set_title("C Which estimate matches the actual spread", loc="left", size=10,
                 weight="bold")


def main():
    with figure_style():
        fig = plt.figure(figsize=(11.2, 3.6), layout="constrained")
        a, b, c = fig.subplots(1, 3, width_ratios=[0.8, 1.15, 1.1])
        panel_draws(a)
        panel_histogram(b, two_directions(60))
        panel_sweep(c)
        for ax in (b, c):
            ax.tick_params(colors=INK)
        save(
            fig,
            "diagnostics-circular-mcse",
            "Monte Carlo error of a circular mean",
            "Draws split between -60 and +60 degrees, the spread of their mean over "
            "repeated samples with the circular SD over root n and the MCSE of sin "
            "over rho beside it, and the ratio of each estimate to the actual spread "
            "across resultant lengths for two-direction and von Mises draws.",
        )


if __name__ == "__main__":
    main()
