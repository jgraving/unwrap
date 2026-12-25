"""Regenerate the figure for the circular diagnostics page.

Run from the repository root with Arial installed (see AGENTS.md):

    python website/diagrams/draw_diagnostics.py

Page: docs/math/diagnostics.md. Four simulated chains sample the same mean
direction, two of them a full turn away from the other two. The left panel
shows the draws as stored, with the ordinary R-hat. The right panel shows
them after ``unwrap`` centres them on the pooled circular mean and wraps
them, with the circular R-hat. Both R-hat values are computed from the
plotted draws (``arviz.rhat`` and ``unwrap.diagnostics.circular_rhat``).
"""

import arviz as az
import numpy as np
from matplotlib.gridspec import GridSpec

from unwrap.circular import circular_mean, wrap_pi
from unwrap.diagnostics import circular_rhat

import matplotlib.pyplot as plt
from docs_figure_style import AMBER, BLUE, MUTED, RULE, deg, figure_style, save

N_DRAWS = 1000
CENTRE = np.deg2rad(43.0)
SPREAD = np.deg2rad(12.0)
RHO = 0.3  # autocorrelation between successive draws


def chains(seed=7):
    """Four autocorrelated chains around one direction, two a turn away."""
    rng = np.random.default_rng(seed)
    noise = rng.normal(0.0, SPREAD * np.sqrt(1 - RHO**2), (4, N_DRAWS))
    draws = np.empty((4, N_DRAWS))
    draws[:, 0] = rng.normal(0.0, SPREAD, 4)
    for t in range(1, N_DRAWS):
        draws[:, t] = RHO * draws[:, t - 1] + noise[:, t]
    draws += CENTRE
    draws[2:] += 2 * np.pi
    return draws


def diagnostics_rhat():
    raw = chains()
    centred = wrap_pi(raw - circular_mean(raw))
    linear = float(az.rhat(raw))
    circular = circular_rhat(raw)
    colours = (BLUE, BLUE, AMBER, AMBER)
    iteration = np.arange(N_DRAWS)

    fig = plt.figure(figsize=(7.4, 3.3))
    gs = GridSpec(1, 2, figure=fig, left=0.1, right=0.98, top=0.84, bottom=0.18, wspace=0.34)

    ax = fig.add_subplot(gs[0])
    for draws, colour in zip(raw, colours):
        ax.plot(iteration, np.rad2deg(draws), color=colour, lw=0.7, alpha=0.9)
    for level in (0, 360):
        ax.axhline(level, color=RULE, lw=0.8, ls=(0, (2, 2)), zorder=0)
    ax.set_ylim(-90, 540)
    ax.set_yticks([0, 180, 360, 540], [deg(t) for t in (0, 180, 360, 540)])
    ax.set_ylabel(r"Draws of $\mu$ as stored")
    ax.set_title(f"Ordinary R-hat {linear:.2f}", loc="left", size=10)
    ax.text(N_DRAWS, 43 + 360 + 60, "two chains", ha="right", va="bottom", size=8, color=MUTED)
    ax.text(N_DRAWS, 43 - 60, "two chains, one full turn lower", ha="right", va="top",
            size=8, color=MUTED)

    ax = fig.add_subplot(gs[1])
    for draws, colour in zip(centred, colours):
        ax.plot(iteration, np.rad2deg(draws), color=colour, lw=0.7, alpha=0.9)
    ax.axhline(0, color=RULE, lw=0.8, ls=(0, (2, 2)), zorder=0)
    ax.set_ylim(-180, 180)
    ax.set_yticks([-180, -90, 0, 90, 180], [deg(t) for t in (-180, -90, 0, 90, 180)])
    ax.set_ylabel("Distance from the circular mean")
    ax.set_title(f"Circular R-hat {circular:.2f}", loc="left", size=10)

    for ax in fig.axes:
        ax.set_xlim(0, N_DRAWS)
        ax.set_xticks([0, 500, 1000])
        ax.set_xlabel("Iteration")

    save(fig, "diagnostics-rhat", "Ordinary and circular R-hat for the same four chains",
         "Two panels show the same four chains of draws of a mean direction against "
         "iteration. On the left the draws are plotted as stored: two chains vary around "
         f"43° and two around 403°, one full turn higher, and the ordinary R-hat is "
         f"{linear:.2f}. On the right the draws are centered on the pooled circular mean and "
         f"wrapped: all four chains overlap around zero, and the circular R-hat is "
         f"{circular:.2f}.")
    return linear, circular


def main():
    with figure_style():
        print("R-hat: ordinary %.2f, circular %.2f" % diagnostics_rhat())


if __name__ == "__main__":
    main()
