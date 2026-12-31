"""Figures of the classical_tests example.

* :func:`plot_rings`: headings with the fitted density and mean direction, one
  ring plot per panel;
* :func:`plot_predictor`: headings and the fitted mean direction along a
  continuous predictor.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from circular_regression.posthoc import predictive_density
from unwrap import plots
from unwrap.intervals import circ_hdi_centered, circular_band, linear_hdi
from unwrap.vonmises import vonmises_pdf

FIG_DIR = Path(__file__).resolve().parents[2] / "figures" / "classical_tests"
set_style, _save = plots.study_style(FIG_DIR, {"svg.fonttype": "none"})

DATA_COLOR = "#3a3a3a"
FIT_COLOR = "#2f64ad"
CONTROL_COLOR = "#8a8a8a"
TREATED_COLOR = "#d48f00"
THETA = np.linspace(-np.pi, np.pi, 361)


def mixture_density(mu, kappa, weight, prob=0.90):
    """Posterior mean and 90% HDI of the density of a mixture at ``THETA``.
    The arguments hold draws by component."""
    density = sum(weight[:, [k]] * vonmises_pdf(THETA, mu[:, [k]], kappa[:, [k]])
                  for k in range(mu.shape[1]))
    return density.mean(axis=0), *linear_hdi(density, prob, axis=0)


def stacked_radii(angles, rim, step=0.075, bins=72):
    """A radius for every heading, so that headings within 5 degrees do not
    cover each other."""
    code = np.round(np.asarray(angles) % (2 * np.pi) / (2 * np.pi / bins)).astype(int) % bins
    place = np.zeros(len(code), int)
    for value in np.unique(code):
        place[code == value] = np.arange((code == value).sum())
    return rim + step * place


def draw_ring(ax, panel):
    """Draw one panel of :func:`plot_rings`."""
    base, rim, scale = 0.7, 1.55, 0.75
    plots.ring_axes(ax, base=base, rim=rim, labels=None)
    color = panel.get("color", FIT_COLOR)
    y = np.asarray(panel["y"])
    radii = stacked_radii(y, rim)
    ax.scatter(y, radii, s=9, color=panel.get("data_color", DATA_COLOR), linewidths=0,
               zorder=6, clip_on=False, label="Data")
    if "mu" in panel:
        mu, kappa = np.asarray(panel["mu"]), np.asarray(panel["kappa"])
        if mu.ndim == 2:             # a mixture: draws by component
            density = mixture_density(mu, kappa, np.asarray(panel["weight"]))
        else:
            mu, density = mu[:, None], predictive_density(THETA, mu, kappa)
        plots.ring_density(ax, THETA, *density, color=color, scale=scale, lw=1.4,
                           label="Model: density of the headings")
        for k in range(mu.shape[1]):
            center, low, high = circ_hdi_centered(mu[:, k], 0.90)
            plots.ring_interval(ax, low, high, radius=0.55, color=color, lw=1.6, cap=0.04)
            ax.scatter([center], [0.55], s=16, color=color, zorder=8,
                       label="Model: mean direction" if k == 0 else None)
    for k, angle in enumerate(np.atleast_1d(panel.get("true", []))):
        ax.plot([angle, angle], [0, 0.42], color=DATA_COLOR, lw=1.2, ls=(0, (3, 2)),
                label="True mean direction" if k == 0 else None)
    if "expected" in panel:
        ax.plot([panel["expected"]] * 2, [0, 0.42], color="#c23b22", lw=1.2,
                label="Expected direction")
    outside = max(rim, radii.max()) + 0.24
    for angle, label in zip(np.arange(4) * np.pi / 2, ("0\u00b0", "90\u00b0", "180\u00b0", "\u221290\u00b0")):
        ax.text(angle, outside, label, ha="center", va="center", size=7, color="#6b6b6b")
    ax.set_ylim(0, outside)
    ax.set_title(panel["title"], fontsize=9, pad=9)


def plot_rings(panels, name, *, save=True):
    """Ring plots of headings and fits, side by side.

    Each panel is a dict with ``title`` and ``y`` (headings), and optionally
    ``mu`` and ``kappa`` (posterior draws, or draws by component together with
    ``weight``), ``true`` (true mean directions), ``expected`` (an expected
    direction), ``color`` and ``data_color``. Dots are headings. The curve is
    the posterior mean of the density of the headings with its 90% HDI, and the
    arc inside the ring is the 90% HDI of the mean direction."""
    fig, axes = plt.subplots(1, len(panels), figsize=(2.75 * len(panels), 3.3), squeeze=False,
                             subplot_kw={"projection": "polar"})
    handles = {}
    for ax, panel in zip(axes[0], panels):
        draw_ring(ax, panel)
        for handle, label in zip(*ax.get_legend_handles_labels()):
            handles.setdefault(label, handle)
    fig.legend(handles.values(), handles.keys(), loc="lower center", frameon=False, fontsize=7.5,
               ncols=1 if len(panels) == 1 else 2)
    rows = len(handles) if len(panels) == 1 else (len(handles) + 1) // 2
    fig.tight_layout(rect=(0, 0.055 * rows, 1, 0.97), w_pad=2)
    _save(fig, save, f"figures/classical_tests/{name}.svg")
    return fig


def plot_predictor(rows, grid, mu_draws, true_mu, *, save=True):
    """Headings against a continuous predictor, with the fitted mean direction,
    its 90% HDI and the true mean direction. ``mu_draws`` holds draws by value
    of ``grid``. The vertical axis shows one turn from -80 to 280 degrees."""
    fig, ax = plt.subplots(figsize=(4.4, 3.4))
    lower = -80
    ax.scatter(rows["x"], plots.wrap_into(np.degrees(rows["heading"]), lower=lower), s=14,
               color=DATA_COLOR, linewidths=0, label="Data")
    line, band = plots.plot_wrapped_band(ax, grid, *circular_band(mu_draws, prob=0.9), lower=lower,
                                         color=FIT_COLOR, alpha=0.24, lw=1.8)
    line.set_label("Model: mean direction")
    truth, _ = plots.plot_wrapped_band(ax, grid, true_mu, lower=lower, color=DATA_COLOR, lw=1.2,
                                       ls="--")
    truth.set_label("True mean direction")
    ax.set(xlabel="Predictor (x)", ylabel="Direction (degrees)", ylim=(lower, lower + 360),
           yticks=[0, 90, 180, 270], xticks=[-1, -0.5, 0, 0.5, 1])
    plots.despine(ax)
    ax.legend(frameon=False, fontsize=7.5, loc="upper left")
    fig.tight_layout()
    _save(fig, save, "figures/classical_tests/continuous_predictor.svg")
    return fig
