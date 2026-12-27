"""Figure helpers for the circular_regression example notebook.

The notebook keeps the statistical code (data generation, the ``bambi`` von
Mises fit, and the posterior/predictive computations); this module holds the
matplotlib "how" (axes, lines, legends, layout) and the export of the
figures.

Style and saving follow the shared house convention from ``unwrap.plots``:
figures render at display resolution (100 dpi) in the notebook cell and are
saved as 300 dpi vector files under ``<repo>/figures/circular_regression/``.
Every public figure function accepts a ``save`` flag (on by default) and an
explicit repo-relative ``save_path`` (the notebook always passes it); the
written files are gitignored.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from unwrap import plots
from unwrap.circular import wrap_pi
from unwrap.intervals import circular_band, linear_hdi
from unwrap.vonmises import vonmises_pdf

import circular_regression_posthoc as posthoc

#: Publication figures for this study live in
#: <repo>/figures/circular_regression/, anchored on this file's location so
#: the output does not depend on the kernel cwd (the notebook may run from
#: notebooks/ or from the repository root).
FIG_DIR = Path(__file__).resolve().parent.parent / "figures" / "circular_regression"

#: Study-specific rcParams on top of the house style (the house style already
#: sets Arial, the 100/300 dpi tiers, type-42 PDF outlines and hairline
#: axes/ticks).
EXTRA_RC = {
    "svg.fonttype": "none",
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 3,
    "ytick.major.size": 3,
}


set_style, _save = plots.study_style(FIG_DIR, EXTRA_RC)


FIT_COLOR = "#2f64ad"  # posterior (the paper's role palette)
TRUTH_COLOR = "#3a3a3a"  # generating curve and observations
#: The two models of the control group.
MODEL_COLORS = {"Constant concentration": "#8a8a8a", "Changing concentration": FIT_COLOR}
DENSITY_COLORS = {**MODEL_COLORS, "Control": "#8a8a8a", "Treated": "#d48f00"}


def bearing_degrees(theta):
    """Lift one turn to [-90, 270) degrees for this experiment's bearing axis."""
    return np.degrees(np.pi / 2 + wrap_pi(theta - np.pi / 2))


def direction_summary(draws):
    """Circular center and central 90% arc, in display degrees at each x."""
    center = np.angle(np.exp(1j * draws).mean(axis=0))
    offsets = np.quantile(wrap_pi(draws - center), [0.05, 0.95], axis=0)
    center_deg = bearing_degrees(center)
    lo, hi = center_deg + np.degrees(offsets)
    return center_deg, lo, hi


def style_cue_axes(axes):
    for ax in axes:
        ax.set(xlabel="Cue strength (x)", xticks=[-1, -0.5, 0, 0.5, 1])
        plots.despine(ax)
    axes[0].set(ylim=(-90, 270), yticks=[-90, 0, 90, 180, 270],
                ylabel="Direction (degrees)")


def plot_predictions(data, grid, mu_draws, kappa_draws, true_mu, true_kappa, *,
                     save=True, save_path="figures/circular_regression/predictions.svg"):
    """Compare both fitted curves and pointwise 90% HDI bands with the simulation.

    The bearing axis shows one turn from -90 to 270 degrees. The direction
    curve and band come from ``unwrap.intervals.circular_band`` and are drawn
    by ``unwrap.plots.plot_wrapped_band``, so they cross the edges of the
    window without a vertical jump.
    """
    fig, axes = plt.subplots(1, 2, figsize=(9, 4))
    style_cue_axes(axes)
    axes[0].set_title("Mean direction", loc="left")
    axes[1].set_title("Concentration", loc="left")
    axes[1].set_ylabel("Concentration (κ)")
    points = axes[0].scatter(data.x, plots.wrap_into(np.degrees(data.y), lower=-90),
                             s=8, linewidths=0, alpha=0.25, color="0.38",
                             label="Heading of one animal")

    center, lo, hi = circular_band(mu_draws, prob=0.9)
    estimate, band = plots.plot_wrapped_band(axes[0], grid, center, lo, hi, lower=-90,
                                              color=FIT_COLOR, alpha=0.24, lw=2)
    reference, _ = plots.plot_wrapped_band(axes[0], grid, np.unwrap(true_mu), lower=-90,
                                            color=TRUTH_COLOR, lw=1.5, ls="--")
    axes[0].set(ylim=(-90, 270), yticks=[-90, 0, 90, 180, 270])

    k_lo, k_hi = linear_hdi(kappa_draws, 0.9, axis=0)
    axes[1].fill_between(grid, k_lo, k_hi, color=FIT_COLOR, alpha=0.24, linewidth=0)
    axes[1].plot(grid, np.median(kappa_draws, axis=0), color=FIT_COLOR, linewidth=2)
    axes[1].plot(grid, true_kappa, "--", color=TRUTH_COLOR, linewidth=1.5)
    axes[1].set_ylim(bottom=0)

    band.set_label("90% HDI")
    estimate.set_label("Estimate")
    reference.set_label("True value")
    fig.legend(handles=[points, estimate, band, reference], loc="lower center",
               ncols=4, frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0.10, 1, 1))
    _save(fig, save, save_path)
    return fig


def plot_ppc(levels, observed, predicted, *, save=True,
             save_path="figures/circular_regression/ppc.svg"):
    """Observed mean direction and mean resultant length of the animals at each
    cue strength, with the 90% predictive interval of each model.

    ``predicted`` maps a model's name to its replicated mean vectors
    (replicates by cue strength), and ``MODEL_COLORS`` gives its color."""
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.4))
    style_cue_axes(axes)
    axes[1].set(ylabel="Mean resultant length", ylim=(0, 1))
    handles = []
    for i, (name, vectors) in enumerate(predicted.items()):
        x = levels + 0.05 * (i - (len(predicted) - 1) / 2)
        lo, mid, hi = np.quantile(np.abs(vectors), [0.05, 0.5, 0.95], axis=0)
        for ax, (center, low, high) in zip(axes, (direction_summary(np.angle(vectors)),
                                                  (mid, lo, hi))):
            handle = ax.errorbar(x, center, yerr=[center - low, high - center], fmt="o", ms=3.5,
                                 color=MODEL_COLORS[name], elinewidth=1.4, capsize=2.5,
                                 label=f"{name} (90% predictive interval)")
        handles.append(handle)
    for ax, values in zip(axes, (bearing_degrees(np.angle(observed)), np.abs(observed))):
        points = ax.scatter(levels, values, s=26, facecolor="white", edgecolor=TRUTH_COLOR,
                            linewidths=1.0, zorder=5, label="Observed")
    fig.legend(handles=[*handles, points], loc="lower center", ncols=3, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0.09, 1, 1))
    _save(fig, save, save_path)
    return fig


def plot_headings(data, *, save=True, save_path="figures/circular_regression/headings.svg"):
    """The simulated headings with the mean direction at each cue strength
    (left), and the mean resultant length (right)."""
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.2))
    style_cue_axes(axes)
    levels = np.sort(data.x.unique())
    vectors = np.array([np.exp(1j * data.y[data.x == level]).mean() for level in levels])
    heading = axes[0].scatter(data.x, bearing_degrees(data.y), s=9, linewidths=0, alpha=0.3,
                              color="0.4", label="Heading of one animal")
    for ax, values in zip(axes, (bearing_degrees(np.angle(vectors)), np.abs(vectors))):
        observed = ax.scatter(levels, values, s=30, facecolor="white", edgecolor=TRUTH_COLOR,
                              linewidths=1.1, zorder=4, label="All animals at one cue strength")
    axes[1].set(ylabel="Mean resultant length", ylim=(0, 1))
    fig.legend(handles=[heading, observed], loc="lower center", ncols=2, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0.09, 1, 1))
    _save(fig, save, save_path)
    return fig


def plot_predictive_density(cues, predictions, observed, true, *, save=True,
                            save_path="figures/circular_regression/density.svg"):
    """Posterior predictive density of a heading at a few cue strengths, as
    ring plots.

    ``predictions`` maps a name in ``DENSITY_COLORS`` to the posterior draws of
    the mean direction and the concentration (each draws by cue).
    ``observed`` maps such a name to its rows of the data, and ``true`` is a
    list of the directions and concentrations that generated the data. Curves
    are the posterior mean and the pointwise 90% HDI, open circles the observed
    density in bins of 30 degrees, and dashed lines the true density."""
    theta = np.linspace(-np.pi, np.pi, 361)
    edges = np.linspace(-np.pi, np.pi, 13)
    centers = (edges[:-1] + edges[1:]) / 2
    base, scale = 0.6, 0.75
    fig, axes = plt.subplots(1, len(cues), figsize=(2.5 * len(cues), 3.1),
                             subplot_kw={"projection": "polar"})
    for j, (ax, cue) in enumerate(zip(axes, cues)):
        plots.ring_axes(ax, base=base, rim=1.25, label_size=7)
        for name, (mu, kappa) in predictions.items():
            plots.ring_density(ax, theta, *posthoc.predictive_density(theta, mu[:, j], kappa[:, j]),
                               color=DENSITY_COLORS[name], scale=scale, lw=1.5, label=name)
        for name, rows in observed.items():
            angles = rows.y[np.isclose(rows.x, cue)]
            density = np.histogram(angles, edges)[0] / (len(angles) * (edges[1] - edges[0]))
            ax.scatter(centers, base + scale * density, s=13, facecolor="white",
                       edgecolor=DENSITY_COLORS[name], linewidths=0.9, zorder=5,
                       label="Observed density")
        for mu, kappa in true:
            ax.plot(theta, base + scale * vonmises_pdf(theta, mu[j], kappa[j]), "--",
                    color=TRUTH_COLOR, lw=0.9, zorder=4, label="True density")
        ax.set_title(f"Cue strength {cue:g}".replace("-", "\u2212"), fontsize=9, pad=10)
    handles, labels = axes[0].get_legend_handles_labels()
    unique = dict(zip(labels, handles))
    fig.legend(unique.values(), unique.keys(), loc="lower center", ncols=4, frameon=False,
               fontsize=8)
    fig.tight_layout(rect=(0, 0.07, 1, 1), w_pad=2.5)
    _save(fig, save, save_path)
    return fig


def plot_elpd_by_cue(table, *, save=True, save_path="figures/circular_regression/elpd.svg"):
    """ELPD of the model with a constant concentration minus that of the model
    with a changing concentration, at each cue strength. ``table`` has the
    columns ``x``, ``delta_elpd`` and ``se_delta``."""
    fig, ax = plt.subplots(figsize=(4.4, 2.7))
    ax.axhline(0, color=TRUTH_COLOR, lw=0.8, ls="--")
    ax.errorbar(table["x"], table["delta_elpd"], yerr=table["se_delta"], fmt="o", ms=4,
                color=MODEL_COLORS["Constant concentration"], elinewidth=1.4, capsize=3)
    ax.set(xlabel="Cue strength (x)", ylabel="ELPD difference", xticks=[-1, -0.5, 0, 0.5, 1])
    plots.despine(ax)
    fig.tight_layout()
    _save(fig, save, save_path)
    return fig


CONTROL_COLOR = "#9e9e9e"
TREATED_COLOR = "#f4a300"
TREATED_LINE_COLOR = "#b77a00"
GENERATING_COLOR = "#3a3a3a"


def plot_treatment(data, grid, mu_draws, kappa_draws, turn_draws, true_mu, true_kappa,
                   true_turn, *, save=True,
                   save_path="figures/circular_regression/treatment.svg"):
    """Two groups along the cue: bearing, turn between the groups, and concentration.

    ``mu_draws`` and ``kappa_draws`` map each group name ("control",
    "treated") to an array of draws by grid value; ``true_mu`` and
    ``true_kappa`` map the same names to the generating curves.
    ``turn_draws`` holds wrap(mu_treated - mu_control) for each draw. Bands
    are pointwise 90% HDIs; direction bands come from
    ``unwrap.intervals.circular_band`` and are drawn by
    ``unwrap.plots.plot_wrapped_band``.
    """
    colours = {"control": CONTROL_COLOR, "treated": TREATED_COLOR}
    lines = {"control": "#6b6b6b", "treated": TREATED_LINE_COLOR}
    fig, axes = plt.subplots(1, 3, figsize=(12, 4))
    style_cue_axes(axes)
    axes[0].set_title("Mean direction", loc="left")
    axes[1].set_title("Difference in direction", loc="left")
    axes[2].set_title("Concentration", loc="left")
    handles = []
    for group in ("control", "treated"):
        rows = data.group == group
        axes[0].scatter(data.x[rows], plots.wrap_into(np.degrees(data.y[rows]), lower=-90),
                        s=6, linewidths=0, alpha=0.2, color=colours[group])
        center, lo, hi = circular_band(mu_draws[group], prob=0.9)
        plots.plot_wrapped_band(axes[0], grid, center, lo, hi, lower=-90,
                                 color=colours[group], alpha=0.3, lw=0)
        line, _ = plots.plot_wrapped_band(axes[0], grid, center, lower=-90,
                                           color=lines[group], lw=2)
        line.set_label(f"{group.capitalize()} (estimate and 90% HDI)")
        handles.append(line)
        plots.plot_wrapped_band(axes[0], grid, np.unwrap(true_mu[group]), lower=-90,
                                 color=GENERATING_COLOR, lw=1.1, ls="--")
        k_lo, k_hi = linear_hdi(kappa_draws[group], 0.9, axis=0)
        axes[2].fill_between(grid, k_lo, k_hi, color=colours[group], alpha=0.3, linewidth=0)
        axes[2].plot(grid, np.median(kappa_draws[group], axis=0), color=lines[group],
                     linewidth=2)
        axes[2].plot(grid, true_kappa[group], "--", color=GENERATING_COLOR, linewidth=1.1)
    axes[0].set(ylim=(-90, 270), yticks=[-90, 0, 90, 180, 270])

    center, lo, hi = circular_band(turn_draws, prob=0.9)
    plots.plot_wrapped_band(axes[1], grid, center, lo, hi, lower=-180,
                             color=TREATED_COLOR, alpha=0.3, lw=0)
    plots.plot_wrapped_band(axes[1], grid, center, lower=-180, color=TREATED_LINE_COLOR, lw=2)
    generating, _ = plots.plot_wrapped_band(axes[1], grid, np.unwrap(true_turn), lower=-180,
                                             color=GENERATING_COLOR, lw=1.1, ls="--")
    axes[1].axhline(0, color="0.6", linewidth=0.6)
    axes[1].set(ylim=(-180, 180), yticks=[-180, -90, 0, 90, 180],
                ylabel="Treated minus control (degrees)")
    axes[2].set(ylabel="Concentration (κ)")
    axes[2].set_ylim(bottom=0)
    generating.set_label("True value")
    fig.legend(handles=[*handles, generating], loc="lower center", ncols=3,
               frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0.10, 1, 1))
    _save(fig, save, save_path)
    return fig
