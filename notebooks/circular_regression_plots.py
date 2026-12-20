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
import arviz as az

from unwrap import plots as _plots
from unwrap.circular import circular_band, linear_hdi, wrap_pi

#: Publication figures for this study live in
#: <repo>/figures/circular_regression/, anchored on this file's location so
#: the output does not depend on the kernel cwd (the notebook may run from
#: notebooks/ or from the repository root).
FIG_DIR = Path(__file__).resolve().parent.parent / "figures" / "circular_regression"

#: Study-specific rcParams on top of the house style (the house style already
#: sets Arial, the 100/300 dpi tiers, type-42 PDF outlines and hairline
#: axes/ticks).
_EXTRA_RC = {
    "svg.fonttype": "none",
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 3,
    "ytick.major.size": 3,
}


def set_style():
    """Consistent figure style across the notebook (house style + the study's
    SVG/hairline additions; figures under ``FIG_DIR``)."""
    _plots.set_style(FIG_DIR, _EXTRA_RC)


def _save(fig, save, save_path):
    """Write ``fig`` to ``save_path`` (a repo-relative path such as
    ``figures/circular_regression/x.svg``) through the house two-res saver.
    The file format follows the path's suffix."""
    if not save:
        return
    _plots.save_by_path(fig, FIG_DIR, save_path)


def plot_trace(idata, var_names, *, save=True,
               save_path="figures/circular_regression/trace.svg"):
    """ArviZ trace plot of the posterior for the named variables.

    arviz 1.x: ``az.plot_trace`` returns a PlotCollection (the old grid-based
    layout and its ``compact`` argument were removed). The collection renders
    itself with ``pc.show()``, so the cell is the single call below (no
    separate ``plt.show()``).
    """
    pc = az.plot_trace(idata, var_names=var_names)
    if save:
        # Anchor on FIG_DIR exactly like _save (the kernel cwd is not
        # reliable): the written file is FIG_DIR/<name of save_path>.
        # savefig.dpi (300) comes from the house style set by set_style.
        p = FIG_DIR / Path(save_path).name
        p.parent.mkdir(parents=True, exist_ok=True)
        pc.savefig(p)
        print(f"Saved figure to: {_plots.repo_rel(p)}")
    pc.show()
    return pc


_FIT = "#086b72"
_TRUTH = "#a33b12"


def _bearing_degrees(theta):
    """Lift one turn to [-90, 270) degrees for this experiment's bearing axis."""
    return np.degrees(np.pi / 2 + wrap_pi(theta - np.pi / 2))


def _direction_summary(draws):
    """Circular center and central 90% arc, in display degrees at each x."""
    center = np.angle(np.exp(1j * draws).mean(axis=0))
    offsets = np.quantile(wrap_pi(draws - center), [0.05, 0.95], axis=0)
    center_deg = _bearing_degrees(center)
    lo, hi = center_deg + np.degrees(offsets)
    return center_deg, lo, hi


def _cue_axes(axes):
    for ax in axes:
        ax.set(xlabel="Cue strength (x)", xticks=[-1, -0.5, 0, 0.5, 1])
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="0.90", linewidth=0.7)
        ax.spines[["right", "top"]].set_visible(False)
    axes[0].set(ylim=(-90, 270), yticks=[-90, 0, 90, 180, 270],
                ylabel="Bearing (degrees)")


def plot_predictions(data, grid, mu_draws, kappa_draws, true_mu, true_kappa, *,
                     save=True, save_path="figures/circular_regression/predictions.svg"):
    """Compare both fitted curves and pointwise 90% HDI bands with the simulation.

    The bearing axis shows one turn from -90 to 270 degrees. The direction
    curve and band come from ``unwrap.circular.circular_band`` and are drawn
    by ``unwrap.plots.plot_wrapped_band``, so they cross the edges of the
    window without a vertical jump.
    """
    fig, axes = plt.subplots(1, 2, figsize=(9, 4))
    _cue_axes(axes)
    axes[0].set_title("Where do animals point?", loc="left")
    axes[1].set_title("How tightly do they align?", loc="left")
    axes[1].set_ylabel("Concentration (κ)")
    points = axes[0].scatter(data.x, _plots.wrap_into(np.degrees(data.y), lower=-90),
                             s=8, linewidths=0, alpha=0.25, color="0.38",
                             label="Individual headings")

    center, lo, hi = circular_band(mu_draws, prob=0.9)
    estimate, band = _plots.plot_wrapped_band(axes[0], grid, center, lo, hi, lower=-90,
                                              color=_FIT, alpha=0.24, lw=2)
    reference, _ = _plots.plot_wrapped_band(axes[0], grid, np.unwrap(true_mu), lower=-90,
                                            color=_TRUTH, lw=1.5, ls="--")
    axes[0].set(ylim=(-90, 270), yticks=[-90, 0, 90, 180, 270])

    k_lo, k_hi = np.array([linear_hdi(col, 0.9) for col in kappa_draws.T]).T
    axes[1].fill_between(grid, k_lo, k_hi, color=_FIT, alpha=0.24, linewidth=0)
    axes[1].plot(grid, np.median(kappa_draws, axis=0), color=_FIT, linewidth=2)
    axes[1].plot(grid, true_kappa, "--", color=_TRUTH, linewidth=1.5)
    axes[1].set_ylim(bottom=0)

    band.set_label("90% HDI")
    estimate.set_label("Fitted")
    reference.set_label("Generating curve")
    fig.legend(handles=[points, estimate, band, reference], loc="lower center",
               ncols=4, frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0.10, 1, 1))
    _save(fig, save, save_path)
    return fig


def plot_ppc(levels, observed, predicted, *, save=True,
             save_path="figures/circular_regression/ppc.svg"):
    """Observed vs replicated circular means and resultant lengths by cue strength."""
    fig, axes = plt.subplots(1, 2, figsize=(9, 4))
    _cue_axes(axes)
    axes[0].set_title("Group mean bearing", loc="left")
    axes[1].set_title("Within-group alignment", loc="left")
    axes[1].set(ylabel="Mean resultant length", ylim=(0, 1))
    mu_summary = _direction_summary(np.angle(predicted))
    lo, med, hi = np.quantile(np.abs(predicted), [0.05, 0.5, 0.95], axis=0)
    for ax, (center, low, high), obs in zip(
        axes, (mu_summary, (med, lo, hi)), (_bearing_degrees(np.angle(observed)), np.abs(observed))
    ):
        interval = ax.vlines(levels, low, high, color=_FIT, linewidth=3,
                             label="90% predictive interval")
        dots = ax.scatter(levels, center, color=_FIT, s=18, zorder=3,
                          label="Predictive center")
        diamonds = ax.scatter(levels, obs, color=_TRUTH, edgecolors="white",
                              linewidths=0.6, marker="D", s=33, zorder=4, label="Observed group")
    fig.legend(handles=[interval, dots, diamonds], loc="lower center", ncols=3,
               frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0.10, 1, 1))
    _save(fig, save, save_path)
    return fig


_CONTROL = "#9e9e9e"
_TREATED = "#f4a300"
_TREATED_LINE = "#b77a00"
_GENERATING = "#3a3a3a"


def plot_treatment(data, grid, mu_draws, kappa_draws, turn_draws, true_mu, true_kappa,
                   true_turn, *, save=True,
                   save_path="figures/circular_regression/treatment.svg"):
    """Two groups along the cue: bearing, turn between the groups, and concentration.

    ``mu_draws`` and ``kappa_draws`` map each group name ("control",
    "treated") to an array of draws by grid value; ``true_mu`` and
    ``true_kappa`` map the same names to the generating curves.
    ``turn_draws`` holds wrap(mu_treated - mu_control) for each draw. Bands
    are pointwise 90% HDIs; direction bands come from
    ``unwrap.circular.circular_band`` and are drawn by
    ``unwrap.plots.plot_wrapped_band``.
    """
    colours = {"control": _CONTROL, "treated": _TREATED}
    lines = {"control": "#6b6b6b", "treated": _TREATED_LINE}
    fig, axes = plt.subplots(1, 3, figsize=(12, 4))
    _cue_axes(axes)
    axes[0].set_title("Where do animals point?", loc="left")
    axes[1].set_title("Turn from control to treated", loc="left")
    axes[2].set_title("How tightly do they align?", loc="left")
    handles = []
    for group in ("control", "treated"):
        rows = data.group == group
        axes[0].scatter(data.x[rows], _plots.wrap_into(np.degrees(data.y[rows]), lower=-90),
                        s=6, linewidths=0, alpha=0.2, color=colours[group])
        center, lo, hi = circular_band(mu_draws[group], prob=0.9)
        _plots.plot_wrapped_band(axes[0], grid, center, lo, hi, lower=-90,
                                 color=colours[group], alpha=0.3, lw=0)
        line, _ = _plots.plot_wrapped_band(axes[0], grid, center, lower=-90,
                                           color=lines[group], lw=2)
        line.set_label(f"{group.capitalize()} (fitted, 90% HDI)")
        handles.append(line)
        _plots.plot_wrapped_band(axes[0], grid, np.unwrap(true_mu[group]), lower=-90,
                                 color=_GENERATING, lw=1.1, ls="--")
        k_lo, k_hi = np.array([linear_hdi(col, 0.9) for col in kappa_draws[group].T]).T
        axes[2].fill_between(grid, k_lo, k_hi, color=colours[group], alpha=0.3, linewidth=0)
        axes[2].plot(grid, np.median(kappa_draws[group], axis=0), color=lines[group],
                     linewidth=2)
        axes[2].plot(grid, true_kappa[group], "--", color=_GENERATING, linewidth=1.1)
    axes[0].set(ylim=(-90, 270), yticks=[-90, 0, 90, 180, 270])

    center, lo, hi = circular_band(turn_draws, prob=0.9)
    _plots.plot_wrapped_band(axes[1], grid, center, lo, hi, lower=-180,
                             color=_TREATED, alpha=0.3, lw=0)
    _plots.plot_wrapped_band(axes[1], grid, center, lower=-180, color=_TREATED_LINE, lw=2)
    generating, _ = _plots.plot_wrapped_band(axes[1], grid, np.unwrap(true_turn), lower=-180,
                                             color=_GENERATING, lw=1.1, ls="--")
    axes[1].axhline(0, color="0.6", linewidth=0.6)
    axes[1].set(ylim=(-180, 180), yticks=[-180, -90, 0, 90, 180],
                ylabel="Treated minus control (degrees)")
    axes[2].set(ylabel="Concentration (κ)")
    axes[2].set_ylim(bottom=0)
    generating.set_label("Generating curve")
    fig.legend(handles=[*handles, generating], loc="lower center", ncols=3,
               frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0.10, 1, 1))
    _save(fig, save, save_path)
    return fig


def paper_image(path, width=None):
    """A committed figure of the repository (``path`` relative to its root,
    e.g. ``assets/interpretation-cartoons/interpretation_cartoons.png``) for
    display: read from the checkout when there is one, otherwise (on Colab)
    downloaded from the repository on GitHub. Returns an
    ``IPython.display.Image``."""
    from pathlib import Path

    from IPython.display import Image

    local = Path(__file__).resolve().parents[1] / path
    if local.exists():
        return Image(filename=str(local), width=width)
    return Image(url=f"https://raw.githubusercontent.com/jgraving/unwrap/main/{path}",
                 embed=True, width=width)
