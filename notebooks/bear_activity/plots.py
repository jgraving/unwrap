"""Figures of the black bear activity example.

The notebook keeps the statistical code (loading the black bear data,
building and fitting the binomial model); this module holds the matplotlib
"how" (axes, bands, cosmetics) and the export of the figure.

Style and saving follow the shared house convention from ``unwrap.plots``:
figures render at display resolution (100 dpi) in the notebook cell and are
saved as 300 dpi vector files under ``<repo>/figures/bear_activity/``.
Every public figure function accepts a ``save`` flag (on by default) and an
explicit repo-relative ``save_path`` (the notebook always passes it); the
written files are gitignored.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from bear_activity.data import SEASON_NAMES
from unwrap import plots
from unwrap.intervals import linear_hdi

#: Publication figures for this study live in
#: <repo>/figures/bear_activity/, anchored on this file's location
#: so the output does not depend on the kernel cwd (the notebook may run
#: from notebooks/ or from the repository root).
FIG_DIR = Path(__file__).resolve().parents[2] / "figures" / "bear_activity"


set_style, _save = plots.study_style(FIG_DIR)

#: Season colours: green for spring and brown for autumn. The brown is much darker,
#: so the two also differ for readers who do not see red and green.
SEASON_COLORS = {"Spring": "#5aa02c", "Fall": "#7a4a1e"}


def black_bear_activity(model, trace, hours=None, prob=0.90):
    """Posterior activity curves for a typical camera site, by season.

    The detection probability per one-hour occasion is predicted from the
    stored posterior with the site effect left out (``include_group_specific
    =False``), so each curve is for a site whose offset is zero.
    Returns a DataFrame with ``Season``, ``Time``, the posterior ``median``
    and the ``low``/``high`` HDI bounds (the posterior of a probability at a
    fixed time is unimodal, so an HDI is a fair summary here).
    """
    import pandas as pd
    from bear_activity.data import harmonics

    if hours is None:
        hours = np.linspace(0, 24, 241)
    seasons = ["Spring", "Fall"]
    grid = pd.DataFrame({
        "Time": np.tile(hours, len(seasons)),
        "Season": pd.Categorical(np.repeat(seasons, len(hours)), categories=seasons),
    })
    for name, values in harmonics(grid["Time"]).items():
        grid[name] = values
    grid["trials"] = 1
    pred = model.predict(trace, data=grid, kind="response_params",
                         include_group_specific=False, inplace=False)
    p = np.asarray(pred.posterior["p"])            # (chain, draw, row)
    p = p.reshape(-1, p.shape[-1])                 # (S, row)
    grid["median"] = np.median(p, axis=0)
    grid["low"], grid["high"] = linear_hdi(p, prob, axis=0)
    return grid[["Season", "Time", "median", "low", "high"]]


def plot_black_bear_activity(curves, *, save=True,
                             save_path="figures/bear_activity/black_bear_activity.pdf"):
    """Black bear activity over the day in spring and autumn: posterior
    median and 90% HDI of the hourly detection probability at a typical
    site, drawn per 1,000 camera-hours. ``curves`` is the output of
    :func:`black_bear_activity`."""
    fig, ax = plt.subplots(figsize=(4.2, 2.6))
    for season, part in curves.groupby("Season", observed=True, sort=False):
        color = SEASON_COLORS[season]
        ax.fill_between(part["Time"], 1000 * part["low"], 1000 * part["high"],
                        color=color, alpha=0.25, linewidth=0, zorder=1)
        ax.plot(part["Time"], 1000 * part["median"], color=color,
                linewidth=1.3, zorder=2, label=SEASON_NAMES[season])

    ax.set_xlabel("Time (hours)", fontsize=8)
    ax.set_ylabel("Hours with a bear detected\n(per 1,000 camera-hours)", fontsize=8)
    ax.tick_params(labelsize=7, width=0.6, length=3, direction="out")
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(0.6)
    plots.despine(ax)
    ax.set_xlim(0, 24)
    ax.set_xticks([0, 6, 12, 18, 24])
    ax.set_ylim(bottom=0)
    ax.legend(frameon=False, fontsize=7, loc="upper left")

    fig.tight_layout()
    _save(fig, save, save_path)
    return fig


GREY = "#9e9e9e"
DARK = "#3a3a3a"


def clean_axes(ax):
    ax.tick_params(labelsize=7, width=0.6, length=3, direction="out")
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(0.6)
    plots.despine(ax)


def hours_from_noon(hours):
    """Position of an hour on an axis from noon to noon, with midnight at 24."""
    hours = np.asarray(hours, float)
    return np.where(hours < 12, hours + 24, hours)


def noon_axis(ax):
    ax.axvline(24, color=GREY, lw=0.6, ls=":", zorder=0)
    ax.set_xlim(12, 36)
    ax.set_xticks([12, 18, 24, 30, 36], ["12:00", "18:00", "0:00", "6:00", "12:00"])
    ax.set_xlabel("Time of day", fontsize=8)


def draw_curve(ax, part, color, label, band=True):
    """A curve from noon to noon, in two pieces that meet, or do not, at midnight."""
    after = part[part["Time"] >= 12]
    before = part[part["Time"] <= 12].assign(Time=lambda d: d["Time"] + 24)
    for piece, name in ((after, label), (before, None)):
        if band:
            ax.fill_between(piece["Time"], piece["low"], piece["high"], color=color, alpha=0.25,
                            linewidth=0, zorder=1)
        ax.plot(piece["Time"], piece["mean"], color=color, lw=1.3, zorder=2, label=name)


def plot_activity(observed, curves=None, previous=None, previous_label="Previous model"):
    """Detections per 1,000 camera-hours from noon to noon, one panel per season.

    ``observed`` is ``observed_activity()``. ``curves`` and ``previous`` are
    ``activity_curves()`` of the model and of the one before it (grey)."""
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.6), sharey=True, constrained_layout=True)
    for ax, (season, color) in zip(axes, SEASON_COLORS.items()):
        if previous is not None:
            draw_curve(ax, previous[previous["Season"] == season], GREY, previous_label, band=False)
        if curves is not None:
            draw_curve(ax, curves[curves["Season"] == season], color, "Model (90% HDI)")
        points = observed[observed["Season"] == season]
        ax.plot(hours_from_noon(points["Time"]), points["rate"], "o", mfc="white", mec=color, mew=0.8,
                ms=3.8, zorder=3, label="Observed")
        ax.set_title(SEASON_NAMES[season], fontsize=8)
        clean_axes(ax)
        noon_axis(ax)
        ax.legend(frameon=False, fontsize=6.5, loc="upper right")
    axes[0].set_ylim(0, 1.08 * axes[0].get_ylim()[1])   # room for the legend
    axes[0].set_ylabel("Hours with a bear detected\n(per 1,000 camera-hours)", fontsize=8)
    return fig


def plot_model_comparison(table):
    """ELPD differences from the best model, with standard errors across sites."""
    fig, ax = plt.subplots(figsize=(4.2, 1.5), constrained_layout=True)
    y = np.arange(len(table))
    ax.errorbar(table["delta_elpd"], y, xerr=table["se_delta_group"], fmt="o", color=DARK, ms=4,
                lw=1.2, capsize=2.5)
    ax.axvline(0, color=GREY, lw=0.6, ls="--", zorder=0)
    ax.set_yticks(y, table["model"])
    ax.set_ylim(len(table) - 0.5, -0.5)
    ax.set_xlabel("ELPD difference from the best model", fontsize=8)
    clean_axes(ax)
    return fig


def plot_simulated_detections(simulated):
    """Observed detections per hour (open circles) and the 90% interval of the
    detections simulated from the model, one panel per season."""
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.6), sharey=True, constrained_layout=True)
    for ax, (season, color) in zip(axes, SEASON_COLORS.items()):
        part = simulated[simulated["Season"] == season]
        x = hours_from_noon(part["Time"])
        ax.errorbar(x, part["mean"], yerr=[part["mean"] - part["low"], part["high"] - part["mean"]],
                    fmt="o", color=color, ms=3, lw=1.1, capsize=0, label="Simulated (90% interval)")
        ax.plot(x, part["observed"], "o", mfc="none", mec=DARK, mew=0.8, ms=4.5, label="Observed")
        ax.set_title(SEASON_NAMES[season], fontsize=8)
        clean_axes(ax)
        noon_axis(ax)
        ax.legend(frameon=False, fontsize=6.5, loc="upper right")
    axes[0].set_ylim(bottom=0)
    axes[0].set_ylabel("Hours with a bear detected", fontsize=8)
    return fig
