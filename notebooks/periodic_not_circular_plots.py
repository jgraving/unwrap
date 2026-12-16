"""Figure helpers for the periodic_not_circular example notebook.

The notebook keeps the statistical code (loading the black bear data,
building and fitting the binomial model); this module holds the matplotlib
"how" (axes, bands, cosmetics) and the export of the figure.

``plot_beta_fit_ppc`` draws the simulated Beta example that the notebook
used to open with. The notebook no longer has it, but
``notebooks/paper_model_figures.py`` still draws the paper figure
``periodic_beta_fit.pdf`` with it from the stored fit. It samples the
posterior predictive draws it needs and summarises them (median and
central percentile intervals).

Style and saving follow the shared house convention from ``unwrap.plots``:
figures render at display resolution (100 dpi) in the notebook cell and are
saved as 300 dpi vector files under ``<repo>/figures/periodic_not_circular/``.
Every public figure function accepts a ``save`` flag (on by default) and an
explicit repo-relative ``save_path`` (the notebook always passes it); the
written files are gitignored.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import arviz as az
import pymc as pm

from unwrap import plots as _plots

#: Publication figures for this study live in
#: <repo>/figures/periodic_not_circular/, anchored on this file's location
#: so the output does not depend on the kernel cwd (the notebook may run
#: from notebooks/ or from the repository root).
FIG_DIR = Path(__file__).resolve().parent.parent / "figures" / "periodic_not_circular"


def set_style():
    """Consistent figure style across the notebook (the shared house
    convention from ``unwrap.plots``; figures under ``FIG_DIR``)."""
    _plots.set_style(FIG_DIR)


def _save(fig, save, save_path):
    """Write ``fig`` to ``save_path`` (a repo-relative path such as
    ``figures/periodic_not_circular/x.pdf``) through the house two-res
    saver. The file format follows the path's suffix."""
    if not save:
        return
    _plots.save_by_path(fig, FIG_DIR, save_path)


def plot_beta_fit_ppc(time, activity, model, trace, *, save=True,
                      save_path="figures/periodic_not_circular/periodic_beta_fit.pdf"):
    """A 24-hour activity rhythm: the simulated observed activity with the
    model's posterior predictive median and central 50%/90% predictive
    intervals overlaid.

    The posterior predictive draws are sampled here (one row per draw) and
    summarised, so the notebook cell is a single call.

    The bands are equal-tailed percentile intervals, not HDIs. The
    predictive Beta is J-shaped for most of the day (density unbounded at
    0 or 1), and around the two crossover times the edge it piles up
    against switches, so a per-time HDI jumps between the top and the
    bottom of the scale and draws vertical walls. Percentiles stay smooth.

    Parameters
    ----------
    time : array of shape (T,)
        Hours in the day.
    activity : array of shape (T,)
        The simulated observed activity.
    model : pm.Model
        The fitted model (the posterior predictive is drawn from it).
    trace : InferenceData
        The fitted model's posterior.
    """
    ppc = pm.sample_posterior_predictive(
        trace, model, var_names=["activity_obs"],
        return_inferencedata=False, progressbar=False,
    )
    # posterior predictive samples: (chain, draw, time) OR (draw, time)
    y = np.asarray(ppc["activity_obs"])
    if y.ndim == 3:
        y = y.reshape(-1, y.shape[-1])  # (S, T)
    elif y.ndim == 2:
        pass
    else:
        raise ValueError(f"Unexpected posterior predictive shape: {y.shape}")

    median = np.median(y, axis=0)
    # Central intervals across draws at each time point: (T, 2) arrays.
    band50 = np.quantile(y, [0.25, 0.75], axis=0).T
    band90 = np.quantile(y, [0.05, 0.95], axis=0).T

    fig, ax = plt.subplots(figsize=(4.2, 2.4))

    # Observations: tiny points, light
    ax.plot(time, activity, ".", color="black", markersize=1.5, alpha=0.35, zorder=2)
    # 50%/90% central bands (outer 90% first, inner 50% on top)
    ax.fill_between(time, band90[:, 0], band90[:, 1], color="tab:orange",
                    alpha=0.18, linewidth=0, zorder=1)
    ax.fill_between(time, band50[:, 0], band50[:, 1], color="tab:orange",
                    alpha=0.35, linewidth=0, zorder=1)
    # Median line
    ax.plot(time, median, color="black", linewidth=1.3, zorder=3)

    # Minimal cosmetics (house style supplies the rest: font, facecolor, dpi)
    ax.set_xlabel("Time (hours)", fontsize=8)
    ax.set_ylabel("Activity", fontsize=8)
    ax.tick_params(labelsize=7, width=0.8, length=3)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_xlim(0, 24)
    ax.set_xticks([0, 6, 12, 18, 24])

    fig.tight_layout()
    _save(fig, save, save_path)
    return fig


#: Season colours for the black bear figure (house roles: amber, blue).
SEASON_COLORS = {"Spring": "#f4a300", "Fall": "#2f64ad"}


def black_bear_activity(model, trace, hours=None, prob=0.90):
    """Posterior activity curves for a typical camera site, by season.

    The detection probability per one-hour occasion is predicted from the
    stored posterior with the site effect left out (``include_group_specific
    =False``), so each curve is for a site whose random intercept is zero.
    Returns a DataFrame with ``Season``, ``Time``, the posterior ``median``
    and the ``low``/``high`` HDI bounds (the posterior of a probability at a
    fixed time is unimodal, so an HDI is a fair summary here).
    """
    import pandas as pd
    from periodic_not_circular_preprocess import harmonics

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
    bounds = np.asarray(az.hdi(p.T, prob=prob))    # (row, 2)
    grid["median"] = np.median(p, axis=0)
    grid["low"], grid["high"] = bounds[:, 0], bounds[:, 1]
    return grid[["Season", "Time", "median", "low", "high"]]


def plot_black_bear_activity(curves, *, save=True,
                             save_path="figures/periodic_not_circular/black_bear_activity.pdf"):
    """Black bear activity over the day in spring and fall: posterior
    median and 90% HDI of the hourly detection probability at a typical
    site, drawn per 1,000 camera-hours. ``curves`` is the output of
    :func:`black_bear_activity`."""
    fig, ax = plt.subplots(figsize=(4.2, 2.6))
    for season, part in curves.groupby("Season", observed=True, sort=False):
        color = SEASON_COLORS[season]
        ax.fill_between(part["Time"], 1000 * part["low"], 1000 * part["high"],
                        color=color, alpha=0.25, linewidth=0, zorder=1)
        ax.plot(part["Time"], 1000 * part["median"], color=color,
                linewidth=1.3, zorder=2, label=season)

    ax.set_xlabel("Time (hours)", fontsize=8)
    ax.set_ylabel("Hours with a bear detected\n(per 1,000 camera-hours)", fontsize=8)
    ax.tick_params(labelsize=7, width=0.6, length=3, direction="out")
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(0.6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_xlim(0, 24)
    ax.set_xticks([0, 6, 12, 18, 24])
    ax.set_ylim(bottom=0)
    ax.legend(frameon=False, fontsize=7, loc="upper left")

    fig.tight_layout()
    _save(fig, save, save_path)
    return fig
