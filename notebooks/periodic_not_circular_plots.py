"""Figure helpers for the periodic_not_circular example notebook.

The notebook keeps the statistical code (loading the black bear data,
building and fitting the binomial model); this module holds the matplotlib
"how" (axes, bands, cosmetics) and the export of the figure.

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
