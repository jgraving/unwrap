"""Figures of the serial-dependence analysis.

* :func:`plot_autocorrelation`: residual autocorrelation (blue, posterior
  mean and 90% interval), heading autocorrelation (open dark-grey circles,
  90% bootstrap interval over animals) and the 90% range of the permutation
  null (dashed grey), one panel per study (the paper's
  ``supp_autocorrelation``);
* :func:`plot_thinning`: the effects fitted to all steps (blue) and to
  every second step (amber), concentration terms above and mean-direction
  terms below, and the density--order ranking by leave-one-locust-out on
  all steps and every third step (``supp_thinning_robustness``).

Colours follow the house roles: blue for estimates, amber for the
alternative fit, dark grey for observations, grey for the reference.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from unwrap import plots as _plots

from heading_autocorrelation import data

BLUE = "#2f64ad"
AMBER = "#f4a300"
DARK = "#3a3a3a"
GREY = "#9e9e9e"

FIG_DIR = Path(__file__).resolve().parents[2] / "figures" / "heading_autocorrelation"

_EXTRA_RC = {"axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
             "xtick.major.size": 3, "ytick.major.size": 3, "axes.spines.top": False,
             "axes.spines.right": False, "font.size": 8, "axes.titlesize": 8,
             "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
             "legend.fontsize": 7}

#: Panel titles (with the step that each lag is a multiple of).
PANEL_TITLES = {
    "locust_alignment": "Locust density–order\n(6 BL steps)",
    "locust_decision": "Locust mixture\n(6 BL steps)",
    "bat_homing": "Bats\n(20 m steps)",
    "zebra_group_escape": "Zebra, + neighbor alignment\n(5 m steps)",
    "beetle_light_pollution": "Beetles\n(successive trials)",
}
X_LABELS = {"body lengths": "Separation (body lengths)", "m": "Separation (m)",
            "trials": "Trials apart"}


def set_style():
    _plots.set_style(FIG_DIR, _EXTRA_RC)


def plot_autocorrelation(results, studies=tuple(PANEL_TITLES)):
    """One panel per study. ``results`` maps a study key to
    ``(residual, heading)``, the tables of :func:`posthoc.residual_acf` and
    :func:`posthoc.heading_acf`."""
    fig, axes = plt.subplots(1, len(studies), figsize=(7.2, 2.1), sharey=True,
                             constrained_layout=True)
    for ax, key in zip(np.atleast_1d(axes), studies):
        resid, head = results[key]
        x = resid["separation"].to_numpy()
        ax.axhline(0, color=GREY, lw=0.6, zorder=0)
        ax.plot(x, resid["null_lo"], ls="--", color=GREY, lw=0.8)
        ax.plot(x, resid["null_hi"], ls="--", color=GREY, lw=0.8,
                label="Residual, permutation null (90%)")
        ax.fill_between(head["separation"], head["lo"], head["hi"], color=GREY,
                        alpha=0.3, lw=0)
        ax.plot(head["separation"], head["mean"], color=DARK, lw=1.0, marker="o", ms=3,
                mfc="white", mew=0.8, label="Heading, centred per animal")
        ax.fill_between(x, resid["lo"], resid["hi"], color=BLUE, alpha=0.3, lw=0)
        ax.plot(x, resid["mean"], color=BLUE, lw=1.2, marker="o", ms=3, label="Residual")
        study = data.STUDIES[key]
        ax.set_title(PANEL_TITLES[key])
        ax.set_xlabel(X_LABELS[study.unit])
        ax.set_xlim(0, None)
    np.atleast_1d(axes)[0].set_ylabel("Autocorrelation")
    handles, labels = np.atleast_1d(axes)[0].get_legend_handles_labels()
    order = [labels.index(n) for n in ("Residual", "Heading, centred per animal",
                                       "Residual, permutation null (90%)")]
    fig.legend([handles[i] for i in order], [labels[i] for i in order], loc="lower center",
               ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.12))
    return fig


#: Panel letters and titles of the thinning figure, by study.
THIN_PANELS = (("a", "locust_alignment", "Locust density–order"),
               ("b", "locust_decision", "Locust mixture"),
               ("c", "bat_homing", "Bats"),
               ("d", "zebra_group_escape", "Zebras (5 m)"))
KAPPA_XLABEL = {"locust_alignment": "Concentration (link scale)",
                "locust_decision": "Concentration (link scale)",
                "bat_homing": "Effect (link scale)",
                "zebra_group_escape": "Concentration (log link, per SD)"}


def _forest(ax, rows, fits, colors, *, zero=0.0):
    effects = list(dict.fromkeys(rows["effect"]))
    n = len(fits)
    for i, effect in enumerate(effects):
        for j, (fit, color) in enumerate(zip(fits, colors)):
            r = rows[(rows["effect"] == effect) & (rows["fit"] == fit)]
            if r.empty:
                continue
            r = r.iloc[0]
            y = i + (j - (n - 1) / 2) * 0.28
            ax.plot([r["lo"], r["hi"]], [y, y], color=color, lw=1.4, solid_capstyle="butt")
            ax.plot(r["mean"], y, "o", color=color, ms=3.5)
    ax.axvline(zero, color=GREY, lw=0.6, zorder=0)
    ax.set_yticks(range(len(effects)), effects)
    ax.set_ylim(len(effects) - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)


def plot_thinning(effects, loio=None, fits=("All steps", "Every 2nd step")):
    """The thinning figure. ``effects`` is :func:`posthoc.effect_table` for
    the four trajectory studies (concatenated); ``loio`` maps a fit label
    (``"All steps"``, ``"Every 3rd step"``) to the leave-one-locust-out
    table of :func:`posthoc.loio_ranking`."""
    colors = (BLUE, AMBER)
    fig = plt.figure(figsize=(7.2, 9.6 if loio is not None else 7.6))
    outer = fig.add_gridspec(3 if loio is not None else 2, 2,
                             height_ratios=[1, 1, 0.62][:3 if loio is not None else 2],
                             hspace=0.38, wspace=0.65, left=0.2, right=0.98, top=0.93,
                             bottom=0.05)
    for idx, (letter, key, title) in enumerate(THIN_PANELS):
        rows = effects[effects["study"] == key]
        kap = rows[rows["kind"] == "kappa"]
        mu = rows[rows["kind"] == "mu"]
        n_k, n_m = kap["effect"].nunique(), mu["effect"].nunique()
        cell = outer[idx // 2, idx % 2].subgridspec(2, 1, height_ratios=[n_k + 1.6, n_m + 1.6],
                                                     hspace=0.55)
        ax_k, ax_m = fig.add_subplot(cell[0]), fig.add_subplot(cell[1])
        _forest(ax_k, kap, fits, colors)
        ax_k.set_xlabel(KAPPA_XLABEL[key])
        ax_k.set_title(title)
        _forest(ax_m, mu, fits, colors)
        ax_m.set_xlabel("Mean direction (°)")
        ax_k.text(-0.55, 1.08, f"{letter}.", transform=ax_k.transAxes, fontweight="bold",
                  fontsize=10, va="bottom")
    handles = [plt.Line2D([], [], color=c, lw=1.6) for c in colors]
    fig.legend(handles, list(fits), loc="upper center", ncol=2, frameon=False,
               bbox_to_anchor=(0.55, 0.995))
    if loio is not None:
        ax = fig.add_subplot(outer[2, :])
        labels = list(loio)
        order = list(loio[labels[0]]["pretty_name"])
        for j, (label, color) in enumerate(zip(labels, colors)):
            t = loio[label].set_index("pretty_name").loc[order]
            y = np.arange(len(order)) + (j - 0.5) * 0.3
            ax.errorbar(t["delta_elpd"], y, xerr=t["se_delta_elpd"].fillna(0), fmt="o",
                        color=color, ms=3.5, lw=1.4, capsize=0, label=label)
        ax.axvline(0, color=GREY, lw=0.6, zorder=0)
        ax.set_yticks(range(len(order)), order)
        ax.set_ylim(len(order) - 0.5, -0.5)
        ax.tick_params(axis="y", length=0)
        ax.set_xlabel("Δ ELPD vs best, leave one animal out (± SE)")
        ax.set_title("Locust density–order model ranking")
        ax.legend(frameon=False, loc="upper left")
        ax.text(-0.2, 1.08, "e.", transform=ax.transAxes, fontweight="bold", fontsize=10,
                va="bottom")
    return fig
