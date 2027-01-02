"""Figures of the correlated-steps analysis.

* :func:`plot_autocorrelation`: residual autocorrelation (blue, posterior
  mean and 90% interval), heading autocorrelation (open dark-grey circles,
  90% bootstrap interval over animals) and the 90% range of the permutation
  null (dashed grey), one panel per study (the paper's
  ``supp_autocorrelation``);
* :func:`plot_metric_comparison`: within-animal concentration, heading correlation,
  centred heading autocorrelation and turning-angle correlation against a
  within-animal permutation null, by treatment;
* :func:`plot_thinning`: the effects fitted to all steps (blue) and to
  every second step (amber), concentration terms above and mean-direction
  terms below, and the density--order ranking by leave-one-locust-out on
  all steps and every third step (``supp_thinning_robustness``).

Colours follow the house roles: blue for estimates, amber for the
alternative fit, dark grey for observations, grey for the reference.
"""
from __future__ import annotations

from pathlib import Path
import re

import matplotlib.pyplot as plt
import numpy as np

from unwrap import plots

from correlated_steps import data, posthoc

BLUE = "#2f64ad"
AMBER = "#f4a300"
DARK = "#3a3a3a"
GREY = "#9e9e9e"

FIG_DIR = Path(__file__).resolve().parents[2] / "figures" / "correlated_steps"

EXTRA_RC = {"axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
            "xtick.major.size": 3, "ytick.major.size": 3, "axes.spines.top": False,
            "axes.spines.right": False, "font.size": 8, "axes.titlesize": 8,
            "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
            "legend.fontsize": 7}

#: Panel titles (with the step that each lag is a multiple of).
PANEL_TITLES = {
    "locust_marching": "Locust density–order\n(9 BL steps)",
    "locust_decision": "Locust mixture\n(9 BL steps)",
    "bat_homing": "Bats\n(20 m steps)",
    "zebra_group_escape": "Zebras\n(5 m steps)",
    "beetle_light_pollution": "Beetles\n(successive trials)",
}
X_LABELS = {"body lengths": "Separation (body lengths)", "m": "Separation (m)",
            "trials": "Trials apart"}


set_style, _ = plots.study_style(FIG_DIR, EXTRA_RC)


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
                label="Random (90%)")
        ax.fill_between(head["separation"], head["lo"], head["hi"], color=GREY,
                        alpha=0.3, lw=0)
        ax.plot(head["separation"], head["mean"], color=DARK, lw=1.0, marker="o", ms=3,
                mfc="white", mew=0.8, label="Heading, centered per individual")
        ax.fill_between(x, resid["lo"], resid["hi"], color=BLUE, alpha=0.3, lw=0)
        ax.plot(x, resid["mean"], color=BLUE, lw=1.2, marker="o", ms=3, label="Residual")
        study = data.STUDIES[key]
        ax.set_title(PANEL_TITLES[key])
        ax.set_xlabel(X_LABELS[study.unit])
        ax.set_xlim(0, None)
    np.atleast_1d(axes)[0].set_ylabel("Autocorrelation")
    handles, labels = np.atleast_1d(axes)[0].get_legend_handles_labels()
    order = [labels.index(n) for n in ("Residual", "Heading, centered per individual",
                                       "Random (90%)")]
    fig.legend([handles[i] for i in order], [labels[i] for i in order], loc="lower center",
               ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.12))
    return fig


#: Panel letters and titles of the thinning figure, by study.
THIN_PANELS = (("a", "locust_marching", "Locust density–order"),
               ("b", "locust_decision", "Locust mixture"),
               ("c", "bat_homing", "Bats"),
               ("d", "zebra_group_escape", "Zebras (5 m)"))
#: ``κ_μ`` of the effect names, set with a subscript in the figure's font.
KAPPA_MU = r"$\mathregular{κ_μ}$"


def subscripts(label):
    """``label`` with the subscripts of ``κ_μ``, ``κ_neighbor``, ``κ_previous`` and ``κ_group`` set as such."""
    return re.sub(r"κ_(\w+)", r"$\\mathregular{κ_{\1}}$", label)


KAPPA_XLABEL = {"locust_marching": f"κ and {KAPPA_MU} (link scale)",
                "locust_decision": "Concentration (link scale)",
                "bat_homing": "Effect (link scale)",
                "zebra_group_escape": "Concentration (log link, per SD)"}


def draw_forest(ax, rows, fits, colors, *, zero=0.0):
    """One row per effect of ``rows`` (:func:`posthoc.effect_table`), with a point at
    the mean and a bar over the interval of each fit."""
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
    ax.set_yticks(range(len(effects)), [subscripts(e) for e in effects])
    ax.set_ylim(len(effects) - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)


def draw_group_loo(ax, group_loo):
    """The ELPD difference of each model from the best one (± SE), one color per
    fit of ``group_loo`` (:func:`posthoc.group_loo_ranking`)."""
    labels = list(group_loo)
    order = list(group_loo[labels[0]]["pretty_name"])
    for j, (label, color) in enumerate(zip(labels, (BLUE, AMBER))):
        t = group_loo[label].set_index("pretty_name").loc[order]
        y = np.arange(len(order)) + (j - 0.5) * 0.3
        ax.errorbar(t["delta_elpd"], y, xerr=t["se_delta_elpd"].fillna(0), fmt="o",
                    color=color, ms=3.5, lw=1.4, capsize=0, label=label)
    ax.axvline(0, color=GREY, lw=0.6, zorder=0)
    ax.set_yticks(range(len(order)), order)
    ax.set_ylim(len(order) - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("Δ ELPD vs best, leave-one-individual-out (± SE)")
    ax.legend(frameon=False, loc="upper left")


def plot_group_loo(group_loo):
    """The model comparison of the density--order locusts (:func:`draw_group_loo`)."""
    fig, ax = plt.subplots(figsize=(5.4, 2.3), constrained_layout=True)
    draw_group_loo(ax, group_loo)
    return fig


def plot_standard_errors(se):
    """ELPD differences between two models with their standard errors across steps
    (grey) and across animals (blue), one row per row of :func:`posthoc.se_table`."""
    fig, ax = plt.subplots(figsize=(5.4, 2.4), constrained_layout=True)
    y = np.arange(len(se))
    for column, color, shift, label in (("se_step", GREY, -0.15, "SE across steps"),
                                        ("se_animal", BLUE, 0.15, "SE across animals")):
        ax.errorbar(se["delta_elpd"], y + shift, xerr=se[column], fmt="o", color=color, ms=3.5,
                    lw=1.4, capsize=0, label=label)
    ax.axvline(0, color=GREY, lw=0.6, zorder=0)
    ax.set_yticks(y, [d if s == "Total" else f"{d}: {s}" for d, s in zip(se["data"], se["subset"])])
    ax.set_ylim(len(se) - 0.5, -0.5)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("ELPD difference (± SE)")
    ax.legend(frameon=False, loc="lower right")
    return fig


def plot_thinning(effects, group_loo=None, fits=("All steps", "Every 2nd step")):
    """The thinning figure. ``effects`` is :func:`posthoc.effect_table` for
    the four trajectory studies (concatenated); ``group_loo`` maps a fit label
    (``"All steps"``, ``"Every 3rd step"``) to the leave-one-locust-out
    table of :func:`posthoc.group_loo_ranking`."""
    colors = (BLUE, AMBER)
    fig = plt.figure(figsize=(7.2, 9.6 if group_loo is not None else 7.6))
    outer = fig.add_gridspec(3 if group_loo is not None else 2, 2,
                             height_ratios=[1, 1, 0.62][:3 if group_loo is not None else 2],
                             hspace=0.38, wspace=0.95, left=0.2, right=0.98, top=0.93,
                             bottom=0.05)
    for idx, (letter, key, title) in enumerate(THIN_PANELS):
        rows = effects[effects["study"] == key]
        kap = rows[rows["kind"] == "kappa"]
        mu = rows[rows["kind"] == "mu"]
        n_k, n_m = kap["effect"].nunique(), mu["effect"].nunique()
        cell = outer[idx // 2, idx % 2].subgridspec(2, 1, height_ratios=[n_k + 1.6, n_m + 1.6],
                                                     hspace=0.55)
        ax_k = fig.add_subplot(cell[0] if n_m else cell[:])
        draw_forest(ax_k, kap, fits, colors)
        ax_k.set_xlabel(KAPPA_XLABEL[key])
        ax_k.set_title(title)
        if n_m:
            ax_m = fig.add_subplot(cell[1])
            draw_forest(ax_m, mu, fits, colors)
            ax_m.set_xlabel("Mean direction (°)")
        ax_k.text(-0.55, 1.08, f"{letter}.", transform=ax_k.transAxes, fontweight="bold",
                  fontsize=10, va="bottom")
    handles = [plt.Line2D([], [], color=c, lw=1.6) for c in colors]
    fig.legend(handles, list(fits), loc="upper center", ncol=2, frameon=False,
               bbox_to_anchor=(0.55, 0.995))
    if group_loo is not None:
        ax = fig.add_subplot(outer[2, :])
        draw_group_loo(ax, group_loo)
        ax.set_title("Locust density–order model ranking")
        ax.text(-0.2, 1.08, "e.", transform=ax.transAxes, fontweight="bold", fontsize=10,
                va="bottom")
    return fig


# ----------------------------------------------------------------------
# Choosing the step length
# ----------------------------------------------------------------------
LIGHT_BLUE = "#8fb0de"
#: The step lengths used in the paper, in each study's unit.
CHOSEN = {"locust": 9.0, "zebra_group_escape": 5.0, "bat_homing": 20.0}


def draw_chosen_step_length(ax, x, label, *, text=True):
    """A dashed line at the step length that the study uses."""
    ax.axvline(x, color=AMBER, ls="--", lw=1.0, zorder=1)
    if text:
        ax.text(x, 0.97, f" chosen\n {label}", transform=ax.get_xaxis_transform(),
                color=AMBER, va="top", ha="left", fontsize=8)


def draw_series(ax, t, color, *, open_marker=False, label=None, band=None, x="step_length",
                y="turning", lo="turning_lo", hi="turning_hi"):
    """One curve with its band: by default the turning-angle correlation against
    the step length."""
    ax.fill_between(t[x], t[lo], t[hi], color=band or color, alpha=0.3 if band else 0.18, lw=0)
    ax.plot(t[x], t[y], color=color, lw=1.2, marker="o", ms=3.5,
            mfc="white" if open_marker else color, mew=0.9, label=label)


#: How the two permutation nulls are drawn: band opacity, line style, label.
NULL_STYLE = {"turns": (0.4, "--", "Turns shuffled"),
              "headings": (0.2, ":", "Headings shuffled")}


def draw_null_band(ax, x, mean, lo, hi, name, *, label=True):
    """The mean and band of one permutation null, in its :data:`NULL_STYLE`."""
    alpha, ls, text = NULL_STYLE[name]
    ax.fill_between(x, lo, hi, color=GREY, alpha=alpha, lw=0, zorder=0,
                    label=text if label else None)
    ax.plot(x, mean, color=GREY, ls=ls, lw=0.9, zorder=0)


def draw_turns_null(ax, t, *, label=True):
    """The null of a step-length sweep: the turns of each animal shuffled."""
    draw_null_band(ax, t["step_length"], t["turns_null"], t["turns_null_lo"], t["turns_null_hi"],
                   "turns", label=label)


def plot_step_length_choice(sweeps):
    """Turning-angle correlation against step length (``supp_step_length_choice``).
    ``sweeps`` maps a study key to its :func:`posthoc.step_length_sweep` table.
    The grey band is the 90% range with the turns shuffled within each animal, the
    reference for the step length."""
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.15), constrained_layout=True)
    ax = axes[0]
    draw_turns_null(ax, sweeps["locust_marching"], label=False)
    draw_turns_null(ax, sweeps["locust_decision"], label=False)
    draw_series(ax, sweeps["locust_marching"], BLUE, label="Density–order")
    draw_series(ax, sweeps["locust_decision"], DARK, open_marker=True, band=GREY, label="Mixture")
    draw_chosen_step_length(ax, CHOSEN["locust"], f"{CHOSEN['locust']:g} BL")
    ax.set_xlabel("Step length (body lengths)")
    ax.set_xticks(range(3, 16, 3))
    ax.set_title("Locusts")
    # right of the line at the chosen step length
    ax.legend(frameon=False, loc="upper right", bbox_to_anchor=(1.05, 0.8), fontsize=6,
              handlelength=1.4, handletextpad=0.4, borderpad=0)
    for ax, key, label, title in ((axes[1], "zebra_group_escape", "5 m", "Zebras"),
                                  (axes[2], "bat_homing", "20 m", "Bats")):
        draw_turns_null(ax, sweeps[key], label=key == "bat_homing")
        draw_series(ax, sweeps[key], BLUE)
        draw_chosen_step_length(ax, CHOSEN[key], label)
        ax.set_xlabel("Step length (m)")
        ax.set_title(title)
        ax.set_xlim(0, None)
    lo = min(float(t[c].min()) for t in sweeps.values() for c in ("turning_lo", "turns_null_lo"))
    hi = max(float(t["turning_hi"].max()) for t in sweeps.values())
    pad = 0.05 * (hi - lo)
    for letter, ax in zip("abc", axes):
        ax.axhline(0, color=GREY, lw=0.6, zorder=0)
        ax.set_ylim(lo - pad, hi + pad)
        ax.text(-0.18, 1.04, f"{letter}.", transform=ax.transAxes, fontweight="bold",
                fontsize=10, va="bottom")
    axes[0].set_ylabel("Turning-angle correlation")
    axes[2].legend(frameon=False, loc="upper right", bbox_to_anchor=(1, 0.8), fontsize=6)
    return fig


#: Colours of the fits in ``supp_zebra_step_length``, in order (2 m, 5 m,
#: every second 5 m step).
ZEBRA_FIT_COLORS = (AMBER, BLUE, LIGHT_BLUE)


def draw_dodged_effects(ax, table, fits, effects):
    """The effects of ``table`` side by side, one color per fit: a point at the mean
    and a bar over the interval."""
    colors = dict(zip(fits, ZEBRA_FIT_COLORS))
    n = len(fits)
    for i, effect in enumerate(effects):
        for j, fit in enumerate(fits):
            r = table[(table["effect"] == effect) & (table["fit"] == fit)].iloc[0]
            x = i + (j - (n - 1) / 2) * 0.27
            ax.plot([x, x], [r["lo"], r["hi"]], color=colors[fit], lw=1.4,
                    solid_capstyle="butt")
            ax.plot(x, r["mean"], "o", color=colors[fit], ms=3.5,
                    label=fit if i == 0 else None)
    ax.axhline(0, color=GREY, lw=0.6, zorder=0)
    ax.set_xticks(range(len(effects)), effects, rotation=25, ha="right",
                  rotation_mode="anchor")
    ax.set_xlim(-0.6, len(effects) - 0.4)
    ax.tick_params(axis="x", length=0)


def plot_zebra_step_length(sweep, residual_lag1, effects,
                           fits=("2 m", "5 m (paper)", "5 m, every 2nd step")):
    """The zebra step-length figure (``supp_zebra_step_length``).

    ``sweep`` is the zebra :func:`posthoc.step_length_sweep` table,
    ``residual_lag1`` maps a step length (m) to the lag-1 residual
    autocorrelation of the model fitted at that length (a row of
    :func:`posthoc.residual_acf`), and ``effects`` is the effect table
    (``effect``, ``kind``, ``fit``, ``mean``, ``lo``, ``hi``) of the fits
    labelled ``fits`` (2 m, 5 m and every second 5 m step, in that order)."""
    fig = plt.figure(figsize=(7.2, 4.9))
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.25], hspace=0.62, left=0.09,
                          right=0.93, top=0.93, bottom=0.17)
    top = gs[0].subgridspec(1, 3, wspace=0.62)
    bottom = gs[1].subgridspec(1, 2, width_ratios=[3.4, 1], wspace=0.25)
    x = sweep["step_length"]
    # a. lag-1 autocorrelation
    ax = fig.add_subplot(top[0])
    draw_series(ax, sweep, DARK, open_marker=True, band=GREY, y="heading_lag1",
                lo="heading_lag1_lo", hi="heading_lag1_hi")
    draw_series(ax, sweep, AMBER, y="relative_heading_lag1", lo="relative_heading_lag1_lo",
                hi="relative_heading_lag1_hi")
    for length, r in sorted(residual_lag1.items()):
        ax.plot(length, r["mean"], "D", color=BLUE, ms=6, zorder=5)
        ax.plot([length, length], [r["lo"], r["hi"]], color=BLUE, lw=1.2, zorder=5)
    ax.text(0.98, 1.0, "Heading,\ncentered per\nindividual", transform=ax.transAxes,
            color=DARK, ha="right", va="top", fontsize=7)
    ax.text(0.98, 0.35, "Heading relative\nto neighbors", transform=ax.transAxes,
            color=AMBER, ha="right", va="center", fontsize=7)
    five = residual_lag1[max(residual_lag1)]
    ax.text(max(residual_lag1) + 0.4, five["mean"] + 0.09, "Residual", color=BLUE, va="center",
            fontsize=7)
    ax.set_ylim(0, 1)
    ax.set_ylabel("Lag-1 autocorrelation")
    ax.set_title("Lag-1 autocorrelation")
    # b. turning-angle correlation
    bx = fig.add_subplot(top[1])
    draw_series(bx, sweep, DARK, band=GREY)
    bx.axhline(0, color=GREY, lw=0.6, zorder=0)
    bx.set_ylabel("Turning-angle correlation")
    bx.set_title("Turning-angle correlation")
    # c. post-approach steps per zebra and step duration
    cx = fig.add_subplot(top[2])
    cx.plot(x, sweep["median_post_steps"], color=DARK, marker="o", ms=3.5, lw=1.2)
    cx.set_yscale("log")
    cx.set_ylabel("Steps per individual")
    cx2 = cx.twinx()
    cx2.plot(x, sweep["median_step_s"], color=AMBER, marker="s", ms=3.5, lw=1.2)
    cx2.set_ylabel("Median step duration (s)", color=AMBER)
    cx2.tick_params(axis="y", colors=AMBER)
    cx2.spines["right"].set_visible(True)
    cx2.spines["right"].set_color(AMBER)
    cx2.spines["top"].set_visible(False)
    cx2.set_ylim(0, None)
    cx.set_title("Steps per individual")
    for letter, a in zip("abc", (ax, bx, cx)):
        a.axvline(CHOSEN["zebra_group_escape"], color=GREY, ls="--", lw=0.8, zorder=0)
        a.set_xlabel("Step length (m)")
        a.set_xlim(0, float(x.max()) + 1)
        a.text(-0.34, 1.06, f"{letter}.", transform=a.transAxes, fontweight="bold",
               fontsize=10, va="bottom")
    # d, e. the coefficients of the two concentrations
    fits = list(fits)
    dx, ex = fig.add_subplot(bottom[0]), fig.add_subplot(bottom[1])
    for a, name in ((dx, "κ_neighbor"), (ex, "κ_previous")):
        table = effects[effects["effect"].str.startswith(name)]
        table = table.assign(effect=table["effect"].str.removeprefix(f"{name}: "))
        draw_dodged_effects(a, table, fits, list(dict.fromkeys(table["effect"])))
        a.set_title(f"Effects on {subscripts(name)}")
    dx.set_ylabel("Effect (log link, per SD)")
    # one row of keys in headroom above the data
    low, high = dx.get_ylim()
    dx.set_ylim(low, high + 0.15 * (high - low))
    dx.legend(frameon=False, loc="upper right", ncols=len(fits), handletextpad=0.2,
              columnspacing=1.2, borderaxespad=0.2)
    for letter, a in (("d", dx), ("e", ex)):
        a.text(-0.1 if letter == "d" else -0.3, 1.06, f"{letter}.", transform=a.transAxes,
               fontweight="bold", fontsize=10, va="bottom")
    return fig


def plot_metric_comparison(table, by="order", xlabel="Order"):
    """Within-individual concentration and three measures of dependence between successive
    steps against ``by`` (:func:`posthoc.metric_comparison`): the observed
    value (blue, 90% bootstrap interval over animals) and the 90% range of
    the within-animal permutation null of the headings (light grey band,
    its mean dotted), which
    is what each measure reads for equally directed animals without any
    dependence between steps, and for the turning-angle correlation also
    the null with each animal's turns permuted (darker grey, dashed), which keeps the
    persistence of the headings but makes successive turns independent."""
    metrics = list(posthoc.METRICS)
    titles = {"resultant": "Within-individual\nconcentration",
              "plain": "Heading correlation\n",
              "centred": "Heading autocorrelation,\ncentered per individual",
              "turning": "Turning-angle\ncorrelation"}
    ylabels = {"resultant": "Mean resultant length", "plain": "Lag-1 correlation",
               "centred": "Lag-1 autocorrelation", "turning": "Lag-1 correlation"}
    fig, axes = plt.subplots(1, len(metrics), figsize=(7.2, 2.2), constrained_layout=True)
    for letter, ax, key in zip("abcd", axes, metrics):
        t = table[table["metric"] == key].sort_values(by)
        x = t[by].to_numpy(float)
        if key != "resultant":
            draw_null_band(ax, x, t["null_mean"], t["null_lo"], t["null_hi"], "headings")
            ax.axhline(0, color=GREY, lw=0.6, zorder=0)
        if key == "turning":
            draw_null_band(ax, x, t["turns_null_mean"], t["turns_null_lo"], t["turns_null_hi"],
                           "turns")
            handles, labels = ax.get_legend_handles_labels()
            ax.legend(handles[::-1], labels[::-1], frameon=False, loc="upper right",
                      fontsize=6)
        ax.vlines(x, t["lo"], t["hi"], color=BLUE, lw=1.2)
        ax.plot(x, t["value"], "o-", color=BLUE, ms=3.5, lw=1.0, label="Observed")
        ax.set_title(titles[key])
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabels[key])
        ax.set_ylim((0, 1) if key == "resultant" else (-0.6, 1))
        ax.text(-0.3, 1.04, f"{letter}.", transform=ax.transAxes, fontweight="bold",
                fontsize=10, va="bottom")
    handles, labels = axes[1].get_legend_handles_labels()
    axes[1].legend(handles[::-1], labels[::-1], frameon=False, loc="lower right")
    return fig
