"""Figures of the results of ``scenarios.py``.

    python paper_figures/simulation_recovery/scenario_figures.py --runs DIR \\
        [--refits DIR1 DIR2] [--font-dir FONTS] [--output-dir OUT]

Writes, as PDF and PNG:

* ``simulation_individuals``: individual mean directions, and few individuals;
* ``simulation_mixtures``: two directions and partly directed headings;
* ``simulation_correlated_steps``: headings that depend on the previous ones;
* ``simulation_locust_directions``: effects of density and order in the locust design.

It also writes the tables of ``scenario_summary.py``. The tables and the figure of the
mixtures use the refits. The errors use the fits that passed the convergence
checks. The model comparisons use every dataset.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SCRIPTS = Path(__file__).resolve().parents[1]
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from unwrap.plots.export import save_pdf  # noqa: E402
from unwrap.plots import resolve_fonts  # noqa: E402

from simulation_recovery.figures import AMBER, BLUE, DARK, GREY, OUT, passed, style_axes  # noqa: E402
from simulation_recovery.scenario_summary import load, tables, with_refits, write_tables  # noqa: E402
from simulation_recovery.scenarios import (  # noqa: E402
    COVARIATE_MODELS, LOCUST_ESTIMATES, LOCUST_STEPS, SHARED_DIRECTION, STUDIES)

#: Correlation of successive residual heading vectors left in the example data at
#: their step lengths (``assets/heading-autocorrelation/heading_autocorrelation.json``).
#: Only the zebra model has predictors that change from step to step. The predictors of the
#: locusts (density and order) and the bats (treatment) differ between individuals.
STEP_LEVEL_EXAMPLES = {"zebras": 0.42}
BETWEEN_INDIVIDUAL_EXAMPLES = {"locusts": 0.51, "bats": 0.75}
#: Each kind of comparison has its own colors, mostly from seaborn's colorblind palette.
#: Differences between individuals accounted for or ignored: offsets for μ, and the SE.
INDIVIDUALS, NO_INDIVIDUALS = "#029e73", "#d55e00"
NARROW_PRIOR, WIDE_PRIOR = "#cc78bc", "#1b4f72"
TRUE_MODEL, OTHER_MODEL = BLUE, AMBER
#: Low to high mixture weight of component 1, and of the directed component (seaborn
#: "crest"), and few to all steps kept ("flare").
COMPONENT_WEIGHTS = ("#e8998d", "#9b2226")
DIRECTED_WEIGHTS = ("#98c691", "#33858d", "#2b3a76")
STEPS_KEPT = ("#eca479", "#c14168", "#562666")
#: The colors of the studies in their main figures.
STUDY_COLORS = {"locusts": "#de8f05", "bats": "#0072b2"}
MODEL_LABELS = {"neither": "no effect", "concentration": "κ", "agreement": "κμ", "both": "κ and κμ",
                SHARED_DIRECTION: "κ, no μ offsets"}


#: Correlated steps in the locust figure, against grey for independent steps.
PETROL = "#146c86"


def factors(table):
    """``table`` with the design factors of each condition as columns."""
    design = pd.DataFrame([{"study": s, "condition": c, **cell}
                           for s, (_, cells) in STUDIES.items() for c, cell in enumerate(cells)])
    return table.merge(design, on=["study", "condition"], suffixes=("", "_design"))


def panel_label(ax, letter, x=-0.02, y=1.12):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=9, weight="bold", ha="right", va="bottom")


def title(ax, text):
    ax.set_title(text, fontsize=7, pad=4)


def mean_and_range(ax, x, values, color, *, marker="o", ls="-", ms=3.2):
    """The mean of ``values`` over datasets and the range of 90% of them."""
    ax.plot([x, x], np.quantile(values, [0.05, 0.95]), color=color, lw=0.9, ls=ls)
    ax.plot(x, np.mean(values), marker, ms=ms, color=color, mec="none")


def elpd_gains(selection, study, comparison, model, without):
    """The ELPD of ``model`` minus that of the model ``without`` the effect, per dataset."""
    g = selection[(selection["study"] == study) & (selection["comparison"] == comparison)
                  & (selection["unit"] == "by_score")]
    wide = g.pivot(index=["study", "condition", "rep"], columns="model", values="delta_elpd")
    return factors((wide[model] - wide[without]).rename("gain").reset_index())


# ----------------------------------------------------------------------
def individuals_figure(params, selection):
    fig = plt.figure(figsize=(7.2, 5.9))
    gs = fig.add_gridspec(2, 1, hspace=0.72, left=0.088, right=0.985, top=0.885, bottom=0.085,
                          height_ratios=[1, 1])
    top = gs[0].subgridspec(1, 2, wspace=0.66, width_ratios=[3, 1.85])[0].subgridspec(1, 3, wspace=0.3)
    errors = factors(params[(params["study"] == "individual_directions") & params["passed"]])
    for k, (name, text) in enumerate((("kappa_intercept", "Within-individual\nconcentration κ (log)"),
                                      ("kappa_slope", "Effect on κ (log)"),
                                      ("sigma", "SD of κ between\nindividuals (log)"))):
        ax = fig.add_subplot(top[k])
        for m, (fit, color, dy) in enumerate((("both", INDIVIDUALS, -0.16),
                                              (SHARED_DIRECTION, NO_INDIVIDUALS, 0.16))):
            for i, truth in enumerate(COVARIATE_MODELS):
                for n, shift, face in ((20, -0.06, "white"), (60, 0.06, color)):
                    e = errors[(errors["parameter"] == name) & (errors["fit"] == fit)
                               & (errors["truth"] == truth) & (errors["n_ind"] == n)]["error"]
                    y = i + dy + shift
                    ax.plot(np.quantile(e, [0.05, 0.95]), [y, y], color=color, lw=0.9)
                    ax.plot(e.mean(), y, "o", ms=3.4, mec=color, mfc=face, mew=0.8)
        ax.axvline(0, color=GREY, lw=0.8, ls=(0, (3, 2)), zorder=0)
        ax.set_yticks(range(4), [MODEL_LABELS[t] for t in COVARIATE_MODELS] if k == 0 else [])
        ax.set_ylim(3.5, -0.5)
        title(ax, text)
        ax.set_xlabel("Estimate − true", fontsize=6.5, labelpad=1)
        style_axes(ax)
        if k == 0:
            ax.set_ylabel("Simulated effect on", fontsize=6.5, labelpad=2)
            panel_label(ax, "a", x=-0.28)
    handles = [mpl.lines.Line2D([], [], color=c, marker="o", ms=3.4, lw=0.9, label=t)
               for c, t in ((INDIVIDUALS, "individual offsets for μ"),
                            (NO_INDIVIDUALS, "no individual offsets for μ"))]
    handles += [mpl.lines.Line2D([], [], color=DARK, marker="o", ms=3.4, lw=0, mfc=f, label=t)
                for f, t in (("white", "20 individuals"), (DARK, "60 individuals"))]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.06, 1.0), ncol=4, fontsize=6.5,
               frameon=False, columnspacing=1.4, handletextpad=0.5)
    ax = fig.add_subplot(gs[0].subgridspec(1, 2, wspace=0.66, width_ratios=[3, 1.85])[1])
    elpd = factors(selection[selection["study"] == "individual_directions"])
    keys = ["truth", "n_ind", "rep"]
    true = elpd[elpd["model"] == elpd["truth"]].set_index(keys)["delta_elpd"]
    elpd = elpd.join(true.rename("true_model"), on=keys)
    elpd["difference"] = elpd["delta_elpd"] - elpd["true_model"]
    y, ticks = 0.0, []
    for truth in COVARIATE_MODELS:
        first = y
        for model in [*(m for m in COVARIATE_MODELS if m != truth), SHARED_DIRECTION]:
            color = NO_INDIVIDUALS if model == SHARED_DIRECTION else INDIVIDUALS
            for n, shift, face in ((20, -0.17, "white"), (60, 0.17, color)):
                d = elpd[(elpd["truth"] == truth) & (elpd["model"] == model)
                         & (elpd["n_ind"] == n)]["difference"]
                ax.plot(np.quantile(d, [0.05, 0.95]), [y + shift] * 2, color=color, lw=0.9)
                ax.plot(d.median(), y + shift, "o", ms=3.0, mec=color, mfc=face, mew=0.8)
            ticks.append((y, MODEL_LABELS[model]))
            y += 1
        middle = (first + y - 1) / 2
        ax.plot([-0.45, -0.45], [first - 0.3, y - 0.7], transform=ax.get_yaxis_transform(), color=DARK,
                lw=0.8, clip_on=False)
        ax.text(-0.48, middle, MODEL_LABELS[truth], transform=ax.get_yaxis_transform(), fontsize=6.5,
                ha="right", va="center")
        y += 0.7
    ax.axvline(0, color=GREY, lw=0.8, ls=(0, (3, 2)), zorder=0)
    ax.set_xscale("symlog", linthresh=10, linscale=1.0)
    ax.set_xticks([-400, -100, -10, 0, 10], ["−400", "−100", "−10", "0", "10"])
    ax.minorticks_off()
    ax.set_xlim(-700, 14)
    ax.set_yticks([t for t, _ in ticks], [t for _, t in ticks])
    ax.set_ylim(y - 1.2, -0.85)
    ax.set_xlabel("ELPD − ELPD of the true model", fontsize=6.5, labelpad=1)
    title(ax, "Model comparison")
    style_axes(ax)
    ax.tick_params(axis="y", length=0, labelsize=5.5)
    ax.text(-0.02, 1.02, "Fitted effect on", transform=ax.transAxes, fontsize=6.5, ha="right", va="bottom")
    ax.text(-0.48, 1.02, "Simulated\neffect on", transform=ax.transAxes, fontsize=6.5, ha="right", va="bottom")
    panel_label(ax, "b", x=-0.72)

    bottom = gs[1].subgridspec(1, 5, wspace=0.42)
    few = factors(params[(params["study"] == "few_individuals") & params["passed"]])
    sizes = [5, 10, 20, 40]
    for k, (name, text) in enumerate((("Intercept", "Population\ndirection (°)"),
                                      ("1|ind_kappa", "Between-individual\nconcentration κμ"),
                                      ("treated", "Effect on\ndirection (°)"),
                                      ("kappa_treated", "Effect on κ"))):
        ax = fig.add_subplot(bottom[k])
        between = name == "1|ind_kappa"
        unit = 1 if between or name == "kappa_treated" else np.degrees(1)
        shifts = iter((-0.27, -0.09, 0.09, 0.27))
        for agreement, marker in ((3.0, "o"), (30.0, "s")):
            for prior, color in (("narrow", NARROW_PRIOR), ("wide", WIDE_PRIOR)):
                g = few[(few["parameter"] == name) & (few["fit"] == prior)
                        & (few["agreement"] == agreement)]
                shift = next(shifts)
                for i, n in enumerate(sizes):
                    mean_and_range(ax, i + shift, unit * g[g["n_ind"] == n]["mean" if between else "error"],
                                   color, marker=marker)
        if between:
            ax.set_yscale("log")
            ax.set_ylim(1.5, 80)
            ax.set_yticks([3, 10, 30], ["3", "10", "30"])
            ax.set_ylabel("Estimate", fontsize=6.5, labelpad=1)
        elif k == 0:
            ax.set_ylabel("Estimate − true", fontsize=6.5, labelpad=2)
        for value in (3, 30) if between else (0,):
            ax.axhline(value, color=GREY, lw=1.0, zorder=0)
        ax.minorticks_off()
        ax.set_xlim(-0.5, 3.5)
        ax.set_xticks(range(4), sizes)
        ax.set_xlabel("Individuals", fontsize=6.5, labelpad=1)
        style_axes(ax)
        title(ax, text)
        if k == 0:
            panel_label(ax, "c", x=-0.28)
    handles = [mpl.lines.Line2D([], [], color=c, lw=1, label=t)
               for c, t in ((NARROW_PRIOR, "narrow prior, expects κμ ≈ 30"),
                            (WIDE_PRIOR, "wide prior on κμ"))]
    handles += [mpl.lines.Line2D([], [], color=DARK, lw=0.9, marker=m, ms=3.4, label=t)
                for m, t in (("o", "true κμ = 3"), ("s", "true κμ = 30"))]
    handles.append(mpl.lines.Line2D([], [], color=GREY, lw=1, label="true value"))
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.06, 0.475), ncol=5,
               fontsize=6.5, frameon=False, columnspacing=1.4, handletextpad=0.5)
    ax = fig.add_subplot(bottom[4])
    gain = elpd_gains(selection, "few_individuals", "narrow", "treatment", "no treatment")
    for effect, color in ((True, DARK), (False, GREY)):
        g = gain[gain["effect"].astype(bool) == effect]
        for i, n in enumerate(sizes):
            mean_and_range(ax, i, g[g["n_ind"] == n]["gain"], color)
    ax.axhline(0, color=GREY, lw=0.8, ls=(0, (3, 2)), zorder=0)
    ax.text(2.7, 165, "effect", fontsize=6.5, color=DARK, ha="right")
    ax.text(3.4, 12, "no effect", fontsize=6.5, color="#6f6f6f", ha="right")
    ax.set_xlim(-0.5, 3.5)
    ax.set_xticks(range(4), sizes)
    ax.set_ylabel("ELPD gain from the treatment", fontsize=6.5, labelpad=1)
    ax.set_xlabel("Individuals", fontsize=6.5, labelpad=1)
    title(ax, "Model comparison")
    style_axes(ax)
    panel_label(ax, "d", x=-0.28)
    return fig


# ----------------------------------------------------------------------
def gains(entries, study, mixture):
    """ELPD of the mixture minus the one-direction model for every dataset, and whether the
    model that the dataset was simulated from (``passed``) and the other one (``other``)
    passed the convergence checks."""
    rows = []
    for e in entries:
        if e["study"] == study:
            elpd = {r["model"]: r["elpd"] for r in e["loo"]["step"]["by_individual"]}
            true = e["cell"]["truth"]
            other = "one direction" if true == mixture else mixture
            rows.append({"condition": e["cell_index"], "gain": elpd[mixture] - elpd["one direction"],
                         "passed": passed(e["fits"][true]), "other": passed(e["fits"][other])})
    return pd.DataFrame(rows)


def gain_panel(cell, table, labels, rows, groups, rng):
    """The gains, and below them how many fits of either model converged, with one column
    per condition in ``labels``, which holds the numbers under it. Equal first numbers of
    neighbors are written once, below the second. ``rows`` names both. Returns the axes
    of the gains."""
    fig = plt.gcf()
    grid = cell.subgridspec(2, 1, height_ratios=[1, 0.3], hspace=0.32)
    ax, strip = fig.add_subplot(grid[0]), fig.add_subplot(grid[1])
    for i, c in enumerate(labels):
        g = table[table["condition"] == c]
        x = i + rng.uniform(-0.28, 0.28, len(g))
        ok = g["passed"].to_numpy()
        ax.plot(x[ok], g["gain"][ok], "o", ms=2.2, color=TRUE_MODEL, mec="none", alpha=0.75)
        ax.plot(x[~ok], g["gain"][~ok], "o", ms=2.2, mfc="none", mec=GREY, mew=0.5)
        if len(g):
            ax.plot([i - 0.34, i + 0.34], [g["gain"].median()] * 2, color=DARK, lw=1.2)
    ax.axhline(0, color=DARK, lw=0.6)
    ax.set_yscale("symlog", linthresh=10, linscale=0.8)
    ax.set_ylim(-15, 420)
    ax.set_yticks([-10, 0, 10, 100], ["−10", "0", "10", "100"])
    ax.minorticks_off()
    ax.set_xticks([])
    for start, stop, text in groups:
        ax.text((start + stop) / 2, 1.03, text, transform=ax.get_xaxis_transform(), ha="center",
                va="bottom", fontsize=6.5, color=DARK)
    share = 100 * table.groupby("condition")[["passed", "other"]].mean().loc[list(labels)]
    for name, color, shift, label in (("passed", TRUE_MODEL, -0.15, "true model"),
                                      ("other", OTHER_MODEL, 0.15, "other model")):
        strip.bar(np.arange(len(labels)) + shift, share[name], width=0.28, color=color, label=label)
    strip.legend(loc="lower left", bbox_to_anchor=(0, 1.1), ncol=2, fontsize=6.5, frameon=False,
                 borderaxespad=0.2, borderpad=0, columnspacing=1.4, handletextpad=0.4,
                 handlelength=1.0, handleheight=0.8)
    strip.set_ylim(0, 100)
    strip.set_yticks([0, 50, 100])
    strip.set_ylabel("Converged\n(%)", fontsize=6.5, labelpad=2, rotation=0, ha="right", va="center")
    numbers = [n for n in labels.values() if n]
    strip.set_xticks(range(len(numbers)), [second for _, second in numbers], fontsize=6.5)
    for panel in (ax, strip):
        panel.set_xlim(-0.6, len(labels) - 0.4)
        style_axes(panel)
        for start, _, _ in groups[1:]:
            panel.axvline(start - 0.5, color=GREY, lw=0.5)
    ax.spines["bottom"].set_visible(False)

    def below(points):
        """Data in x, and ``points`` under the axis in y."""
        return strip.get_xaxis_transform() + mpl.transforms.ScaledTranslation(
            0, -points / 72, fig.dpi_scale_trans)

    for first in dict.fromkeys(first for first, _ in numbers):
        at = [i for i, n in enumerate(numbers) if n[0] == first]
        strip.plot([at[0] - 0.25, at[-1] + 0.25], [0, 0], transform=below(14.5), color=DARK, lw=0.6,
                   clip_on=False)
        strip.text(np.mean(at), 0, first, transform=below(17.5), ha="center", va="top", fontsize=6.5)
    for name, points in zip(rows, (17.5, 5.5)):
        strip.text(-0.3, 0, name, transform=below(points), ha="right", va="top", fontsize=6.5)
    return ax


def mixtures_figure(entries):
    """``entries`` are the datasets with their refits. The conditions with one direction
    and correlated steps are not shown: an individual that keeps another heading for a
    while has a second direction, which a mixture describes correctly."""
    rng = np.random.default_rng(0)
    fig = plt.figure(figsize=(7.2, 7.6))
    gs = fig.add_gridspec(3, 1, hspace=0.5, left=0.106, right=0.985, top=0.95, bottom=0.065,
                          height_ratios=[1.2, 1.2, 0.9])
    two = {c: (f"{d['separation']}°", f"{d['weight']:g}") for c, d in enumerate(STUDIES["two_directions"][1])
           if d["truth"] == "two directions"}
    one = {c: () for c, d in enumerate(STUDIES["two_directions"][1])
           if d["truth"] == "one direction" and d["rho"] == 0}
    ax = gain_panel(gs[0], gains(entries, "two_directions", "two directions"), {**two, **one},
               ("True separation", "True p(component 1)"),
               [(0, 7, "Simulated with two directions"), (8, 8, "With one direction")], rng)
    ax.set_ylabel("ELPD\nbimodal − unimodal", fontsize=6.5, labelpad=2)
    panel_label(ax, "a", x=-0.055, y=1.03)
    part = {c: (f"{d['kappa']:g}", f"{d['weight']:g}") for c, d in enumerate(STUDIES["part_directed"][1])
            if d["truth"] == "part directed"}
    one = {c: () for c, d in enumerate(STUDIES["part_directed"][1])
           if d["truth"] == "one direction" and d["rho"] == 0}
    ax = gain_panel(gs[1], gains(entries, "part_directed", "part directed"), {**part, **one}, ("True κ", "True p(directed)"),
               [(0, 8, "Simulated with directed and undirected headings"), (9, 9, "All directed")], rng)
    ax.set_ylabel("ELPD\nvMU − vM", fontsize=6.5, labelpad=2)
    panel_label(ax, "b", x=-0.055, y=1.03)
    handles = [mpl.lines.Line2D([], [], ls="", marker="o", ms=3, color=TRUE_MODEL, label="true model converged"),
               mpl.lines.Line2D([], [], ls="", marker="o", ms=3, mfc="none", mec=GREY, label="true model did not converge"),
               mpl.lines.Line2D([], [], color=DARK, lw=1.2, label="median")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.06, 1.005), ncol=3, fontsize=6.5,
               frameon=False, columnspacing=1.4, handletextpad=0.4)

    bottom = gs[2].subgridspec(2, 4, wspace=0.42, hspace=0, height_ratios=[0.1, 1])
    _, params, _ = tables(entries)
    good = factors(params[params["passed"]])

    def estimates(ax, g, x, transform, colors_by, colors):
        """Mean estimate and the range of 90% of the estimates."""
        for j, (level, color) in enumerate(colors.items()):
            h = g[g[colors_by] == level]
            xs = sorted(h[x].unique())
            for i, v in enumerate(xs):
                e = transform(h[h[x] == v])
                at = i + 0.2 * (j - (len(colors) - 1) / 2)
                ax.plot([at, at], np.quantile(e, [0.05, 0.95]), color=color, lw=0.9)
                ax.plot(at, e.mean(), "o", ms=3.4, color=color, mec="none")
            ax.set_xticks(range(len(xs)), [f"{v:g}" for v in xs])
            ax.set_xlim(-0.5, len(xs) - 0.5)
        style_axes(ax)

    def weight_legend(ax, name, colors):
        """The colors of a pair of panels, above the left one, ``ax``."""
        handles = [mpl.lines.Line2D([], [], marker="o", ms=3.4, lw=0.9, color=color, mec="none", label=f"{w:g}")
                   for w, color in colors.items()]
        handles.append(mpl.lines.Line2D([], [], color=GREY, lw=0.8, label="true value"))
        label = ax.text(0, 1.3, name, transform=ax.transAxes, fontsize=6.5, va="bottom")
        right = label.get_window_extent().transformed(ax.transAxes.inverted()).x1
        ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(right + 0.06, 1.305),
                  ncol=len(handles), fontsize=6.5, frameon=False, borderaxespad=0, borderpad=0,
                  columnspacing=1.0, handletextpad=0.4, handlelength=1.3)

    def expit(v):
        return 1 / (1 + np.exp(-v))

    shades = dict(zip((0.5, 0.8), COMPONENT_WEIGHTS))
    t = good[(good["study"] == "two_directions") & (good["fit"] == "two directions")]
    ax = fig.add_subplot(bottom[1, 0])
    wide = t.pivot(index=["condition", "rep", "separation", "weight"], columns="parameter", values="mean").reset_index()
    wide["estimate"] = np.degrees((wide["mu2_Intercept"] - wide["Intercept"]) % (2 * np.pi))
    estimates(ax, wide, "separation", lambda h: h["estimate"], "weight", shades)
    for i, v in enumerate((60, 90, 120, 180)):
        ax.plot([i - 0.35, i + 0.35], [v, v], color=GREY, lw=0.8, zorder=0)
    title(ax, "Separation (°)")
    ax.set_xlabel("True separation (°)", fontsize=6.5, labelpad=1)
    ax.set_ylabel("Estimate", fontsize=6.5, labelpad=2)
    panel_label(ax, "c", x=-0.28, y=1.29)
    weight_legend(ax, "True p(component 1)", shades)
    ax = fig.add_subplot(bottom[1, 1])
    estimates(ax, t[t["parameter"] == "w_Intercept"], "separation", lambda h: expit(h["mean"]), "weight", shades)
    for w in shades:
        ax.axhline(w, color=GREY, lw=0.8, zorder=0)
    ax.set_ylim(0, 1)
    title(ax, "Mixture weight,\np(component 1)")
    ax.set_xlabel("True separation (°)", fontsize=6.5, labelpad=1)
    p = good[(good["study"] == "part_directed") & (good["fit"] == "part directed")]
    shades = dict(zip((0.3, 0.6, 0.9), DIRECTED_WEIGHTS))
    ax = fig.add_subplot(bottom[1, 2])
    estimates(ax, p[p["parameter"] == "w_Intercept"], "kappa", lambda h: expit(h["mean"]), "weight", shades)
    for w in shades:
        ax.axhline(w, color=GREY, lw=0.8, zorder=0)
    ax.set_ylim(0, 1)
    title(ax, "Mixture weight,\np(directed)")
    ax.set_xlabel("True κ", fontsize=6.5, labelpad=1)
    panel_label(ax, "d", x=-0.2, y=1.29)
    weight_legend(ax, "True p(directed)", shades)
    ax = fig.add_subplot(bottom[1, 3])
    estimates(ax, p[p["parameter"] == "kappa_Intercept"], "kappa", lambda h: np.logaddexp(0, h["mean"]), "weight", shades)
    for i, v in enumerate((1, 2, 4)):
        ax.plot([i - 0.35, i + 0.35], [v, v], color=GREY, lw=0.8, zorder=0)
    ax.set_ylim(bottom=0)
    title(ax, "Within-individual\nconcentration κ")
    ax.set_xlabel("True κ", fontsize=6.5, labelpad=1)
    return fig


# ----------------------------------------------------------------------
#: Conditions with one direction and the number of individuals and steps, the differences
#: between individuals and the residual autocorrelation of the locust decision and bat data.
MATCHED = {"locusts": ("two_directions", 14), "bats": ("part_directed", 15)}


def correlated_figure(params, selection, entries):
    table = factors(params[(params["study"] == "correlated_steps") & params["passed"]])
    rhos = sorted(table["rho"].unique())
    measured = [np.mean([e["residual_autocorrelation"][0]["mean"] for e in entries
                         if e["study"] == "correlated_steps" and e["cell"]["rho"] == r]) for r in rhos]
    # The step-level effects of the example data have a residual autocorrelation of 0.42.
    # The results at the two highest values, 0.70 and 0.82, are in the tables only.
    step_level = rhos[:3]
    fig, axes = plt.subplots(2, 4, figsize=(7.2, 4.6))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.86, bottom=0.09, hspace=0.6, wspace=0.35)
    fits = {"every 1": (STEPS_KEPT[2], "every step"), "every 2": (STEPS_KEPT[1], "every second step"),
            "every 4": (STEPS_KEPT[0], "every fourth step")}
    panels = [("x", "Step-level effect\non direction (°)", (-4, 20)),
              ("kappa_x", "Step-level effect\non κ", (-0.2, 1.0)),
              ("treated", "Between-individual effect\non direction (°)", (-8, 40)),
              ("kappa_treated", "Between-individual effect\non κ", (-0.4, 2.0))]
    for ax, (name, text, limits), letter in zip(axes[0], panels, "abcd"):
        g = table[(table["parameter"] == name) & (table["true"] != 0)]
        unit = 1 if name.startswith("kappa") else np.degrees(1)
        ax.axhline(0, color=DARK, lw=0.6, ls=(0, (3, 2)), zorder=0)
        ax.axhline(unit * g["true"].iloc[0], color=GREY, lw=1.0, zorder=0)
        for (fit, (color, _)), shift in zip(fits.items(), (-0.028, 0, 0.028)):
            for at, rho in zip(measured, rhos if letter in "cd" else step_level):
                mean_and_range(ax, at + shift, unit * g.loc[(g["fit"] == fit) & (g["rho"] == rho), "mean"], color)
        ax.set_ylim(*limits)
        if letter == "a":
            ax.set_ylabel("Estimate", fontsize=6.5, labelpad=2)
        style_axes(ax)
        title(ax, text)
        panel_label(ax, letter, x=-0.1, y=1.03)
    panels = [("kappa_Intercept", "Within-individual\nconcentration κ", 4),
              ("1|ind_kappa", "Between-individual\nconcentration κμ", 10),
              ("kappa_1|ind_sigma", "SD of κ between\nindividuals", 3)]
    for ax, (name, text, top), letter in zip(axes[1], panels, "efg"):
        for i, (name_of_study, (study, condition)) in enumerate(MATCHED.items()):
            color = STUDY_COLORS[name_of_study]
            g = params[(params["study"] == study) & (params["condition"] == condition)
                       & (params["parameter"] == name)]
            link = (lambda v: np.logaddexp(0, v)) if name == "kappa_Intercept" else np.asarray
            e = link(g["mean"].to_numpy())
            ax.plot([i - 0.3, i + 0.3], [link(g["true"].iloc[0])] * 2, color=GREY, lw=1.0, zorder=0)
            ax.plot([i, i], np.quantile(e, [0.05, 0.95]), color=color, lw=0.9)
            ax.plot(i, e.mean(), "o", ms=3.6, color=color, mec="none")
        ax.set_xlim(-0.6, 1.6)
        ax.set_xticks([0, 1], list(MATCHED))
        ax.set_ylim(0, top)
        ax.set_xlabel("Simulations matched to", fontsize=6.5, labelpad=1)
        if letter == "e":
            ax.set_ylabel("Estimate", fontsize=6.5, labelpad=2)
        style_axes(ax)
        title(ax, text)
        panel_label(ax, letter, x=-0.1, y=1.03)
    ax = axes[1, 3]
    gain = elpd_gains(selection, "correlated_steps", "step, every 1", "x", "no x")
    for effect, color in ((True, DARK), (False, GREY)):
        for at, rho in zip(measured, step_level):
            mean_and_range(ax, at, gain[(gain["effect"].astype(bool) == effect) & (gain["rho"] == rho)]["gain"], color)
    ax.axhline(0, color=GREY, lw=0.8, ls=(0, (3, 2)), zorder=0)
    ax.text(0.19, 60, "effect", fontsize=6.5, color=DARK, ha="center")
    ax.text(0.19, 4, "no effect", fontsize=6.5, color="#6f6f6f", ha="center")
    ax.set_ylim(-30, 100)
    ax.set_ylabel("ELPD gain from the step-level effect", fontsize=6.5, labelpad=1)
    style_axes(ax)
    title(ax, "Model comparison")
    panel_label(ax, "h", x=-0.1, y=1.03)
    for ax, examples in ((axes[0, 0], STEP_LEVEL_EXAMPLES), (axes[0, 1], STEP_LEVEL_EXAMPLES),
                         (axes[0, 2], BETWEEN_INDIVIDUAL_EXAMPLES),
                         (axes[0, 3], BETWEEN_INDIVIDUAL_EXAMPLES), (axes[1, 3], STEP_LEVEL_EXAMPLES)):
        ax.set_xlim(-0.08, 0.95 if examples is BETWEEN_INDIVIDUAL_EXAMPLES else 0.7)
        ax.set_xticks([0, 0.25, 0.5, 0.75], ["0", "0.25", "0.5", "0.75"])
        if examples is STEP_LEVEL_EXAMPLES:
            ax.set_xticks([0, 0.25, 0.5], ["0", "0.25", "0.5"])
        ax.set_xlabel("Residual autocorrelation", fontsize=6.5, labelpad=1)
        for name, value in examples.items():
            ax.plot([value] * 2, [0, 0.06], transform=ax.get_xaxis_transform(), color=DARK, lw=1.0)
            ax.text(value, 0.08, name, transform=ax.get_xaxis_transform(), fontsize=6,
                    color=DARK, ha="center", va="bottom")
    handles = [mpl.lines.Line2D([], [], color=c, marker="o", ms=3.4, lw=1, label=t) for c, t in fits.values()]
    handles.append(mpl.lines.Line2D([], [], color=GREY, lw=1, label="true value"))
    handles.append(mpl.lines.Line2D([], [], color=DARK, marker="|", ms=6, lw=0, label="studies with such an effect"))
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.06, 1.0), ncol=5, fontsize=6.5,
               frameon=False, columnspacing=1.6)
    return fig


def locust_figure(params):
    """The density and order design of the locust study: the 90% interval of the change of the
    mean resultant length from the lowest to the highest order in every dataset, sorted by the
    estimate, with the true value."""
    table = factors(params[(params["study"] == "locust_directions") & params["passed"]])
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2))
    fig.subplots_adjust(left=0.085, right=0.99, top=0.84, bottom=0.13, wspace=0.24)
    colors = dict(zip(LOCUST_STEPS, (GREY, PETROL)))
    truths = {"neither": "none", "concentration": "κ", "agreement": "κμ", "both": "κ and κμ"}
    for ax, part, text, letter in (
            (axes[0], "within", "Within-individual concentration κ", "a"),
            (axes[1], "between", "Between-individual concentration κμ", "b")):
        g = table[table["parameter"] == f"{part}_change"]
        ax.axhline(LOCUST_ESTIMATES[part], color=DARK, lw=0.7, ls=(0, (3, 2)), zorder=0)
        for i, truth in enumerate(truths):
            for steps, start in zip(LOCUST_STEPS, (-0.41, 0.03)):
                h = g[(g["truth"] == truth) & (g["steps"] == steps)].sort_values("mean")
                x = i + start + np.linspace(0, 0.38, len(h))
                ax.vlines(x, h["lo"], h["hi"], color=colors[steps], lw=0.45, alpha=0.45)
                ax.plot(x, h["mean"], color=colors[steps], lw=1.2)
            ax.plot([i - 0.43, i + 0.43], [h["true"].iloc[0]] * 2, color=DARK, lw=1.1)
        ax.set_xticks(range(len(truths)), list(truths.values()))
        ax.set_xlim(-0.5, len(truths) - 0.5)
        ax.set_ylim(-0.27, 1)
        ax.set_yticks(np.arange(-0.2, 1.01, 0.2))
        ax.set_xlabel("Simulated effects on", fontsize=6.5, labelpad=2)
        ax.set_ylabel("Effect of order", fontsize=6.5, labelpad=2)
        style_axes(ax)
        ax.set_title(text, fontsize=7, pad=5)
        panel_label(ax, letter, x=-0.1, y=1.02)
    handles = [mpl.lines.Line2D([], [], color=colors[s], lw=1.2, label=t)
               for s, t in zip(LOCUST_STEPS, ("independent steps", "correlated steps"))]
    handles += [mpl.lines.Line2D([], [], color=DARK, lw=1.1, label="true value"),
                mpl.lines.Line2D([], [], color=DARK, lw=0.7, ls=(0, (3, 2)),
                                 label="estimated effect from data")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.07, 1.0), ncol=4, fontsize=6.5,
               frameon=False, columnspacing=1.6)
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--runs", type=Path, required=True)
    ap.add_argument("--refits", type=Path, nargs="*", default=[])
    ap.add_argument("--font-dir", type=Path, default=None)
    ap.add_argument("--output-dir", type=Path, default=OUT)
    a = ap.parse_args()
    resolve_fonts(a.font_dir)
    mpl.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "axes.unicode_minus": True})
    entries = load(a.runs)
    _, params, selection = tables(entries)
    write_tables(entries, a.refits, a.output_dir)
    figures = {"simulation_individuals": individuals_figure(params, selection),
               "simulation_mixtures": mixtures_figure(with_refits(entries, a.refits)),
               "simulation_correlated_steps": correlated_figure(params, selection, entries),
               "simulation_locust_directions": locust_figure(params)}
    for name, fig in figures.items():
        save_pdf(fig, a.output_dir / f"{name}.pdf")
        fig.savefig(a.output_dir / f"{name}.png", dpi=300)
        print(a.output_dir / f"{name}.pdf")


if __name__ == "__main__":
    main()
