"""Figures of the results of ``scenarios.py``.

    python notebooks/simulation_recovery/scenario_figures.py --runs DIR [--font-dir FONTS] [--output-dir OUT]

Writes, as PDF and PNG:

* ``simulation_individuals``: individuals with their own mean directions, and few
  individuals;
* ``simulation_mixtures``: two directions and partly directed headings;
* ``simulation_correlated_steps``: headings that depend on the previous ones.

Coverage and errors use the fits that passed the convergence checks. The model
comparisons use every dataset, and mark those with a fit that failed.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

NB = Path(__file__).resolve().parents[1]
if str(NB) not in sys.path:
    sys.path.insert(0, str(NB))

from unwrap.figure_export import save_pdf  # noqa: E402
from unwrap.plots import resolve_fonts  # noqa: E402

from simulation_recovery.figures import AMBER, BLUE, DARK, GREY, OUT, style_axes  # noqa: E402
from simulation_recovery.scenario_summary import load, tables  # noqa: E402
from simulation_recovery.scenarios import NO_DIRECTIONS, OWN_MODELS, STUDIES  # noqa: E402

#: Correlation of successive residual heading vectors left in the example data at
#: their step lengths (``assets/heading-autocorrelation/heading_autocorrelation.json``).
EXAMPLES = {"zebras": 0.42, "locusts, order": 0.51, "locusts, decision": 0.63, "bats": 0.75}
#: ELPD of the mixture minus the single von Mises in the examples (same file).
LOCUST_GAIN, BAT_GAIN = 142.1, 188.8
MODEL_LABELS = {"neither": "neither", "concentration": "κ", "agreement": "κμ", "both": "both",
                NO_DIRECTIONS: "no own directions"}


def factors(table):
    """``table`` with the design factors of each condition as columns."""
    design = pd.DataFrame([{"study": s, "condition": c, **cell}
                           for s, (_, cells) in STUDIES.items() for c, cell in enumerate(cells)])
    return table.merge(design, on=["study", "condition"], suffixes=("", "_design"))


def panel_label(ax, letter, x=-0.02, y=1.12):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=9, weight="bold", ha="right", va="bottom")


def title(ax, text):
    ax.set_title(text, fontsize=7, pad=4)


def coverage_axis(ax, label=True):
    ax.axhline(90, color=GREY, lw=0.8, ls=(0, (3, 2)), zorder=0)
    ax.set_ylim(-3, 103)
    ax.set_yticks([0, 25, 50, 75, 90, 100])
    if label:
        ax.set_ylabel("Coverage of 90% intervals (%)", fontsize=6.5, labelpad=2)
    style_axes(ax)


def coverage_line(ax, x, groups, color, *, label=None, ls="-", marker="o", face=None):
    """Coverage with its binomial standard error. ``groups`` holds one Series of
    covered or not for each ``x``."""
    p = np.array([g.mean() for g in groups])
    se = np.sqrt(p * (1 - p) / [len(g) for g in groups])
    ax.errorbar(x, 100 * p, 100 * se, color=color, ls=ls, lw=1.0, elinewidth=0.6, marker=marker,
                ms=3.6, mec=color, mew=0.8, mfc=color if face is None else face, label=label)


# ----------------------------------------------------------------------
def individuals_figure(params, selection):
    fig = plt.figure(figsize=(7.2, 5.9))
    gs = fig.add_gridspec(2, 1, hspace=0.72, left=0.075, right=0.985, top=0.885, bottom=0.085,
                          height_ratios=[1, 1])
    top = gs[0].subgridspec(1, 5, wspace=0.42, width_ratios=[1, 1, 1, 1.25, 1.25])
    own = factors(params[(params["study"] == "own_directions") & params["passed"]])
    for k, (name, text) in enumerate((("kappa_intercept", "Concentration κ (log)"),
                                      ("kappa_slope", "Effect on κ (log)"),
                                      ("sigma", "SD of κ between\nindividuals (log)"))):
        ax = fig.add_subplot(top[k])
        for m, (fit, color, dy) in enumerate((("both", BLUE, -0.16), (NO_DIRECTIONS, AMBER, 0.16))):
            for i, truth in enumerate(OWN_MODELS):
                for n, shift, face in ((20, -0.06, "white"), (60, 0.06, color)):
                    e = own[(own["parameter"] == name) & (own["fit"] == fit)
                            & (own["truth"] == truth) & (own["n_ind"] == n)]["error"]
                    y = i + dy + shift
                    ax.plot(np.quantile(e, [0.05, 0.95]), [y, y], color=color, lw=0.9)
                    ax.plot(e.mean(), y, "o", ms=3.4, mec=color, mfc=face, mew=0.8)
        ax.axvline(0, color=GREY, lw=0.8, ls=(0, (3, 2)), zorder=0)
        ax.set_yticks(range(4), [MODEL_LABELS[t] for t in OWN_MODELS] if k == 0 else [])
        ax.set_ylim(3.5, -0.5)
        title(ax, text)
        ax.set_xlabel("Estimate − true", fontsize=6.5, labelpad=1)
        style_axes(ax)
        if k == 0:
            ax.set_ylabel("Covariate affects", fontsize=6.5, labelpad=2)
            panel_label(ax, "a", x=-0.28)
    handles = [mpl.lines.Line2D([], [], color=c, marker="o", ms=3.4, lw=0.9, label=t)
               for c, t in ((BLUE, "own mean directions"), (AMBER, "without own mean directions"))]
    handles += [mpl.lines.Line2D([], [], color=DARK, marker="o", ms=3.4, lw=0, mfc=f, label=t)
                for f, t in (("white", "20 individuals"), (DARK, "60 individuals"))]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.06, 1.0), ncol=4, fontsize=6.5,
               frameon=False, columnspacing=1.4, handletextpad=0.5)
    ranks = factors(selection[(selection["study"] == "own_directions")]
                    .drop_duplicates(["condition", "rep"]))
    models = [*OWN_MODELS, NO_DIRECTIONS]
    for k, n in enumerate((20, 60)):
        ax = fig.add_subplot(top[3 + k])
        counts = np.array([[np.mean(ranks[(ranks["truth"] == t) & (ranks["n_ind"] == n)]["best"] == m)
                            for m in models] for t in OWN_MODELS])
        ax.imshow(counts, cmap="Blues", vmin=0, vmax=1, aspect="auto")
        for i, j in np.ndindex(counts.shape):
            ax.text(j, i, f"{100 * counts[i, j]:.0f}", ha="center", va="center", fontsize=6.5,
                    color="white" if counts[i, j] > 0.55 else DARK)
        ax.set_xticks(range(5), [MODEL_LABELS[m] for m in models], fontsize=6, rotation=35,
                      ha="right", rotation_mode="anchor")
        ax.set_yticks(range(4), [MODEL_LABELS[t] for t in OWN_MODELS] if k == 0 else [], fontsize=6)
        ax.tick_params(length=0)
        for s in ax.spines.values():
            s.set_visible(False)
        title(ax, f"Ranked first (%),\n{n} individuals")
        ax.set_xlabel("Candidate", fontsize=6.5, labelpad=0)
        if k == 0:
            panel_label(ax, "b", x=-0.2)

    bottom = gs[1].subgridspec(1, 5, wspace=0.42)
    few = factors(params[(params["study"] == "few_individuals") & params["passed"]])
    sizes = [5, 10, 20, 40]
    for k, (name, text) in enumerate((("Intercept", "Population direction"),
                                      ("1|ind_kappa", "Agreement κμ"),
                                      ("treated", "Effect on direction"),
                                      ("kappa_treated", "Effect on κ"))):
        ax = fig.add_subplot(bottom[k])
        for agreement, ls, marker in ((3.0, "-", "o"), (30.0, (0, (2, 1.5)), "s")):
            for prior, color in (("narrow", BLUE), ("wide", AMBER)):
                g = few[(few["parameter"] == name) & (few["fit"] == prior)
                        & (few["agreement"] == agreement)]
                shift = {"narrow": 0.97, "wide": 1.03}[prior]
                coverage_line(ax, np.array(sizes) * shift,
                              [g[g["n_ind"] == n]["covered"].astype(float) for n in sizes], color,
                              ls=ls, marker=marker)
        coverage_axis(ax, k == 0)
        ax.set_xscale("log")
        ax.set_xticks(sizes, sizes)
        ax.minorticks_off()
        ax.set_xlabel("Individuals", fontsize=6.5, labelpad=1)
        title(ax, text)
        if k == 0:
            panel_label(ax, "c", x=-0.28)
    handles = [mpl.lines.Line2D([], [], color=c, lw=1, label=t)
               for c, t in ((BLUE, "narrow prior on κμ"), (AMBER, "wide prior on κμ"))]
    handles += [mpl.lines.Line2D([], [], color=DARK, lw=1, ls=ls, marker=m, ms=3.4, label=t)
                for ls, m, t in (("-", "o", "loose agreement (κμ = 3)"),
                                 ((0, (2, 1.5)), "s", "close agreement (κμ = 30)"))]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.06, 0.475), ncol=4,
               fontsize=6.5, frameon=False, columnspacing=1.4, handletextpad=0.5)
    ax = fig.add_subplot(bottom[4])
    ranks = factors(selection[(selection["study"] == "few_individuals")
                              & (selection["comparison"] == "narrow")]
                    .drop_duplicates(["condition", "rep"]))
    for effect, color, text in ((True, BLUE, "effect"), (False, GREY, "no effect")):
        g = ranks[ranks["effect"] == effect]
        coverage_line(ax, sizes, [(g[g["n_ind"] == n]["best"] == "treatment").astype(float)
                                  for n in sizes], color)
        ax.text(40, {True: 93, False: 24}[effect], text, fontsize=6.5, color=DARK, ha="right", va="top" if effect else "bottom")
    ax.set_xscale("log")
    ax.set_xticks(sizes, sizes)
    ax.minorticks_off()
    ax.set_ylim(-3, 103)
    ax.set_ylabel("Treatment model first (%)", fontsize=6.5, labelpad=1)
    ax.set_xlabel("Individuals", fontsize=6.5, labelpad=1)
    title(ax, "Model comparison")
    style_axes(ax)
    panel_label(ax, "d", x=-0.28)
    return fig


# ----------------------------------------------------------------------
def gains(selection, study, mixture):
    """ELPD of the mixture minus the one-direction model for every dataset."""
    s = selection[(selection["study"] == study) & (selection["unit"] == "by_individual")]
    wide = s.pivot(index=["condition", "rep"], columns="model", values="elpd")
    ok = s.drop_duplicates(["condition", "rep"]).set_index(["condition", "rep"])["passed"]
    return pd.DataFrame({"gain": wide[mixture] - wide["one direction"], "passed": ok}).reset_index()


def gain_panel(ax, table, labels, groups, data, rng):
    for i, c in enumerate(labels):
        g = table[table["condition"] == c]
        x = i + rng.uniform(-0.28, 0.28, len(g))
        ok = g["passed"].to_numpy()
        ax.plot(x[ok], g["gain"][ok], "o", ms=2.2, color=BLUE, mec="none", alpha=0.75)
        ax.plot(x[~ok], g["gain"][~ok], "o", ms=2.2, mfc="none", mec=GREY, mew=0.5)
        if len(g):
            ax.plot([i - 0.34, i + 0.34], [g["gain"].median()] * 2, color=DARK, lw=1.2)
        if c in data:
            ax.plot(i, data[c], marker="D", ms=4.2, color=AMBER, mec="none")
    ax.axhline(0, color=DARK, lw=0.6)
    ax.set_yscale("symlog", linthresh=10, linscale=0.8)
    ax.set_ylim(-15, 420)
    ax.set_yticks([-10, 0, 10, 100], ["−10", "0", "10", "100"])
    ax.minorticks_off()
    ax.set_xticks(range(len(labels)), list(labels.values()), fontsize=6)
    ax.set_xlim(-0.6, len(labels) - 0.4)
    style_axes(ax)
    for start, stop, text in groups:
        ax.text((start + stop) / 2, 1.03, text, transform=ax.get_xaxis_transform(), ha="center",
                va="bottom", fontsize=6.5, color=DARK)
        if start:
            ax.axvline(start - 0.5, color=GREY, lw=0.5)


def mixtures_figure(params, selection):
    rng = np.random.default_rng(0)
    fig = plt.figure(figsize=(7.2, 6.4))
    gs = fig.add_gridspec(3, 1, hspace=0.72, left=0.075, right=0.985, top=0.945, bottom=0.075,
                          height_ratios=[1, 1, 0.95])
    ax = fig.add_subplot(gs[0])
    two = {c: f"{d['separation']}°\n{d['weight']:g}" for c, d in enumerate(STUDIES["two_directions"][1])
           if d["truth"] == "two directions"}
    one = {c: f"{d['rho']:g}" for c, d in enumerate(STUDIES["two_directions"][1])
           if d["truth"] == "one direction"}
    gain_panel(ax, gains(selection, "two_directions", "two directions"), {**two, **one},
               [(0, 7, "two directions: separation, weight"), (8, 12, "one direction: step correlation"),
                (13, 14, "locust-sized")], {13: LOCUST_GAIN, 14: LOCUST_GAIN}, rng)
    ax.set_ylabel("ELPD, two directions\n− one direction", fontsize=6.5, labelpad=2)
    panel_label(ax, "a", x=-0.055, y=1.03)
    ax = fig.add_subplot(gs[1])
    part = {c: f"{d['kappa']:g}\n{d['weight']:g}" for c, d in enumerate(STUDIES["part_directed"][1])
            if d["truth"] == "part directed"}
    one = {c: f"{d['rho']:g}" for c, d in enumerate(STUDIES["part_directed"][1])
           if d["truth"] == "one direction"}
    gain_panel(ax, gains(selection, "part_directed", "part directed"), {**part, **one},
               [(0, 8, "part directed: κ, directed fraction"), (9, 13, "all directed: step correlation"),
                (14, 15, "bat-sized")], {14: BAT_GAIN, 15: BAT_GAIN}, rng)
    ax.set_ylabel("ELPD, part directed\n− all directed", fontsize=6.5, labelpad=2)
    panel_label(ax, "b", x=-0.055, y=1.03)
    handles = [mpl.lines.Line2D([], [], ls="", marker="o", ms=3, color=BLUE, label="both fits converged"),
               mpl.lines.Line2D([], [], ls="", marker="o", ms=3, mfc="none", mec=GREY, label="a fit did not converge"),
               mpl.lines.Line2D([], [], color=DARK, lw=1.2, label="median"),
               mpl.lines.Line2D([], [], ls="", marker="D", ms=4, color=AMBER, label="gain in the real data")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.06, 1.005), ncol=4, fontsize=6.5,
               frameon=False, columnspacing=1.4, handletextpad=0.4)

    bottom = gs[2].subgridspec(1, 4, wspace=0.42)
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

    def expit(v):
        return 1 / (1 + np.exp(-v))

    shades = {0.5: BLUE, 0.8: AMBER}
    t = good[(good["study"] == "two_directions") & (good["fit"] == "two directions")]
    ax = fig.add_subplot(bottom[0])
    wide = t.pivot(index=["condition", "rep", "separation", "weight"], columns="parameter", values="mean").reset_index()
    wide["estimate"] = np.degrees((wide["mu2_Intercept"] - wide["Intercept"]) % (2 * np.pi))
    estimates(ax, wide, "separation", lambda h: h["estimate"], "weight", shades)
    for i, v in enumerate((60, 90, 120, 180)):
        ax.plot([i - 0.35, i + 0.35], [v, v], color=GREY, lw=0.8, zorder=0)
    title(ax, "Separation (°)")
    ax.set_xlabel("True separation (°)", fontsize=6.5, labelpad=1)
    ax.set_ylabel("Estimate", fontsize=6.5, labelpad=2)
    panel_label(ax, "c", x=-0.28)
    ax = fig.add_subplot(bottom[1])
    estimates(ax, t[t["parameter"] == "w_Intercept"], "separation", lambda h: expit(h["mean"]), "weight", shades)
    for w in shades:
        ax.axhline(w, color=GREY, lw=0.8, zorder=0)
        ax.text(3.45, w + (0.08 if w > 0.6 else -0.09), f"weight {w:g}", fontsize=6, ha="right", va="bottom", color=DARK)
    ax.set_ylim(0, 1)
    title(ax, "Weight of one direction")
    ax.set_xlabel("True separation (°)", fontsize=6.5, labelpad=1)
    p = good[(good["study"] == "part_directed") & (good["fit"] == "part directed")]
    shades = {0.3: GREY, 0.6: BLUE, 0.9: AMBER}
    ax = fig.add_subplot(bottom[2])
    estimates(ax, p[p["parameter"] == "w_Intercept"], "kappa", lambda h: expit(h["mean"]), "weight", shades)
    for w in shades:
        ax.axhline(w, color=GREY, lw=0.8, zorder=0)
    ax.set_ylim(0, 1)
    title(ax, "Directed fraction")
    ax.set_xlabel("True κ", fontsize=6.5, labelpad=1)
    panel_label(ax, "d", x=-0.2)
    ax = fig.add_subplot(bottom[3])
    estimates(ax, p[p["parameter"] == "kappa_Intercept"], "kappa", lambda h: np.logaddexp(0, h["mean"]), "weight", shades)
    for i, v in enumerate((1, 2, 4)):
        ax.plot([i - 0.35, i + 0.35], [v, v], color=GREY, lw=0.8, zorder=0)
    for j, (w, color) in enumerate(shades.items()):
        ax.text(0.04, 0.97 - 0.1 * j, f"fraction {w:g}", transform=ax.transAxes, fontsize=6.5, va="top", color=color if color != GREY else "#6f6f6f")
    ax.set_ylim(bottom=0)
    title(ax, "Concentration κ")
    ax.set_xlabel("True κ", fontsize=6.5, labelpad=1)
    return fig


# ----------------------------------------------------------------------
def correlated_figure(params, selection, entries):
    table = factors(params[(params["study"] == "correlated_steps") & params["passed"]])
    rhos = sorted(table["rho"].unique())
    measured = [np.mean([e["residual_autocorrelation"][0]["mean"] for e in entries
                         if e["study"] == "correlated_steps" and e["cell"]["rho"] == r]) for r in rhos]
    fig, axes = plt.subplots(2, 4, figsize=(7.2, 4.6))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.86, bottom=0.09, hspace=0.55, wspace=0.35)
    fits = {"every 1": (BLUE, "every step"), "every 2": (AMBER, "every second step"),
            "every 4": (GREY, "every fourth step")}
    panels = [("x", "Step-level effect\non direction"), ("kappa_x", "Step-level effect\non κ"),
              ("treated", "Effect between individuals\non direction"),
              ("kappa_treated", "Effect between individuals\non κ"),
              ("kappa_Intercept", "Concentration κ"), ("1|ind_kappa", "Agreement κμ"),
              ("kappa_1|ind_sigma", "SD of κ between\nindividuals")]
    for ax, (name, text), letter in zip(axes.flat, panels, "abcdefg"):
        g = table[table["parameter"] == name]
        for fit, (color, _) in fits.items():
            h = g[g["fit"] == fit]
            coverage_line(ax, measured, [h[h["rho"] == r]["covered"].astype(float) for r in rhos], color)
        coverage_axis(ax, letter in "ae")
        title(ax, text)
        panel_label(ax, letter, x=-0.1, y=1.03)
    ax = axes.flat[7]
    s = factors(selection[(selection["study"] == "correlated_steps")
                          & selection["comparison"].isin(["group, every 1", "step, every 1"])]
                .drop_duplicates(["condition", "rep", "comparison"]))
    s = s[~s["effect"].astype(bool)]
    for name, color, text in (("step", AMBER, "one step left out"), ("group", BLUE, "one individual left out")):
        h = s[s["comparison"] == f"{name}, every 1"]
        coverage_line(ax, measured, [(h[h["rho"] == r]["best"] == "x").astype(float) for r in rhos], color, label=text)
    ax.legend(fontsize=6, frameon=False, loc="upper left", handlelength=1.4, borderaxespad=0)
    ax.set_ylim(-3, 103)
    ax.set_ylabel("Absent effect ranked first (%)", fontsize=6.5, labelpad=1)
    style_axes(ax)
    title(ax, "Model comparison")
    panel_label(ax, "h", x=-0.1, y=1.03)
    for ax in axes.flat:
        ax.set_xlim(-0.05, 0.95)
        ax.set_xticks([0, 0.25, 0.5, 0.75], ["0", "0.25", "0.5", "0.75"])
        for value in EXAMPLES.values():
            ax.plot([value] * 2, [0, 0.045], transform=ax.get_xaxis_transform(), color=DARK, lw=1.0)
    for ax in axes[1]:
        ax.set_xlabel("Correlation of successive steps", fontsize=6.5, labelpad=1)
    handles = [mpl.lines.Line2D([], [], color=c, marker="o", ms=3.4, lw=1, label=t) for c, t in fits.values()]
    handles.append(mpl.lines.Line2D([], [], color=DARK, marker="|", ms=6, lw=0, label="zebras, locusts (two studies) and bats"))
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.06, 1.0), ncol=4, fontsize=6.5,
               frameon=False, columnspacing=1.6)
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--runs", type=Path, required=True)
    ap.add_argument("--font-dir", type=Path, default=None)
    ap.add_argument("--output-dir", type=Path, default=OUT)
    a = ap.parse_args()
    resolve_fonts(a.font_dir)
    mpl.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "axes.unicode_minus": True})
    entries = load(a.runs)
    _, params, selection = tables(entries)
    a.output_dir.mkdir(parents=True, exist_ok=True)
    for name, fig in (("simulation_individuals", individuals_figure(params, selection)),
                      ("simulation_mixtures", mixtures_figure(params, selection)),
                      ("simulation_correlated_steps", correlated_figure(params, selection, entries))):
        save_pdf(fig, a.output_dir / f"{name}.pdf")
        fig.savefig(a.output_dir / f"{name}.png", dpi=300)
        print(a.output_dir / f"{name}.pdf")


if __name__ == "__main__":
    main()
