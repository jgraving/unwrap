"""Supplement figure and summary of the simulation recovery check.

Reads the per-replicate JSON files written by ``fit.py`` and
writes ``simulation_recovery.pdf``, ``.png`` and ``simulation_recovery.json``
(the numbers quoted in the paper) to ``assets/simulation-recovery/``, or to
``--output-dir``.

    python notebooks/simulation_recovery/figures.py --runs DIR [--font-dir FONTS] [--output-dir OUT]

``DIR`` holds the ``glmm/`` and ``mixture/`` result folders.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

NB = Path(__file__).resolve().parents[1]
REPO = NB.parent
if str(NB) not in sys.path:
    sys.path.insert(0, str(NB))

from unwrap.plots import resolve_fonts  # noqa: E402

from simulation_recovery.fit import GLMM_MODELS, MIX_MODELS  # noqa: E402

OUT = REPO / "assets" / "simulation-recovery"

DARK, GREY = "#3a3a3a", "#9e9e9e"
#: seaborn colorblind green and vermilion. Green: the interval contains the true value,
#: or the fit is of the model that the data were simulated from. Vermilion: it is not.
RIGHT, WRONG = "#029e73", "#d55e00"
#: White to dark green, for the share of datasets on which a model ranked first.
GREENS = mpl.colors.LinearSegmentedColormap.from_list("greens", ["#f3faf7", RIGHT, "#01543d"])

GLMM_PARAMS = [
    # key, label, scale (to display units), unit
    ("Intercept", r"Mean intercept $\beta_0$", np.degrees(1.0), "°"),
    ("x", r"Mean slope $\beta_1$", np.degrees(1.0), "°"),
    ("kappa_Intercept", r"Concentration intercept $\gamma_0$", 1.0, ""),
    ("kappa_x", r"Concentration slope $\gamma_1$", 1.0, ""),
    ("kappa_1|ind_sigma", r"Individual SD $\sigma$", 1.0, ""),
]
MIX_PARAMS = [
    ("mu", r"Mean direction $\mu$", np.degrees(1.0), "°"),
    ("kappa", r"Concentration $\kappa$", 1.0, ""),
    ("w", r"Directed weight $\omega$", 1.0, ""),
]
SHORT = {"Intercept-only": "Intercept", "x on mean": "x → μ",
         "x on concentration": "x → κ", "x on both": "x → μ, κ",
         "von Mises": "vM", "von Mises-Uniform": "vMU"}


#: Sampling gates applied to every fit (R-hat and ESS on the circular scale
#: for angles), as in the case studies.
GATES = dict(max_rhat=1.01, min_ess=400, max_divergences=0)


def passed(fit):
    return (fit["max_rhat"] <= GATES["max_rhat"]
            and min(fit["min_ess_bulk"], fit["min_ess_tail"]) >= GATES["min_ess"]
            and fit["divergences"] <= GATES["max_divergences"])


def load(folder):
    return [json.loads(p.read_text()) for p in sorted(Path(folder).glob("*.json"))]


def truth_fit_passed(entries):
    """Datasets whose data-generating-model fit passed the gates (used for
    recovery); a dataset whose true-model fit failed is counted, not used."""
    return [e for e in entries if passed(e["fits"][e["truth_model"]])]


def all_fits_passed(entries):
    """Datasets on which every candidate passed the gates (used for LOIO)."""
    return [e for e in entries if all(passed(f) for f in e["fits"].values())]


def interval_errors(entries, key, angular):
    """Rows of (error of mean, lo - true, hi - true, covered) for one parameter."""
    rows = []
    for e in entries:
        p = e["params"].get(key)
        if p is None:
            continue
        if angular:
            lo = (p["lo"] - p["true"] + np.pi) % (2 * np.pi) - np.pi
            hi = lo + (p["hi"] - p["lo"]) % (2 * np.pi)
            err = p["error"]
            if err < lo - 1e-9:           # keep the mean inside its arc
                err += 2 * np.pi
        else:
            lo, hi, err = p["lo"] - p["true"], p["hi"] - p["true"], p["error"]
        rows.append((err, lo, hi, p["covered"]))
    return np.array(rows, float).reshape(-1, 4)


def binom_se(p, n):
    return float(np.sqrt(p * (1 - p) / n)) if n else float("nan")


def summarise_params(entries, params):
    out = {}
    for key, _, scale, _ in params:
        r = interval_errors(entries, key, angular=key in ("Intercept", "mu"))
        if len(r) == 0:
            continue
        cov = float(r[:, 3].mean())
        out[key] = {"n": len(r), "coverage": cov, "coverage_se": binom_se(cov, len(r)),
                    "bias": float(r[:, 0].mean()), "bias_se": float(r[:, 0].std(ddof=1) / np.sqrt(len(r))),
                    "rmse": float(np.sqrt(np.mean(r[:, 0] ** 2))),
                    "display_scale": float(scale)}
    return out


def selection(entries, models):
    """Counts[truth, selected] of the LOIO best model, and how often the
    data-generating model is within 2 SE of the best."""
    idx = {m: i for i, m in enumerate(models)}
    counts = np.zeros((len(models), len(models)), int)
    within = {m: [] for m in models}
    for e in entries:
        t = e["truth_model"]
        best = e["loio"][0]["model"]
        counts[idx[t], idx[best]] += 1
        row = next(r for r in e["loio"] if r["model"] == t)
        within[t].append(row["delta_elpd"] >= -2 * row["se_delta"])
    return counts, {m: float(np.mean(v)) if v else float("nan") for m, v in within.items()}


def fit_checks(entries):
    f = [v for e in entries for v in e["fits"].values()]
    fails = [(e["truth_model"], e["rep"], name, v) for e in entries
             for name, v in e["fits"].items() if not passed(v)]
    return {"n_fits": len(f), "n_failed_gates": len(fails),
            "failed": [{"truth_model": t, "rep": r, "fitted_model": n,
                        "max_rhat": v["max_rhat"], "min_ess_bulk": v["min_ess_bulk"],
                        "divergences": v["divergences"]} for t, r, n, v in fails],
            "max_rhat": max(v["max_rhat"] for v in f),
            "min_ess_bulk": min(v["min_ess_bulk"] for v in f),
            "min_ess_tail": min(v["min_ess_tail"] for v in f),
            "fits_with_divergences": sum(v["divergences"] > 0 for v in f),
            "total_divergences": sum(v["divergences"] for v in f),
            "fits_with_k_over_0.7": sum(v["k_over_0.7"] > 0 for v in f),
            "groups_with_k_over_0.7": sum(v["k_over_0.7"] for v in f)}


def style_axes(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(0.6)
    ax.tick_params(direction="out", width=0.6, length=2.5, labelsize=6.5)


def caterpillar(ax, rows, scale, unit, title, summ):
    order = np.argsort(rows[:, 0])
    r = rows[order] * np.array([scale, scale, scale, 1.0])
    xs = np.arange(len(r))
    for x, (m, lo, hi, cov) in zip(xs, r):
        c = RIGHT if cov else WRONG
        ax.plot([x, x], [lo, hi], color=c, lw=0.6, alpha=0.85, solid_capstyle="butt")
        ax.plot(x, m, "o", ms=1.4, color=c, mec="none")
    ax.axhline(0.0, color=DARK, lw=0.7, zorder=3)
    ax.set_xlim(-1, len(r))
    ax.set_xticks([])
    b = summ["bias"] * scale
    ax.set_title(title, fontsize=7, pad=11)
    ax.text(0.5, 1.02, f"coverage {100 * summ['coverage']:.0f}%, bias {b:+.2f}{unit}",
            transform=ax.transAxes, ha="center", va="bottom", fontsize=6, color=DARK)
    ax.set_ylabel(f"Estimate − true{(' (' + unit + ')') if unit else ''}", fontsize=6.5,
                  labelpad=1)
    ax.set_xlabel(f"{len(r)} datasets", fontsize=6.5, labelpad=1)
    style_axes(ax)
    ax.spines["bottom"].set_visible(False)


def confusion(ax, counts, models, title):
    frac = counts / counts.sum(axis=1, keepdims=True)
    ax.imshow(frac, cmap=GREENS, vmin=0, vmax=1)
    for i in range(len(models)):
        for j in range(len(models)):
            ax.text(j, i, f"{counts[i, j]}", ha="center", va="center", fontsize=6.5,
                    color="white" if frac[i, j] > 0.55 else DARK)
    labels = [SHORT[m] for m in models]
    ax.set_xticks(range(len(models)), labels, rotation=35, ha="right", fontsize=6)
    ax.set_yticks(range(len(models)), labels, fontsize=6)
    ax.set_xlabel("Ranked first by LOIO", fontsize=6.5, labelpad=1)
    ax.set_ylabel("Data-generating model", fontsize=6.5, labelpad=2)
    ax.set_title(title, fontsize=7, pad=2)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", type=Path, required=True)
    ap.add_argument("--font-dir", type=Path, default=None)
    ap.add_argument("--output-dir", type=Path, default=OUT)
    a = ap.parse_args()
    resolve_fonts(a.font_dir, italic=True)
    mpl.rcParams.update({"font.family": "Arial", "font.sans-serif": ["Arial"],
                         "pdf.fonttype": 42, "ps.fonttype": 42, "mathtext.fontset": "custom",
                         "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
                         "mathtext.bf": "Arial:bold"})

    glmm_all = load(a.runs / "glmm")
    mix_all = load(a.runs / "mixture")
    glmm = truth_fit_passed(glmm_all)
    mix_vmu = [e for e in truth_fit_passed(mix_all) if e["truth_model"] == "von Mises-Uniform"]
    g_summ = summarise_params(glmm, GLMM_PARAMS)
    m_summ = summarise_params(mix_vmu, MIX_PARAMS)
    g_sel, m_sel = all_fits_passed(glmm_all), all_fits_passed(mix_all)
    g_counts, g_within = selection(g_sel, list(GLMM_MODELS))
    m_counts, m_within = selection(m_sel, list(MIX_MODELS))

    fig = plt.figure(figsize=(7.2, 5.0))
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.05], hspace=0.62,
                          left=0.07, right=0.99, top=0.90, bottom=0.11)
    top = gs[0].subgridspec(1, 5, wspace=0.55)
    bot = gs[1].subgridspec(1, 5, wspace=0.55, width_ratios=[1, 1, 1, 1.35, 0.8])
    for k, (key, label, scale, unit) in enumerate(GLMM_PARAMS):
        ax = fig.add_subplot(top[k])
        caterpillar(ax, interval_errors(glmm, key, key == "Intercept"), scale, unit,
                    label, g_summ[key])
    for k, (key, label, scale, unit) in enumerate(MIX_PARAMS):
        ax = fig.add_subplot(bot[k])
        caterpillar(ax, interval_errors(mix_vmu, key, key == "mu"), scale, unit, label,
                    m_summ[key])
    ax = fig.add_subplot(bot[3])
    confusion(ax, g_counts, list(GLMM_MODELS), "Hierarchical GLM")
    ax = fig.add_subplot(bot[4])
    confusion(ax, m_counts, list(MIX_MODELS), "Mixture")
    fig.text(0.035, 0.975, "Hierarchical von Mises GLM: 90% HDIs of the data-generating model",
             fontsize=7.5, ha="left")
    fig.text(0.035, 0.475, "von Mises–Uniform mixture: 90% HDIs", fontsize=7.5, ha="left")
    for x, y, letter in ((0.01, 0.975, "a"), (0.01, 0.475, "b"), (0.605, 0.475, "c")):
        fig.text(x, y, letter, fontsize=9, weight="bold", va="baseline")
    fig.text(0.63, 0.475, "Leave-one-individual-out model selection", fontsize=7.5,
             ha="left")

    out = a.output_dir
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "simulation_recovery.pdf")
    fig.savefig(out / "simulation_recovery.png", dpi=300)
    summary = {
        "gates": GATES,
        "glmm": {"n_datasets": len(glmm_all), "n_recovery": len(glmm),
                 "n_selection": len(g_sel), "params": g_summ,
                 "selection_counts": {"models": list(GLMM_MODELS), "counts": g_counts.tolist()},
                 "truth_within_2se_of_best": g_within, "fits": fit_checks(glmm_all)},
        "mixture": {"n_datasets": len(mix_all), "n_recovery_vmu": len(mix_vmu),
                    "n_selection": len(m_sel), "params": m_summ,
                    "selection_counts": {"models": list(MIX_MODELS), "counts": m_counts.tolist()},
                    "truth_within_2se_of_best": m_within, "fits": fit_checks(mix_all)},
    }
    (out / "simulation_recovery.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
