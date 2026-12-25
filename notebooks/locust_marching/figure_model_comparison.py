#!/usr/bin/env python3
"""Supplementary figure: three ways to model how closely the locusts' mean
directions agree.

In every model each individual has its own mean direction, and density, order
and their interaction act on the concentration of its headings. The models
differ in ``kappa_mu``, how closely the mean directions agree:

* one value for all stimuli;
* one value for each order level; and
* the full model, where it depends on density, order and their interaction.

The figure shows a, the PSIS leave-one-individual-out ELPD of the models; b,
``kappa_mu`` in each of them; and c, the difference in held-out ELPD for each
individual between one model and the next.

``--fits-root <dir>``, a checkout of unwrap-fits or an empty directory, first
rewrites the checked-in table that the figure draws (``model_comparison.json``)
from the two individual-direction fits and their held-out scores. The full model's scores are in
``own_direction.json`` (``figure_direction_agreement.py``), and its ``kappa_mu`` is
computed from the pinned fit that the main figure uses.

    python notebooks/locust_marching/figure_model_comparison.py \\
        --data-root <dir with the fit> --download --output-dir <dir>
"""
import argparse
import json
import sys
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.transforms import Bbox

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from locust_marching import figures as F  # noqa: E402
from unwrap.intervals import linear_hdi, linear_hdi_mean  # noqa: E402

STEM = "locust_model_comparison"
TABLE = F.ASSETS / "model_comparison.json"
SPECIFICATION = "Density × Order"
#: Key, label and colour of each model, from simple to complex.
MODELS = (("one_level", "One for all", "#7f7f7f"),
          ("by_order", "One per order level", F.ORDER_COLOR),
          ("full", "Full model", "#2f64ad"))
#: Right and bottom edges of the drawn part of the page, in points from its
#: top left.
RIGHT, BOTTOM = 526.0, 392.0

CAPTION = (
    "Three models of how closely the locusts' mean directions agree. In every "
    "model each of the 454 individuals has its own mean direction, and density, "
    "order and their interaction act on the concentration of its headings. The "
    "models differ in the concentration κμ of the individuals' mean directions "
    "around the population mean direction: one value for all stimuli (gray), "
    "one value for each order level (purple), or a smooth function of density, order "
    "and their interaction (the full model, blue, used in the main figure). "
    "(a) PSIS leave-one-individual-out ELPD, as the difference from the full "
    "model, with bars of ±1 standard error of the paired difference. "
    "(b) κμ against order. Gray line and band: one value for all stimuli. "
    "Purple points: one value for each order level. Red curves: the full model at each "
    "density. Lines and points are posterior means, with 90% highest-density "
    "intervals. "
    "(c) Difference in held-out ELPD for each individual, ranked: one value per "
    "order level minus one value for all stimuli (left), and the full model "
    "minus one value per order level (right). The numbers count the "
    "individuals whose held-out ELPD is higher under the model of that color.")


def build(root, df):
    """The checked-in table: held-out scores and ``kappa_mu`` of the two
    individual-direction models. ``df`` is the step table."""
    from locust_marching import figure_direction_agreement, fit, posthoc

    out = {"basis": "PSIS leave-one-individual-out: the log predictive density of all headings "
                    "of each held-out individual, with its mean direction and concentration "
                    "offset integrated out. kappa_mu is the posterior mean and 90% HDI.",
           "recompute": "notebooks/locust_marching/figure_model_comparison.py --fits-root",
           "fits_revision": fit.PIN_REVISION, "models": {}}
    for key, name in (("one_level", fit.INDIVIDUAL_DIRECTION),
                      ("by_order", fit.INDIVIDUAL_DIRECTION_BY_ORDER)):
        meta = fit.step_meta(name)
        idata = posthoc.standard_names(
            fit.load_pinned(name, meta=meta, data=df[fit.FIT_COLUMNS], root=root), df)
        gate = posthoc.sampling_gates(idata)
        agreement = idata.posterior["agreement"].values
        agreement = agreement.reshape(agreement.shape[0] * agreement.shape[1], -1)
        scores = figure_direction_agreement.scores(root, name)
        out["models"][key] = {
            "fit": name, "sampler": {k: meta[k] for k in (*fit.SAMPLER, "seed")},
            "kappa_priors": meta["kappa_priors"], "agreement_priors": meta["agreement_priors"],
            "gate": {k: gate[k] for k in ("divergences", "max_rhat", "min_ess_bulk", "min_ess_tail")},
            "elpd": float(scores["elpd_i"].sum()), "pareto_k_max": float(scores["pareto_k"].max()),
            "n_k_over_0_7": int((scores["pareto_k"] > .7).sum()),
            "kappa_mu": [[float(v) for v in linear_hdi_mean(k, .9)] for k in agreement.T],
            "animal_id": [int(i) for i in scores["animal_id"]],
            "scores": [round(float(v), 6) for v in scores["elpd_i"]]}
    return out


def load_scores(table=None, full=None):
    """Each model's held-out scores, on the same individuals."""
    table = table or json.loads(TABLE.read_text(encoding="utf-8"))
    full = full or F.load_comparison()
    scores = {"full": np.asarray(full["scores"][SPECIFICATION], float)}
    for key, model in table["models"].items():
        if model["animal_id"] != full["animal_id"]:
            raise ValueError("The models were scored on different individuals")
        scores[key] = np.asarray(model["scores"], float)
    if not all(np.isfinite(v).all() for v in scores.values()):
        raise ValueError("Invalid individual scores")
    return scores


def differences(scores):
    """Each model's ELPD difference from the full model and its paired
    standard error."""
    out = {}
    for key, _, _ in MODELS:
        d = scores[key] - scores["full"]
        out[key] = (float(d.sum()), float(d.std(ddof=1) * len(d) ** .5))
    return out


def agreement_curves(post, centres):
    """The full model's ``kappa_mu`` against order at each density (posterior
    mean and 90% HDI)."""
    order = np.linspace(0, 1, 101)
    curves = []
    for density in F.DENSITY_LEVELS:
        kappa = F.level_concentration(post, "kmu", centres, order, density)
        low, high = linear_hdi(kappa, .90, axis=0)
        curves.append({"mean": kappa.mean(axis=0), "low": low, "high": high})
    return order, curves


def draw_panel_title(fig, letter, x, y, center, text):
    F.panel_letter(fig, x, y, letter)
    F.page_text(fig, center, y + 3, text, ha="center", va="top", fontsize=11, weight="bold")


def draw(scores, kappa_mu, curves):
    """The figure, on the upper left part of a page of the paper figure."""
    fig = F.new_page()
    label = {key: text for key, text, _ in MODELS}
    color = {key: c for key, _, c in MODELS}

    draw_panel_title(fig, "a", 8, 14, 174, "Model comparison")
    ax = F.axes_at(fig, 108, 44, 132, 116)
    F.style_axis(ax)
    rows = differences(scores)
    for y, (key, _, c) in enumerate(MODELS):
        delta, se = rows[key]
        ax.errorbar(delta, y, xerr=se, fmt="o", ms=5.7, color=c, capsize=3, elinewidth=1.1, capthick=1)
    ax.axvline(0, lw=.8, color=F.MUTED, ls=(0, (4, 3)), zorder=0)
    ax.set_yticks(range(len(MODELS)), [label[key] for key, _, _ in MODELS])
    for tick, (_, _, c) in zip(ax.get_yticklabels(), MODELS):
        tick.set_color(c)
    ax.set_ylim(-.5, len(MODELS) - .5)
    low = min(delta - se for delta, se in rows.values())
    ax.set_xlim(1.06 * low, max(-.06 * low, 1.3 * max(d + s for d, s in rows.values())))
    ax.set_xlabel("ELPD difference", labelpad=4)

    draw_panel_title(fig, "b", 262, 14, 382, "Agreement between individuals")
    ax = F.axes_at(fig, 304, 44, 156, 116)
    F.style_axis(ax)
    mean, lo, hi = kappa_mu["one_level"][0]
    ax.fill_between([0, 1], lo, hi, color=color["one_level"], alpha=.25, lw=0)
    ax.plot([0, 1], [mean, mean], color=color["one_level"], lw=1.5)
    order, by_density = curves
    handles = []
    for i in range(len(by_density) - 1, -1, -1):
        c, curve = mpl.colormaps["Reds"](.45 + .10 * i), by_density[i]
        ax.fill_between(order, curve["low"], curve["high"], color=c, alpha=.12, lw=0)
        handles += ax.plot(order, curve["mean"], color=c, lw=1.5)
    level = np.array(kappa_mu["by_order"])
    ax.errorbar(F.ORDER_LEVELS, level[:, 0], yerr=[level[:, 0] - level[:, 1], level[:, 2] - level[:, 0]],
                fmt="o", ms=4.5, color=color["by_order"], capsize=2.5, elinewidth=1.1, capthick=1,
                zorder=5, clip_on=False)
    ax.set_xlim(-.03, 1.03); ax.set_ylim(0, None)
    ax.set_xticks(F.ORDER_LEVELS, ["0", "0.2", "0.4", "0.6", "0.8", "1.0"])
    ax.set_xlabel("Order", labelpad=4)
    ax.set_ylabel(r"Concentration $\kappa_\mu$", labelpad=4)
    fig.legend(handles, [f"{d:g}" for d in F.DENSITY_LEVELS[::-1]], title="Density", loc="upper left",
               bbox_to_anchor=(472 / F.PAGE_WIDTH, 1 - 50 / F.PAGE_HEIGHT), alignment="left",
               frameon=False, fontsize=9, title_fontsize=9, handlelength=1.4, handletextpad=.5,
               labelspacing=.1, borderpad=0, borderaxespad=0)

    draw_panel_title(fig, "c", 8, 214, 287, "Individual-level prediction")
    pairs = (("by_order", "one_level"), ("full", "by_order"))
    ranked = [np.sort(scores[a] - scores[b])[::-1] for a, b in pairs]
    lowest, highest = min(v[-1] for v in ranked), max(v[0] for v in ranked)
    for column, ((first, second), v) in enumerate(zip(pairs, ranked)):
        higher = int((v > 0).sum())
        ax = F.axes_at(fig, 48 + column * 246, 246, 220, 100)
        F.style_axis(ax)
        for part, start, key in ((v[:higher], 0, first), (v[higher:], higher, second)):
            ax.stairs(part, np.arange(start, start + len(part) + 1), baseline=0, fill=True,
                      color=color[key], lw=0)
        ax.axhline(0, lw=.8, color=F.MUTED, ls=(0, (4, 3)))
        ax.set_xlim(-3, len(v)); ax.set_ylim(1.08 * lowest, 1.25 * highest)
        ax.set_xticks(range(0, len(v) + 1, 100))
        ax.text(.98, .93, f"{higher} favor {NAMES[first]}", transform=ax.transAxes,
                ha="right", va="center", color=color[first])
        ax.text(.04, .08, f"{len(v) - higher} favor {NAMES[second]}", transform=ax.transAxes,
                va="center", color=color[second])
        ax.set_xlabel("Individuals (ranked)", labelpad=4)
        if column:
            ax.tick_params(labelleft=False)
        else:
            ax.set_ylabel("ELPD difference", labelpad=4)
    return fig


#: The models' names inside the sentences of panel c.
NAMES = {"one_level": "one for all", "by_order": "one per order level", "full": "the full model"}


def save(fig, output):
    """Write the drawn part of the page as PDF and PNG."""
    output.mkdir(parents=True, exist_ok=True)
    box = Bbox([[0, (F.PAGE_HEIGHT - BOTTOM) / 72], [RIGHT / 72, F.PAGE_HEIGHT / 72]])
    fig.savefig(output / f"{STEM}.pdf", bbox_inches=box, facecolor="white",
                metadata={"CreationDate": None, "Creator": "unwrap figure_model_comparison.py"})
    fig.savefig(output / f"{STEM}.png", bbox_inches=box, facecolor="white", dpi=200)


def main(argv=None):
    import xarray as xr

    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--fits-root", type=Path, help="rewrite the table from these fits first")
    parser.add_argument("--steps-root", help="the unwrap-data checkout, for --fits-root")
    parser.add_argument("--data-root", type=Path,
                        default=F.FITS_ROOT)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=F.ROOT / "assets/locust-model-comparison")
    parser.add_argument("--font-dir", type=Path)
    args = parser.parse_args(argv)
    if args.fits_root:
        from locust_marching import fit

        table = build(args.fits_root, fit.load_steps(args.steps_root))
        TABLE.write_text(json.dumps(table, indent=1, ensure_ascii=False) + "\n",
                         encoding="utf-8")
    table = json.loads(TABLE.read_text(encoding="utf-8"))
    fonts = F.resolve_fonts(args.font_dir)
    root = F.prepare_inputs(args.data_root, download=args.download)
    with xr.open_dataset(root / F.DIRECTION_AGREEMENT_FIT, group="posterior", engine="h5netcdf") as post:
        curves = agreement_curves(post, F.load_comparison()["centres"])
    scores = load_scores(table)
    with mpl.rc_context({**F.page_style(), "pdf.fonttype": 42}):
        save(draw(scores, {k: m["kappa_mu"] for k, m in table["models"].items()}, curves),
             args.output_dir)
    rows = differences(scores)
    provenance = {"script": "notebooks/locust_marching/figure_model_comparison.py",
                  "inputs_sha256": {**F.INPUT_HASHES, TABLE.name: F.sha256(TABLE),
                                    "own_direction.json": F.sha256(F.ASSETS / "own_direction.json")},
                  "fits_repository": F.pinned.FITS_REPO, "fits_revision": F.FIT_REVISION,
                  "font_family": "Arial", "fonts": fonts,
                  "elpd_difference_from_full": {k: {"delta": d, "se": s} for k, (d, s) in rows.items()},
                  "caption": CAPTION}
    (args.output_dir / f"{STEM}.json").write_text(
        json.dumps(provenance, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    for key, (delta, se) in rows.items():
        print(f"{key:10s} {scores[key].sum():10.2f} {delta:7.1f} ± {se:.1f}")


if __name__ == "__main__":
    main()
