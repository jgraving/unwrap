"""Figure supplement: other model-selection methods for the locust density/order example.

Figure 5f (locust_density_figure.py) shows PSIS leave-one-individual-out from one
fit per specification. This supplement shows three other comparisons:

(a) exact leave-one-individual-out: each specification of the step-level
    hierarchical model refitted once per held-out individual (444 refits per
    specification, every refit passing R-hat <= 1.01, bulk/tail ESS >= 400 and
    0 divergences);
(b) the individual-means screening: PSIS-LOO on one mean direction per individual
    (selection.json, from the notebook's screening table);
(c) per-step PSIS-LOO of the hierarchical model, which predicts new headings
    from individuals already in the fit.

(a) and (c) come from assets/locust_density_order/selection_methods.csv, made
from scratch/rust_loio/{gated_*.json,psis_full.json} on the
scratch/rust-loio-bench branch (PR #196).

Points are ELPD differences from the best specification, with +/-1 SE bars,
drawn like Figure 5f. Arial only: the script refuses a font fallback.

    python notebooks/locust_density_elpd_supplement.py --font-dir /path/to/arial --output-dir figures/locust-density
"""
import argparse
import csv
import json
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
ASSETS = HERE / "assets" / "locust_density_order"
ORDER = ["Density × Order", "Density + Order", "Order", "Density", "Intercept-only"]
INK, MUTED = "#262626", "#686868"
INCL, EXCL = "#1f77b4", "#ff7f0e"


PANELS = (("a", "Exact leave-one-\nindividual-out", "exact_loio"),
          ("b", "Individual means\n(PSIS-LOO)", "screening"),
          ("c", "Per-step\nPSIS-LOO", "psis_loo_step"))


def load():
    tables = {}
    with open(ASSETS / "selection_methods.csv") as f:
        for r in csv.DictReader(f):
            tables.setdefault(r["method"], {})[r["name"]] = (
                float(r["delta"]), float(r["se"]), r["has_order"] == "True")
    screening = json.loads((ASSETS / "selection.json").read_text())
    tables["screening"] = {r["name"]: (r["delta"], r["se"], r["has_order"]) for r in screening["models"]}
    return tables


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--font-dir", type=Path)
    p.add_argument("--output-dir", type=Path, default=HERE.parent / "figures" / "locust-density")
    a = p.parse_args(argv)
    if a.font_dir:
        for f in a.font_dir.glob("*.[tT][tT][fF]"):
            font_manager.fontManager.addfont(str(f))
    font_manager.findfont(font_manager.FontProperties(family="Arial"), fallback_to_default=False)
    tables = load()
    with mpl.rc_context({"font.family": "Arial", "font.size": 9, "text.color": INK,
                         "axes.labelcolor": INK, "pdf.fonttype": 42, "svg.fonttype": "path"}):
        fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.7), sharey=True, gridspec_kw={"wspace": .3})
        for ax, (letter, title, key) in zip(axes, PANELS):
            rows = tables[key]
            for side, spine in ax.spines.items():
                spine.set_visible(side in ("left", "bottom")); spine.set_linewidth(.65); spine.set_color(INK)
            ax.tick_params(length=3, width=.65, pad=3, colors=INK, labelsize=9)
            for y, name in enumerate(ORDER[::-1]):
                d, se, has_order = rows[name]
                ax.errorbar(d, y, xerr=se, color=INCL if has_order else EXCL,
                            fmt="o" if has_order else "s", ms=5.2, capsize=3, elinewidth=1.1, capthick=1)
            ax.axvline(0, lw=.8, color=MUTED, ls=(0, (4, 3)))
            ax.set_ylim(-.3, len(ORDER) - .7)
            ax.set_xlabel("ELPD difference", labelpad=6)
            ax.set_title(title, fontsize=9, weight="bold", pad=8)
            ax.text(-.12 if letter != "a" else -.8, 1.12, letter + ".", transform=ax.transAxes,
                    fontsize=12, weight="bold", ha="left", va="bottom")
        axes[0].set_yticks(range(len(ORDER)), ORDER[::-1])
        axes[-1].legend(handles=[Line2D([], [], color=c, marker=m, ls="none", label=t, ms=5.5)
                                 for c, m, t in ((INCL, "o", "Order included"), (EXCL, "s", "Order excluded"))],
                        loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False, fontsize=9)
        fig.tight_layout()
        a.output_dir.mkdir(parents=True, exist_ok=True)
        stem = a.output_dir / "locust_density_elpd_supplement"
        for ext in ("pdf", "png"):
            fig.savefig(f"{stem}.{ext}", dpi=300, bbox_inches="tight")
    print(f"Wrote {stem}.pdf/.png")


if __name__ == "__main__":
    main()
