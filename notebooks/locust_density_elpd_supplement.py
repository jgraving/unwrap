"""Figure supplement: exact leave-one-individual-out validation of Figure 5f.

Exact refits are drawn as filled markers and the PSIS estimate of Figure 5f as
open markers, one above the other for each specification.

Figure 5f (locust_density_figure.py) shows PSIS leave-one-individual-out from one
fit per specification of the step-level hierarchical model. This supplement shows
the exact comparison it approximates: each specification refitted once per
held-out individual (444 refits per specification, every refit passing
R-hat <= 1.01, bulk/tail ESS >= 400 and 0 divergences). Values come from
assets/locust_density_order/selection_methods.csv, made from
scratch/rust_loio/{gated_*.json,psis_full.json} on the scratch/rust-loio-bench
branch (PR #196).

Points are ELPD differences from the best specification, with +/-1 SE bars,
drawn like Figure 5f. Arial only: the script refuses a font fallback.

    python notebooks/locust_density_elpd_supplement.py --font-dir /path/to/arial --output-dir assets/locust-density-publication
"""
import argparse
import csv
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


PANELS = (("", "Leave-one-individual-out: exact vs PSIS", "exact_loio"),)


def load():
    tables = {}
    with open(ASSETS / "selection_methods.csv") as f:
        for r in csv.DictReader(f):
            tables.setdefault(r["method"], {})[r["name"]] = (
                float(r["delta"]), float(r["se"]), r["has_order"] == "True")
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
        fig, axes = plt.subplots(1, len(PANELS), figsize=(4.2, 2.7), squeeze=False)
        axes = axes[0]
        for ax, (letter, title, key) in zip(axes, PANELS):
            rows = tables[key]
            for side, spine in ax.spines.items():
                spine.set_visible(side in ("left", "bottom")); spine.set_linewidth(.65); spine.set_color(INK)
            ax.tick_params(length=3, width=.65, pad=3, colors=INK, labelsize=9)
            # Exact refits (filled) above the PSIS estimate of Figure 5f (open).
            for y, name in enumerate(ORDER[::-1]):
                for dy, (d, se, has_order), filled in ((.17, rows[name], True),
                                                       (-.17, tables["psis_loio"][name], False)):
                    color = INCL if has_order else EXCL
                    ax.errorbar(d, y + dy, xerr=se, color=color, fmt="o" if has_order else "s",
                                ms=5, mfc=color if filled else "white", mec=color, mew=1.1,
                                capsize=2.5, elinewidth=1.1, capthick=1)
            ax.axvline(0, lw=.8, color=MUTED, ls=(0, (4, 3)))
            ax.set_ylim(-.3, len(ORDER) - .7)
            ax.set_xlabel("ELPD difference", labelpad=6)
            ax.set_title(title, fontsize=9, weight="bold", pad=8)
        axes[0].set_yticks(range(len(ORDER)), ORDER[::-1])
        axes[-1].legend(handles=[Line2D([], [], color=c, marker=m, ls="none", label=t, ms=5.5, mfc=f, mew=1.1)
                                 for c, m, t, f in ((INCL, "o", "Order included", INCL),
                                                    (EXCL, "s", "Order excluded", EXCL),
                                                    (MUTED, "o", "Exact refits", MUTED),
                                                    (MUTED, "o", "PSIS (Figure 5f)", "white"))],
                        loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False, fontsize=9)
        fig.tight_layout()
        a.output_dir.mkdir(parents=True, exist_ok=True)
        stem = a.output_dir / "locust_density_elpd_supplement"
        for ext in ("pdf", "png"):
            fig.savefig(f"{stem}.{ext}", dpi=300, bbox_inches="tight")
    print(f"Wrote {stem}.pdf/.png")


if __name__ == "__main__":
    main()
