"""Figure supplement: locust density/order model selection, two ways.

(a) Screening PSIS-LOO on one mean direction per individual (444 individuals),
    from the notebook's saved screening table (assets/locust_density_order/selection.json).
(b) Exact leave-one-animal-out CV of the step-level hierarchical model
    (444 refits per specification, every refit passing R-hat <= 1.01,
    bulk/tail ESS >= 400 and 0 divergences), from
    assets/locust_density_order/loio_selection.csv (unwrap PR 196,
    scratch/rust_loio/loio_model_selection.csv).

Both panels show ELPD differences from the best specification with +/-1 SE
bars. Arial only: the script refuses a font fallback.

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


def load():
    screen = {m["name"]: (m["delta"], m["se"], m["has_order"])
              for m in json.loads((ASSETS / "selection.json").read_text())["models"]}
    with open(ASSETS / "loio_selection.csv") as f:
        loio = {r["pretty_name"]: (float(r["delta_elpd"]), float(r["se_delta_elpd"]),
                                   r["has_order"] == "True") for r in csv.DictReader(f)}
    return screen, loio


def panel(ax, rows, title):
    for side, spine in ax.spines.items():
        spine.set_visible(side in ("left", "bottom")); spine.set_linewidth(.65); spine.set_color(INK)
    ax.tick_params(length=3, width=.65, pad=3, colors=INK, labelsize=9)
    for y, name in enumerate(ORDER[::-1]):
        d, se, has_order = rows[name]
        ax.errorbar(d, y, xerr=se, color=INCL if has_order else EXCL,
                    fmt="o" if has_order else "s", ms=5.7, capsize=3, elinewidth=1.1, capthick=1)
    ax.axvline(0, lw=.8, color=MUTED, ls=(0, (4, 3)))
    ax.set_yticks(range(len(ORDER)), ORDER[::-1])
    ax.set_ylim(-.3, len(ORDER) - .7)
    ax.set_xlabel("ELPD difference", labelpad=6)
    ax.set_title(title, fontsize=9.5, weight="bold", loc="left", pad=8)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--font-dir", type=Path)
    p.add_argument("--output-dir", type=Path, default=HERE.parent / "figures" / "locust-density")
    a = p.parse_args(argv)
    if a.font_dir:
        for f in a.font_dir.glob("*.[tT][tT][fF]"):
            font_manager.fontManager.addfont(str(f))
    font_manager.findfont(font_manager.FontProperties(family="Arial"), fallback_to_default=False)
    screen, loio = load()
    with mpl.rc_context({"font.family": "Arial", "font.size": 9, "text.color": INK,
                         "axes.labelcolor": INK, "pdf.fonttype": 42, "svg.fonttype": "path"}):
        fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.4), sharey=True)
        panel(axes[0], screen, "a  Individual means, PSIS-LOO")
        panel(axes[1], loio, "b  Exact leave-one-individual-out")
        axes[1].legend(handles=[Line2D([], [], color=c, marker=m, ls="none", label=t, ms=5.5)
                                for c, m, t in ((INCL, "o", "Order included"), (EXCL, "s", "Order excluded"))],
                       loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False, fontsize=9)
        fig.tight_layout(w_pad=2.5)
        a.output_dir.mkdir(parents=True, exist_ok=True)
        stem = a.output_dir / "locust_density_elpd_supplement"
        for ext in ("pdf", "png"):
            fig.savefig(f"{stem}.{ext}", dpi=300, bbox_inches="tight")
    print(f"Wrote {stem}.pdf/.png")


if __name__ == "__main__":
    main()
