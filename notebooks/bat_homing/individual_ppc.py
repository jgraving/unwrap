"""Per-bat posterior predictive check of the vMU fit, in the paper's style.

Supplement to the bat homing composite. For each of the 67 bats, the
observed goal-relative headings are bootstrapped within the bat and
summarised by a von Mises kernel density, and the same summary is taken
over posterior predictive replicates of that bat's steps under its own
fitted mixture (directed von Mises component plus uniform component).
The numbers come from the notebook's own ``posthoc.individual_ppc`` on the
pinned fit, so this figure and the notebook's per-animal grid show the
same bands; only the layout and styling follow the paper.

    python notebooks/bat_homing/individual_ppc.py --data-root PATH \
        --font-dir /path/to/arial-fonts
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
import numpy as np  # noqa: E402

NB = Path(__file__).resolve().parents[1]
if str(NB) not in sys.path:
    sys.path.insert(0, str(NB))  # the study package

from bat_homing import figure_core as core  # noqa: E402
from bat_homing.layout_data import _read_context  # noqa: E402

OUTPUT_DIR = Path(__file__).resolve().parents[2] / "assets" / "goldshtein-bats-individual-ppc"
STEM = "bat_individual_ppc"
LABELS = ("Control", "Eye cover", "+ Magnet", "+ Anosmia")
PALETTE = ("#0072B2", "#BC7300", "#008664", "#C95118")
INK = "#222222"
N_COLS = 10
CELL_IN = 0.68          # width and height of one polar panel (inches)
LABEL_W_IN = 0.95       # left margin holding the treatment labels


def _format_polar(ax, ppc):
    """Bare polar axes: zero-density ring, half-scale ring and a goal tick."""
    edge, amp, rmax = ppc["EDGE_RADIUS"], ppc["AMP"], ppc["RMAX"]
    theta = np.linspace(0, 2 * np.pi, 361)
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_ylim(0, rmax)
    ax.spines["polar"].set_visible(False)
    ax.grid(False)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.plot(theta, np.full_like(theta, edge), color="0.72", lw=.5, zorder=0)
    ax.plot(theta, np.full_like(theta, edge + .5 * amp), color="0.88", lw=.4, zorder=0)
    ax.plot([0, 0], [edge, rmax], color="0.8", lw=.5, zorder=0)


def draw(ppc, levels):
    """One block of rows per treatment, bats in tag order within a block."""
    by_level = {level: [r for r in ppc["results"] if r["treat"] == level] for level in levels}
    rows = [int(np.ceil(len(by_level[level]) / N_COLS)) for level in levels]
    gap_in = .12
    legend_in = .38
    height = sum(rows) * CELL_IN + gap_in * (len(levels) - 1) + legend_in + .05
    width = LABEL_W_IN + N_COLS * CELL_IN + .05
    fig = plt.figure(figsize=(width, height))
    angles, to_r = ppc["angles"], ppc["to_r"]
    top = height - .05
    for level, label, color, n_rows in zip(levels, LABELS, PALETTE, rows, strict=True):
        fig.text(.05 / width, (top - .5 * CELL_IN) / height, label, color=color,
                 fontsize=8, fontweight="bold", ha="left", va="center")
        for k, r in enumerate(by_level[level]):
            row, col = divmod(k, N_COLS)
            x0 = (LABEL_W_IN + col * CELL_IN) / width
            y0 = (top - (row + 1) * CELL_IN) / height
            ax = fig.add_axes([x0 + .04 * CELL_IN / width, y0 + .02 * CELL_IN / height,
                               .92 * CELL_IN / width, .8 * CELL_IN / height],
                              projection="polar")
            _format_polar(ax, ppc)
            ax.fill_between(angles, to_r(r["obs_lo"]), to_r(r["obs_hi"]),
                            facecolor="0.25", edgecolor="none", alpha=.2, zorder=1)
            ax.fill_between(angles, to_r(r["ppc_lo"]), to_r(r["ppc_hi"]),
                            facecolor=color, edgecolor="none", alpha=.3, zorder=2)
            ax.plot(angles, to_r(r["ppc_med"]), color=color, lw=.8, zorder=4)
            ax.plot(angles, to_r(r["obs_med"]), color=INK, lw=.7, ls=(0, (2.2, 1.4)), zorder=5)
            fig.text(x0 + .5 * CELL_IN / width, y0 + .86 * CELL_IN / height, str(r["tag"]),
                     fontsize=5.5, color="0.35", ha="center", va="bottom")
        top -= n_rows * CELL_IN + gap_in
    handles = [Line2D([0], [0], color=INK, lw=.8, ls=(0, (2.2, 1.4))),
               Patch(facecolor="0.25", alpha=.2, edgecolor="none"),
               Line2D([0], [0], color="0.4", lw=1.0),
               Patch(facecolor="0.4", alpha=.3, edgecolor="none")]
    labels = ["Data (bootstrap median)", "Data interval",
              "Model (posterior predictive median)", "Model interval"]
    fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False, fontsize=7,
               handlelength=1.8, columnspacing=1.4, bbox_to_anchor=(.5, .005))
    return fig


def summarise(ppc, levels):
    """Per-bat agreement: share of headings where each median lies inside
    the other's interval (a plain-number companion to the picture)."""
    out = {}
    for r in ppc["results"]:
        obs_in = np.mean((r["obs_med"] >= r["ppc_lo"]) & (r["obs_med"] <= r["ppc_hi"]))
        out[str(r["tag"])] = {
            "treatment": LABELS[list(levels).index(r["treat"])],
            "observed_median_inside_model_interval": float(obs_in),
        }
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path,
                        default=core.ROOT / ".cache/goldshtein-bats-figure" / core.pinned.FITS_REVISION)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--font-dir", type=Path)
    parser.add_argument("--font-family", default="Arial")
    args = parser.parse_args(argv)
    root = core.prepare_inputs(args.data_root, download=args.download)
    fonts = core.resolve_fonts(args.font_dir, args.font_family)
    ctx, posthoc, _plots, _lake = _read_context(root)
    ppc = posthoc.individual_ppc(ctx["idata_vmu"], ctx["df_track"])
    levels = list(ppc["treat_levels"])
    if len(levels) != len(LABELS):
        raise RuntimeError(f"expected {len(LABELS)} treatments, got {levels}")
    style = {"font.family": args.font_family, "font.size": 7, "pdf.fonttype": 42,
             "text.color": INK}
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with mpl.rc_context(style):
        fig = draw(ppc, levels)
        pdf = args.output_dir / f"{STEM}.pdf"
        fig.savefig(pdf, metadata={"Title": "bat individual ppc",
                                   "CreationDate": None, "ModDate": None})
        fig.savefig(args.output_dir / f"{STEM}.png", dpi=200)
        plt.close(fig)
    agreement = summarise(ppc, levels)
    summary = {
        "inputs_sha256": core.INPUT_HASHES,
        "data_revision": core.DATA_REVISION,
        "fonts": fonts,
        "fit": f"fit_cache/{core.FIELD_FITS['harmonic']['vmu']}.nc",
        "interval": {"kind": "pointwise highest-density interval",
                     "probability": posthoc.HDI_PROB},
        "kde_kappa": posthoc.KAPPA_KDE,
        "bootstrap_resamples_per_bat": posthoc.N_BOOT,
        "posterior_draws_per_bat": posthoc.MAX_DRAWS,
        "seed": posthoc.RNG_SEED,
        "n_bats_by_treatment": {
            label: sum(r["treat"] == level for r in ppc["results"])
            for level, label in zip(levels, LABELS, strict=True)},
        "observed_median_inside_model_interval": agreement,
        "bats_with_observed_median_inside_model_interval_at_90pct_of_headings": sum(
            v["observed_median_inside_model_interval"] >= .9 for v in agreement.values()),
    }
    (args.output_dir / f"{STEM}.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k: summary[k] for k in ("n_bats_by_treatment",
          "bats_with_observed_median_inside_model_interval_at_90pct_of_headings")}))


if __name__ == "__main__":
    main()
