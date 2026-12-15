"""Sensitivity of the bat results to the lake's target field.

The main analysis measures each lake step against the harmonic field
(``FIELD_FITS["harmonic"]``). This supplement refits the same vM and vMU
models with the lake bearing taken down the smoothed distance to the shore
(``FIELD_FITS["smoothed_distance"]``) and compares, for each field, the step
count, the vMU-minus-vM ELPD difference (overall and within treatment), the
treatment-minus-control goalward-probability contrasts at ±30° and ±90°, the
directed-component contrasts in concentration (Δκ) and directed-step weight
(Δω), and the treatment-minus-control goalward difference at every sector
half-width from 0° to 90°.

    python notebooks/bat_homing/field_sensitivity.py --data-root PATH \\
        --font-dir /path/to/arial-fonts
"""
import argparse
from functools import partial
import json
from pathlib import Path
import sys
from unittest.mock import patch

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

NB = Path(__file__).resolve().parents[1]
if str(NB) not in sys.path:
    sys.path.insert(0, str(NB))  # the study package

from unwrap import datasets  # noqa: E402

from bat_homing import figure_core as core  # noqa: E402
from bat_homing.goalward_sweep import HALF_WIDTHS, population_parameters, sweep  # noqa: E402
from bat_homing.layout_data import (  # noqa: E402
    PANEL_C_CLOSE_HALF_WIDTH_DEG, PANEL_C_GOAL_HALF_WIDTH_DEG, PANEL_C_HDI_PROB)

OUTPUT_DIR = Path(__file__).resolve().parents[2] / "assets" / "goldshtein-bats-field-sensitivity"
STEM = "bat_field_sensitivity"
LABELS = ("Control", "Eye cover", "+ Magnet", "+ Anosmia")
FIELDS = ("harmonic", "smoothed_distance")
FIELD_LABELS = {"harmonic": "Harmonic field (main)", "smoothed_distance": "Smoothed distance"}
FIELD_COLORS = {"harmonic": "#2f64ad", "smoothed_distance": "#9e9e9e"}
INK = "#222222"


def _modules(root):
    """The notebook helpers, imported with the pinned lake outline."""
    configured = partial(datasets.bat_homing_lake_outline_path, data_root=root)
    with patch.object(datasets, "bat_homing_lake_outline_path", configured):
        from bat_homing import data as preprocess
        from bat_homing import plots, posthoc
    return preprocess, posthoc, plots, configured()


def _runs(mask):
    """Half-widths where ``mask`` holds, as ``[first, last]`` degree ranges."""
    runs, start = [], None
    for d, inside in zip(HALF_WIDTHS, mask):
        if inside and start is None:
            start = int(d)
        if not inside and start is not None:
            runs.append([start, int(d) - 1])
            start = None
    if start is not None:
        runs.append([start, int(HALF_WIDTHS[-1])])
    return runs


def field_summary(root, lake_field):
    """Every compared quantity for one lake field."""
    preprocess, posthoc, plots, lake_path = _modules(root)
    with (patch.object(core, "_import_notebook_modules",
                       return_value=(preprocess, posthoc, plots)),
          patch.object(plots, "LAKE_GEOJSON", str(lake_path))):
        _, df_track, _ = core.model_table(root, lake_field)
        idata_vm, idata_vmu = core.restored_fits(root, df_track, lake_field)
    delta = posthoc.elpd_diff_total_and_by_treatment(
        idata_vmu=idata_vmu, idata_vm=idata_vm, df_fit=df_track,
        treat_col="treatment", treat_name_col="treatmentName", var_name=None)
    elpd = {}
    for row in delta.itertuples():
        key = "Total" if row.row_type == "total" else LABELS[int(row.treatment) - 1]
        elpd[key] = {"delta_elpd": float(row.delta_elpd), "se": float(row.se_delta_elpd)}

    fit = f"fit_cache/{core.FIELD_FITS[lake_field]['vmu']}.nc"
    curves = sweep(*population_parameters(root / fit))
    contrasts = {label: np.asarray(c) for label, c in curves["contrasts"].items()}
    sectors = {str(d): {label: [float(v) for v in c[d]] for label, c in contrasts.items()}
               for d in (PANEL_C_CLOSE_HALF_WIDTH_DEG, PANEL_C_GOAL_HALF_WIDTH_DEG)}
    excludes_zero = {label: {"below_zero": _runs(c[:, 2] < 0), "above_zero": _runs(c[:, 1] > 0)}
                     for label, c in contrasts.items()}

    directed = posthoc.directed_component_contrasts(idata_vmu.posterior, prob=PANEL_C_HDI_PROB)
    component = {
        name: {"Control": list(v["reference"]),
               **{LABELS[t - 1]: list(c) for t, c in v["contrasts"].items()}}
        for name, v in directed.items()}

    counts = df_track.groupby("treatment", observed=True).size()
    return {
        "fits": {k: f"fit_cache/{v}.nc" for k, v in core.FIELD_FITS[lake_field].items()},
        "n_steps": int(len(df_track)),
        "n_steps_by_treatment": {LABELS[int(t) - 1]: int(n) for t, n in counts.items()},
        "elpd_difference_vmu_minus_vm": elpd,
        "goalward_contrasts_by_half_width_degrees": sectors,
        "directed_component": component,
        "sweep": {
            "half_width_degrees": curves["half_width_degrees"],
            "contrasts": curves["contrasts"],
            "largest_difference_half_width_degrees": {
                label: int(HALF_WIDTHS[np.argmin(c[:, 0])]) for label, c in contrasts.items()},
            "interval_excludes_zero": excludes_zero,
        },
    }


def _dodge(ax, y, values, color, offset, marker="o", filled=True, label=None):
    mean, lo, hi = values
    ax.errorbar(mean, y + offset, xerr=[[mean - lo], [hi - mean]], fmt=marker, ms=3.4,
                color=color, mfc=color if filled else "white", mec=color, mew=.8,
                elinewidth=.8, capsize=0, label=label)


def draw(result):
    fig = plt.figure(figsize=(7.2, 4.6))
    top = fig.add_gridspec(1, 4, left=.1, right=.99, top=.9, bottom=.57, wspace=.45)
    bottom = fig.add_gridspec(1, 3, left=.1, right=.99, top=.4, bottom=.1, wspace=.12)
    offsets = {"harmonic": -.13, "smoothed_distance": .13}

    def rows(ax, labels):
        ax.set_yticks(range(len(labels)), labels)
        ax.set_ylim(len(labels) - .5, -.5)
        ax.axvline(0, color="0.45", ls="--", lw=.7, zorder=0)

    ax = fig.add_subplot(top[0])
    labels = ("Total",) + LABELS
    for field in FIELDS:
        elpd = result[field]["elpd_difference_vmu_minus_vm"]
        for i, label in enumerate(labels):
            d = elpd[label]
            _dodge(ax, i, (d["delta_elpd"], d["delta_elpd"] - d["se"], d["delta_elpd"] + d["se"]),
                   FIELD_COLORS[field], offsets[field])
    rows(ax, labels)
    ax.set_xlabel("ΔELPD (vMU − vM)")
    ax.set_title("Model comparison", fontsize=7)
    panels = [
        ("Goalward probability\ndifference", "goalward", (str(PANEL_C_CLOSE_HALF_WIDTH_DEG),
                                                          str(PANEL_C_GOAL_HALF_WIDTH_DEG))),
        ("Δκ (directed component)", "kappa", None),
        ("Δω (directed weight)", "omega", None),
    ]
    for k, (xlabel, kind, sectors) in enumerate(panels, start=1):
        ax = fig.add_subplot(top[k])
        for field in FIELDS:
            for i, label in enumerate(LABELS[1:]):
                if kind == "goalward":
                    s = result[field]["goalward_contrasts_by_half_width_degrees"]
                    _dodge(ax, i - .06, s[sectors[0]][label], FIELD_COLORS[field], offsets[field],
                           filled=False)
                    _dodge(ax, i + .06, s[sectors[1]][label], FIELD_COLORS[field], offsets[field])
                else:
                    _dodge(ax, i, result[field]["directed_component"][kind][label],
                           FIELD_COLORS[field], offsets[field])
        rows(ax, [f"{label} − Control" for label in LABELS[1:]])
        if k > 1:
            ax.tick_params(labelleft=False)
        ax.set_xlabel(xlabel)
        if kind == "goalward":
            ax.set_title(f"open ±{sectors[0]}°, filled ±{sectors[1]}°", fontsize=6)
    for k, label in enumerate(LABELS[1:]):
        ax = fig.add_subplot(bottom[k])
        ax.axhline(0, color="0.45", ls="--", lw=.7)
        for field in FIELDS:
            c = np.asarray(result[field]["sweep"]["contrasts"][label])
            d = np.asarray(result[field]["sweep"]["half_width_degrees"])
            ax.fill_between(d, c[:, 1], c[:, 2], color=FIELD_COLORS[field], alpha=.2, lw=0)
            ax.plot(d, c[:, 0], color=FIELD_COLORS[field], lw=1.1,
                    label=f"{FIELD_LABELS[field]} (n = {result[field]['n_steps']:,})")
        ax.set(xlim=(0, 90), ylim=(-.25, .08), xticks=range(0, 91, 15))
        ax.set_title(f"{label} − Control", fontsize=7)
        if k:
            ax.tick_params(labelleft=False)
        else:
            ax.set_ylabel("Goalward probability\ndifference")
        if k == 1:
            ax.set_xlabel("Sector half-width (±°)")
        if k == 2:
            ax.legend(frameon=False, loc="lower right", fontsize=6, handlelength=1.4)
    for x, y, letter in ((.01, .97, "a"), (.01, .45, "b")):
        fig.text(x, y, letter, fontweight="bold", fontsize=9, va="top")
    return fig


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path,
                        default=core.ROOT / ".cache/goldshtein-bats-figure" / core.DATA_REVISION)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--font-dir", type=Path)
    parser.add_argument("--font-family", default="Arial")
    args = parser.parse_args(argv)
    root = core.prepare_inputs(args.data_root, download=args.download)
    fonts = core.resolve_fonts(args.font_dir, args.font_family)
    result = {field: field_summary(root, field) for field in FIELDS}
    style = {"font.family": args.font_family, "font.size": 7, "pdf.fonttype": 42,
             "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": INK,
             "axes.linewidth": .6, "xtick.major.width": .6, "ytick.major.width": .6,
             "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.direction": "out",
             "ytick.direction": "out", "axes.spines.top": False, "axes.spines.right": False}
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with mpl.rc_context(style):
        fig = draw(result)
        fig.savefig(args.output_dir / f"{STEM}.pdf",
                    metadata={"CreationDate": None, "ModDate": None})
        fig.savefig(args.output_dir / f"{STEM}.png", dpi=300)
        plt.close(fig)
    summary = {"inputs_sha256": core.INPUT_HASHES, "data_revision": core.DATA_REVISION,
               "fonts": fonts, "hdi_prob": PANEL_C_HDI_PROB, **result}
    (args.output_dir / f"{STEM}.json").write_text(json.dumps(summary, indent=1) + "\n")


if __name__ == "__main__":
    main()
