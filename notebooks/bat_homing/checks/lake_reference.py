"""Does the way the lake's direction is measured change the bat results?

Sensitivity of the bat results to the lake's target field.

The main analysis measures each lake step against the harmonic field
(``FIELD_FITS["harmonic"]``). This supplement refits the same vM and vMU
models with the lake bearing taken down the smoothed distance to the shore
(``FIELD_FITS["smoothed_distance"]``) and with the average direction to the
whole lake (``FIELD_FITS["average_direction"]``), and compares, for each field,
the step count, the vMU-minus-vM ELPD difference (overall and within treatment), the
treatment-minus-control goalward-probability contrasts at ±30° and ±90°, the
directed-component contrasts in concentration (Δκ) and directed-step weight
(Δω), the shift in mean direction, and the treatment-minus-control goalward
difference at every sector half-width from 0° to 90°. It also reports how much
each field's direction turns between consecutive steps.

Answer: the treatment effects have similar sizes and the same signs with every
field, except the shift in mean direction with anosmia, which is close to zero.
They are small and uncertain, so some 90% intervals that end close to zero
include it with one field and not with another.

    python notebooks/bat_homing/checks/lake_reference.py --data-root PATH \\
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
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402
import numpy as np  # noqa: E402

NB = Path(__file__).resolve().parents[2]
if str(NB) not in sys.path:
    sys.path.insert(0, str(NB))  # the study package

from unwrap import datasets  # noqa: E402
from unwrap.circular import circular_mean  # noqa: E402
from unwrap.intervals import linear_hdi  # noqa: E402
from unwrap.link.numpy import circular_modulo  # noqa: E402

from bat_homing import figure_core as core  # noqa: E402
from bat_homing.data import wrap_deg  # noqa: E402
from bat_homing.goalward_sweep import HALF_WIDTHS, population_parameters, sweep  # noqa: E402
from bat_homing.layout_data import (  # noqa: E402
    PANEL_C_CLOSE_HALF_WIDTH_DEG, PANEL_C_GOAL_HALF_WIDTH_DEG, PANEL_C_HDI_PROB,
    goal_window_probability)

OUTPUT_DIR = Path(__file__).resolve().parents[3] / "assets" / "goldshtein-bats-field-sensitivity"
STEM = "bat_field_sensitivity"
LABELS = ("Control", "Eye cover", "+ Magnet", "+ Anosmia")
FIELDS = ("harmonic", "smoothed_distance", "average_direction")
FIELD_COLORS = {"harmonic": "#2f64ad", "smoothed_distance": "#9e9e9e",
                "average_direction": "#c8702a"}
INK = "#222222"


def import_bat_modules(root):
    """The notebook helpers, imported with the pinned lake outline."""
    configured = partial(datasets.bat_homing_lake_outline_path, data_root=root)
    with patch.object(datasets, "bat_homing_lake_outline_path", configured):
        from bat_homing import data as preprocess
        from bat_homing import plots, posthoc
    return preprocess, posthoc, plots, configured()


def degree_ranges(mask):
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


def directions(tracks):
    """How the lake's direction behaves along the tracks, for each field.

    ``tracks`` maps each field to its full step table
    (:func:`figure_core.model_table`). Gives the change in direction between
    consecutive steps of a lake-bound bat (gaps in tracking excluded) and the
    difference from the harmonic direction at the same step, in degrees.
    """
    lake = {field: t[t["dest"] == "Agamon"] for field, t in tracks.items()}
    main = lake["harmonic"]["bearing_to_dest_deg"].to_numpy()
    out = {}
    for field, t in lake.items():
        bearing = t["bearing_to_dest_deg"].to_numpy()
        same = ((t["tag"].to_numpy()[1:] == t["tag"].to_numpy()[:-1])
                & (t["segment_id"].to_numpy()[1:] == t["segment_id"].to_numpy()[:-1]))
        turn = np.abs(wrap_deg(np.diff(bearing)))[same]
        turn = turn[np.isfinite(turn)]
        offset = np.abs(wrap_deg(bearing - main))
        offset = offset[np.isfinite(offset)]
        out[field] = {
            "turn_between_steps_degrees": {
                "max": float(turn.max()), "p99": float(np.percentile(turn, 99)),
                "median": float(np.median(turn)), "n": int(turn.size)},
            "difference_from_harmonic_degrees": {
                "median": float(np.median(offset)), "p95": float(np.percentile(offset, 95))},
        }
    return out


def contrast_signs(path):
    """The treatment-minus-control shift in mean direction (degrees, 90% HDI
    around the circular mean), and the posterior probability that each
    contrast has the sign of its mean."""
    mu, kappa = population_parameters(path)
    out = {"direction_shift_degrees": {}, "posterior_probability_of_sign": {}}
    probability = out["posterior_probability_of_sign"]

    def sign(name, label, draws):
        side = np.mean(draws < 0) if draws.mean() < 0 else np.mean(draws > 0)
        probability.setdefault(name, {})[label] = float(side)

    for t, label in enumerate(LABELS[1:], start=1):
        shift = circular_modulo(mu[:, t] - mu[:, 0])
        center = circular_mean(shift)
        around = circular_modulo(shift - center)
        mean, (lo, hi) = np.degrees(center), np.degrees(linear_hdi(around, PANEL_C_HDI_PROB))
        out["direction_shift_degrees"][label] = [float(mean), float(mean + lo), float(mean + hi)]
        sign("direction", label, center + around)
        sign("kappa", label, kappa[:, t] - kappa[:, 0])
        for d in (PANEL_C_CLOSE_HALF_WIDTH_DEG, PANEL_C_GOAL_HALF_WIDTH_DEG):
            mass = goal_window_probability(mu, kappa, d)
            sign(f"goalward_{d}", label, mass[:, t] - mass[:, 0])
    return out


def field_summary(root, lake_field):
    """Every compared quantity for one lake field, and its step table."""
    preprocess, posthoc, plots, lake_path = import_bat_modules(root)
    with (patch.object(core, "_import_notebook_modules",
                       return_value=(preprocess, posthoc, plots)),
          patch.object(plots, "LAKE_GEOJSON", str(lake_path))):
        track, df_track, _ = core.model_table(root, lake_field)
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
    excludes_zero = {label: {"below_zero": degree_ranges(c[:, 2] < 0),
                             "above_zero": degree_ranges(c[:, 1] > 0)}
                     for label, c in contrasts.items()}

    directed = posthoc.directed_component_contrasts(idata_vmu.posterior, prob=PANEL_C_HDI_PROB)
    component = {
        name: {"Control": list(v["reference"]),
               **{LABELS[t - 1]: list(c) for t, c in v["contrasts"].items()}}
        for name, v in directed.items()}

    counts = df_track.groupby("treatment", observed=True).size()
    summary = {
        "fits": {k: f"fit_cache/{v}.nc" for k, v in core.FIELD_FITS[lake_field].items()},
        "n_steps": int(len(df_track)),
        "n_steps_by_treatment": {LABELS[int(t) - 1]: int(n) for t, n in counts.items()},
        "elpd_difference_vmu_minus_vm": elpd,
        "goalward_contrasts_by_half_width_degrees": sectors,
        "directed_component": component,
        **contrast_signs(root / fit),
        "sweep": {
            "half_width_degrees": curves["half_width_degrees"],
            "contrasts": curves["contrasts"],
            "largest_difference_half_width_degrees": {
                label: int(HALF_WIDTHS[np.argmin(c[:, 0])]) for label, c in contrasts.items()},
            "interval_excludes_zero": excludes_zero,
        },
    }
    return summary, track


FIELD_LEGEND = {"harmonic": "Harmonic field (main analysis)",
                "smoothed_distance": "Smoothed distance to shore",
                "average_direction": "Average direction to the lake"}
OFFSETS = {"harmonic": -.22, "smoothed_distance": 0, "average_direction": .22}


def draw_estimate(ax, y, values, color):
    mean, lo, hi = values
    ax.errorbar(mean, y, xerr=[[mean - lo], [hi - mean]], fmt="o", ms=3.2, color=color,
                mec=color, elinewidth=.9, capsize=0)


def label_rows(ax, labels, show_labels=True):
    ax.set_yticks(range(len(labels)), labels if show_labels else [""] * len(labels))
    ax.set_ylim(len(labels) - .5, -.5)
    ax.axvline(0, color="0.55", ls="--", lw=.6, zorder=0)
    ax.tick_params(axis="y", length=0)


def draw(result):
    """Three panels: (a) ELPD, (b) treatment-minus-control contrasts in four
    small columns that share one set of row labels, (c) the sector sweep.
    Field is encoded by colour only and explained once, in the top legend."""
    fig = plt.figure(figsize=(7.2, 5.0))
    left = fig.add_gridspec(1, 1, left=.115, right=.29, top=.83, bottom=.55)
    right = fig.add_gridspec(1, 4, left=.43, right=.99, top=.83, bottom=.55, wspace=.18)
    bottom = fig.add_gridspec(1, 3, left=.115, right=.99, top=.37, bottom=.1, wspace=.12)
    treated = LABELS[1:]

    ax = fig.add_subplot(left[0])
    labels = ("All bats",) + LABELS
    for field in FIELDS:
        elpd = result[field]["elpd_difference_vmu_minus_vm"]
        for i, label in enumerate(("Total",) + LABELS):
            d = elpd[label]
            draw_estimate(ax, i + OFFSETS[field],
                          (d["delta_elpd"], d["delta_elpd"] - d["se"], d["delta_elpd"] + d["se"]),
                          FIELD_COLORS[field])
    label_rows(ax, labels)
    ax.set_xlim(-15, 230)
    ax.set_xlabel("ΔELPD, vMU − vM\n(± 1 SE)")
    ax.set_title("Model comparison", fontsize=7, loc="left")

    close, wide = str(PANEL_C_CLOSE_HALF_WIDTH_DEG), str(PANEL_C_GOAL_HALF_WIDTH_DEG)
    columns = [
        (f"Goalward, ±{close}°", "goalward", close, (-.27, .07)),
        (f"Goalward, ±{wide}°", "goalward", wide, (-.12, .03)),
        ("Concentration κ", "kappa", None, (-2.6, .5)),
        ("Directed weight ω", "omega", None, (-.08, .07)),
    ]
    for k, (title, kind, sector, xlim) in enumerate(columns):
        ax = fig.add_subplot(right[k])
        for field in FIELDS:
            for i, label in enumerate(treated):
                if kind == "goalward":
                    v = result[field]["goalward_contrasts_by_half_width_degrees"][sector][label]
                else:
                    v = result[field]["directed_component"][kind][label]
                draw_estimate(ax, i + OFFSETS[field], v, FIELD_COLORS[field])
        label_rows(ax, treated, show_labels=(k == 0))
        ax.set_xlim(*xlim)
        ax.xaxis.set_major_locator(MaxNLocator(3))
        ax.set_title(title, fontsize=7)
        if k == 0:
            ax.text(-.02, 1.2, "Treatment − Control (90% HDI)", transform=ax.transAxes,
                    ha="left", va="bottom", fontsize=7)
    fig.text(.71, .475, "Difference", ha="center", fontsize=7)

    for k, label in enumerate(treated):
        ax = fig.add_subplot(bottom[k])
        ax.axhline(0, color="0.55", ls="--", lw=.6)
        ax.axvline(int(close), color="0.85", lw=.6, zorder=0)
        for field in FIELDS:
            c = np.asarray(result[field]["sweep"]["contrasts"][label])
            d = np.asarray(result[field]["sweep"]["half_width_degrees"])
            color = FIELD_COLORS[field]
            if field == "harmonic":
                ax.fill_between(d, c[:, 1], c[:, 2], color=color, alpha=.18, lw=0)
                ax.plot(d, c[:, 0], color=color, lw=1.2)
            else:
                ax.plot(d, c[:, 0], color=color, lw=1.0)
                ax.plot(d, c[:, 1], color=color, lw=.6, ls=(0, (2, 1.5)))
                ax.plot(d, c[:, 2], color=color, lw=.6, ls=(0, (2, 1.5)))
        ax.set(xlim=(0, 90), ylim=(-.29, .08), xticks=range(0, 91, 30))
        ax.set_title(f"{label} − Control", fontsize=7)
        if k:
            ax.tick_params(labelleft=False)
        else:
            ax.set_ylabel("Goalward probability\ndifference")
        if k == 1:
            ax.set_xlabel("Sector half-width (±°)")

    handles = [Line2D([], [], color=FIELD_COLORS[f], marker="o", ms=3.2, lw=1.2)
               for f in FIELDS]
    names = [f"{FIELD_LEGEND[f]}, {result[f]['n_steps']:,} steps" for f in FIELDS]
    fig.legend(handles, names, loc="upper center", bbox_to_anchor=(.53, 1.0), ncol=3,
               frameon=False, fontsize=7, handlelength=1.2, columnspacing=1.2)
    for x, y, letter in ((.01, .885, "a"), (.36, .885, "b"), (.01, .43, "c")):
        fig.text(x, y, letter, fontweight="bold", fontsize=9, va="top")
    return fig


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path,
                        default=core.ROOT / ".cache/goldshtein-bats-figure" / core.pinned.FITS_REVISION)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--font-dir", type=Path)
    parser.add_argument("--font-family", default="Arial")
    parser.add_argument("--from-json", type=Path,
                        help="redraw from a saved bat_field_sensitivity.json instead of the fits")
    args = parser.parse_args(argv)
    fonts = core.resolve_fonts(args.font_dir, args.font_family)
    if args.from_json:
        saved = json.loads(args.from_json.read_text())
        result = {field: saved[field] for field in FIELDS}
    else:
        root = core.prepare_inputs(args.data_root, download=args.download)
        summaries = {field: field_summary(root, field) for field in FIELDS}
        result = {field: summary for field, (summary, _) in summaries.items()}
        for field, d in directions({f: t for f, (_, t) in summaries.items()}).items():
            result[field]["lake_direction"] = d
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
    if args.from_json:  # keep the provenance of the fits the numbers came from
        summary = {**saved, "fonts": fonts}
    else:
        summary = {"inputs_sha256": core.INPUT_HASHES, "data_revision": core.DATA_REVISION,
                   "fonts": fonts, "hdi_prob": PANEL_C_HDI_PROB, **result}
    (args.output_dir / f"{STEM}.json").write_text(json.dumps(summary, indent=1) + "\n")


if __name__ == "__main__":
    main()
