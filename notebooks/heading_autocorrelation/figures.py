"""Render the serial-dependence figures of the circstats paper from pinned fits.

Nothing is refitted. The full fits are each study's pinned snapshot and the
refits on thinned steps are this study's (``fit.PIN_SHA256``):

* ``supp_autocorrelation.pdf``/``.png``: residual and heading
  autocorrelation with the permutation null, for the five studies;
* ``supp_thinning_robustness.pdf``/``.png``: effects on all steps and on
  every second step, and the density--order ranking by leave-one-locust-out
  on all steps and on every third step.

The numbers quoted in the appendix go to ``heading_autocorrelation.json``
(lag-1 values and nulls, design effects, SD ratios, the ranking and the
standard errors of the step-level PSIS-LOO comparisons, with the animal and
the step as the unit), with the code revision and the SHA-256 of every
output::

    python notebooks/heading_autocorrelation/figures.py --output-dir build/hac \\
        [--font-dir /path/to/arial] [--data-root DIR]
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd

from unwrap.pinned import sha256

from heading_autocorrelation import data, fit, models, plots, posthoc

REPO = Path(__file__).resolve().parents[2]
STEM = "heading_autocorrelation"
FIGURES = {"autocorrelation": "supp_autocorrelation", "thinning": "supp_thinning_robustness"}
TRAJECTORY = ("locust_alignment", "locust_decision", "bat_homing", "zebra_group_escape")
EVERY2 = {"locust_alignment": "hac_locust_density_hier_every2",
          "locust_decision": "hac_locust_direction_bimodal_every2",
          "bat_homing": "hac_bats_vmu_every2",
          "zebra_group_escape": "hac_zebra_masked5m_M2_every2"}


def compute(data_root=None, *, loio=True, log=print):
    """Every table behind the two figures and the appendix text."""
    tables = {key: data.load_steps(key, data_root=data_root) for key in data.STUDIES}
    out = {"acf": {}, "effects": [], "se_rows": [], "diagnostics": {}}
    full_fits = {}
    for key, df in tables.items():
        t0 = time.time()
        model, idata = fit.load_full(key, df)
        full_fits[key] = (model, idata)
        out["acf"][key] = (posthoc.residual_acf(key, model, idata, df),
                           posthoc.heading_acf(key, df))
        log(f"{key}: autocorrelation in {time.time() - t0:.0f} s")
    for key in TRAJECTORY:
        df = tables[key]
        thin_fits = {"All steps": full_fits[key][1]}
        _, thin_fits["Every 2nd step"] = fit.load_or_fit(EVERY2[key], data.thin(df, 2))
        if key == "locust_alignment":
            _, thin_fits["Other half"] = fit.load_or_fit(
                "hac_locust_density_hier_every2_other", data.thin(df, 2, 1))
        out["effects"].append(posthoc.effect_table(key, thin_fits))
        for label, idata in thin_fits.items():
            if label != "All steps":
                out["diagnostics"][f"{key}: {label}"] = posthoc.sampling_summary(idata)
    out["effects"] = pd.concat(out["effects"], ignore_index=True)
    out["se_rows"] += posthoc.mixture_se_rows(tables["locust_decision"],
                                              *fit.load_mixture_pair(tables["locust_decision"]))
    out["se_rows"] += posthoc.bat_se_rows(tables["bat_homing"],
                                          *fit.load_bat_pair(tables["bat_homing"]))
    out["se_table"] = posthoc.se_table(out["se_rows"])
    if loio:
        df = tables["locust_alignment"]
        df3 = data.thin(df, 3)
        every3 = fit.thinned_candidates(df3)
        for label, (_, idata) in every3.items():
            out["diagnostics"][f"locust_alignment candidate {label}: every 3rd step"] = \
                posthoc.sampling_summary(idata)
        t3 = posthoc.effect_table("locust_alignment",
                                  {"Every 3rd step": every3["Density × Order"][1]})
        out["effects"] = pd.concat([out["effects"], t3], ignore_index=True)
        out["loio"] = {"All steps": posthoc.loio_ranking(fit.load_density_order_candidates(df), df),
                       "Every 3rd step": posthoc.loio_ranking(every3, df3)}
    return out


def numbers(out):
    """The appendix's numbers, as plain JSON."""
    lag1 = {}
    for key, (resid, head) in out["acf"].items():
        r = resid.iloc[0]
        lag1[key] = {"residual": round(float(r["mean"]), 3),
                     "residual_interval": [round(float(r["lo"]), 3), round(float(r["hi"]), 3)],
                     "null_mean": round(float(r["null_mean"]), 3),
                     "null_interval": [round(float(r["null_lo"]), 3),
                                       round(float(r["null_hi"]), 3)],
                     "heading": round(float(head.iloc[0]["mean"]), 3)}
    zebra = out["acf"]["zebra_group_escape"][0]
    first = zebra[zebra["mean"] > zebra["null_hi"]]["lag"]
    ratios = posthoc.sd_ratios(out["effects"])
    res = {
        "lag1": lag1,
        "zebra_residual_lags_1_to_4": [round(float(v), 3) for v in zebra["mean"].iloc[:4]],
        "zebra_design_effect": [round(v, 3) for v in
                                posthoc.design_effect(zebra["mean"].iloc[:4])],
        "zebra_last_lag_above_null": int(first.max()) if len(first) else None,
        "effects": json.loads(out["effects"].round(4).to_json(orient="records")),
        "sd_ratios": json.loads(ratios.round(3).to_json(orient="records")),
        "se_table": json.loads(out["se_table"].round(3).to_json(orient="records")),
        "diagnostics": out["diagnostics"],
    }
    if "loio" in out:
        res["loio"] = {k: json.loads(v[["pretty_name", "elpd", "delta_elpd", "se_delta_elpd"]]
                                     .round(2).to_json(orient="records"))
                       for k, v in out["loio"].items()}
    return res


def render(out, output_dir):
    import matplotlib.pyplot as plt

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    plots.set_style()
    written = []
    figs = {"autocorrelation": plots.plot_autocorrelation(out["acf"]),
            "thinning": plots.plot_thinning(out["effects"], out.get("loio"))}
    for kind, fig in figs.items():
        for ext in ("pdf", "png"):
            path = output_dir / f"{FIGURES[kind]}.{ext}"
            fig.savefig(path, dpi=300, bbox_inches="tight", pad_inches=0.02,
                        metadata={"CreationDate": None} if ext == "pdf" else None)
            written.append(path)
        plt.close(fig)
    return written


def _revision():
    try:
        return subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], check=True,
                              capture_output=True, text=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def register_fonts(font_dir):
    from matplotlib import font_manager

    if font_dir is not None:
        for path in sorted(Path(font_dir).glob("*.[tT][tT][fF]")):
            font_manager.fontManager.addfont(str(path))
    path = font_manager.findfont(font_manager.FontProperties(family="Arial"),
                                 fallback_to_default=False)
    return {"font_family": "Arial", "file": Path(path).name, "sha256": sha256(Path(path))}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--font-dir", type=Path)
    parser.add_argument("--data-root", type=Path,
                        help="an unwrap-data checkout to read the data and the "
                             "studies' own pinned fits from")
    parser.add_argument("--download", action="store_true",
                        help="download pinned files that are missing")
    args = parser.parse_args(argv)
    fit.DOWNLOAD = args.download
    if args.data_root is not None:
        # the studies' pinned fits are looked up in $UNWRAP_DATA_ROOT/unwrap-data
        os.environ["UNWRAP_DATA_ROOT"] = str(args.data_root.resolve().parent)
    fonts = register_fonts(args.font_dir)
    out = compute(args.data_root)
    written = render(out, args.output_dir)
    record = {"code_revision": _revision(), "fit_pin_revision": fit.PIN_REVISION,
              "fit_pins": fit.PIN_SHA256, "fonts": fonts, "numbers": numbers(out),
              "outputs": {p.name: sha256(p) for p in written}}
    (args.output_dir / f"{STEM}.json").write_text(json.dumps(record, indent=2) + "\n")
    print(f"wrote {', '.join(p.name for p in written)} and {STEM}.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
