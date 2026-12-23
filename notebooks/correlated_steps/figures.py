"""Render the correlated-steps figures of the paper from pinned fits.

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

    python notebooks/correlated_steps/figures.py [autocorrelation] \\
        --output-dir build/hac [--font-dir /path/to/arial] [--data-root DIR]

The ``step-length`` subcommand draws the two figures of the appendix
section "Choosing a step length":

* ``supp_step_length_choice.pdf``/``.png``: the turning-angle correlation
  against step length for the locusts, zebras and bats
  (:func:`posthoc.step_length_sweep`; no model), with the descriptive
  numbers (and the zebra lag-1 heading autocorrelation, step durations and
  post-approach steps per zebra) in ``step_length.json``;
* ``supp_zebra_step_length.pdf``/``.png``: the zebra worked example, from the
  fits of :data:`ZEBRA_STEP_FITS` (the "+ neighbor alignment" model with
  3-nearest-neighbor predictors at 2 m, the study's pinned 5 m fit and every
  second 5 m step), with its numbers in ``zebra_step_length.json``::

    python notebooks/correlated_steps/figures.py step-length \\
        --output-dir build/hac-step [--font-dir /path/to/arial] [--data-root DIR]

``zebra-step-length`` draws only the zebra figure, and ``--fit LABEL=NAME``
swaps one of its fits for another refit of ``models.REFITS``.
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

from correlated_steps import data, fit, models, plots, posthoc

REPO = Path(__file__).resolve().parents[2]
STEM = "heading_autocorrelation"
FIGURES = {"autocorrelation": "supp_autocorrelation", "thinning": "supp_thinning_robustness",
           "step_length_choice": "supp_step_length_choice",
           "zebra_step_length": "supp_zebra_step_length"}
STEP_STEM = "step_length"
ZEBRA_STEP_STEM = "zebra_step_length"
ZEBRA = "zebra_group_escape"
#: The fits compared in ``supp_zebra_step_length``: figure label ->
#: ``(step length in m, refit name in models.REFITS)``, where ``None`` is
#: the study's own pinned 5 m fit (``fit.load_full``). All three use group
#: predictors from the 3 nearest neighbors. ``--fit LABEL=NAME`` overrides
#: an entry in the ``zebra-step-length`` subcommand.
ZEBRA_STEP_FITS = {"2 m": (2.0, "hac_zebra_masked2m_k3_log_lin_spread_M2"),
                   "5 m (paper)": (5.0, None),
                   "5 m, every 2nd step": (5.0, "hac_zebra_masked5m_k3_log_lin_spread_M2_every2")}
#: the lags that are 10 m apart at 2 m and at 5 m
LAG_10M = {2.0: 5, 5.0: 2}
SWEEP_STUDIES = ("locust_marching", "locust_decision", ZEBRA, "bat_homing")
TRAJECTORY = ("locust_marching", "locust_decision", "bat_homing", "zebra_group_escape")
EVERY2 = {"locust_marching": models.locust_refit("t_density * t_order", "every2"),
          "locust_decision": "hac_locust_direction_bimodal_every2",
          "bat_homing": "hac_bats_vmu_h2_every2",
          "zebra_group_escape": "hac_zebra_masked5m_k3_log_lin_spread_M2_every2"}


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
        if key == "locust_marching":
            _, thin_fits["Other half"] = fit.load_or_fit(
                models.locust_refit("t_density * t_order", "every2_other"), data.thin(df, 2, 1))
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
        df = tables["locust_marching"]
        df3 = data.thin(df, 3)
        every3 = fit.thinned_candidates(df3)
        for label, idata in every3.items():
            out["diagnostics"][f"locust_marching candidate {label}: every 3rd step"] = \
                posthoc.sampling_summary(idata)
        t3 = posthoc.effect_table("locust_marching",
                                  {"Every 3rd step": every3["Density × Order"]})
        out["effects"] = pd.concat([out["effects"], t3], ignore_index=True)
        out["loio"] = {"All steps": posthoc.loio_ranking(fit.load_density_order_candidates(df), df),
                       "Every 3rd step": posthoc.loio_ranking(every3, df3)}
    return out


def numbers(out):
    """The appendix's numbers, as plain JSON."""
    lag1 = {}
    for key, (resid, head) in out["acf"].items():
        r = resid.iloc[0]
        lag1[key] = {"residual": round(float(r["mean"]), 4),
                     "residual_interval": [round(float(r["lo"]), 4), round(float(r["hi"]), 4)],
                     "null_mean": round(float(r["null_mean"]), 4),
                     "null_interval": [round(float(r["null_lo"]), 4),
                                       round(float(r["null_hi"]), 4)],
                     "heading": round(float(head.iloc[0]["mean"]), 4)}
    zebra = out["acf"]["zebra_group_escape"][0]
    first = zebra[zebra["mean"] > zebra["null_hi"]]["lag"]
    ratios = posthoc.sd_ratios(out["effects"])
    res = {
        "lag1": lag1,
        "zebra_residual_lags_1_to_4": [round(float(v), 4) for v in zebra["mean"].iloc[:4]],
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


def _save(figs, output_dir):
    import matplotlib.pyplot as plt

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for kind, fig in figs.items():
        for ext in ("pdf", "png"):
            path = output_dir / f"{FIGURES[kind]}.{ext}"
            fig.savefig(path, dpi=300, bbox_inches="tight", pad_inches=0.02,
                        metadata={"CreationDate": None} if ext == "pdf" else None)
            written.append(path)
        plt.close(fig)
    return written


def render(out, output_dir):
    plots.set_style()
    return _save({"autocorrelation": plots.plot_autocorrelation(out["acf"]),
                  "thinning": plots.plot_thinning(out["effects"], out.get("loio"))},
                 output_dir)


# ----------------------------------------------------------------------
# Choosing the step length
# ----------------------------------------------------------------------
def compute_step_length(data_root=None, *, log=print):
    """The turning-angle sweeps of the four trajectory studies, with the
    zebra step statistics (:func:`posthoc.step_length_sweep`); no model."""
    return {"sweeps": {key: posthoc.step_length_sweep(key, data_root=data_root, log=log)
                       for key in SWEEP_STUDIES}}


def _r(v, n=3):
    return None if v is None else round(float(v), n)


def step_length_numbers(out):
    """The descriptive numbers of the step-length section, as plain JSON."""
    sweeps = out["sweeps"]
    turning = {key: [{"step_length": _r(r["step_length"], 2), "r": _r(r["turning"]),
                      "interval": [_r(r["turning_lo"]), _r(r["turning_hi"])],
                      "pairs": int(r["turn_pairs"]), "animals": int(r["animals"])}
                     for _, r in t.iterrows()]
               for key, t in sweeps.items()}
    z = sweeps[ZEBRA].set_index("step_length")
    zebra = {}
    for length, r in z.iterrows():
        zebra[f"{length:g} m"] = {
            "heading_lag1": _r(r["heading_lag1"]),
            "heading_lag1_interval": [_r(r["heading_lag1_lo"]), _r(r["heading_lag1_hi"])],
            "relative_heading_lag1": _r(r["relative_heading_lag1"]),
            "relative_heading_lag1_interval": [_r(r["relative_heading_lag1_lo"]),
                                               _r(r["relative_heading_lag1_hi"])],
            "median_step_s": _r(r["median_step_s"], 2),
            "slowest10_step_s": _r(r["slowest10_step_s"], 1),
            "median_post_steps": _r(r["median_post_steps"], 1),
            "zebras_with_post_steps": int(r["zebras_with_post_steps"]),
            "zebras_keeping_min_post_steps": int(r["zebras_keeping_min_post_steps"]),
            "steps": int(r["steps"])}
    short = z.loc[[1.0, 2.0, 3.0], "turning"]
    return {
        "turning_angle": turning,
        "zebra_turning_1_to_3m": [_r(short.min()), _r(short.max())],
        "zebra_turning_5m": _r(z.loc[5.0, "turning"]),
        "zebra": zebra,
        "min_post_steps": posthoc.MIN_POST_STEPS,
        "zebra_step_ratio_2m_over_5m": _r(z.loc[2.0, "steps"] / z.loc[5.0, "steps"], 2),
    }


def render_step_length(out, output_dir):
    plots.set_style()
    return _save({"step_length_choice": plots.plot_step_length_choice(out["sweeps"])},
                 output_dir)


def compute_zebra_step_length(data_root=None, fits=None, *, sweep=None, log=print):
    """Every table behind ``supp_zebra_step_length``: the zebra sweep, and
    for each fit of ``fits`` (default :data:`ZEBRA_STEP_FITS`) its effects,
    sampling diagnostics and residual autocorrelation at lag 1 and at 10 m."""
    fits = dict(ZEBRA_STEP_FITS if fits is None else fits)
    if sweep is None:
        sweep = posthoc.step_length_sweep(ZEBRA, data_root=data_root, log=log)
    tables, idatas = {}, {}
    out = {"sweep": sweep, "diagnostics": {}, "residual": {}, "steps": {}, "fits": {}}
    for label, (length, name) in fits.items():
        if length not in tables:
            tables[length] = data.load_steps(
                ZEBRA, data_root=data_root, step_length=None if length == 5.0 else length)
        df = tables[length]
        if name is None:
            model, idata = fit.load_full(ZEBRA, df)
        else:
            refit = models.REFITS[name]
            model, idata = fit.load_or_fit(name, data.thin(df, refit.every, refit.offset))
            out["diagnostics"][label] = posthoc.sampling_summary(idata)
        idatas[label] = idata
        out["fits"][label] = {"step_length": length, "fit": name or "study's pinned fit"}
        if name is None or models.REFITS[name].every == 1:
            # residual autocorrelation of each fit on all steps at its length
            t0 = time.time()
            out["residual"][length] = posthoc.residual_acf(ZEBRA, model, idata, df,
                                                           [1, LAG_10M[length]])
            out["steps"][length] = len(df)
            log(f"zebra residual autocorrelation at {length:g} m in {time.time() - t0:.0f} s")
    out["effects"] = posthoc.zebra_effect_table(idatas)
    return out


def zebra_step_length_numbers(out):
    """The model-based numbers of the zebra worked example, as plain JSON."""
    def summary(rows):
        return {r["effect"]: {"mean": _r(r["mean"]), "interval": [_r(r["lo"]), _r(r["hi"])]}
                for _, r in rows.iterrows()}

    effects = {f: {"kappa": summary(rows[rows["kind"] == "kappa"]),
                   "mean_direction_deg": summary(rows[rows["kind"] == "mu"])}
               for f, rows in out["effects"].groupby("fit", sort=False)}
    resid = {f"{length:g} m": {
        "lag1": _r(t.iloc[0]["mean"], 4), "lag1_interval": [_r(t.iloc[0]["lo"]),
                                                         _r(t.iloc[0]["hi"])],
        "lag1_null_interval": [_r(t.iloc[0]["null_lo"]), _r(t.iloc[0]["null_hi"])],
        "at_10m": _r(t.iloc[1]["mean"]), "at_10m_lag": int(t.iloc[1]["lag"]),
        "at_10m_interval": [_r(t.iloc[1]["lo"]), _r(t.iloc[1]["hi"])]}
        for length, t in out["residual"].items()}
    return {"fits": out["fits"], "effects": effects,
            "approach_mean_direction_deg": {
                f: effects[f]["mean_direction_deg"]["Approach"] for f in effects},
            "residual": resid,
            "steps": {f"{k:g} m": v for k, v in out["steps"].items()},
            "diagnostics": out["diagnostics"]}


def render_zebra_step_length(out, output_dir):
    plots.set_style()
    lag1 = {length: t.iloc[0] for length, t in out["residual"].items()}
    return _save({"zebra_step_length": plots.plot_zebra_step_length(
        out["sweep"], lag1, out["effects"], fits=list(out["fits"]))}, output_dir)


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


def _parser():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--font-dir", type=Path)
    parser.add_argument("--data-root", type=Path,
                        help="an unwrap-data checkout to read the data and the "
                             "studies' own pinned fits from")
    parser.add_argument("--download", action="store_true",
                        help="download pinned files that are missing")
    return parser


def _setup(argv):
    args = _parser().parse_args(argv)
    fit.DOWNLOAD = args.download
    if args.data_root is not None:
        # the studies' pinned fits are looked up in $UNWRAP_DATA_ROOT/unwrap-data
        os.environ["UNWRAP_DATA_ROOT"] = str(args.data_root.resolve().parent)
    return args, register_fonts(args.font_dir)


def _write_record(args, fonts, written, stem, numbers, pins):
    record = {"code_revision": _revision(), "fit_pin_revision": fit.PIN_REVISION,
              "fit_pin_revision_unwrap_fits": fit.FITS_PIN_REVISION,
              "fit_pins": pins, "fonts": fonts, "numbers": numbers,
              "outputs": {p.name: sha256(p) for p in written}}
    (args.output_dir / f"{stem}.json").write_text(json.dumps(record, indent=2) + "\n")
    print(f"wrote {', '.join(p.name for p in written)} and {stem}.json")


def _zebra_pins(fits):
    names = {n for _, n in fits.values() if n}
    return {k: v for k, v in {**fit.PIN_SHA256, **fit.FITS_PIN_SHA256}.items()
            if any(Path(k).name.startswith(n + ".") for n in names)}


def main_step_length(argv=None) -> int:
    """Both step-length figures: the turning-angle sweep and the zebra
    worked example (from :data:`ZEBRA_STEP_FITS`, reusing the zebra sweep)."""
    args, fonts = _setup(argv)
    out = compute_step_length(args.data_root)
    written = render_step_length(out, args.output_dir)
    _write_record(args, fonts, written, STEP_STEM, step_length_numbers(out), {})
    zebra = compute_zebra_step_length(args.data_root, sweep=out["sweeps"][ZEBRA])
    written = render_zebra_step_length(zebra, args.output_dir)
    _write_record(args, fonts, written, ZEBRA_STEP_STEM, zebra_step_length_numbers(zebra),
                  _zebra_pins(ZEBRA_STEP_FITS))
    return 0


def main_zebra_step_length(argv=None) -> int:
    fits = dict(ZEBRA_STEP_FITS)
    rest = []
    argv = list(argv or [])
    while argv:
        a = argv.pop(0)
        if a == "--fit":
            label, name = argv.pop(0).split("=", 1)
            fits[label] = (fits[label][0], None if name in ("", "full") else name)
        else:
            rest.append(a)
    args, fonts = _setup(rest)
    out = compute_zebra_step_length(args.data_root, fits)
    written = render_zebra_step_length(out, args.output_dir)
    _write_record(args, fonts, written, ZEBRA_STEP_STEM, zebra_step_length_numbers(out),
                  _zebra_pins(fits))
    return 0


SUBCOMMANDS = ("autocorrelation", "step-length", "zebra-step-length")


def main(argv=None) -> int:
    """``figures.py [autocorrelation|step-length|zebra-step-length] ...``; without a
    subcommand the autocorrelation and thinning figures are drawn."""
    argv = list(sys.argv[1:] if argv is None else argv)
    command = argv.pop(0) if argv and argv[0] in SUBCOMMANDS else "autocorrelation"
    if command == "step-length":
        return main_step_length(argv)
    if command == "zebra-step-length":
        return main_zebra_step_length(argv)
    args, fonts = _setup(argv)
    out = compute(args.data_root)
    written = render(out, args.output_dir)
    record = {"code_revision": _revision(), "fit_pin_revision": fit.PIN_REVISION,
              "fit_pin_revision_unwrap_fits": fit.FITS_PIN_REVISION,
              "fit_pin_revision_locusts": fit.LOCUST_PIN_REVISION,
              "fit_pins": {**fit.PIN_SHA256, **fit.FITS_PIN_SHA256, **fit.LOCUST_PIN_SHA256},
              "fonts": fonts, "numbers": numbers(out),
              "outputs": {p.name: sha256(p) for p in written}}
    (args.output_dir / f"{STEM}.json").write_text(json.dumps(record, indent=2) + "\n")
    print(f"wrote {', '.join(p.name for p in written)} and {STEM}.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
