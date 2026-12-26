"""How well does each beetle model predict a beetle it has not seen?

Leave-one-beetle-out for the four beetle light-pollution models, with an
exact refit of every beetle whose PSIS Pareto k exceeds 0.7.

1. PSIS of the four pinned fits (``posthoc.group_loo_comparison``).
2. For each (model, beetle) with k > 0.7: refit that model without the
   beetle (same priors, sampler settings and seed as the pinned fit), check
   its convergence, and score the held-out beetle's exits with all of its
   offsets integrated out, averaged over the refit's draws (log-mean-exp).
   A refit that fails its check is repeated once with twice the draws and
   another seed. If that fails too, its record is saved and the script stops.
3. Write to ``--out``: the per-beetle tables ``beetles_loio_<model>.csv``,
   which panel f of the paper figure reads, the refits, and
   ``loio_summary.json`` with the comparison and the convergence checks.

It refits models, so run it on a compute machine, not in CI. ``--list``
only prints the beetles that need a refit.

Run from the repository root::

    python notebooks/beetle_light_pollution/checks/exact_loio.py --out /path/to/output
"""
import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "notebooks"))

from unwrap.diagnostics import check_convergence  # noqa: E402
from unwrap.loo import compare_elpd  # noqa: E402

from beetle_light_pollution import data, fit, models, posthoc  # noqa: E402

THRESHOLD = 0.7
RETRY_SEED = 50000
#: Each model: its name in ``posthoc.group_loo_comparison``, how to build it,
#: its sampler settings and its parameters that are angles.
MODELS = {
    "light": ("Pooled light-on only", models.treatment_model, fit.TREATMENT_SAMPLER,
              ["on", "off:Individual", "on|Individual"]),
    "pooled": ("Pooled per treatment", models.pooled_offsets_model, fit.TREATMENT_SAMPLER,
               ["Intercept", "Light", "off|Individual", "on|Individual"]),
    "additive": ("Pooled contrast", models.additive_offsets_model, fit.TREATMENT_SAMPLER,
                 ["Intercept", "Light", "1|Individual", "Light|Individual"]),
    "baseline": ("No treatment", models.baseline_model, fit.BASELINE_SAMPLER,
                 ["Intercept", "1|Individual"]),
}


def held_out_elpd(kind, idata, held_out):
    """Log predictive density of the held-out beetle's exits under a refit."""
    score = posthoc.group_loo_baseline if kind == "baseline" else posthoc.group_loo_light
    log_lik = score(idata, held_out).log_lik.values
    if log_lik.shape[2] != 1:
        raise ValueError(f"{log_lik.shape[2]} beetles held out, expected one")
    return float(logsumexp(log_lik) - np.log(log_lik.size))


def refit_without(kind, individual, df, *, fit_model=None):
    """Refit ``kind`` without ``individual``. Returns ``(idata, checks)``, the last
    refit and the convergence check of each attempt. The last one passed, or
    both attempts failed."""
    _, build, sampler, angles = MODELS[kind]
    kept = df.loc[df["Individual"].astype(str) != individual].copy()
    kept["Individual"] = kept["Individual"].cat.remove_unused_categories()
    fit_model = fit_model or (lambda table, **kw: build(table).fit(**kw, progressbar=False))
    checks = []
    for settings in ({**sampler, "random_seed": fit.SEED},
                     {**sampler, "draws": 2 * sampler["draws"], "random_seed": RETRY_SEED}):
        idata = fit_model(kept, **settings)
        check = check_convergence(idata, angles)
        checks.append({**settings, **check.as_dict()})
        print(check, flush=True)
        if check.passed:
            break
    return idata, checks


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path)
    ap.add_argument("--data-root")
    ap.add_argument("--list", action="store_true", help="print the beetles to refit and stop")
    args = ap.parse_args()
    if not (args.out or args.list):
        ap.error("--out is required")

    df = data.load_model_table(data_root=args.data_root)
    fits = {"light": fit.load_or_fit_treatment(models.treatment_model(df)),
            "pooled": fit.load_or_fit_pooled(models.pooled_offsets_model(df)),
            "additive": fit.load_or_fit_additive(models.additive_offsets_model(df)),
            "baseline": fit.load_or_fit_baseline(models.baseline_model(df))}
    table, results = posthoc.group_loo_comparison(
        fits["baseline"], fits["light"], df, idata_pooled=fits["pooled"],
        idata_additive=fits["additive"])
    print(table.to_string(index=False, float_format="{:.2f}".format), flush=True)
    results = {kind: results[name] for kind, (name, *_) in MODELS.items()}
    to_refit = [(kind, str(b)) for kind, r in results.items()
                for b in r.groups[r.pareto_k > THRESHOLD]]
    print("to refit:", to_refit, flush=True)
    if args.list:
        return

    args.out.mkdir(parents=True, exist_ok=True)
    frames = {kind: pd.DataFrame({"beetle": r.groups.astype(str), "elpd": r.elpd_i,
                                  "pareto_k": r.pareto_k, "method": "psis"}).set_index("beetle")
              for kind, r in results.items()}
    refits = []
    for kind, individual in to_refit:
        print(f"exact refit: {kind} without beetle {individual}", flush=True)
        start = time.time()
        idata, checks = refit_without(kind, individual, df)
        idata.to_netcdf(args.out / f"beetles_loio_refit_{kind}_without_{individual}.nc")
        record = {"model": kind, "beetle": individual,
                  "pareto_k": float(frames[kind].loc[individual, "pareto_k"]),
                  "elpd_psis": float(frames[kind].loc[individual, "elpd"]),
                  "seconds": round(time.time() - start), "checks": checks}
        if not checks[-1]["passed"]:
            (args.out / "failed_refit.json").write_text(json.dumps(record, indent=1, default=float))
            raise SystemExit(f"{kind} without beetle {individual} failed its convergence check twice; "
                             f"see {args.out / 'failed_refit.json'}")
        held_out = df.loc[df["Individual"].astype(str) == individual].copy()
        held_out["Individual"] = held_out["Individual"].astype(str)
        record["elpd_exact"] = held_out_elpd(kind, idata, held_out)
        print(json.dumps(record, indent=1, default=float), flush=True)
        refits.append(record)
        frames[kind].loc[individual, ["elpd", "method"]] = [record["elpd_exact"], "exact_refit"]

    for kind, frame in frames.items():
        frame.to_csv(args.out / f"beetles_loio_{kind}.csv")
    final = compare_elpd({MODELS[kind][0]: frame.rename(columns={"elpd": "elpd_i"})
                          for kind, frame in frames.items()}, threshold=THRESHOLD)
    print(final.to_string(index=False, float_format="{:.2f}".format))
    summary = {
        "psis_table": table.to_dict(orient="records"),
        "final_table": final.to_dict(orient="records"),
        "refits": refits, "threshold": THRESHOLD,
        "pinned_fits": {fit.FITS_PIN_REVISION: fit.FITS_PIN_SHA256, fit.PIN_REVISION: fit.PIN_SHA256},
        "unwrap_commit": subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"],
                                        capture_output=True, text=True).stdout.strip(),
    }
    (args.out / "loio_summary.json").write_text(json.dumps(summary, indent=1, default=float))


if __name__ == "__main__":
    main()
