"""How well does each beetle model predict a beetle it has not seen?

LOIO for the beetle light-pollution models, with an
exact refit of every beetle whose PSIS Pareto k exceeds 0.7.

1. PSIS LOIO of both pinned fits, exactly as the notebook does
   (``posthoc.loio_comparison``).
2. For each (model, beetle) with k > 0.7: refit that model without the
   beetle (same priors, sampler settings and seed as the pinned fit), check a
   convergence gate, and score the held-out beetle's exits with all of its
   offsets integrated out, averaged over the refit's draws (log-mean-exp).
3. Write per-beetle CSVs (PSIS and final ELPD), the gates and a summary to
   ``--out``.

These are the beetle LOIO tables (PSIS, with exact refits where k > 0.7)
that the paper's beetle LOIO numbers come from. Formerly
``tools/beetle_loio.py``. It refits models, so run it on a compute machine,
not in CI.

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

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "notebooks"))

from scipy.special import logsumexp  # noqa: E402

from unwrap.diagnostics import circular_summary  # noqa: E402
from unwrap.inference import compare_group_loo  # noqa: E402

from beetle_light_pollution import data, fit, models, posthoc  # noqa: E402

LIGHT, BASE = "light", "baseline"
NAMES = {LIGHT: "Pooled light-on only", BASE: "No treatment"}  # as posthoc.loio_comparison
CIRC = {LIGHT: ["on", "off:Individual", "on|Individual"],
        BASE: ["Intercept", "1|Individual"]}
THRESHOLD = 0.7


def gate(idata, circ):
    post = idata.posterior
    names = list(post.data_vars)
    s = circular_summary(idata, var_names=names, circ_var_names=[c for c in circ if c in names])
    div = int(idata.sample_stats["diverging"].sum())
    out = {"divergences": div, "max_rhat": float(s["r_hat"].max()),
           "min_ess_bulk": float(s["ess_bulk"].min()), "min_ess_tail": float(s["ess_tail"].min()),
           "n_parameters": int(len(s))}
    out["ok"] = bool(div == 0 and out["max_rhat"] <= 1.01 and out["min_ess_bulk"] >= 400
                     and out["min_ess_tail"] >= 400)
    return out


def heldout_elpd(kind, idata, df_out):
    if kind == LIGHT:
        ll, labels = posthoc.condition_group_log_likelihood(idata, df_out)
    else:
        r = posthoc.loio_baseline(idata, df_out)
        ll, labels = r.log_lik.values.reshape(-1, r.groups.size), r.groups
    assert labels.size == 1
    ll = np.asarray(ll)[:, 0]
    return float(logsumexp(ll) - np.log(ll.size)), int(ll.size)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--data-root")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    df = data.load_beetle_model_table(data_root=args.data_root)
    m_treat, m_base = models.treatment_model(df), models.baseline_model(df)
    idata_treat = fit.load_or_fit_treatment(m_treat)
    idata_base = fit.load_or_fit_baseline(m_base)

    table, results = posthoc.loio_comparison(idata_base, idata_treat, df)
    print(table.to_string(index=False, float_format="{:.2f}".format), flush=True)
    res = {LIGHT: results[NAMES[LIGHT]], BASE: results[NAMES[BASE]]}

    frames, refits = {}, []
    for kind, r in res.items():
        labels = r.groups.astype(str)
        f = pd.DataFrame({"beetle": labels,
                          "n_exits": [int((df["Individual"].astype(str) == b).sum()) for b in labels],
                          "elpd_psis": r.elpd_i, "pareto_k": r.pareto_k})
        f["elpd"] = f["elpd_psis"]
        f["method"] = "psis"
        frames[kind] = f

    sampler = {LIGHT: fit.TREATMENT_SAMPLER, BASE: fit.BASELINE_SAMPLER}
    build = {LIGHT: models.treatment_model, BASE: models.baseline_model}
    for kind, f in frames.items():
        for i in np.where(f["pareto_k"].to_numpy() > THRESHOLD)[0]:
            b = f.loc[i, "beetle"]
            print(f"exact refit: {kind} without beetle {b} (k = {f.loc[i, 'pareto_k']:.3f})", flush=True)
            mask = df["Individual"].astype(str) == b
            df_in = df.loc[~mask].copy()
            df_in["Individual"] = df_in["Individual"].cat.remove_unused_categories()
            df_out = df.loc[mask].copy()
            df_out["Individual"] = df_out["Individual"].astype(str)
            t1 = time.time()
            idata = build[kind](df_in).fit(**sampler[kind], random_seed=fit.SEED, progressbar=False)
            g = gate(idata, CIRC[kind])
            attempt = 1
            if not g["ok"]:
                print("gate failed, refitting once with 2x draws and seed 50000", g, flush=True)
                s2 = dict(sampler[kind]); s2["draws"] = 2 * s2["draws"]
                idata = build[kind](df_in).fit(**s2, random_seed=50000, progressbar=False)
                g = gate(idata, CIRC[kind]); attempt = 2
            elpd, S = heldout_elpd(kind, idata, df_out)
            idata.to_netcdf(args.out / f"refit_{kind}_without_beetle_{b}.nc")
            rec = {"model": kind, "beetle": b, "pareto_k": float(f.loc[i, "pareto_k"]),
                   "elpd_psis": float(f.loc[i, "elpd_psis"]), "elpd_exact": elpd,
                   "draws": S, "attempt": attempt, "seconds": round(time.time() - t1), "gate": g}
            print(json.dumps(rec, indent=1), flush=True)
            refits.append(rec)
            f.loc[i, "elpd"] = elpd
            f.loc[i, "method"] = "exact_refit"

    for kind, f in frames.items():
        f.to_csv(args.out / f"beetles_loio_{kind}.csv", index=False)

    # Comparison from the final per-beetle ELPD (PSIS, exact where refit).
    class R:  # minimal stand-in for GroupLOO in compare_group_loo
        def __init__(self, f):
            from unwrap.inference import se_of_sum
            self.elpd_i = f["elpd"].to_numpy(float); self.pareto_k = f["pareto_k"].to_numpy(float)
            self.groups = f["beetle"].to_numpy(); self.threshold = THRESHOLD
            self.elpd = float(self.elpd_i.sum()); self.se = se_of_sum(self.elpd_i)
    assert (frames[LIGHT]["beetle"].values == frames[BASE]["beetle"].values).all()
    final = compare_group_loo({NAMES[k]: R(f) for k, f in frames.items()})
    print(final.to_string(index=False, float_format="{:.2f}".format))
    diff = frames[LIGHT]["elpd"].to_numpy() - frames[BASE]["elpd"].to_numpy()
    summary = {
        "psis_table": table.to_dict(orient="records"),
        "final_table": final.to_dict(orient="records"),
        "light_minus_baseline": {"elpd": float(diff.sum()),
                                 "se": float(np.sqrt(diff.size * np.var(diff, ddof=1)))},
        "refits": refits, "threshold": THRESHOLD, "seed": fit.SEED,
        "pinned_fits": {LIGHT: {"revision": fit.FITS_PIN_REVISION, "sha256": fit.FITS_PIN_SHA256},
                        BASE: {"revision": fit.PIN_REVISION, "sha256": fit.PIN_SHA256}},
        "unwrap_commit": subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"],
                                        capture_output=True, text=True).stdout.strip(),
        "seconds": round(time.time() - t0),
    }
    (args.out / "loio_summary.json").write_text(json.dumps(summary, indent=1, default=float))
    print("done", round(time.time() - t0), "s")


if __name__ == "__main__":
    main()
