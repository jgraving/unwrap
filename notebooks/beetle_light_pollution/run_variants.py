"""Fit the #523 development variants (:mod:`variants`) one at a time and
compare each with the per-condition and additive treatment fits:

    python -m beetle_light_pollution.run_variants --variant cell --out DIR \
        --condition-cache DIR_WITH_fit_cache

(run from ``notebooks/``). Writes the fit, ``report.json`` and the
per-beetle LOIO in ``DIR``. Development only; removed before merge.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import arviz as az
import numpy as np

from unwrap import fit_cache
from unwrap.circular import circular_summary, resultant_length_angles
from unwrap.inference import compare_group_loo
from unwrap.link.numpy import circular_modulo

from . import data, fit, models, posthoc, variants


def hdi(x, prob=0.90):
    x = np.sort(np.asarray(x).ravel())
    m = int(np.floor(prob * x.size))
    i = int(np.argmin(x[m:] - x[:x.size - m]))
    return [round(float(x[i]), 4), round(float(x[i + m]), 4)]


def summ(x):
    return {"mean": round(float(np.mean(x)), 4), "hdi90": hdi(x)}


def flat(post, name):
    return post[name].transpose("chain", "draw", ...).values.reshape(
        post.sizes["chain"] * post.sizes["draw"], -1).squeeze()


def beetle_directions(post):
    """(off, on): each beetle's mean direction per condition, (S, beetles)."""
    if "off:Individual" in post:
        off = flat(post, "off:Individual")
    elif "off" in post:
        off = flat(post, "off")[:, None] + flat(post, "off|Individual")
    else:  # per-condition treatment model (Intercept + Light)
        a, b = flat(post, "Intercept")[:, None], flat(post, "Light")[:, None]
        o, n = posthoc.direction_offsets(post)
        S = a.shape[0]
        return (circular_modulo(a + o.reshape(S, -1)), circular_modulo(a + b + n.reshape(S, -1)))
    on = flat(post, "on")[:, None] + flat(post, "on|Individual")
    return circular_modulo(off), circular_modulo(on)


def panel_d(post):
    off, on = beetle_directions(post)
    r_off, r_on = resultant_length_angles(off, axis=1), resultant_length_angles(on, axis=1)
    out = {"observed_R_off": summ(r_off), "observed_R_on": summ(r_on),
           "observed_R_on_minus_off": summ(r_on - r_off)}
    for cond, k in (("off", posthoc.KAPPA_OFF), ("on", posthoc.KAPPA_ON)):
        if k in post:
            kk = flat(post, k)
            out[f"kappa_{cond}"] = summ(kk)
            out[f"A_{cond}"] = summ(posthoc.A_of_kappa(kk))
    if "A_off" in out:
        a_off, a_on = posthoc.A_of_kappa(flat(post, posthoc.KAPPA_OFF)), posthoc.A_of_kappa(flat(post, posthoc.KAPPA_ON))
        out["A_on_minus_off"] = summ(a_on - a_off)
        out["log_kappa_ratio"] = summ(np.log(flat(post, posthoc.KAPPA_ON) / flat(post, posthoc.KAPPA_OFF)))
    return out


def variant_group_ll(idata, df, n_nodes, backend):
    post = idata.posterior
    y = df["HeadingRadians"].to_numpy(float)
    x = df["Light"].to_numpy(float)
    S = post.sizes["chain"] * post.sizes["draw"]
    on = flat(post, "on")[:, None] * x[None, :]
    if "off:Individual" in post:
        # A held-out beetle's light-off direction reverts to its circular-
        # uniform prior: a block with concentration zero around anything.
        mu, k_off = on, np.full(S, 1e-12)
    else:
        mu, k_off = on + flat(post, "off")[:, None] * (1 - x)[None, :], flat(post, posthoc.KAPPA_OFF)
    eta = flat(post, "kappa_Intercept")[:, None] + flat(post, "kappa_Light")[:, None] * x[None, :]
    return posthoc.group_log_likelihood(
        y, df["Individual"].astype(str).to_numpy(), mu, eta,
        direction_blocks=[(k_off, x == 0), (flat(post, posthoc.KAPPA_ON), x == 1)],
        concentration_effects=[(flat(post, "kappa_1|Individual_sigma"), np.ones_like(x)),
                               (flat(post, "kappa_Light|Individual_sigma"), x)],
        n_nodes=n_nodes, backend=backend)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", required=True, choices=variants.VARIANTS)
    ap.add_argument("--out", required=True)
    ap.add_argument("--condition-cache", required=True,
                    help="directory holding fit_cache/beetles_condition_fit.*")
    ap.add_argument("--seed", type=int, default=fit.SEED)
    ap.add_argument("--n-nodes", type=int, default=48)
    ap.add_argument("--backend", default=None)
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    df = data.load_beetle_model_table()

    nc = out / f"beetles_{a.variant}_fit.nc"
    t0 = time.time()
    if nc.exists():
        idata = az.from_netcdf(nc)
    else:
        idata = variants.build(a.variant, df).fit(**fit.TREATMENT_SAMPLER, random_seed=a.seed,
                                                  progressbar=False)
        idata.to_netcdf(nc)
    fit_s = time.time() - t0
    post = idata.posterior
    circ = [v for v in ("off", "on", "off|Individual", "on|Individual", "off:Individual") if v in post]
    lin = [v for v in (posthoc.KAPPA_OFF, posthoc.KAPPA_ON, "kappa_Intercept", "kappa_Light",
                       "kappa_1|Individual_sigma", "kappa_Light|Individual_sigma") if v in post]
    summary = circular_summary(idata, var_names=circ + lin, circ_var_names=circ)
    gates = {"divergences": int(idata.sample_stats["diverging"].sum()),
             "max_rhat": round(float(summary["r_hat"].max()), 4),
             "worst_rhat": str(summary["r_hat"].idxmax()),
             "min_ess_bulk": float(summary["ess_bulk"].min()),
             "min_ess_tail": float(summary["ess_tail"].min()),
             "worst_ess": str(summary["ess_bulk"].idxmin()), "fit_seconds": round(fit_s)}
    gates["pass"] = (gates["divergences"] == 0 and gates["max_rhat"] <= 1.01
                     and gates["min_ess_bulk"] >= 400 and gates["min_ess_tail"] >= 400)
    print("gates", gates, flush=True)
    report = {"variant": a.variant, "seed": a.seed, "sampler": fit.TREATMENT_SAMPLER,
              "gates": gates, "panel_d": panel_d(post)}
    summary.to_csv(out / "summary.csv")

    cond = fit_cache.load_snapshot(fit.TREATMENT, expect=fit.treatment_meta(),
                                   directory=Path(a.condition_cache) / "fit_cache")
    additive = fit.load_or_fit_additive(models.additive_offsets_model(df))
    baseline = fit.load_or_fit_baseline(models.baseline_model(df))
    report["panel_d_per_condition"] = panel_d(cond.posterior)
    report["panel_d_additive"] = panel_d(additive.posterior)
    print("panel d", json.dumps(report["panel_d"], indent=1), flush=True)

    if gates["pass"]:
        ll, labels = variant_group_ll(idata, df, a.n_nodes, a.backend)
        ll2, _ = variant_group_ll(idata, df, 2 * a.n_nodes, a.backend)
        report["max_abs_ll_change_doubling_nodes"] = float(np.max(np.abs(ll2 - ll)))
        results = {a.variant: posthoc._group_loo(idata, ll, labels),
                   "Per-condition": posthoc.loio_light(cond, df, backend=a.backend),
                   "Additive": posthoc.loio_light(additive, df, backend=a.backend),
                   "Baseline": posthoc.loio_baseline(baseline, df)}
        table = compare_group_loo(results)
        print(table.to_string(), flush=True)
        report["loio_table"] = json.loads(table.to_json(orient="index"))
        report["pareto_k_max"] = {k: float(np.max(v.pareto_k)) for k, v in results.items()}
        posthoc.loio_by_beetle(results).to_csv(out / "loio_by_beetle.csv", index=False)
    else:
        print("gates failed: LOIO skipped", flush=True)
    (out / "report.json").write_text(json.dumps(report, indent=1, default=str))
    print("wrote", out)


if __name__ == "__main__":
    main()
