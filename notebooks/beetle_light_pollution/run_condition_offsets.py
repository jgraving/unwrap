"""Fit the per-condition-offsets beetle model and compare it with the
treatment model by leave-one-beetle-out ELPD (development check).

    python -m beetle_light_pollution.run_condition_offsets --out DIR

(run from ``notebooks/``). Saves the fit and a JSON summary in ``DIR``.
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import arviz as az
import bambi as bmb
import numpy as np

from unwrap.circular import circular_summary
from unwrap.inference import compare_group_loo

from . import condition_offsets as co
from . import data, fit, models, posthoc


def hdi(x, prob=0.90):
    x = np.sort(np.asarray(x).ravel())
    m = int(np.floor(prob * x.size))
    i = int(np.argmin(x[m:] - x[:x.size - m]))
    return [float(x[i]), float(x[i + m])]


def summ(x):
    return {"mean": float(np.mean(x)), "hdi90": hdi(x)}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=fit.SEED)
    ap.add_argument("--n-nodes", type=int, default=48)
    ap.add_argument("--offset-kappa-lognormal", nargs=2, type=float, metavar=("LOG_MEDIAN", "SIGMA"),
                    help="LogNormal(mu, sigma) prior for both offset concentrations "
                         "(default: the treatment model's log 30, 0.5)")
    ap.add_argument("--backend", default=None, help="jax (GPU) or numpy; default jax when installed")
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    df = data.load_beetle_model_table()
    nc_path = out / "beetles_condition_offsets_fit.nc"
    if nc_path.exists():
        idata_new = az.from_netcdf(nc_path)
    else:
        prior = None
        if a.offset_kappa_lognormal:
            mu_log, sigma_log = a.offset_kappa_lognormal
            prior = bmb.Prior("LogNormal", mu=mu_log, sigma=sigma_log)
        model = co.condition_offsets_model(df, offset_kappa_prior=prior)
        idata_new = model.fit(**fit.TREATMENT_SAMPLER, random_seed=a.seed, progressbar=False)
        idata_new.to_netcdf(nc_path)

    # Gates (the notebook's: R-hat <= 1.01, ESS >= 400, no divergences),
    # direction terms on the circle.
    var_names = ["Intercept", "Light", "off|Individual", "on|Individual", co.KAPPA_OFF,
                 co.KAPPA_ON, "kappa_Intercept", "kappa_Light", "kappa_1|Individual_sigma",
                 "kappa_Light|Individual_sigma"]
    summary = circular_summary(idata_new, var_names=var_names,
                               circ_var_names=["Intercept", "Light", "off|Individual",
                                               "on|Individual"])
    print(summary.to_string())
    div = int(idata_new.sample_stats["diverging"].sum())
    gates = {"divergences": div, "max_rhat": float(summary["r_hat"].max()),
             "min_ess_bulk": float(summary["ess_bulk"].min()),
             "min_ess_tail": float(summary["ess_tail"].min()),
             "worst_rhat": str(summary["r_hat"].idxmax()),
             "worst_ess": str(summary["ess_bulk"].idxmin())}
    print("gates", gates)

    # Panel d for a new beetle.
    agree = co.between_agreement(idata_new)
    k_off = idata_new.posterior[co.KAPPA_OFF].values.ravel()
    k_on = idata_new.posterior[co.KAPPA_ON].values.ravel()
    panel_d = {"A_off": summ(agree[0]), "A_on": summ(agree[1]),
               "A_on_minus_off": summ(agree[1] - agree[0]),
               "P(A_on > A_off)": float(np.mean(agree[1] > agree[0])),
               "kappa_off": summ(k_off), "kappa_on": summ(k_on),
               "kappa_on_minus_off": summ(k_on - k_off),
               "log_kappa_ratio": summ(np.log(k_on / k_off))}
    print("panel d", json.dumps(panel_d, indent=1))

    # LOIO. Check the integral against the library on the baseline model,
    # then compare the per-condition model with the treatment model.
    idata_base = fit.load_or_fit_baseline(models.baseline_model(df))
    idata_treat = fit.load_or_fit_treatment(models.treatment_model(df))
    t0 = time.time()
    lib_base = posthoc.loio_baseline(idata_base, df)
    print(f"baseline LOIO (library) {time.time() - t0:.0f} s", flush=True)
    ll, labels = co.baseline_group_ll(idata_base, df, n_nodes=a.n_nodes, backend=a.backend)
    ours_base = posthoc._group_loo(idata_base, ll, labels)
    check = {"library_baseline_elpd": float(np.sum(lib_base.elpd_i)),
             "ours_baseline_elpd": float(np.sum(ours_base.elpd_i))}
    print("integral check", check)

    ll, labels = co.condition_offsets_group_ll(idata_new, df, n_nodes=a.n_nodes, backend=a.backend)
    res_new = posthoc._group_loo(idata_new, ll, labels)
    ll20, _ = co.condition_offsets_group_ll(idata_new, df, n_nodes=a.n_nodes + 16, backend=a.backend)
    nodes_check = float(np.max(np.abs(ll20 - ll)))
    print(f"per-condition LOIO {time.time() - t0:.0f} s", flush=True)
    res_treat = posthoc.loio_light(idata_treat, df, backend=a.backend)
    print(f"treatment LOIO {time.time() - t0:.0f} s", flush=True)
    results = {"Per-condition direction offsets": res_new,
               "Treatment (current)": res_treat,
               "No treatment (baseline)": lib_base}
    table = compare_group_loo(results)
    print(table.to_string())
    per_beetle = posthoc.loio_by_beetle({"Per-condition": res_new, "Current": res_treat})
    print(per_beetle.to_string())

    report = {"seed": a.seed, "offset_kappa_lognormal": a.offset_kappa_lognormal, "sampler": fit.TREATMENT_SAMPLER, "gates": gates,
              "panel_d": panel_d, "integral_check": check,
              "max_abs_ll_change_nodes": nodes_check,
              "loio_table": json.loads(table.to_json(orient="index")),
              "pareto_k_max": {k: float(np.max(v.pareto_k)) for k, v in results.items()}}
    (out / "report.json").write_text(json.dumps(report, indent=1, default=str))
    summary.to_csv(out / "summary.csv")
    per_beetle.to_csv(out / "loio_by_beetle.csv", index=False)
    print("wrote", out)


if __name__ == "__main__":
    main()
