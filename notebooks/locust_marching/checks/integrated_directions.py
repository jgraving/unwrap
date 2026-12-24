"""Do the results change when the locusts' mean directions are integrated out?

Answer: no. For all five predictor sets, the estimates (within 0.07 posterior
SDs) and the leave-one-individual-out scores are the same as when every mean
direction is sampled. The integrated fits have no divergences and give 16 to 36
times as many effective samples for the same number of gradient evaluations.

``models.direction_agreement_model`` can sample a mean direction for every locust or
integrate the directions out of the likelihood, which gives the same posterior
for the other parameters. This script fits the integrated version for the five
predictor sets of ``models.MODELS`` and compares it with the pinned sampled
fits: the sampling gates, how efficiently each version samples, the
population parameters and the leave-one-individual-out scores.

``fit`` samples one predictor set, with the study's settings, into the fit
cache, or loads it from there. Density x order is
already pinned::

    UNWRAP_PY_FIT_CACHE=1 UNWRAP_PY_FIT_CACHE_DIR=DIR \\
        python notebooks/locust_marching/checks/integrated_directions.py fit "t_density + t_order"

``compare`` reads the pinned fits and the four fits in ``DIR`` and writes the
JSON. It never samples::

    python notebooks/locust_marching/checks/integrated_directions.py compare \\
        --fits DIR --output notebooks/locust_marching/checks/results/integrated_directions.json
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np

from unwrap import fit_cache
from unwrap.diagnostics import circular_summary

from locust_marching import fit, models, posthoc

#: Minutes from the start of a fit's job to its end, building and compiling
#: the model included, for the pinned fits. Two fits (eight chains) ran at a
#: time, so these are only roughly comparable.
PINNED_MINUTES = {
    "locust_density_own_direction_intercept": 48.9,
    "locust_density_own_direction_t_density": 45.7,
    "locust_density_own_direction_t_order": 47.4,
    "locust_density_own_direction_t_densitypt_order": 47.4,
    "locust_density_own_direction_t_densityxt_order": 46.5,
    "locust_density_own_direction_intercept_integrated": 3.4,
    "locust_density_own_direction_t_density_integrated": 6.0,
    "locust_density_own_direction_t_order_integrated": 6.5,
    "locust_density_own_direction_t_densitypt_order_integrated": 10.4,
    "locust_density_own_direction_t_densityxt_order_integrated": 9.8,
}


def _minutes_file(directory, name):
    return Path(directory) / f"{name}.minutes.json"


def fit_integrated(rhs):
    """Fit the integrated model with right-hand side ``rhs`` into the cache."""
    if not fit_cache.enabled():
        raise SystemExit("set UNWRAP_PY_FIT_CACHE=1 and UNWRAP_PY_FIT_CACHE_DIR")
    name = fit.direction_agreement_name(rhs, integrate=True)
    df = fit.load_steps()
    new = not (fit_cache.cache_dir() / f"{name}.nc").exists()
    start = time.time()
    idata = fit.load_or_fit_direction_agreement(
        models.direction_agreement_model(df, rhs, integrate=True), df, rhs, integrate=True)
    if new:
        _minutes_file(fit_cache.cache_dir(), name).write_text(
            json.dumps({"minutes": round((time.time() - start) / 60, 1)}) + "\n")
    print(name, posthoc.sampling_gates(idata))


def load(rhs, integrate, df, directory):
    """The pinned fit or, for the four that are not pinned, the one in ``directory``."""
    name = fit.direction_agreement_name(rhs, integrate)
    data, meta = df[fit.FIT_COLUMNS], fit.step_meta(name)
    if f"fit_cache/{name}.nc" in fit.PIN_SHA256:
        return name, fit.load_pinned(name, meta=meta, data=data), PINNED_MINUTES[name]
    idata = fit_cache.load_snapshot(name, expect=meta, directory=directory, data=data,
                                    data_sha256=fit_cache.data_fingerprint(data))
    saved = _minutes_file(directory, name)
    return name, idata, json.loads(saved.read_text())["minutes"] if saved.exists() else None


def sampling(idata):
    """Gates, gradient evaluations after tuning (leapfrog steps), and the ESS
    of the population parameters, also per gradient evaluation."""
    steps = np.asarray(idata.sample_stats["n_steps"].values, float)
    total = steps.sum()
    s = circular_summary(idata, circ_var_names=[v for v in ("mu",) if v in idata.posterior],
                         var_names=[v for v in idata.posterior.data_vars
                                    if "locust" not in idata.posterior[v].dims])
    ess = {p: {"ess_bulk": round(float(r["ess_bulk"]), 1),
               "ess_tail": round(float(r["ess_tail"]), 1),
               "r_hat": round(float(r["r_hat"]), 5),
               "ess_bulk_per_gradient": float(r["ess_bulk"] / total),
               "ess_tail_per_gradient": float(r["ess_tail"] / total)}
           for p, r in s.iterrows()}
    chains, draws = steps.shape
    return {"gate": posthoc.sampling_gates(idata), "chains": chains,
            "draws_per_chain": draws, "draws": chains * draws,
            "gradient_evaluations": int(total),
            "gradient_evaluations_per_draw": round(float(steps.mean()), 2),
            "divergences_per_chain": idata.sample_stats["diverging"].values.sum(1).tolist(),
            "population_parameters": ess,
            "min_population_ess_bulk": min(e["ess_bulk"] for e in ess.values()),
            "min_population_ess_bulk_per_1000_gradients":
                1000 * min(e["ess_bulk_per_gradient"] for e in ess.values()),
            "min_population_ess_tail_per_1000_gradients":
                1000 * min(e["ess_tail_per_gradient"] for e in ess.values())}


def compare(directory, df=None):
    df = fit.load_steps() if df is None else df
    out = {"fits_revision": fit.PIN_REVISION, "settings": {
        "sampled": fit.sampler_settings(fit.direction_agreement_name("", False)),
        "integrated": fit.sampler_settings(fit.direction_agreement_name("", True)), "seed": fit.SEED},
        "minutes": "job time with model building and compilation; two fits at a time",
        "fits": {}, "comparisons": {}}
    fits = {"sampled": {}, "integrated": {}}
    for label, rhs in models.MODELS:
        for version in fits:
            name, idata, minutes = load(rhs, version == "integrated", df, directory)
            fits[version][label] = idata
            out["fits"][name] = {"model": label, "version": version, "minutes": minutes,
                                 **sampling(idata)}
    tables, scores = {}, {}
    for version, f in fits.items():
        tables[version], scores[version] = posthoc.direction_agreement_comparison(f, df)
    for label, _ in models.MODELS:
        a, b = (scores[v][label] for v in ("sampled", "integrated"))
        assert (a.index == b.index).all()
        d = (b["elpd_i"] - a["elpd_i"]).to_numpy()
        t = posthoc.compare_versions(fits["sampled"][label], fits["integrated"][label], df)
        out["comparisons"][label] = {
            "parameters": {p: {"_".join(c for c in col if c): round(float(v), 4)
                               for col, v in r.items()} for p, r in t.iterrows()},
            "max_abs_difference_in_sd": round(float(t["difference"].abs().max()), 4),
            "max_direction_vector_difference": round(t.attrs["directions"], 4),
            "elpd_sampled": round(float(a["elpd_i"].sum()), 3),
            "elpd_integrated": round(float(b["elpd_i"].sum()), 3),
            "elpd_integrated_minus_sampled": round(float(d.sum()), 3),
            "se_difference": round(float(np.sqrt(len(d) * d.var(ddof=1))), 3),
            "max_pareto_k_sampled": round(float(a["pareto_k"].max()), 3),
            "max_pareto_k_integrated": round(float(b["pareto_k"].max()), 3)}
    out["ranking"] = {v: json.loads(t.round(3).to_json(orient="records"))
                      for v, t in tables.items()}
    return out


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("fit")
    p.add_argument("rhs", choices=[rhs for _, rhs in models.MODELS])
    p = sub.add_parser("compare")
    p.add_argument("--fits", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.command == "fit":
        fit_integrated(args.rhs)
        return 0
    if fit_cache.enabled():
        raise SystemExit("unset UNWRAP_PY_FIT_CACHE: compare reads the pinned fits")
    out = compare(args.fits)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
