"""Do the results change when the locusts' mean directions are integrated out?

Answer: no. For all five predictor sets, the estimates (within 0.07 posterior
SDs) and the leave-one-individual-out scores are the same as when every mean
direction is sampled. The integrated fits have no divergences and give 23 to 41
times as many effective samples for the same number of gradient evaluations.

``models.direction_agreement_model`` can sample a mean direction for every locust or
integrate the directions out of the likelihood, which gives the same posterior
for the other parameters. This script takes the integrated version for the five
predictor sets of ``models.MODELS`` and compares it with the sampled one: the
sampling gates, how efficiently each version samples, the population
parameters and the leave-one-individual-out scores.

It reads the ten pinned fits and never samples. The scores integrate over every
locust's concentration, so run it on a compute machine::

    python notebooks/locust_marching/checks/integrated_directions.py
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import numpy as np

from unwrap import fit_cache
from unwrap.diagnostics import circular_summary

from locust_marching import fit, models, posthoc

RESULTS = Path(__file__).parent / "results" / "integrated_directions.json"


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


def compare(df=None):
    df = fit.load_steps() if df is None else df
    out = {"fits_revision": fit.PIN_REVISION, "settings": {
        "sampled": fit.sampler_settings(fit.direction_agreement_name("", False)),
        "integrated": fit.sampler_settings(fit.direction_agreement_name("", True)), "seed": fit.SEED},
        "fits": {}, "comparisons": {}}
    fits = {"sampled": {}, "integrated": {}}
    for label, rhs in models.MODELS:
        for version in fits:
            name = fit.direction_agreement_name(rhs, version == "integrated")
            idata = fit.load_pinned(name, meta=fit.step_meta(name), data=df[fit.FIT_COLUMNS])
            fits[version][label] = idata
            out["fits"][name] = {"model": label, "version": version, **sampling(idata)}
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
    parser.add_argument("--data-root", help="unwrap-data checkout")
    parser.add_argument("--output", type=Path, default=RESULTS)
    args = parser.parse_args(argv)
    if fit_cache.enabled():
        raise SystemExit("unset UNWRAP_PY_FIT_CACHE: this reads the pinned fits")
    out = compare(fit.load_steps(args.data_root))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
