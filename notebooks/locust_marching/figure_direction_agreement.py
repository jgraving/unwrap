#!/usr/bin/env python3
"""Write the scores drawn in panels f and g of the locust figure.

Collects the leave-one-individual-out results of the five full-model fits
(every individual has its own mean direction) into
``notebooks/assets/locust_density_order/direction_agreement.json``: each model's
ELPD, its paired difference from the best model, its largest Pareto k and its
between-individual SD, each individual's held-out scores, and the predictor
means that the models subtract. Nothing is fitted or scored here.

    python notebooks/locust_marching/figure_direction_agreement.py --fits-root <dir>

``<dir>`` is a checkout of unwrap-fits at ``fit.PIN_REVISION``, or an empty
directory: missing files are downloaded. The scores are its
``loio/locust_density/<fit name>.csv`` (one row per held-out individual, from
``posthoc.direction_agreement_group_loo``), checked against :data:`SCORES_SHA256`.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from locust_marching import fit, models, posthoc  # noqa: E402
from unwrap import pinned  # noqa: E402
from unwrap.intervals import linear_hdi_mean  # noqa: E402

OUT = (Path(__file__).resolve().parents[2]
       / "notebooks/assets/locust_density_order/direction_agreement.json")
BEST = "Density × Order"
#: The held-out scores in unwrap-fits, by fit name.
SCORES_SHA256 = {
    "locust_density_own_direction_t_densityxt_order_integrated":
        "fcb351e10a65cf748c98b25e7d49f2b02e06762d609af46f2720209ea5d96750",
    "locust_density_own_direction_t_densitypt_order_integrated":
        "c75599b3f7bf9917b7da9e005506502852089a486ca83f3ce3ce65b2b7a74c7e",
    "locust_density_own_direction_t_order_integrated":
        "661347bca2643029ad6f7777eb04843816d170fb84bf1c48ff50bcc0b1104314",
    "locust_density_own_direction_t_density_integrated":
        "74b3d3d6649395efabb356eb46b13f4e875109b2fcf365f26fc1e046d0b05bd8",
    "locust_density_own_direction_intercept_integrated":
        "a4a558133c671dd7c0bc6d9a96b5395f8f028c5dc56f26fcba52378f6d354140",
    "locust_density_individual_direction":
        "6bbcd2692f36a8564f62a1aa7d1d8fdcb257d2200742d89e32d0cb1b01d69341",
    "locust_density_individual_direction_by_order":
        "980ffb5daeaa83a1da1943b5543b7a2f88e93e165c706e8bd02b4d76a3e8c5c5",
}


def scores(root, name):
    """The held-out scores of the fit ``name``, sorted by individual."""
    path = f"loio/locust_density/{name}.csv"
    pinned.fetch(Path(root), {path: SCORES_SHA256[name]}, fit.PIN_REVISION,
                 repo=pinned.FITS_REPO, download=True)
    table = pd.read_csv(Path(root) / path).sort_values("animal_id", ignore_index=True)
    if not np.isfinite(table["elpd_i"]).all():
        raise ValueError(f"{name}: invalid scores")
    return table


def build(root, df):
    """The table, best model first. ``df`` is the step table."""
    results = {}
    for name, rhs in models.MODELS:
        key = fit.direction_agreement_name(rhs)
        idata = fit.load_pinned(key, meta=fit.step_meta(key), data=df[fit.FIT_COLUMNS], root=root)
        gate = posthoc.sampling_gates(idata)
        sigma = linear_hdi_mean(idata.posterior["sigma"].values.ravel(), .9)
        results[name] = scores(root, key), gate, [float(v) for v in sigma]
    names = sorted(results, key=lambda name: -results[name][0]["elpd_i"].sum())
    if names[0] != BEST:
        raise ValueError(f"The best model is now {names[0]}; panels h and i draw {BEST}")
    best = results[BEST][0]
    rows = []
    for name in names:
        table, gate, (mean, low, high) = results[name]
        if list(table["animal_id"]) != list(best["animal_id"]):
            raise ValueError("The models were scored on different individuals")
        difference = (table["elpd_i"] - best["elpd_i"]).to_numpy()
        k = table["pareto_k"].to_numpy()
        rows.append({"name": name, "has_order": "Order" in name,
                     "elpd": float(table["elpd_i"].sum()), "delta": float(difference.sum()),
                     "se": float(difference.std(ddof=1) * len(difference) ** .5),
                     "pareto_k_max": float(k.max()), "n_k_over_0_7": int((k > .7).sum()),
                     "sigma": {"mean": mean, "low": low, "high": high},
                     "divergences": gate["divergences"], "max_rhat": gate["max_rhat"],
                     "min_ess_bulk": gate["min_ess_bulk"], "min_ess_tail": gate["min_ess_tail"]})
    product = df["t_density"] * df["t_order"]
    sampler = fit.step_meta(fit.direction_agreement_name("t_density * t_order"))
    return {
        "basis": "PSIS leave-one-individual-out of the full model, in which every individual has "
                 "its own mean direction: the log predictive density of all headings of each "
                 "held-out individual, with its mean direction and concentration offset "
                 "integrated out. se is the standard error of the paired difference.",
        "recompute": "notebooks/locust_marching/figure_direction_agreement.py",
        "fits_revision": fit.PIN_REVISION,
        "sampler": {k: sampler[k] for k in (*fit.SAMPLER, "seed")},
        "kappa_priors": sampler["kappa_priors"], "agreement_priors": sampler["agreement_priors"],
        "centres": {"t_density": float(df["t_density"].mean()),
                    "t_order": float(df["t_order"].mean()),
                    "t_density:t_order": float(product.mean())},
        "models": rows,
        "animal_id": [int(i) for i in best["animal_id"]],
        "scores": {name: [round(float(v), 6) for v in results[name][0]["elpd_i"]]
                   for name in names}}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--fits-root", type=Path, required=True)
    parser.add_argument("--data-root", help="an unwrap-data checkout")
    parser.add_argument("--output", type=Path, default=OUT)
    args = parser.parse_args(argv)
    table = build(args.fits_root, fit.load_steps(args.data_root))
    args.output.write_text(json.dumps(table, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    for row in table["models"]:
        print(f"{row['name']:16s} {row['elpd']:10.2f} {row['delta']:7.1f} ± {row['se']:4.1f}  "
              f"k {row['pareto_k_max']:.2f}  R-hat {row['max_rhat']:.4f}  ESS "
              f"{row['min_ess_bulk']:.0f}/{row['min_ess_tail']:.0f}  divergences {row['divergences']}")


if __name__ == "__main__":
    main()
