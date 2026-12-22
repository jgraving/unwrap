#!/usr/bin/env python3
"""Write the table behind panels f and g of the locust figure.

Collects the leave-one-individual-out results of the five full-model fits
(every individual has its own mean direction) into
``notebooks/assets/locust_density_order/own_direction.json``: each model's
ELPD, its paired difference from the best model, its largest Pareto k and its
between-individual SD, each individual's held-out scores, and the predictor
means that the models subtract. Nothing is fitted or scored here.

    python notebooks/locust_marching/figure_own_direction.py --results <dir>

``<dir>`` holds the results of the fits: ``scores.csv`` (one row per held-out
individual), ``summary.json`` and ``terms.json``.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

OUT = (Path(__file__).resolve().parents[2]
       / "notebooks/assets/locust_density_order/own_direction.json")
BEST = "Density × Order"
#: Largest accepted gap between a model's total and the sum of its scores.
TOLERANCE = 0.01


def build(results):
    """The table, best model first."""
    results = Path(results)
    scores = pd.read_csv(results / "scores.csv").sort_values("animal_id")
    summary = json.loads((results / "summary.json").read_text(encoding="utf-8"))
    centres = json.loads((results / "terms.json").read_text(encoding="utf-8"))[BEST]
    models = summary["models"]
    names = sorted(models, key=lambda name: -models[name]["elpd"])
    if names[0] != BEST:
        raise ValueError(f"The best model is now {names[0]}; panels h and i draw {BEST}")
    rows = []
    for name in names:
        elpd = scores[f"elpd_{name}"].to_numpy()
        if not np.isfinite(elpd).all() or abs(elpd.sum() - models[name]["elpd"]) > TOLERANCE:
            raise ValueError(f"{name}: the scores do not add up to the model's ELPD")
        difference = elpd - scores[f"elpd_{BEST}"].to_numpy()
        k = scores[f"k_{name}"].to_numpy()
        mean, low, high = models[name]["summary"]["sigma"]
        gate = models[name]["gate"]
        rows.append({"name": name, "has_order": "Order" in name, "elpd": float(elpd.sum()),
                     "delta": float(difference.sum()),
                     "se": float(difference.std(ddof=1) * len(difference) ** .5),
                     "pareto_k_max": float(k.max()), "n_k_over_0_7": int((k > .7).sum()),
                     "sigma": {"mean": mean, "low": low, "high": high},
                     "divergences": gate["divergences"], "max_rhat": gate["max_rhat"],
                     "min_ess_bulk": gate["min_ess_bulk"], "min_ess_tail": gate["min_ess_tail"]})
    return {
        "basis": "PSIS leave-one-individual-out of the full model, in which every individual has "
                 "its own mean direction: the log predictive density of all headings of each "
                 "held-out individual, with its mean direction and concentration offset "
                 "integrated out. se is the standard error of the paired difference.",
        "recompute": "notebooks/locust_marching/figure_own_direction.py",
        "sources_sha256": {name: hashlib.sha256((results / name).read_bytes()).hexdigest()
                           for name in ("scores.csv", "summary.json", "terms.json")},
        "sampler": {**summary["sampler"], "seed": summary["seed"]},
        "centres": centres, "models": rows,
        "animal_id": [int(i) for i in scores["animal_id"]],
        "scores": {name: [round(float(v), 6) for v in scores[f"elpd_{name}"]] for name in names}}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=OUT)
    args = parser.parse_args(argv)
    table = build(args.results)
    args.output.write_text(json.dumps(table, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    for row in table["models"]:
        print(f"{row['name']:16s} {row['elpd']:10.2f} {row['delta']:7.1f} ± {row['se']:4.1f}  "
              f"k {row['pareto_k_max']:.2f}  R-hat {row['max_rhat']:.4f}  ESS "
              f"{row['min_ess_bulk']:.0f}/{row['min_ess_tail']:.0f}  divergences {row['divergences']}")


if __name__ == "__main__":
    main()
