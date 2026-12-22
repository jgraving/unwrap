#!/usr/bin/env python3
"""Write each individual's held-out score under the five candidate models.

Panel f shows the sum over individuals of these scores. This repeats its
comparison (``fit.fit_candidates`` with the pinned fits, then
``posthoc.loio_comparison``), keeps the terms of each sum, and checks that
they add up to the totals in ``psis_loio_selection.json`` before writing
``notebooks/assets/locust_density_order/psis_loio_individuals.json``.
Nothing is sampled, but the scoring needs the notebook environment and the
raw tracks, and takes a few minutes.
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "notebooks"))

ASSETS = ROOT / "notebooks/assets/locust_density_order"
SELECTION = ASSETS / "psis_loio_selection.json"
OUT = ASSETS / "psis_loio_individuals.json"
#: Largest accepted difference from panel f's totals, which are printed to
#: four decimals (nats).
TOLERANCE = 0.01


def individual_rows(results, df):
    """One row per individual: its treatment, number of headings, and the
    held-out score (``elpd``) and Pareto k under each model."""
    ids = df["animal_id"].astype(str)
    animals = df.assign(animal_id=ids).groupby("animal_id").agg(
        order=("order", "first"), density=("density", "first"), headings=("y", "size"))
    groups = next(iter(results.values())).groups.astype(str)
    if len(groups) != len(animals) or set(groups) != set(animals.index):
        raise ValueError("The scored individuals differ from those in the data")
    for name, result in results.items():
        if not np.array_equal(result.groups.astype(str), groups):
            raise ValueError(f"{name} scores the individuals in another order")
    rows = []
    for i, animal in enumerate(groups):
        info = animals.loc[animal]
        rows.append({"animal_id": animal, "order": float(info["order"]),
                     "density": float(info["density"]), "headings": int(info["headings"]),
                     "elpd": {name: round(float(r.elpd_i[i]), 6) for name, r in results.items()},
                     "pareto_k": {name: round(float(r.pareto_k[i]), 4) for name, r in results.items()}})
    return rows


def check_totals(rows, selection, tolerance=TOLERANCE):
    """Raise unless each model's scores sum to its total in panel f."""
    for model in selection["models"]:
        total = sum(row["elpd"][model["name"]] for row in rows)
        if abs(total - model["elpd"]) > tolerance:
            raise ValueError(f"{model['name']}: the individual scores sum to {total:.4f}, "
                             f"panel f has {model['elpd']:.4f}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, help="Checkout of jgraving/unwrap-data")
    parser.add_argument("--output", type=Path, default=OUT)
    args = parser.parse_args(argv)
    from locust_marching import fit, posthoc

    df = fit.load_steps(args.data_root)
    fits, _ = fit.fit_candidates(df)
    _, results = posthoc.loio_comparison(fits, df)
    rows = individual_rows(results, df)
    check_totals(rows, json.loads(SELECTION.read_text()))
    obj = {"basis": ("Terms of panel f's PSIS leave-one-individual-out sums: the log "
                     "predictive density of all headings of each held-out individual, with "
                     "its concentration random intercept integrated out."),
           "selection_sha256": hashlib.sha256(SELECTION.read_bytes()).hexdigest(),
           "fits_sha256": {k: v for k, v in fit.PIN_SHA256.items() if k.endswith(".nc")},
           "recompute": "notebooks/locust_marching/figure_loio_individuals.py",
           "individuals": rows}
    args.output.write_text(json.dumps(obj, indent=1, ensure_ascii=False) + "\n")
    print(f"Wrote {args.output}: {len(rows)} individuals, totals match panel f")


if __name__ == "__main__":
    main()
