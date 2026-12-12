#!/usr/bin/env python3
"""Write panel g's between-individual standard deviations from the cached fits.

Reads the five cached candidate fits of ``notebooks/locust_density_order/locust_density_order.ipynb``
(``fit_cache/locust_density_hier_*.nc`` in ``jgraving/unwrap-data``, the same
gated fits that panel f scores) and writes
``notebooks/assets/locust_density_order/individual_sd.json``: for each
specification, the posterior mean and 90% highest-density interval of the
standard deviation of the individual concentration intercepts
(``kappa_1|animal_id_sigma``, on the pre-softplus scale). Nothing is sampled.
"""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import xarray as xr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "notebooks"))
from locust_density_order import figures as figure

OUT = figure.ASSETS / "individual_sd.json"
VARIABLE = "kappa_1|animal_id_sigma"
#: Panel f's model names and the fit-cache stem of each specification.
FITS = {"Density × Order": "locust_density_hier_t_densityxt_order",
        "Order": "locust_density_hier_t_order",
        "Density + Order": "locust_density_hier_t_densitypt_order",
        "Intercept-only": "locust_density_hier_intercept",
        "Density": "locust_density_hier_t_density"}
REFERENCE = "Intercept-only"
PROBABILITY = .90


def summarize(data_root):
    cache = Path(data_root) / "fit_cache"
    draws, rows = {}, []
    for name, stem in FITS.items():
        path = cache / f"{stem}.nc"
        digest = figure.sha256(path)
        meta = json.loads((cache / f"{stem}.meta.json").read_text())
        if meta["sha256"] != digest:
            raise ValueError(f"{path.name} does not match its metadata checksum")
        with xr.open_dataset(path, group="posterior", engine="h5netcdf") as ds:
            sigma = ds[VARIABLE].transpose("chain", "draw").values
        with xr.open_dataset(path, group="sample_stats", engine="h5netcdf") as ds:
            divergences = int(ds["diverging"].sum())
        if divergences:
            raise ValueError(f"{path.name} has {divergences} divergences")
        if not np.isfinite(sigma).all() or (sigma <= 0).any():
            raise ValueError(f"{path.name} has invalid {VARIABLE} draws")
        draws[name] = sigma.ravel()
        low, high = figure.hdi(draws[name], PROBABILITY)
        rows.append({"name": name, "has_order": "Order" in name,
                     "mean": float(draws[name].mean()), "low": float(low), "high": float(high),
                     "chains": int(sigma.shape[0]), "draws_per_chain": int(sigma.shape[1]),
                     "divergences": divergences, "fit": f"fit_cache/{stem}.nc",
                     "fit_sha256": digest, "fit_settings": meta["extra"]})
    reference = float(np.mean(draws[REFERENCE]**2))
    for row in rows:
        # Share of the reference model's between-individual variance that
        # the specification's predictors account for (ratio of posterior
        # mean variances; the fits are separate, so no joint interval).
        row["variance_explained"] = float(1 - np.mean(draws[row["name"]]**2)/reference)
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, required=True,
                        help="Checkout of jgraving/unwrap-data")
    parser.add_argument("--output", type=Path, default=OUT)
    args = parser.parse_args(argv)
    revision = subprocess.run(["git", "rev-parse", "HEAD"], cwd=args.data_root,
                              capture_output=True, text=True).stdout.strip() or None
    obj = {"data_repository": "jgraving/unwrap-data", "data_revision": revision,
           "variable": VARIABLE,
           "basis": ("Standard deviation of the individual concentration random intercepts "
                     "(pre-softplus scale) in each of the five gated Bambi fits of the "
                     "step-level hierarchical model that panel f scores (444 individuals, "
                     "23,740 headings; one treatment per individual). mean is the posterior "
                     "mean; low and high bound the 90% highest-density interval. "
                     "variance_explained is 1 - E[sigma^2] / E[sigma^2 of Intercept-only]."),
           "hdi_probability": PROBABILITY, "reference": REFERENCE,
           "recompute": "locust_density_order.fit.fit_candidates (seed 123)",
           "models": summarize(args.data_root)}
    args.output.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + "\n")
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
