"""Score one bat from an exact refit without it (run fit.py --drop-tag first).

    python exact.py --out OUT_DIR --coding full --tag TAG [--thin 4]

Prints the exact LOIO ELPD of the bat (log of the posterior-mean marginal
likelihood under the fit without it) next to its PSIS value from
loio_<coding>.csv, and appends a row to OUT_DIR/exact.csv.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.special import logsumexp

import common
from unwrap.loo import group_marginal_log_likelihood

ap = argparse.ArgumentParser()
ap.add_argument("--out", type=Path, required=True)
ap.add_argument("--coding", choices=common.CODINGS, required=True)
ap.add_argument("--tag", required=True)
ap.add_argument("--thin", type=int, default=4)
ap.add_argument("--n-t", type=int, default=61)
ap.add_argument("--float32", action="store_true")
args = ap.parse_args()

df = common.build_step_table()
d = common.design(df, args.coding)
sel = df["tag"].astype(str).to_numpy() == str(args.tag)
y = df["HeadingRadians"].to_numpy()[sel]
post = xr.open_dataset(args.out / f"post_{args.coding}_drop_{args.tag}.nc")
post = post.isel(draw=slice(None, None, args.thin))
ll, _ = group_marginal_log_likelihood(
    y, np.zeros(y.size), **common.group_integral_arguments(post, d["treat_idx"][sel], d["n_treat"]),
    n_t=args.n_t, float32=args.float32, backend="jax", pair_batch=64)
exact = float(logsumexp(ll[:, 0]) - np.log(ll.shape[0]))
psis = pd.read_csv(args.out / f"loio_{args.coding}.csv").astype({"tag": str})
row = psis[psis["tag"] == str(args.tag)].iloc[0]
print(f"{args.coding} bat {args.tag}: exact {exact:.3f}, PSIS {row['elpd']:.3f} (k {row['pareto_k']:.2f})")
f = args.out / "exact.csv"
pd.DataFrame([{"coding": args.coding, "tag": args.tag, "exact": exact, "psis": row["elpd"],
               "pareto_k": row["pareto_k"]}]).to_csv(f, mode="a", header=not f.exists(), index=False)
