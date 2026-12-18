"""Score one bat from an exact refit without it (run fit.py --drop-tag first).

    python exact.py --out OUT_DIR --coding full --tag TAG [--thin 4] [--K 9]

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
import vmu_marginal as vm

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
tb = np.array([d["treat_idx"][sel][0]])
post = xr.open_dataset(args.out / f"post_{args.coding}_drop_{args.tag}.nc")
m, e, l, kb, sa, sc = common.population_predictors(post, tb, d["n_treat"], thin=args.thin)
Y, M, _ = vm.pad_groups(y, np.zeros(y.size))
ll, g, _ = vm.marginal_ll(Y, M, m, e, l, kb, sa, sc, n_t=args.n_t, float32=args.float32,
                          pair_chunk=64)
exact = float(logsumexp(ll[:, 0]) - np.log(ll.shape[0]))
psis = pd.read_csv(args.out / f"loio_{args.coding}.csv").astype({"tag": str})
row = psis[psis["tag"] == str(args.tag)].iloc[0]
print(f"{args.coding} bat {args.tag}: exact {exact:.3f}, PSIS {row['elpd']:.3f} (k {row['pareto_k']:.2f})")
f = args.out / "exact.csv"
pd.DataFrame([{"coding": args.coding, "tag": args.tag, "exact": exact, "psis": row["elpd"],
               "pareto_k": row["pareto_k"]}]).to_csv(f, mode="a", header=not f.exists(), index=False)
