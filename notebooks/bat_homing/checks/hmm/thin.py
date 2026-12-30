"""Copy the HMM fits with fewer draws, small enough for unwrap-fits.

    python thin.py --fits fits --out fits_thinned

Keeps the same number of evenly spaced draws of every chain, in the layout of ``fit.py``, so
``compare.py``, ``states.py`` and ``group_loo.py`` run on the copies. ``source.json`` holds
the number of draws and the SHA-256 of each complete fit.
"""
import argparse
import hashlib
import json
from pathlib import Path

import xarray as xr

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--fits", type=Path, required=True)
parser.add_argument("--out", type=Path, required=True)
parser.add_argument("--names", nargs="+", default=["hmm_full", "hmm_pooled", "hmm_null"])
parser.add_argument("--draws", type=int, default=1000, help="draws to keep of each chain")
args = parser.parse_args()
args.out.mkdir(parents=True, exist_ok=True)
source = {}
for name in args.names:
    path = args.fits / f"{name}.nc"
    posterior = xr.open_dataset(path, group="posterior")
    n_draws, n_chains = posterior.sizes["draw"], posterior.sizes["chain"]
    if n_draws % args.draws:
        raise SystemExit(f"{name}: {n_draws} draws per chain is not a multiple of {args.draws}")
    kept = posterior.isel(draw=slice(None, None, n_draws // args.draws)).astype("float32")
    kept.to_netcdf(args.out / f"{name}.nc", group="posterior",
                   encoding={v: {"zlib": True, "complevel": 6} for v in kept.data_vars})
    source[name] = {"chains": n_chains, "draws_per_chain": n_draws, "kept_per_chain": kept.sizes["draw"],
                    "bytes": path.stat().st_size, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
(args.out / "source.json").write_text(json.dumps(source, indent=1) + "\n")
print(json.dumps(source, indent=1))
