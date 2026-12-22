"""Fit (or load) one vMU treatment coding and save its latent draws.

    python fit.py --coding full|pooled|null --out OUT_DIR [--cache-dir DIR]

``full`` loads the published snapshot ``bats_vmu_h2`` from the unwrap-data
fit cache (checked against the current step table; no refit). ``pooled`` and
``null`` are fitted with the notebook's sampler settings (PyMC NUTS, 4
chains, tune 2000, draws 4000, target_accept 0.9, seed 123). The gate
(0 divergences, R-hat <= 1.01, bulk and tail ESS >= 400 on every latent
parameter, circular R-hat/ESS for the angles) is printed and written to
OUT_DIR/gate_<coding>.json; a failing gate exits non-zero.
"""
import argparse
import json
import time
from pathlib import Path

import numpy as np

import common

ap = argparse.ArgumentParser()
ap.add_argument("--coding", choices=common.CODINGS, required=True)
ap.add_argument("--out", type=Path, required=True)
ap.add_argument("--cache-dir", type=Path, default=None,
                help="unwrap-data fit_cache/ (needed for --coding full)")
ap.add_argument("--drop-tag", default=None,
                help="exact LOIO: leave this bat out of the fit")
ap.add_argument("--seed", type=int, default=123)
ap.add_argument("--tag-kappa-prior", type=float, nargs=2, metavar=("MEDIAN", "SD"),
                default=common.MU_TAG_KAPPA_PRIOR,
                help="prior of mu_tag_kappa, to test the sensitivity to it")
args = ap.parse_args()
args.out.mkdir(parents=True, exist_ok=True)

df = common.build_step_table()
print("steps", len(df), "bats", df["tag"].nunique())
assert len(df) == 13573 and df["tag"].nunique() == 67, "step table differs from the notebook's"

name = args.coding if args.drop_tag is None else f"{args.coding}_drop_{args.drop_tag}"
same_prior = tuple(args.tag_kappa_prior) == tuple(common.MU_TAG_KAPPA_PRIOR)
t0 = time.time()
if args.coding == "full" and args.drop_tag is None and same_prior:
    from unwrap import fit_cache
    fd = common.fit_data_frame(df)
    snap = fit_cache.load_snapshot(
        "bats_vmu_h2", directory=args.cache_dir,
        expect={"model": "vmu_mixture_full", "seed": 123, "tune": 2000, "draws": 4000,
                "target_accept": 0.9, **common.MU_TAG_KAPPA_META},
        data_sha256=fit_cache.data_fingerprint(fd), data=fd)
    post = snap["posterior"].to_dataset()
    stats = snap["sample_stats"].to_dataset()
else:
    import pymc as pm
    if args.drop_tag is not None:
        keep = df["tag"].astype(str) != str(args.drop_tag)
        assert (~keep).sum() > 0, f"no bat {args.drop_tag}"
        df = df[keep].copy()
    d = common.design(df, args.coding)
    model = common.build_vmu(d["y"], d["tag_idx"], d["treat_idx"], d["n_treat"],
                             by_treatment=args.coding == "agreement",
                             tag_kappa_prior=args.tag_kappa_prior)
    with model:
        idata = pm.sample(tune=2000, draws=4000, target_accept=0.9, random_seed=args.seed,
                          progressbar=False)
    post = idata.posterior.to_dataset() if hasattr(idata.posterior, "to_dataset") else idata.posterior
    stats = idata.sample_stats.to_dataset() if hasattr(idata.sample_stats, "to_dataset") else idata.sample_stats
print(f"fit/load {time.time() - t0:.0f} s")

latents = [v for v in common.LATENTS + ["mu_tag", "eta_kappa_tag", "logit_p_tag"] if v in post]
post[latents].to_netcdf(args.out / f"post_{name}.nc")

# gate
from unwrap.circular import circular_summary
import arviz as az
angles = [v for v in ("mu0", "mu_treat", "mu_tag") if v in latents]
summ = circular_summary(az.from_dict({"posterior": {v: post[v].values for v in latents}}),
                        var_names=latents, circ_var_names=angles)
div = int(np.asarray(stats["diverging"]).sum())
worst = {"max_rhat": float(summ["r_hat"].max()), "min_ess_bulk": float(summ["ess_bulk"].min()),
         "min_ess_tail": float(summ["ess_tail"].min()), "divergences": div,
         "worst_rhat_param": str(summ["r_hat"].idxmax()),
         "worst_ess_param": str(summ["ess_bulk"].idxmin()),
         "seconds": round(time.time() - t0)}
worst["mu_tag_kappa_prior"] = list(args.tag_kappa_prior)
worst["mu_tag_kappa"] = summ[summ.index.str.startswith("mu_tag_kappa")].iloc[:, :4].astype(float).to_dict("index")
worst["ok"] = bool(div == 0 and worst["max_rhat"] <= 1.01 and worst["min_ess_bulk"] >= 400
                   and worst["min_ess_tail"] >= 400)
print(json.dumps(worst, indent=1))
(args.out / f"gate_{name}.json").write_text(json.dumps(worst, indent=1))
if not worst["ok"]:
    raise SystemExit(f"GATE FAILED for {name}")
