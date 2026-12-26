"""PSIS leave-one-bat-out for the vMU treatment codings.

    python loio.py --out OUT_DIR [--codings full pooled null] [--thin 4] [--float32]
    python loio.py --out OUT_DIR --check     # check the integral only

Reads OUT_DIR/post_<coding>.nc (from fit.py). ``unwrap.loo.loo_group_marginal``
integrates each bat's three offsets (direction, concentration and weight) over
their population distributions and scores the resulting (S, 67) log-likelihoods
by PSIS. Writes OUT_DIR/loio_<coding>.csv (per bat: elpd, pareto k, n steps,
treatment) and OUT_DIR/loio_summary.json.
"""
import argparse
import json
import time
from pathlib import Path

import arviz as az
import numpy as np
import pandas as pd
import xarray as xr

import common
from unwrap.loo import elpd_diff_from_pointwise, group_marginal_log_likelihood, loo_group_marginal

ap = argparse.ArgumentParser()
ap.add_argument("--out", type=Path, required=True)
ap.add_argument("--codings", nargs="+", default=list(common.CODINGS))
ap.add_argument("--thin", type=int, default=4)
ap.add_argument("--n-t", type=int, default=61,
                help="nodes per axis over the concentration and weight offsets")
ap.add_argument("--float32", action="store_true")
ap.add_argument("--pair-batch", type=int, default=64)
ap.add_argument("--check", action="store_true")
args = ap.parse_args()

df = common.build_step_table()
y, tags = df["HeadingRadians"].to_numpy(), df["tag"].astype(str).to_numpy()
individuals = pd.DataFrame({"tag": tags, "treatment": common.design(df, "full")["full_idx"]}).groupby("tag")
n_steps, treatment = individuals.size(), individuals["treatment"].first()
print("bats", len(n_steps), "steps per bat: median", int(n_steps.median()), "max", n_steps.max())


def inputs(coding, thin):
    """The thinned posterior of one coding, and the arguments of its integral."""
    post = xr.open_dataset(args.out / f"post_{coding}.nc").isel(draw=slice(None, None, thin))
    d = common.design(df, coding)
    return post, common.group_integral_arguments(post, d["treat_idx"], d["n_treat"])


OPTIONS = dict(backend="jax", pair_batch=args.pair_batch)

if args.check:
    # 64 draws of the full model, every bat: more nodes, and single precision.
    _, arguments = inputs("full", 250)
    settings = {"n61": dict(n_t=61), "n81": dict(n_t=81), "n101": dict(n_t=101),
                "f32": dict(n_t=args.n_t, float32=True)}
    ll = {}
    for name, setting in settings.items():
        t = time.time()
        ll[name], labels = group_marginal_log_likelihood(y, tags, **arguments, **setting, **OPTIONS)
        print(f"{name}: {time.time() - t:.0f} s", flush=True)
    for name in ("n61", "n81", "f32"):
        d = ll[name] - ll["n101"]
        print(f"{name} - n101: max per-draw {np.abs(d).max():.2e}, "
              f"max per-bat mean {np.abs(d.mean(0)).max():.2e}, bat {labels[np.abs(d).max(0).argmax()]}")
    raise SystemExit

summary, elpd = {}, {}
for coding in args.codings:
    t = time.time()
    post, arguments = inputs(coding, args.thin)
    loo = loo_group_marginal(az.from_dict({"posterior": {"mu0": post["mu0"].values}}), tags, y=y,
                             **arguments, n_t=args.n_t, float32=args.float32, **OPTIONS)
    if not np.all(np.isfinite(loo.log_lik)):
        raise SystemExit(f"{coding}: non-finite marginal log-likelihood")
    elpd[coding] = loo.elpd_i
    pd.DataFrame({"tag": loo.groups, "treatment": treatment[loo.groups].to_numpy(),
                  "n_steps": n_steps[loo.groups].to_numpy(), "elpd": loo.elpd_i,
                  "pareto_k": loo.pareto_k}).to_csv(args.out / f"loio_{coding}.csv", index=False)
    np.save(args.out / f"ll_{coding}.npy", loo.log_lik.values.reshape(-1, len(loo.groups)))
    summary[coding] = {
        "elpd": loo.elpd, "se": loo.se, "max_k": float(loo.pareto_k.max()),
        "n_k_gt_0.7": int(loo.needs_refit.size), "tags_k_gt_0.7": loo.needs_refit.tolist(),
        "draws": loo.log_lik.sizes["chain"] * loo.log_lik.sizes["draw"], "n_t": args.n_t,
        "float32": args.float32, "seconds": round(time.time() - t),
    }
    print(coding, json.dumps(summary[coding]), flush=True)

best = max(summary, key=lambda c: summary[c]["elpd"])
for coding in summary:
    difference, se = elpd_diff_from_pointwise(elpd[coding], elpd[best])
    summary[coding].update(delta_vs_best=float(difference), se_delta=float(se))
(args.out / "loio_summary.json").write_text(json.dumps(summary, indent=1))
print(json.dumps(summary, indent=1))
