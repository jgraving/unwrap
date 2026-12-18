"""PSIS leave-one-bat-out for the vMU treatment codings.

    python loio.py --out OUT_DIR [--codings full pooled null] [--thin 4] [--K 9]
    python loio.py --out OUT_DIR --check     # quadrature checks only

Reads OUT_DIR/post_<coding>.nc (from fit.py). Each bat's three offsets
(direction, concentration, weight) are integrated over their population
distributions with 3-D adaptive Gauss-Hermite (vmu_marginal.py), giving an
(S, 67) log-likelihood matrix scored by PSIS. Writes
OUT_DIR/loio_<coding>.csv (per bat: elpd, pareto k, n steps, treatment) and
OUT_DIR/loio_summary.json.
"""
import argparse
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
import arviz as az

import common
import vmu_marginal as vm
from unwrap.inference import loo_pointwise

ap = argparse.ArgumentParser()
ap.add_argument("--out", type=Path, required=True)
ap.add_argument("--codings", nargs="+", default=list(common.CODINGS))
ap.add_argument("--thin", type=int, default=4)
ap.add_argument("--K", type=int, default=9)
ap.add_argument("--pair-chunk", type=int, default=512)
ap.add_argument("--check", action="store_true")
args = ap.parse_args()

df = common.build_step_table()
Y, M, labels = vm.pad_groups(df["HeadingRadians"].to_numpy(), df["tag"].astype(str).to_numpy())
tags = df["tag"].astype(str).to_numpy()
n_steps = M.sum(1).astype(int)
print("bats", len(labels), "steps per bat: median", int(np.median(n_steps)), "max", n_steps.max())


def bat_treatment(coding):
    d = common.design(df, coding)
    first = {t: i for i, t in reversed(list(enumerate(tags)))}
    return (np.array([d["treat_idx"][first[g]] for g in labels]),
            np.array([d["full_idx"][first[g]] for g in labels]), d["n_treat"])


def inputs(coding, thin):
    post = xr.open_dataset(args.out / f"post_{coding}.nc")
    tb, _, nt = bat_treatment(coding)
    nc = post.sizes["chain"]
    return common.population_predictors(post, tb, nt, thin=thin), nc


if args.check:
    # 1) nodes per dimension on every bat, 64 draws of the full model;
    # 2) dense trapezoid reference on the 3 bats with the most steps, 2 draws.
    (m, e, l, kb, sa, sc), _ = inputs("full", 250)
    S = min(64, m.shape[0])
    res = {}
    for K in (7, 9, 11):
        t = time.time()
        ll, g, _ = vm.marginal_ll(Y, M, m[:S], e[:S], l[:S], kb[:S], sa[:S], sc[:S], K=K,
                                  pair_chunk=args.pair_chunk)
        res[K] = ll
        print(f"K={K}: {time.time() - t:.0f} s, max |grad| at mode {g.max():.1e}", flush=True)
    for K in (7, 9):
        d = np.abs(res[K] - res[11])
        print(f"K={K} vs 11: max per-draw diff {d.max():.2e}, "
              f"max per-bat mean diff {np.abs((res[K] - res[11]).mean(0)).max():.2e}")
    for g in np.argsort(-n_steps)[:3]:
        for s in range(2):
            t = time.time()
            bf = vm.brute_force(Y[g, :n_steps[g]], m[s, g], e[s, g], l[s, g], kb[s], sa[s], sc[s],
                                nb=1440, nz=301)
            print(f"bat {labels[g]} ({n_steps[g]} steps) draw {s}: brute {bf:.5f}, "
                  f"K9 {res[9][s, g]:.5f}, err {res[9][s, g] - bf:.1e} ({time.time() - t:.0f} s)",
                  flush=True)
    raise SystemExit

summary = {}
for coding in args.codings:
    t = time.time()
    (m, e, l, kb, sa, sc), nc = inputs(coding, args.thin)
    ll, g, modes = vm.marginal_ll(Y, M, m, e, l, kb, sa, sc, K=args.K, pair_chunk=args.pair_chunk)
    secs = time.time() - t
    if not np.all(np.isfinite(ll)):
        raise SystemExit(f"{coding}: non-finite marginal log-likelihood")
    nd = ll.shape[0] // nc
    tmp = az.from_dict({"posterior": {"_": np.zeros((nc, nd))},
                        "log_likelihood": {"bat": ll.reshape(nc, nd, -1)}},
                       dims={"bat": ["bat"]}, coords={"bat": labels})
    elpd_i, k, _ = loo_pointwise(tmp, var_name="bat")
    _, full_t, _ = bat_treatment(coding)
    out = pd.DataFrame({"tag": labels, "treatment": full_t, "n_steps": n_steps,
                        "elpd": elpd_i, "pareto_k": k})
    out.to_csv(args.out / f"loio_{coding}.csv", index=False)
    np.save(args.out / f"ll_{coding}.npy", ll)
    summary[coding] = {
        "elpd": float(elpd_i.sum()), "se": float(np.sqrt(len(elpd_i) * np.var(elpd_i, ddof=1))),
        "max_k": float(k.max()), "n_k_gt_0.7": int((k > 0.7).sum()),
        "tags_k_gt_0.7": [str(x) for x in labels[k > 0.7]],
        "draws": int(ll.shape[0]), "K": args.K, "seconds": round(secs),
        "max_grad_at_mode": float(g.max()),
    }
    print(coding, json.dumps(summary[coding]), flush=True)

base = max(summary, key=lambda c: summary[c]["elpd"])
fr = {c: pd.read_csv(args.out / f"loio_{c}.csv") for c in summary}
for c in summary:
    d = fr[c]["elpd"].to_numpy() - fr[base]["elpd"].to_numpy()
    summary[c]["delta_vs_best"] = float(d.sum())
    summary[c]["se_delta"] = float(np.sqrt(len(d) * np.var(d, ddof=1))) if c != base else 0.0
(args.out / "loio_summary.json").write_text(json.dumps(summary, indent=1))
print(json.dumps(summary, indent=1))
