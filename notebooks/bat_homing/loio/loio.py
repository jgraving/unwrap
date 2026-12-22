"""PSIS leave-one-bat-out for the vMU treatment codings.

    python loio.py --out OUT_DIR [--codings full pooled null] [--thin 4] [--float32]
    python loio.py --out OUT_DIR --check     # quadrature checks only

Reads OUT_DIR/post_<coding>.nc (from fit.py). Each bat's three offsets
(direction, concentration, weight) are integrated over their population
distributions with the nested rule of vmu_marginal.py (sinh-mapped trapezoid
over concentration and weight, adaptive Gauss-Hermite over direction), giving an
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
ap.add_argument("--codings", nargs="+", default=["full", "pooled", "null"])
ap.add_argument("--thin", type=int, default=4)
ap.add_argument("--K", type=int, default=9, help="Gauss-Hermite nodes (rule gauss_hermite)")
ap.add_argument("--rule", default="nested", choices=["nested", "gauss_hermite", "qmc"])
ap.add_argument("--n-t", type=int, default=61, help="nested rule: grid points per axis")
ap.add_argument("--float32", action="store_true")
ap.add_argument("--pair-chunk", type=int, default=64)
ap.add_argument("--check", action="store_true")
ap.add_argument("--check-brute", action="store_true", help="with --check: also the CPU brute-force grid")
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


RULE = dict(rule=args.rule, K=args.K, n_t=args.n_t, float32=args.float32)

if args.check:
    # 64 draws of the full model, every bat:
    # 1) nested n_t (61, 81, 101) in float64, and float32 at the chosen n_t;
    # 2) the old 9-node Gauss-Hermite, to show how far off it was;
    # 3) optionally a dense trapezoid reference (NumPy, slow) on the two bats
    #    where 61 and 101 disagree most and the bat with the most steps.
    (m, e, l, kb, sa, sc), _ = inputs("full", 250)
    S = min(64, m.shape[0])
    A = (Y, M, m[:S], e[:S], l[:S], kb[:S], sa[:S], sc[:S])
    res = {}
    for name, kw in [("n61", dict(n_t=61)), ("n81", dict(n_t=81)), ("n101", dict(n_t=101)),
                     ("f32", dict(n_t=args.n_t, float32=True)),
                     ("gh9", dict(rule="gauss_hermite", K=9))]:
        t = time.time()
        res[name], g, _ = vm.marginal_ll(*A, pair_chunk=args.pair_chunk, **kw)
        print(f"{name}: {time.time() - t:.0f} s, max |grad| at mode {g.max():.1e}", flush=True)
    for a in ("n61", "n81", "f32", "gh9"):
        d = res[a] - res["n101"]
        print(f"{a} - n101: max per-draw {np.abs(d).max():.2e}, "
              f"max per-bat mean {np.abs(d.mean(0)).max():.2e}, bat {labels[np.abs(d).max(0).argmax()]}")
    if args.check_brute:
        worst = list(np.argsort(-np.abs(res["n61"] - res["n101"]).max(0))[:2])
        for g in worst + [int(np.argmax(n_steps))]:
            s = int(np.abs(res["n61"][:, g] - res["n101"][:, g]).argmax())
            t = time.time()
            bf = vm.brute_force(Y[g, :n_steps[g]], m[s, g], e[s, g], l[s, g], kb[s], sa[s], sc[s],
                                nb=1440, nz=321)
            print(f"bat {labels[g]} ({n_steps[g]} steps) draw {s}: brute {bf:.4f}, "
                  + ", ".join(f"{k} {res[k][s, g] - bf:+.1e}" for k in res)
                  + f" ({time.time() - t:.0f} s)", flush=True)
    raise SystemExit

summary = {}
for coding in args.codings:
    t = time.time()
    (m, e, l, kb, sa, sc), nc = inputs(coding, args.thin)
    ll, g, modes = vm.marginal_ll(Y, M, m, e, l, kb, sa, sc, pair_chunk=args.pair_chunk,
                                   progress=True, **RULE)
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
        "draws": int(ll.shape[0]), **{k: v for k, v in RULE.items()}, "seconds": round(secs),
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
