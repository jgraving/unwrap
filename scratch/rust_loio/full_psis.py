"""Full-data fits of the five specs (same sampler settings as the LOIO folds, seed 7, gated),
then PSIS-LOO per step and PSIS leave-one-individual-out (conditional and marginal) from each fit."""
import json, os, subprocess, sys
import numpy as np, arviz as az, xarray as xr
from scipy.special import i0e, logsumexp
from gate import gate
from loio_lib import read_rust, marg_loglik, G
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
B = "locust_rs/target/release/locust_rs"
SPECS = [("Density × Order", "111"), ("Density + Order", "110"), ("Order", "010"),
         ("Density", "100"), ("Intercept-only", "000")]
D = np.load("data.npz"); y, Xc, g = D["y"], D["Xc"], D["g"].astype(int)

def psis(ll):   # ll: (S, N) -> elpd_i, k_i; S = 4 chains x 1000 draws in chain order
    L = ll.reshape(4, -1, ll.shape[1])
    idata = az.from_dict({"posterior": {"x": np.zeros(L.shape[:2])}, "log_likelihood": {"y": L}})
    r = az.loo(idata, pointwise=True)
    return np.asarray(r.elpd_i).ravel(), np.asarray(r.pareto_k).ravel()

out = {}
for name, mask in SPECS:
    f = f"full_{mask}.bin"
    if not os.path.exists(f):
        env = dict(os.environ, LOCUST_MASK=mask, LOCUST_LOWRANK="1")
        r = json.loads(subprocess.run([B, "sample", "data.bin", "suff", "-1", "1000", "1000", "4", "7", "0.9", f],
                                      capture_output=True, text=True, check=True, env=env).stdout)
        div = sum(r["divergences"])
    else:
        div = None
    gt = gate(f); print(name, "gate", gt, "div", div, flush=True)
    m = np.array([int(c) for c in mask], float)
    A = read_rust(f, 453).reshape(-1, 453); A[:, 1:4] *= m; A[:, 5:8] *= m
    mu = A[:, [0]] + A[:, 1:4] @ Xc.T
    kap = np.logaddexp(0, A[:, [4]] + A[:, 5:8] @ Xc.T + A[:, [8]] * A[:, 9 + g])
    ll_step = kap * np.cos(y - mu) - np.log(2*np.pi) - np.log(i0e(kap)) - kap
    e_s, k_s = psis(ll_step)
    ll_cond = np.stack([ll_step[:, g == i].sum(1) for i in range(G)], 1)
    e_c, k_c = psis(ll_cond)
    ll_marg = np.stack([marg_loglik(A, i) for i in range(G)], 1)
    e_m, k_m = psis(ll_marg)
    out[mask] = dict(name=name, gate={k: (v if isinstance(v, bool) else float(v)) for k, v in gt.items()}, div=div,
                     step=dict(elpd_i=e_s.tolist(), k=k_s.tolist()),
                     indiv_cond=dict(elpd_i=e_c.tolist(), k=k_c.tolist()),
                     indiv_marg=dict(elpd_i=e_m.tolist(), k=k_m.tolist()))
    for key in ("step", "indiv_cond", "indiv_marg"):
        e, k = np.array(out[mask][key]["elpd_i"]), np.array(out[mask][key]["k"])
        print(f"  {key}: elpd {e.sum():.1f}  k>0.7: {(k>0.7).sum()}/{len(k)}  max k {k.max():.2f}", flush=True)
json.dump(out, open("psis_full.json", "w"))
