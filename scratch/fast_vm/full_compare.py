import time, numpy as np, numba
src = open("bench_const.py").read(); exec(src[:src.index("def numpy_group")])
fast.group_ll_const_sinh(y, codes, mu_g[:2], eta_g[:2], sd[:2])
sub = np.arange(0, S, 10); Rs = np.load("ref_sub.npy")
ref = fast.group_ll_const_sinh(y, codes, mu_g, eta_g, sd, 0.1, 12.0)[:, inv]
print("sinh h=0.1 vs trapezoid ref on subset:", np.max(np.abs(ref[sub] - Rs[:, inv])))
eR, kR = psis(ref)
print(f"REFERENCE ELPD {eR.sum():.3f}  k>0.7: {(kR>0.7).sum()}  k>1: {(kR>1).sum()}")
rows = []
def run(name, f):
    f()  # warm
    t = time.perf_counter(); ll = f()[:, inv]; dt = time.perf_counter() - t
    e, k = psis(ll)
    rows.append((name, dt, np.max(np.abs(ll - ref)), e.sum() - eR.sum(), np.max(np.abs(e - eR)), np.max(np.abs(k - kR)), int((k > 0.7).sum())))
from unwrap.inference import loo_group_marginal
def cur(nn):
    r = loo_group_marginal(idata, ids, mu=mu, kappa=kappa, y=y, concentration_sigma="kappa_1|animal_id_sigma", n_nodes=nn)
    return r.log_lik.values.reshape(S, -1)[:, perm]   # undo: we index [:, inv] afterwards
run("current code, GH 60", lambda: cur(60))
for nn in (60, 120, 200):
    run(f"numba fused, GH {nn}", lambda nn=nn: fast.group_ll_const(y, codes, mu_g, eta_g, sd, n_nodes=nn))
for h in (0.3, 0.25, 0.2):
    run(f"numba fused, sinh h={h}", lambda h=h: fast.group_ll_const_sinh(y, codes, mu_g, eta_g, sd, h, 10.0))
print(f"{'method':28s} {'time s':>7s} {'max|dll|':>9s} {'dELPD':>9s} {'max|delpd_i|':>12s} {'max|dk|':>8s} k>0.7")
for r in rows:
    print(f"{r[0]:28s} {r[1]:7.2f} {r[2]:9.1e} {r[3]:+9.3f} {r[4]:12.1e} {r[5]:8.1e} {r[6]}")
import pandas as pd
pd.DataFrame(rows, columns=["method","seconds","max_abs_dll","delta_elpd","max_abs_delpd_i","max_abs_dk","n_k_gt_0.7"]).to_csv("const_results.csv", index=False)
np.savez("ref_full.npz", ll=ref, elpd_i=eR, k=kR)
