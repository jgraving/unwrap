"""Per-step path: same locust fit, but mu/eta handed over per observation and
the within-animal-constant shortcut disabled, so the cost is what a model with
step-level covariates (zebra-like) pays. Run on a 400-draw subset."""
import time, numpy as np
src = open("bench_const.py").read(); exec(src[:src.index("def numpy_group")])
import unwrap.inference as inf
from unwrap.link.numpy import inverse_softplus
REF = np.load("ref_full.npz")
sub = np.arange(0, S, 10); Ssub = sub.size
mu_o = mu.reshape(S, -1)[sub]; eta_o = inverse_softplus(kappa.reshape(S, -1)[sub]); sd_o = sd[sub]
ref_sub = REF["ll"][sub]
rows = []
# current code, general path (monkeypatch np.allclose in the constant check off)
orig = inf.np.allclose
inf.np.allclose = lambda *a, **k: False
for nn in (60,):
    t = time.perf_counter()
    ll, lab = inf.group_marginal_log_likelihood(y, ids, mu_o, eta_o, concentration_sigma=sd_o, n_nodes=nn)
    dt = time.perf_counter() - t
    rows.append((f"current code, GH {nn}", dt, np.max(np.abs(ll - ref_sub)), np.sum(np.mean(ll - ref_sub, 0))))
inf.np.allclose = orig
order_cols = inv
fast.group_ll_general(y, codes, mu_o[:2], eta_o[:2], sd_o[:2]); fast.group_ll_general_sinh(y, codes, mu_o[:2], eta_o[:2], sd_o[:2])
for nn in (60,):
    t = time.perf_counter(); ll = fast.group_ll_general(y, codes, mu_o, eta_o, sd_o, nn)[:, inv]; dt = time.perf_counter() - t
    rows.append((f"numba fused, GH {nn}", dt, np.max(np.abs(ll - ref_sub)), np.sum(np.mean(ll - ref_sub, 0))))
for h in (0.3, 0.25):
    t = time.perf_counter(); ll = fast.group_ll_general_sinh(y, codes, mu_o, eta_o, sd_o, h, 10.0)[:, inv]; dt = time.perf_counter() - t
    rows.append((f"numba fused, sinh h={h}", dt, np.max(np.abs(ll - ref_sub)), np.sum(np.mean(ll - ref_sub, 0))))
print("per-step path, 400 draws x 23,740 steps x 444 animals; times x10 = full 4000 draws")
for r in rows: print(f"{r[0]:28s} {r[1]:8.2f}s (x10 = {r[1]*10:7.1f}s)  max|dll| {r[2]:.1e}  sum mean dll {r[3]:+.3f}")
import pandas as pd
pd.DataFrame(rows, columns=["method","seconds_400_draws","max_abs_dll","sum_mean_dll"]).to_csv("general_results.csv", index=False)
