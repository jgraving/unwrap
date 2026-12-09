import time, numpy as np
src = open("bench_const.py").read(); exec(src[:src.index("def numpy_group")])
sub = np.arange(0, S, 10)
t=time.perf_counter()
R1 = fast.group_ll_const_trap(y, codes, mu_g[sub], eta_g[sub], sd[sub], 20001, 10.0); print("trap20001", time.perf_counter()-t)
R2 = fast.group_ll_const_trap(y, codes, mu_g[sub], eta_g[sub], sd[sub], 40001, 12.0)
print("trap self-convergence max", np.max(np.abs(R1-R2)))
np.save("ref_sub.npy", R2)
def rep(name, ll):
    d = ll - R2
    print(f"{name:22s} max|d|={np.max(np.abs(d)):.2e}  mean|d|={np.mean(np.abs(d)):.2e}")
for nn in (20, 40, 60, 100, 200, 300):
    rep(f"GH {nn}", fast.group_ll_const(y, codes, mu_g[sub], eta_g[sub], sd[sub], n_nodes=nn))
for nn in (5, 9, 15, 21, 31):
    rep(f"adaptive GH {nn}", fast.group_ll_const_agh(y, codes, mu_g[sub], eta_g[sub], sd[sub], n_nodes=nn))
