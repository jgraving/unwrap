import time, numpy as np
exec(open("bench_const.py").read().split("# numpy, per-animal")[0])
fast.group_ll_const(y, codes, mu_g[:2], eta_g[:2], sd[:2]); fast.group_ll_const_agh(y, codes, mu_g[:2], eta_g[:2], sd[:2])
ref = {}
for nn in (60, 100, 150, 200, 300):
    t=time.perf_counter(); ll=fast.group_ll_const(y, codes, mu_g, eta_g, sd, n_nodes=nn); dt=time.perf_counter()-t
    ref[nn]=ll; compare(f"GH {nn}", ll, dt)
R = ref[300]
for nn in (3, 5, 7, 9, 15, 21):
    t=time.perf_counter(); ll=fast.group_ll_const_agh(y, codes, mu_g, eta_g, sd, n_nodes=nn); dt=time.perf_counter()-t
    compare(f"adaptive GH {nn}", ll, dt); print("    vs GH300 max|dll|", np.max(np.abs(ll-R)))
for nn in (60,100,150,200): print(f"GH{nn} vs GH300 max|dll|", np.max(np.abs(ref[nn]-R)))
np.save("ll_gh300.npy", R[:, inv])
