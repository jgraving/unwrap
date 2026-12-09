import time, numpy as np
src = open("bench_const.py").read(); exec(src[:src.index("def numpy_group")])
sub = np.arange(0, S, 10); R = np.load("ref_sub.npy")
fast.group_ll_const_sinh(y, codes, mu_g[:2], eta_g[:2], sd[:2])
for h in (0.5, 0.4, 0.3, 0.25, 0.2, 0.15):
    t = time.perf_counter(); ll = fast.group_ll_const_sinh(y, codes, mu_g[sub], eta_g[sub], sd[sub], h, 10.0); dt = time.perf_counter()-t
    d = ll - R
    print(f"sinh trap h={h}: max|d|={np.max(np.abs(d)):.2e} mean|d|={np.mean(np.abs(d)):.2e} {dt*10:.2f}s/4000 draws")
