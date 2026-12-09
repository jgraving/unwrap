import time, numpy as np
src = open("bench_const.py").read(); exec(src[:src.index("def numpy_group")])
sub = np.arange(0, S, 10); R = np.load("ref_sub.npy")
fast.group_ll_const_mtrap(y, codes, mu_g[:2], eta_g[:2], sd[:2])
for h, M in ((1.0, 6), (1.0, 8), (0.75, 10), (0.5, 12), (0.5, 16), (0.5, 20), (0.25, 40)):
    t = time.perf_counter(); ll = fast.group_ll_const_mtrap(y, codes, mu_g[sub], eta_g[sub], sd[sub], h, M); dt = time.perf_counter()-t
    d = ll - R
    print(f"mode trap h={h} M={M} ({2*M+1} pts, ±{h*M}τ): max|d|={np.max(np.abs(d)):.2e} mean|d|={np.mean(np.abs(d)):.2e} {dt*10:.2f}s/4000 draws")
