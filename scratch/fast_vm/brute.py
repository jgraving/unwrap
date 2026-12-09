import numpy as np
exec(open("bench_const.py").read().split("# numpy, per-animal")[0])
from scipy.special import i0e, logsumexp
R = np.load("ll_gh300.npy")       # label order
G60 = B["ll"].reshape(S, -1)
d = np.abs(G60 - R)
s_idx, g_idx = np.unravel_index(np.argsort(d, axis=None)[-6:], d.shape)
n_g = np.bincount(codes).astype(float); cy = np.bincount(codes, np.cos(y)); sy = np.bincount(codes, np.sin(y))
perm_ = perm  # label j -> first-order col: first-order col i has label perm[i]; need col for label j
col_of_label = inv
def brute(s, j):
    gcol = col_of_label[j]
    m, e0, sds = mu_g[s, gcol], eta_g[s, gcol], sd[s]
    c = cy[gcol]*np.cos(m) + sy[gcol]*np.sin(m); ng = n_g[gcol]
    a = np.linspace(-40*sds, 40*sds, 400001)
    k = np.logaddexp(0, e0 + a)
    lg = k*c - ng*(np.log(2*np.pi) + np.log(i0e(k)) + k) - 0.5*(a/sds)**2 - 0.5*np.log(2*np.pi*sds**2)
    da = a[1]-a[0]
    return logsumexp(lg) + np.log(da), ng, sds, e0, a[np.argmax(lg)]
for s, j in zip(s_idx, g_idx):
    b, ng, sds, e0, amode = brute(s, j)
    print(f"s={s} g={j} n={ng:.0f} sd={sds:.3f} eta={e0:.2f} mode_a={amode:.3f}  brute={b:.6f} GH60={G60[s,j]:.6f} GH300={R[s,j]:.6f}")
# random sample
rng = np.random.default_rng(0)
errs60, errs300 = [], []
for _ in range(300):
    s, j = rng.integers(S), rng.integers(G60.shape[1])
    b = brute(s, j)[0]; errs60.append(G60[s,j]-b); errs300.append(R[s,j]-b)
print("random 300: max|GH60-brute|", np.max(np.abs(errs60)), "max|GH300-brute|", np.max(np.abs(errs300)))
