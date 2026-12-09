import time, numpy as np, os
from common import *
import fast
from scipy.special import i0e, logsumexp
from unwrap.link.numpy import inverse_softplus
from unwrap.inference import loo_pointwise
import arviz as az

B = np.load("baseline.npz", allow_pickle=True)
S = nc * nd
labels = B["groups"]
first_ids = ids[np.unique(row, return_index=True)[1]][np.argsort(np.unique(row, return_index=True)[0])]
# column j of mu_c corresponds to first-appearance animal j; codes = row
perm = np.searchsorted(labels, first_ids)   # labels sorted -> position of each first-appearance id
inv = np.argsort(perm)                       # reorder (S, G) in first order -> label order
mu_g = mu_c.reshape(S, -1); eta_g = inverse_softplus(kappa_c.reshape(S, -1)); sd = sigma_c.reshape(S)
codes = row.astype(np.int64)

def psis(ll):
    tmp = az.from_dict({"posterior": {"_": np.zeros((nc, nd))}, "log_likelihood": {"group": ll.reshape(nc, nd, -1)}},
                       dims={"group": ["group"]})
    e, k, _ = loo_pointwise(tmp, var_name="group")
    return e, k

def compare(name, ll, t):
    ll = ll[:, inv]
    e, k = psis(ll)
    print(f"{name:34s} {t:8.3f}s  max|dll|={np.max(np.abs(ll-B['ll'].reshape(S,-1))):.2e}  "
          f"dELPD={e.sum()-B['elpd_i'].sum():+.2e}  max|dk|={np.max(np.abs(k-B['k'])):.2e}  "
          f"max|delpd_i|={np.max(np.abs(e-B['elpd_i'])):.2e}  k>0.7:{(k>0.7).sum()}")

# numpy, per-group inputs, chunked over draws
def numpy_group(n_nodes=60, chunk=500):
    n_g = np.bincount(codes).astype(float); cy = np.bincount(codes, np.cos(y)); sy = np.bincount(codes, np.sin(y))
    z, lw = fast.gauss_hermite(n_nodes)
    out = np.empty((S, n_g.size))
    for c0 in range(0, S, chunk):
        sl = slice(c0, c0+chunk)
        m = mu_g[sl]; c = cy*np.cos(m) + sy*np.sin(m)
        k = np.logaddexp(0, eta_g[sl][..., None] + sd[sl, None, None]*z)
        v = lw + k*c[..., None] - n_g[:, None]*(fast.LOG_2PI + np.log(i0e(k)) + k)
        out[sl] = logsumexp(v, axis=-1)
    return out

t=time.perf_counter(); ll=numpy_group(); compare("numpy, per-animal inputs", ll, time.perf_counter()-t)
fast.group_ll_const(y, codes, mu_g[:2], eta_g[:2], sd[:2])  # compile
for nn in (60, 30, 20, 15, 10, 7, 5):
    t=time.perf_counter(); ll=fast.group_ll_const(y, codes, mu_g, eta_g, sd, n_nodes=nn); dt=time.perf_counter()-t
    compare(f"numba fused, {nn} nodes", ll, dt)
import numba; numba.set_num_threads(1)
t=time.perf_counter(); ll=fast.group_ll_const(y, codes, mu_g, eta_g, sd, n_nodes=60); compare("numba fused, 60 nodes, 1 thread", ll, time.perf_counter()-t)
t=time.perf_counter(); psis(ll); print("PSIS alone", time.perf_counter()-t)
