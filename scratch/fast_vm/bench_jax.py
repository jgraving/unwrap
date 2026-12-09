import time, numpy as np
src = open("bench_const.py").read(); exec(src[:src.index("def numpy_group")])
import jax, jax.numpy as jnp, fast_jax as FJ
print(jax.devices(), "x64:", jax.config.jax_enable_x64)
import os; CH = int(os.environ.get("JAX_CHUNK", "500"))
REF = np.load("ref_full.npz")
n_g = np.bincount(codes).astype(float); cy = np.bincount(codes, np.cos(y)); sy = np.bincount(codes, np.sin(y))
z, lw = fast.gauss_hermite(60)
def chunked(f, chunk, *extra):
    out = []
    for c0 in range(0, S, chunk):
        sl = slice(c0, c0 + chunk)
        out.append(f(cy, sy, n_g, mu_g[sl], eta_g[sl], sd[sl], *extra))
    return np.asarray(jnp.concatenate(out))
for name, f, chunk, extra in (("jax GH 60", FJ.const_gh, CH, (z, lw)),
                               ("jax sinh h=0.25 (61 nodes)", FJ.const_sinh, CH, (np.arange(-30, 31) * 0.25,)),
                               ("jax sinh h=0.3 (51 nodes)", FJ.const_sinh, CH, (np.arange(-25, 26) * 0.3,))):
    chunked(f, chunk, *extra)
    t = time.perf_counter(); ll = chunked(f, chunk, *extra)[:, inv]; dt = time.perf_counter() - t
    e, k = psis(ll)
    print(f"{name:28s} {dt:6.2f}s  max|dll| vs ref {np.max(np.abs(ll-REF['ll'])):.1e}  dELPD {e.sum()-REF['elpd_i'].sum():+.4f}  max|dk| {np.max(np.abs(k-REF['k'])):.1e}")
