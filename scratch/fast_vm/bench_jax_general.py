import time, numpy as np
src = open("bench_const.py").read(); exec(src[:src.index("def numpy_group")])
import jax, jax.numpy as jnp, fast_jax as FJ
from unwrap.link.numpy import inverse_softplus
REF = np.load("ref_full.npz"); sub = np.arange(0, S, 10)
mu_o = mu.reshape(S, -1)[sub]; eta_o = inverse_softplus(kappa.reshape(S, -1)[sub]); sd_o = sd[sub]
ref_sub = REF["ll"][sub]; G = int(codes.max()) + 1; cj = jnp.asarray(codes)
z, lw = fast.gauss_hermite(60)
import os; CH = int(os.environ.get("JAX_CHUNK", "8")); print(jax.devices(), "x64:", jax.config.jax_enable_x64, "chunk", CH)
def chunked(f, chunk, *extra, **kw):
    out = []
    for c0 in range(0, sub.size, chunk):
        sl = slice(c0, c0 + chunk)
        out.append(f(y, cj, mu_o[sl], eta_o[sl], sd_o[sl], *extra, G=G, **kw))
    return np.asarray(jnp.concatenate(out))
for name, f, extra, kw in (("jax GH 60", FJ.general_gh, (z, lw), {}),
                           ("jax sinh h=0.25 (61 nodes)", FJ.general_sinh, (np.arange(-30, 31) * 0.25,), {"iters": 12}),
                           ("jax sinh h=0.3 (51 nodes)", FJ.general_sinh, (np.arange(-25, 26) * 0.3,), {"iters": 12})):
    chunked(f, CH, *extra, **kw)
    t = time.perf_counter(); ll = chunked(f, CH, *extra, **kw)[:, inv]; dt = time.perf_counter() - t
    print(f"{name:28s} {dt:6.2f}s (x10 = {dt*10:6.1f}s)  max|dll| vs ref {np.max(np.abs(ll-ref_sub)):.1e}")
