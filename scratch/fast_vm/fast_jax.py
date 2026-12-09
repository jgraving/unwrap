"""JAX version of the constant-within-group kernels (GH and sinh quadrature)."""
import math
import jax, jax.numpy as jnp
import os
jax.config.update("jax_enable_x64", os.environ.get("JAX_X64", "1") == "1")
from jax.scipy.special import i0e, i1e, logsumexp

LOG_2PI = math.log(2 * math.pi)

def _log_i0(k):
    return jnp.log(i0e(k)) + k

@jax.jit
def const_gh(cy, sy, n_g, mu, eta, sd, z, logw):
    c = cy * jnp.cos(mu) + sy * jnp.sin(mu)                    # (S, G)
    k = jax.nn.softplus(eta[..., None] + sd[:, None, None] * z)  # (S, G, Q)
    v = logw + k * c[..., None] - n_g[:, None] * (LOG_2PI + _log_i0(k))
    return logsumexp(v, axis=-1)

def _h(a, e0, c, ng, inv_var):
    x = e0 + a
    k = jax.nn.softplus(x); sig = jax.nn.sigmoid(x)
    i0 = i0e(k); r = i1e(k) / i0
    h = k * c - ng * (LOG_2PI + jnp.log(i0) + k) - 0.5 * a * a * inv_var
    g = c - ng * r
    dr = jnp.where(k > 1e-8, 1.0 - r / jnp.maximum(k, 1e-8) - r * r, 0.5)
    return h, sig * g - a * inv_var, sig * (1 - sig) * g - sig * sig * ng * dr - inv_var

@jax.jit
def const_sinh(cy, sy, n_g, mu, eta, sd, u):
    """u: fixed grid of sinh-map nodes (step h); Newton with damping, fixed iterations."""
    c = cy * jnp.cos(mu) + sy * jnp.sin(mu)
    sdb = sd[:, None]; inv_var = 1.0 / sdb**2
    def body(_, a):
        h, h1, h2 = _h(a, eta, c, n_g, inv_var)
        step = jnp.where(h2 < 0, -h1 / h2, h1 * sdb**2)
        step = jnp.clip(step, -sdb, sdb)
        return a + step
    a = jax.lax.fori_loop(0, 30, body, jnp.zeros_like(eta))
    _, _, h2 = _h(a, eta, c, n_g, inv_var)
    tau = jnp.where(h2 < 0, 1.0 / jnp.sqrt(jnp.where(h2 < 0, -h2, 1.0)), sdb)
    hstep = u[1] - u[0]
    aq = a[..., None] + tau[..., None] * jnp.sinh(u)
    k = jax.nn.softplus(eta[..., None] + aq)
    v = (jnp.log(jnp.cosh(u)) + k * c[..., None] - n_g[:, None] * (LOG_2PI + _log_i0(k))
         - 0.5 * aq**2 * inv_var[..., None] - 0.5 * jnp.log(2 * jnp.pi * sdb[..., None]**2))
    return jnp.log(tau * hstep) + logsumexp(v, axis=-1)


from functools import partial

@partial(jax.jit, static_argnames=("G",))
def general_gh(y, codes, mu, eta, sd, z, logw, G):
    c = jnp.cos(y - mu)                                           # (S, n)
    k = jax.nn.softplus(eta[..., None] + sd[:, None, None] * z)   # (S, n, Q)
    t = k * c[..., None] - LOG_2PI - _log_i0(k)
    seg = jax.vmap(lambda tt: jax.ops.segment_sum(tt, codes, num_segments=G))(t)  # (S, G, Q)
    return logsumexp(seg + logw, axis=-1)

@partial(jax.jit, static_argnames=("G", "iters"))
def general_sinh(y, codes, mu, eta, sd, u, G, iters=12):
    c = jnp.cos(y - mu)
    sdb = sd[:, None]; inv_var = 1.0 / sdb**2
    segsum = jax.vmap(lambda tt: jax.ops.segment_sum(tt, codes, num_segments=G))
    def derivs(a):
        x = eta + a[:, codes]
        k = jax.nn.softplus(x); sig = jax.nn.sigmoid(x)
        r = i1e(k) / i0e(k)
        g = c - r
        dr = jnp.where(k > 1e-8, 1.0 - r / jnp.maximum(k, 1e-8) - r * r, 0.5)
        h1 = segsum(sig * g) - a * inv_var
        h2 = segsum(sig * (1 - sig) * g - sig * sig * dr) - inv_var
        return h1, h2
    def body(_, a):
        h1, h2 = derivs(a)
        step = jnp.where(h2 < 0, -h1 / h2, h1 * sdb**2)
        return a + jnp.clip(step, -sdb, sdb)
    a = jax.lax.fori_loop(0, iters, body, jnp.zeros((eta.shape[0], G)))
    _, h2 = derivs(a)
    tau = jnp.where(h2 < 0, 1.0 / jnp.sqrt(jnp.where(h2 < 0, -h2, 1.0)), sdb)
    aq = a[..., None] + tau[..., None] * jnp.sinh(u)              # (S, G, Q)
    k = jax.nn.softplus(eta[..., None] + aq[:, codes, :])          # (S, n, Q)
    t = k * c[..., None] - LOG_2PI - _log_i0(k)
    v = segsum(t) + jnp.log(jnp.cosh(u)) - 0.5 * aq**2 * inv_var[..., None] - 0.5 * jnp.log(2 * jnp.pi * sdb[..., None]**2)
    return jnp.log(tau * (u[1] - u[0])) + logsumexp(v, axis=-1)
