"""Array backends for the group integral: JAX (fast, GPU) and NumPy (fallback).

The integrand and the integration rules are written once against the small
interface below. The JAX backend differentiates the log integrand
automatically and compiles each batch with ``jax.jit``, so it runs on a GPU
when JAX has one. The NumPy backend takes the same code with central finite
differences for the derivatives (used only to find modes and curvatures,
which steer where the nodes go). It is slow on large problems but needs no
extra install.

Every function works on a batch of independent (draw, group) pairs along
the leading axes, so the gradient of the summed log integrand is each pair's
own gradient.
"""
from __future__ import annotations

import math

import numpy as np

LOG_2PI = math.log(2.0 * math.pi)


class NumpyBackend:
    """NumPy implementation of the backend interface."""

    name = "numpy"

    def __init__(self, dtype="float64"):
        import scipy.special as sp

        self.xp = np
        self.dtype = np.dtype(dtype)
        self._sp = sp

    # --- elementwise special functions ------------------------------------
    def i0e(self, x):
        return self._sp.i0e(x)

    def logsumexp(self, a, axis):
        return self._sp.logsumexp(a, axis=axis)

    def log_softmax(self, a, axis):
        return a - self._sp.logsumexp(a, axis=axis, keepdims=True)

    def softplus(self, x):
        return np.logaddexp(0.0, x)

    def asarray(self, a, dtype=None):
        return np.asarray(a, dtype=dtype or self.dtype)

    # --- control flow -----------------------------------------------------
    def fori(self, n, body, init):
        val = init
        for i in range(n):
            val = body(i, val)
        return val

    def scan_blocks(self, body, init, blocks):
        """``carry = body(carry, block)`` over the leading axis of each array in
        ``blocks`` (a tuple)."""
        carry = init
        for i in range(blocks[0].shape[0]):
            carry = body(carry, tuple(b[i] for b in blocks))
        return carry

    def jit(self, fn, **_):
        return fn

    # --- derivatives ------------------------------------------------------
    def grad_hess(self, f, theta, dims):
        """Gradient and Hessian of ``f`` (pairs -> value) in the coordinates
        ``dims`` of ``theta`` (..., D), by central differences."""
        h = 1e-4
        D = len(dims)
        f0 = f(theta)
        g = np.empty(theta.shape[:-1] + (D,))
        H = np.empty(theta.shape[:-1] + (D, D))
        plus, minus = [], []
        for a, i in enumerate(dims):
            e = np.zeros(theta.shape[-1])
            e[i] = h
            fp, fm = f(theta + e), f(theta - e)
            plus.append(fp)
            minus.append(fm)
            g[..., a] = (fp - fm) / (2 * h)
            H[..., a, a] = (fp - 2 * f0 + fm) / (h * h)
        for a, i in enumerate(dims):
            for b in range(a + 1, D):
                j = dims[b]
                e = np.zeros(theta.shape[-1])
                e[i], e[j] = h, h
                fpp, fmm = f(theta + e), f(theta - e)
                hij = (fpp - plus[a] - plus[b] + 2 * f0 - minus[a] - minus[b] + fmm) / (2 * h * h)
                H[..., a, b] = H[..., b, a] = hij
        return g, H


class JaxBackend:
    """JAX implementation: automatic derivatives, ``jit``, GPU when present."""

    name = "jax"

    def __init__(self, dtype="float64"):
        import jax
        import jax.numpy as jnp
        from jax.scipy.special import i0e, logsumexp

        self._jax = jax
        self.xp = jnp
        self.dtype = jnp.dtype(dtype)
        self._i0e = i0e
        self._lse = logsumexp

    def i0e(self, x):
        return self._i0e(x)

    def logsumexp(self, a, axis):
        return self._lse(a, axis=axis)

    def log_softmax(self, a, axis):
        return self._jax.nn.log_softmax(a, axis=axis)

    def softplus(self, x):
        return self._jax.nn.softplus(x)

    def asarray(self, a, dtype=None):
        return self.xp.asarray(a, dtype=dtype or self.dtype)

    def fori(self, n, body, init):
        return self._jax.lax.fori_loop(0, n, body, init)

    def scan_blocks(self, body, init, blocks):
        def step(carry, block):
            return body(carry, block), None

        carry, _ = self._jax.lax.scan(step, init, blocks)
        return carry

    def jit(self, fn, **kw):
        return self._jax.jit(fn, **kw)

    def grad_hess(self, f, theta, dims):
        """Gradient and Hessian of ``f`` in the coordinates ``dims``.

        For one or two coordinates, forward over forward mode: each
        ``jvp`` of a directional derivative returns one gradient entry and
        one Hessian entry, about four evaluations of ``f``. For more, the
        gradient of the summed values (pairs are independent) by reverse
        mode, and one forward-mode derivative of it per coordinate.
        """
        jax, jnp = self._jax, self.xp
        idx = list(dims)
        units = [jnp.zeros_like(theta).at[..., i].set(1.0) for i in dims]
        if len(dims) <= 2:
            def directional(e):
                return lambda t: jax.jvp(f, (t,), (e,))[1]

            g, H = [], [[None] * len(dims) for _ in dims]
            for a, ea in enumerate(units):
                for b in range(a, len(dims)):
                    ga, hab = jax.jvp(directional(ea), (theta,), (units[b],))
                    if b == a:
                        g.append(ga)
                    H[a][b] = H[b][a] = hab
            return (jnp.stack(g, axis=-1),
                    jnp.stack([jnp.stack(row, axis=-1) for row in H], axis=-2))
        gfun = jax.grad(lambda t: jnp.sum(f(t)))
        g_full = gfun(theta)
        cols = [jax.jvp(gfun, (theta,), (e,))[1][..., idx] for e in units]
        return g_full[..., idx], jnp.stack(cols, axis=-1)


def get_backend(name, dtype="float64"):
    """``"jax"`` or ``"numpy"``; ``"jax"`` raises ImportError if JAX is missing."""
    if name == "numpy":
        return NumpyBackend(dtype)
    if name == "jax":
        return JaxBackend(dtype)
    raise ValueError(f"unknown backend {name!r}")
