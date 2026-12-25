"""JAX backend of ``zebra_group_escape.posthoc.approach_decomposition``.

The model evaluations of the approach decomposition (every coalition of
factors, for every posterior draw, simulated zebra and step pair) as compiled
double-precision array functions, on a GPU when JAX has one. The random
draws, the Shapley weights and the intervals stay in NumPy, so both backends
evaluate the same samples. Not public API.
"""
from functools import partial

import numpy as np
import jax
import jax.numpy as jnp
from jax.scipy.special import i0e, i1e

from unwrap.group_integral.adaptive_jax import enable_x64

_TWO_PI = 2.0 * np.pi


def _density_at_zero(mu, kap):
    """Von Mises density at heading 0 (``unwrap.vonmises.vonmises_pdf``)."""
    return jnp.exp(kap * (jnp.cos(mu) - 1.0)) / (_TWO_PI * i0e(kap))


def _kappa(base, slope, x):
    """``(D, Z, P)`` concentration: log link, capped as ``zebra_group_escape.models._kappa_of``."""
    eta = base[..., None] + jnp.einsum("cdz,cp->dzp", slope, x)
    return jnp.exp(jnp.minimum(eta, 50.0))


@partial(jax.jit, static_argnames=("stat",))
def _level(base, slope, x, mu, stat):
    kap = _kappa(base, slope, x)
    if stat == "mrl":
        return (i1e(kap) / i0e(kap) * jnp.cos(mu)[..., None]).mean(axis=(1, 2))
    return _density_at_zero(mu[..., None], kap).mean(axis=(1, 2))


@jax.jit
def _density(base, slope, x, mu, theta):
    kap = _kappa(base, slope, x)
    norm = _TWO_PI * i0e(kap)
    return jax.lax.map(
        lambda th: jnp.mean(jnp.exp(kap * (jnp.cos(th - mu)[..., None] - 1.0)) / norm),
        theta)


def level(base, slope, x, mu, stat):
    """``(D,)`` expected following of one step state, averaged over zebras and steps.

    ``base`` ``(D, Z)`` is the concentration intercept, ``slope`` ``(C, D, Z)``
    the slopes on the ``C`` predictors, ``x`` ``(C, P)`` their values, and
    ``mu`` ``(D, Z)`` the mean direction relative to the group. With
    ``stat="density"`` it is the density at heading 0, the group direction.
    """
    with enable_x64(True):
        args = [jnp.asarray(a, jnp.float64) for a in (base, slope, x, mu)]
        return np.array(_level(*args, stat))


def density(base, slope, x, mu, theta):
    """Predictive density over the headings ``theta`` for one step state."""
    with enable_x64(True):
        args = [jnp.asarray(a, jnp.float64) for a in (base, slope, x, mu, theta)]
        return np.array(_density(*args))


@jax.jit
def _window_grid(eta_x, d_y, mu):
    def row(dy):
        kap = jnp.exp(jnp.minimum(eta_x + dy[None, :, None], 50.0))     # (G, D, N)
        return _density_at_zero(mu[None, :, None], kap).mean(axis=(1, 2))
    return jax.lax.map(row, d_y)


def window_density_grid(eta_x, d_y, mu):
    """``(H, G)`` density at heading 0 over a 2-D predictor grid, averaged over draws and steps.

    ``eta_x`` ``(G, D, N)`` is the concentration predictor of ``N`` steps
    for ``D`` draws with the first predictor at each of its ``G`` grid values
    and the second at its first grid value; ``d_y`` ``(H, D)`` adds the
    second predictor's change to each of its ``H`` values (the predictor is
    additive, so the two sweeps combine); ``mu`` ``(D,)`` is the mean
    direction relative to the group.
    """
    with enable_x64(True):
        args = [jnp.asarray(a, jnp.float64) for a in (eta_x, d_y, mu)]
        return np.array(_window_grid(*args))
