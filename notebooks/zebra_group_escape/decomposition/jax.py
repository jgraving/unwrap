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

from unwrap.integrals.adaptive.jax import enable_x64

_TWO_PI = 2.0 * np.pi


def _density_at_zero(mu, kap):
    """Von Mises density at heading 0 (``unwrap.vonmises.vonmises_pdf``)."""
    return jnp.exp(kap * (jnp.cos(mu) - 1.0)) / (_TWO_PI * i0e(kap))


def _kappa(base, slope, x):
    """``(D, Z, P)`` concentration: log link, with the linear predictor capped at 50."""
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
    ``stat="density"`` it is the density at heading 0, the neighbor direction.
    """
    with enable_x64(True):
        args = [jnp.asarray(a, jnp.float64) for a in (base, slope, x, mu)]
        return np.array(_level(*args, stat))


def density(base, slope, x, mu, theta):
    """Predictive density over the headings ``theta`` for one step state."""
    with enable_x64(True):
        args = [jnp.asarray(a, jnp.float64) for a in (base, slope, x, mu, theta)]
        return np.array(_density(*args))
