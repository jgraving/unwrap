"""Group log-likelihoods for general group effects, on the public arguments.

:func:`general_log_likelihood` brings the arrays to one shape (S, n, K), lists
every effect as a :class:`~unwrap.group_integral.effects.GroupEffect` and
picks the backend; :mod:`unwrap.group_integral.engine` integrates.
"""
import warnings

import numpy as np

from .effects import GroupEffect, per_draw
from .engine import marginal_log_likelihood


def with_components(a, name, n_draws, n):
    """(S, n, K) float array from (S, n, K), (S, n), (S, 1) or (n,)."""
    a = np.asarray(a, float)
    if a.ndim == 1:
        a = a[None, :]
    if a.ndim == 2:
        a = a[:, :, None]
    if a.ndim != 3 or a.shape[1] not in (1, n) or a.shape[0] not in (1, n_draws):
        raise ValueError(f"{name} must have shape (S, n, K), (S, n), (S, 1) or (n,)")
    return np.broadcast_to(a, (n_draws, n, a.shape[2]))


def list_effects(direction_kappa, direction_sigma, concentration_sigma, concentration_slopes,
                 effects):
    """All effects as one list, the simple arguments first."""
    simple = []
    if direction_kappa is not None:
        simple.append(GroupEffect("mu", kappa=direction_kappa))
    if direction_sigma is not None:
        simple.append(GroupEffect("mu", sigma=direction_sigma))
    if concentration_sigma is not None:
        simple.append(GroupEffect("kappa", sigma=concentration_sigma))
    simple += [GroupEffect("kappa", x=x, sigma=sd) for sd, x in concentration_slopes or ()]
    return simple + list(effects or ())


def default_backend():
    """JAX when it is installed, otherwise NumPy with a warning."""
    try:
        import jax  # noqa: F401
    except ImportError:
        warnings.warn("general group effects run much faster with JAX "
                      "(pip install 'unwrap-circular[jax]'); using NumPy", stacklevel=4)
        return "numpy"
    return "jax"


def general_log_likelihood(y, group, mu, eta, *, weight_eta, uniform, effects, effect_cholesky,
                           direction_kappa, direction_sigma, concentration_sigma,
                           concentration_slopes, kappa_link, backend, **options):
    """``(ll, labels, info)`` for :func:`unwrap.loo.group_marginal_log_likelihood`,
    which describes the arguments. ``options`` go to
    :func:`~unwrap.group_integral.engine.marginal_log_likelihood`."""
    if not isinstance(kappa_link, str):
        raise ValueError("general group effects need kappa_link by name")
    y = np.asarray(y, float).reshape(-1)
    n = y.size
    if np.asarray(group).reshape(-1).size != n:
        raise ValueError("group must have one label per observation")

    predictors = {"mu": mu, "eta": eta}
    if weight_eta is not None:
        predictors["weight_eta"] = weight_eta
    n_draws = max(np.shape(a)[0] if np.ndim(a) > 1 else 1 for a in predictors.values())
    predictors = {name: with_components(a, name, n_draws, n) for name, a in predictors.items()}
    n_components = max(predictors["mu"].shape[2], predictors["eta"].shape[2])
    predictors = {name: np.broadcast_to(a, (n_draws, n, n_components)).copy()
                  for name, a in predictors.items()}
    if uniform is None:
        uniform = n_components == 1 and weight_eta is not None

    effects = list_effects(direction_kappa, direction_sigma, concentration_sigma,
                           concentration_slopes, effects)
    scales = {}
    for i, effect in enumerate(effects):
        if effect.x is not None and np.asarray(effect.x).reshape(-1).size != n:
            raise ValueError(f"{effect.label}: x needs one value per observation")
        scales[i] = per_draw(effect.kappa if effect.circular else effect.sigma, n_draws,
                             effect.label)
    return marginal_log_likelihood(
        y, group, predictors["mu"], predictors["eta"], predictors.get("weight_eta"), effects,
        scales, effect_cholesky, uniform=uniform, kappa_link=kappa_link,
        backend=backend or default_backend(), **options)
