"""Specification of a group's own effects (the ones integrated out).

A :class:`GroupEffect` says what one of a group's effects adds to and what its
population distribution is. A list of them describes every effect of one
grouping factor; :func:`unwrap.loo.group_marginal_log_likelihood`
integrates them out of each group's likelihood.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Optional

import numpy as np

TARGETS = ("mu", "kappa", "weight")


@dataclass(frozen=True)
class GroupEffect:
    """One effect of a grouping factor, integrated over its population.

    Parameters
    ----------
    target : ``"mu"``, ``"kappa"`` or ``"weight"``
        What the effect adds to: the mean direction (radians), the
        concentration linear predictor (before the inverse link) or the
        logit of a mixture component's weight.
    component : int
        Which von Mises component it targets (0 for a single von Mises or a
        von Mises–uniform mixture).
    x : (n,) array or None
        Covariate for a slope: the effect adds ``value * x_j`` to
        observation ``j``. None for an intercept (``x_j = 1``).
    sigma : (S,) array, scalar, posterior variable name or None
        Standard deviation of a Normal population, ``value ~ Normal(0,
        sigma)``.
    kappa : (S,) array, scalar, posterior variable name or None
        Concentration of a von Mises population, ``value ~ VonMises(0,
        kappa)``. Only for a direction intercept (``target="mu"``,
        ``x=None``). Give exactly one of ``sigma`` and ``kappa``.
    name : str
        Label used in messages.

    Normal effects can be correlated within a group: pass the Cholesky
    factor of their covariance (in the order the Normal effects are listed)
    as ``effect_cholesky``; then ``sigma`` is ignored.
    """

    target: str
    component: int = 0
    x: Any = None
    sigma: Any = None
    kappa: Any = None
    name: Optional[str] = None

    def __post_init__(self):
        if self.target not in TARGETS:
            raise ValueError(f"target must be one of {TARGETS}, got {self.target!r}")
        if int(self.component) < 0:
            raise ValueError("component must be >= 0")
        if (self.sigma is None) == (self.kappa is None):
            raise ValueError("give exactly one of sigma (Normal) and kappa (von Mises)")
        if self.kappa is not None and (self.target != "mu" or self.x is not None):
            raise ValueError("a von Mises population is only for a direction intercept "
                             "(target='mu', x=None)")

    @property
    def circular(self):
        """True for a von Mises direction intercept (integrated over the circle)."""
        return self.kappa is not None

    @property
    def label(self):
        """Name for messages, such as ``"kappa[0] slope"``."""
        kind = "intercept" if self.x is None else "slope"
        return self.name or f"{self.target}[{self.component}] {kind}"


def per_draw(value, n_draws, name):
    """``value`` as (n_draws,) floats: one per draw, or a scalar repeated. None stays None."""
    if value is None:
        return None
    v = np.asarray(value, float).reshape(-1)
    if v.size == 1:
        v = np.full(n_draws, float(v[0]))
    if v.size != n_draws:
        raise ValueError(f"{name} must have one value per draw ({n_draws}), got {v.size}")
    return v
