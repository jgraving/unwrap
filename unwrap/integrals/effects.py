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
    """One effect of a group, to be integrated out over its population distribution.

    :func:`unwrap.loo.loo_group_marginal` and
    :func:`unwrap.loo.group_marginal_log_likelihood` take a list of them as ``effects``,
    for models with mixture weights, slopes or correlated effects.

    Parameters
    ----------
    target : {'mu', 'kappa', 'weight'}
        What the effect adds to: the mean direction, in radians, the linear predictor of
        the concentration, or the logit of a mixture weight.
    component : int
        The von Mises component that it belongs to. It is 0 for a single von Mises or a
        von Mises-uniform mixture.
    x : array_like, optional
        Predictor of a slope, one value per observation. Without it, the effect is an
        intercept.
    sigma : str or array_like, optional
        Standard deviation of a Normal population distribution: one number, one value per
        draw, or the name of a posterior variable.
    kappa : str or array_like, optional
        Concentration of a von Mises population distribution, for an intercept of the
        mean direction. Give either ``sigma`` or ``kappa``.
    name : str, optional
        Name of the effect in messages.

    Attributes
    ----------
    circular : bool
        Whether the population distribution is a von Mises.
    label : str
        The name of the effect in messages, such as ``"kappa[0] slope"``.

    Raises
    ------
    ValueError
        If the arguments do not fit together, such as a von Mises distribution for a
        slope.

    Notes
    -----
    If ``effect_cholesky`` gives the covariance of the Normal effects, their ``sigma`` is
    not used.

    Examples
    --------
    Offsets of the individuals in the mean direction and in the mixture weight of the
    von Mises component:

    >>> from unwrap.loo import GroupEffect
    >>> effects = [GroupEffect("mu", kappa="1|individual_kappa"),
    ...            GroupEffect("weight", sigma="w_1|individual_sigma")]
    >>> [effect.label for effect in effects]
    ['mu[0] intercept', 'weight[0] intercept']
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
        """Whether the population distribution is a von Mises."""
        return self.kappa is not None

    @property
    def label(self):
        """The name of the effect in messages, such as ``"kappa[0] slope"``."""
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
