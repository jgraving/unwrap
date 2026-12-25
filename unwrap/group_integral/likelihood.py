"""The log integrand of a group's marginal likelihood.

For one (draw, group) pair and a value ``theta`` of the group's own effects,
the integrand is the group's joint likelihood times the population density
of its effects. The likelihood of an observation ``y`` is a mixture

    sum_k w_k VonMises(y | mu_k, kappa_k)  [+ w_u / (2 pi)]

with ``K >= 1`` von Mises components and an optional uniform component.
With one component and no uniform this is the plain von Mises GLMM, with one
component and a uniform it is the von Mises-uniform (vMU) mixture, and with
``K >= 2`` it is a von Mises mixture. The weights are a softmax of the
component logits (the uniform component's logit is fixed at 0, so for the
vMU ``w = sigmoid(logit)``). Each group effect adds ``value * x_j`` to one
component's mean direction, concentration linear predictor or logit.

``theta`` holds one coordinate per effect, in the order the effects are
listed: the angle itself for a direction intercept, whose population is a von
Mises or a wrapped Normal distribution, and a standard normal ``z`` for the
other Normal effects, whose values are ``L z`` with ``L`` the Cholesky factor of
their covariance (``diag(sigma)`` when uncorrelated).
"""
from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Optional, Tuple

from .backend import LOG_2PI


@dataclass(frozen=True)
class Structure:
    """The static shape of the problem (what the compiled code depends on)."""

    n_components: int
    uniform: bool
    has_logit: bool
    link: str
    targets: Tuple[Tuple[str, int], ...]     # (target, component) per effect
    circular: Tuple[bool, ...]               # integrated over one turn, per effect
    turns: int = 0                           # turns summed for a wrapped Normal population
    wrapped: Tuple[bool, ...] = ()           # wrapped Normal instead of von Mises

    @property
    def n_effects(self):
        """Number of effects (coordinates of ``theta``)."""
        return len(self.targets)

    @property
    def normal_index(self):
        """Indices of the Normal effects."""
        return tuple(i for i, c in enumerate(self.circular) if not c)

    @property
    def circular_index(self):
        """Indices of the von Mises effects."""
        return tuple(i for i, c in enumerate(self.circular) if c)

    @property
    def inner(self):
        """Coordinates integrated by the inner rule: the direction effects,
        which are narrow and close to Gaussian once the others are fixed."""
        return tuple(i for i, (t, _) in enumerate(self.targets) if t == "mu")

    @property
    def outer(self):
        """The concentration and weight effects (the sinh-trapezoid rule):
        their likelihood can flatten out into a tail bounded only by the
        population distribution."""
        return tuple(i for i, (t, _) in enumerate(self.targets) if t != "mu")


def concentration(B, name, x):
    """Kappa from the linear predictor ``x``, by the inverse link ``name``."""
    xp = B.xp
    if name == "softplus":
        return B.softplus(x)
    if name == "exp":
        return xp.exp(xp.minimum(x, 80.0 if B.dtype == xp.float32 else 700.0))
    if name == "identity":
        return x
    raise ValueError(f"unknown kappa_link {name!r}")


def log_integrand(B, st: Structure, data, theta):
    """log (likelihood x population density) for each pair.

    ``data`` holds the pair batch (leading axis P): ``y``, ``mask`` (P, N);
    ``mu``, ``eta`` and, with logits, ``logit`` (P, N, K), or (P, 1, K) when
    constant within each group, which saves evaluating the inverse link and
    the Bessel function per observation; ``X``, per effect, None for an
    intercept or the (P, N) covariate; ``kb`` (P, n_circular) von Mises
    concentrations, or the SDs of wrapped Normal ones; ``L``
    (P, n_normal, n_normal) Cholesky factors.
    ``theta`` is (..., P, E): any leading node axes broadcast.
    """
    xp = B.xp
    E = st.n_effects
    value = [None] * E
    if st.circular_index:
        for a, i in enumerate(st.circular_index):
            value[i] = theta[..., i]
    if st.normal_index:
        z = xp.stack([theta[..., i] for i in st.normal_index], axis=-1)   # (..., P, En)
        v = xp.einsum("...pj,pij->...pi", z, data["L"])
        for a, i in enumerate(st.normal_index):
            value[i] = v[..., a]

    def shifted(base, target, k):
        out = base[..., k]
        for i, (t, c) in enumerate(st.targets):
            if t == target and c == k:
                x = data["X"][i]
                out = out + value[i][..., None] * (1.0 if x is None else x)
        return out

    y = data["y"]
    terms = []
    for k in range(st.n_components):
        m = shifted(data["mu"], "mu", k)
        kappa = concentration(B, st.link, shifted(data["eta"], "kappa", k))
        terms.append(kappa * (xp.cos(y - m) - 1.0) - xp.log(B.i0e(kappa)) - LOG_2PI)
    if st.n_components == 1 and st.uniform:
        # von Mises-uniform: w = sigmoid(logit), without stacking per observation.
        lg = shifted(data["logit"], "weight", 0) if st.has_logit else xp.zeros_like(terms[0])
        per_obs = xp.logaddexp(-B.softplus(-lg) + terms[0], -B.softplus(lg) - LOG_2PI)
    elif st.has_logit or st.uniform or st.n_components > 1:
        logits = [shifted(data["logit"], "weight", k) if st.has_logit
                  else xp.zeros_like(terms[0]) for k in range(st.n_components)]
        if st.uniform:
            logits.append(xp.zeros_like(logits[0]))
            terms.append(xp.full_like(terms[0], -LOG_2PI))
        # Components without an effect keep their base shape: broadcast first.
        logits = xp.broadcast_arrays(*logits)
        terms = xp.broadcast_arrays(*terms)
        logw = B.log_softmax(xp.stack(logits, axis=-1), axis=-1)
        per_obs = B.logsumexp(logw + xp.stack(terms, axis=-1), axis=-1)
    else:
        per_obs = terms[0]
    ll = xp.sum(xp.where(data["mask"], per_obs, 0.0), axis=-1)

    for a, i in enumerate(st.circular_index):
        kb = data["kb"][..., a]
        b = theta[..., i]
        if st.wrapped and st.wrapped[i]:
            b = (b + math.pi) % (2 * math.pi) - math.pi
            copies = [-0.5 * ((b + 2 * math.pi * turn) / kb) ** 2
                      for turn in range(-st.turns, st.turns + 1)]
            ll = (ll + B.logsumexp(xp.stack(copies, axis=0), axis=0) - xp.log(kb)
                  - 0.5 * LOG_2PI)
        else:
            ll = ll + kb * (xp.cos(b) - 1.0) - LOG_2PI - xp.log(B.i0e(kb))
    for i in st.normal_index:
        ll = ll - 0.5 * theta[..., i] ** 2 - 0.5 * LOG_2PI
    return ll


def structure_from_effects(effects, n_components, uniform, has_logit, link, *,
                           independent=True, widest=0.0) -> Structure:
    """The :class:`Structure` of a list of :class:`GroupEffect`. An
    ``independent`` Normal direction intercept is integrated over one turn as a
    wrapped Normal, whose copies are summed as far as ``widest``, the largest
    SD, needs."""
    wrapped = tuple(independent and e.target == "mu" and e.x is None and not e.circular
                    for e in effects)
    return Structure(n_components=int(n_components), uniform=bool(uniform),
                     has_logit=bool(has_logit), link=str(link),
                     targets=tuple((e.target, int(e.component)) for e in effects),
                     circular=tuple(bool(e.circular) or w for e, w in zip(effects, wrapped)),
                     wrapped=wrapped, turns=math.ceil(10 * widest / (2 * math.pi)))


def check_structure(st: Structure) -> Optional[str]:
    """A reason the structure cannot be integrated, or None."""
    for t, k in st.targets:
        if k >= st.n_components:
            return f"an effect targets component {k}, but there are {st.n_components}"
        if t == "weight" and not st.has_logit:
            return "a weight effect needs weight logits (weight_eta)"
    if st.n_components == 1 and st.has_logit and not st.uniform:
        return "weight logits with one component need the uniform component"
    return None
