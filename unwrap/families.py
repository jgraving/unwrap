"""Bambi families for circular data beyond the built-in ``"vonmises"``.

:func:`VonMisesUniform` is the von Mises–uniform mixture (vMU): some headings
are directed and the rest are uniform around the circle.
"""
import bambi as bmb

from unwrap.distributions import VonMisesUniformMixture
from unwrap.link.bambi import LINKS

__all__ = ["VonMisesUniform"]


def VonMisesUniform(link=None):
    """Bambi family of the von Mises–uniform mixture.

    Its parameters are the directed component's mean direction ``mu`` (the
    response formula) and concentration ``kappa``, and its weight ``w``, the
    fraction of directed headings. Each takes its own formula, with predictors
    and group-specific terms::

        model = bmb.Model(
            bmb.Formula("heading ~ x + (1 | animal)",
                        "kappa ~ x + (1 | animal)",
                        "w ~ x + (1 | animal)"),
            data, family=VonMisesUniform(), priors=priors)

    The links are identity for ``mu``, softplus for ``kappa`` and logit for
    ``w``; ``link`` replaces any of them, for example ``{"kappa": "log"}``.
    Without a formula of their own, ``kappa`` and ``w`` are single parameters
    with the priors ``HalfNormal(10)`` and ``Beta(2, 2)``.
    """
    links = {"mu": "identity", "kappa": LINKS["softplus"], "w": "logit"}
    unknown = set(link or {}) - set(links)
    if unknown:
        raise ValueError(f"unknown parameters in link: {sorted(unknown)}; "
                         f"this family has {sorted(links)}")
    family = bmb.Family(
        "vonmises_uniform",
        bmb.Likelihood("VonMisesUniformMixture", params=["mu", "kappa", "w"],
                       parent="mu", dist=VonMisesUniformMixture),
        {**links, **(link or {})})
    family.set_default_priors({"kappa": bmb.Prior("HalfNormal", sigma=10.0),
                               "w": bmb.Prior("Beta", alpha=2.0, beta=2.0)})
    return family
