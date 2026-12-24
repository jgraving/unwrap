"""Bambi families for circular data beyond the built-in ``"vonmises"``.

:func:`VonMisesUniform` is the von Mises–uniform mixture (vMU): some headings
are directed and the rest are uniform around the circle.
:func:`TwoVonMises` is the mixture of two von Mises components: headings
around two directions.
"""
import bambi as bmb

from unwrap.distributions import TwoVonMisesMixture, VonMisesUniformMixture
from unwrap.link.bambi import LINKS
from unwrap.prior import CircularUniformPrior

__all__ = ["VonMisesUniform", "TwoVonMises"]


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
    family = _family("vonmises_uniform", "VonMisesUniformMixture", VonMisesUniformMixture,
                     {"mu": "identity", "kappa": LINKS["softplus"], "w": "logit"}, link)
    family.set_default_priors({"kappa": bmb.Prior("HalfNormal", sigma=10.0),
                               "w": bmb.Prior("Beta", alpha=2.0, beta=2.0)})
    return family


def TwoVonMises(link=None):
    """Bambi family of a mixture of two von Mises components, for headings
    around two directions.

    Its parameters are the mean directions ``mu1`` (the response formula) and
    ``mu2``, the concentrations ``kappa1`` and ``kappa2``, and the weight ``w``
    of the first component. Each takes its own formula, with predictors and
    group-specific terms::

        model = bmb.Model(
            bmb.Formula("heading ~ x + (1 | animal)",
                        "mu2 ~ x + (1 | animal)",
                        "kappa1 ~ x", "kappa2 ~ x",
                        "w ~ x + (1 | animal)"),
            data, family=TwoVonMises(), priors=priors)

    The links are identity for the directions, softplus for the
    concentrations and logit for ``w``; ``link`` replaces any of them. Without
    a formula of their own, ``mu2`` is a single direction with a uniform prior,
    ``kappa1`` and ``kappa2`` have the prior ``HalfNormal(10)`` and ``w`` has
    ``Beta(2, 2)``.

    The two components can swap without changing the likelihood. Unless the
    priors tell them apart, put them in one order with
    :func:`unwrap.mixture.sort_two_vonmises` before looking at the fit.
    """
    family = _family("two_vonmises", "TwoVonMisesMixture", TwoVonMisesMixture,
                     {"mu1": "identity", "mu2": "identity", "kappa1": LINKS["softplus"],
                      "kappa2": LINKS["softplus"], "w": "logit"}, link)
    family.set_default_priors({"mu2": CircularUniformPrior(),
                               "kappa1": bmb.Prior("HalfNormal", sigma=10.0),
                               "kappa2": bmb.Prior("HalfNormal", sigma=10.0),
                               "w": bmb.Prior("Beta", alpha=2.0, beta=2.0)})
    return family


def _family(name, likelihood, dist, links, link):
    """A Bambi family whose first parameter takes the response formula."""
    unknown = set(link or {}) - set(links)
    if unknown:
        raise ValueError(f"unknown parameters in link: {sorted(unknown)}; "
                         f"this family has {sorted(links)}")
    return bmb.Family(name, bmb.Likelihood(likelihood, params=list(links),
                                           parent=next(iter(links)), dist=dist),
                      {**links, **(link or {})})
