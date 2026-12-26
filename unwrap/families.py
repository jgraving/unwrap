"""Bambi families for circular data beyond the built-in ``"vonmises"``.

:func:`VonMisesUniform` is the von Mises–uniform mixture (vMU): some headings
are directed and the rest are uniform around the circle.
:func:`VonMisesMixture` is the mixture of two von Mises components: headings
around two directions. :func:`MarginalVonMises` is the von Mises distribution
of a whole group of headings (all headings of one individual, for example),
with the group's mean direction integrated out.
"""
import bambi as bmb
import numpy as np
import pandas as pd
import pytensor.tensor as pt
import xarray as xr

from unwrap import distributions
from unwrap.circular import wrap_pi
from unwrap.link.bambi import LINKS
from unwrap.prior import CircularUniformPrior

__all__ = ["VonMisesUniform", "VonMisesMixture", "MarginalVonMises", "resultant_vectors",
           "draw_group_directions"]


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
    family = _family("vonmises_uniform", "VonMisesUniformMixture",
                     distributions.VonMisesUniformMixture,
                     {"mu": "identity", "kappa": LINKS["softplus"], "w": "logit"}, link)
    family.set_default_priors({"kappa": bmb.Prior("HalfNormal", sigma=10.0),
                               "w": bmb.Prior("Beta", alpha=2.0, beta=2.0)})
    return family


def VonMisesMixture(link=None):
    """Bambi family of a mixture of two von Mises components, for headings
    around two directions.

    It is :class:`unwrap.distributions.VonMisesMixture` with two components.
    Its parameters are the mean directions ``mu1`` (the response formula) and
    ``mu2``, the concentrations ``kappa1`` and ``kappa2``, and the weight ``w``
    of the first component. Each takes its own formula, with predictors and
    group-specific terms::

        model = bmb.Model(
            bmb.Formula("heading ~ x + (1 | animal)",
                        "mu2 ~ x + (1 | animal)",
                        "kappa1 ~ x", "kappa2 ~ x",
                        "w ~ x + (1 | animal)"),
            data, family=VonMisesMixture(), priors=priors)

    The links are identity for the directions, softplus for the
    concentrations and logit for ``w``; ``link`` replaces any of them. Without
    a formula of their own, ``mu2`` is a single direction with a uniform prior,
    ``kappa1`` and ``kappa2`` have the prior ``HalfNormal(10)`` and ``w`` has
    ``Beta(2, 2)``.

    The two components can swap without changing the likelihood. Unless the
    priors tell them apart, put them in one order with
    :func:`unwrap.mixture.sort_vonmises_mixture` before looking at the fit.
    """
    family = _family("vonmises_mixture", "VonMisesMixture", _TwoComponents,
                     {"mu1": "identity", "mu2": "identity", "kappa1": LINKS["softplus"],
                      "kappa2": LINKS["softplus"], "w": "logit"}, link)
    family.set_default_priors({"mu2": CircularUniformPrior(),
                               "kappa1": bmb.Prior("HalfNormal", sigma=10.0),
                               "kappa2": bmb.Prior("HalfNormal", sigma=10.0),
                               "w": bmb.Prior("Beta", alpha=2.0, beta=2.0)})
    return family


class _TwoComponents:
    """:class:`unwrap.distributions.VonMisesMixture` with one argument per
    parameter of each component, as Bambi passes them. ``w`` is the weight of
    the first component."""

    def __new__(cls, name, w, mu1, mu2, kappa1, kappa2, **kwargs):
        return distributions.VonMisesMixture(
            name, *cls._by_component(w, mu1, mu2, kappa1, kappa2), **kwargs)

    @classmethod
    def dist(cls, w, mu1, mu2, kappa1, kappa2, **kwargs):
        return distributions.VonMisesMixture.dist(
            *cls._by_component(w, mu1, mu2, kappa1, kappa2), **kwargs)

    @staticmethod
    def _by_component(w, mu1, mu2, kappa1, kappa2):
        w, mu1, mu2, kappa1, kappa2 = pt.broadcast_arrays(w, mu1, mu2, kappa1, kappa2)
        return [pt.stack(pair, axis=-1) for pair in ((w, 1 - w), (mu1, mu2), (kappa1, kappa2))]


def MarginalVonMises(link=None):
    """Bambi family of the headings of a group, such as all headings of one
    individual in one condition, with the group's mean direction integrated out.

    The headings of a group are von Mises around the group's own mean
    direction, and the mean directions of the groups are von Mises around
    ``mu``::

        direction ~ VonMises(mu, kappa_mu)
        heading   ~ VonMises(direction, kappa)

    Each row of the data is one group. The response has three columns: the
    number of headings ``n`` and the sums ``C`` and ``S`` of their cosines and
    sines. :func:`resultant_vectors` makes this table::

        groups = resultant_vectors(data, "heading", by=["animal", "treatment"])
        model = bmb.Model(
            bmb.Formula("c(n, C, S) ~ treatment",
                        "kappa ~ treatment + (1 | animal)",
                        "kappa_mu ~ treatment"),
            groups, family=MarginalVonMises(), priors=priors)

    ``mu`` (the response formula) is the mean direction of the population,
    ``kappa`` the concentration of the headings within a group, and
    ``kappa_mu`` the concentration of the mean directions between groups. The
    predictors can differ between groups, but not between the headings of one
    group.

    The links are identity for ``mu`` and softplus for both concentrations;
    ``link`` replaces any of them. Without a formula of their own, ``kappa``
    and ``kappa_mu`` are single parameters with the prior ``HalfNormal(10)``.

    The sampler does not draw the mean directions, so a large or uncertain
    ``kappa_mu`` does not slow it down. :func:`draw_group_directions` draws
    them afterwards.
    """
    family = _family("marginal_vonmises", "MarginalVonMises", distributions.MarginalVonMises,
                     {"mu": "identity", "kappa": LINKS["softplus"],
                      "kappa_mu": LINKS["softplus"]}, link, _MarginalFamily)
    family.set_default_priors({"kappa": bmb.Prior("HalfNormal", sigma=10.0),
                               "kappa_mu": bmb.Prior("HalfNormal", sigma=10.0)})
    return family


def resultant_vectors(data, angle, by):
    """Resultant vector of each group of angles, the table that
    :func:`MarginalVonMises` is fitted to.

    ``data`` has one row per angle, ``angle`` names its column of angles in
    radians, and ``by`` names the columns that define a group, as one name
    or a list. A group is all angles that share a mean direction, such as one
    individual in one condition. Every predictor of the model has to be in
    ``by``, because it needs one value per group::

        groups = resultant_vectors(data, "heading", by=["animal", "treatment"])

    Returns one row per group, sorted by the columns of ``by``: these columns,
    the number of angles ``n``, and the resultant vector ``(C, S)``, the sums of
    the cosines and sines of the angles. A missing angle or label is an error.
    """
    by = [by] if isinstance(by, str) else list(by)
    reserved = {"n", "C", "S"} & set(by)
    if reserved:
        raise ValueError(f"rename the columns {sorted(reserved)}: the result uses these names")
    angles = data[angle].to_numpy(float)
    if not np.isfinite(angles).all():
        raise ValueError(f"{int((~np.isfinite(angles)).sum())} angles are missing or infinite; "
                         "leave them out first")
    unlabelled = int(data[by].isna().any(axis=1).sum())
    if unlabelled:
        raise ValueError(f"{unlabelled} angles have no label in {by}; leave them out first")
    sums = pd.DataFrame({"n": 1, "C": np.cos(angles), "S": np.sin(angles)}, index=data.index)
    return (pd.concat([data[by], sums], axis=1)
            .groupby(by, observed=True)[["n", "C", "S"]].sum().reset_index())


def draw_group_directions(mu, kappa, kappa_mu, C, S, seed=None):
    """Mean direction of each group, drawn given the parameters of a
    :func:`MarginalVonMises` model.

    ``mu``, ``kappa`` and ``kappa_mu`` are posterior draws with the groups on
    the last axis, and ``C`` and ``S`` the sums of the cosines and sines of
    each group's headings. Returns radians in ``[-pi, pi)``, in the shape of
    the draws.
    """
    x = kappa * np.asarray(C, float) + kappa_mu * np.cos(mu)
    y = kappa * np.asarray(S, float) + kappa_mu * np.sin(mu)
    return wrap_pi(np.random.default_rng(seed).vonmises(np.arctan2(y, x), np.hypot(x, y)))


class _MarginalFamily(bmb.Family):
    def posterior_predictive(self, model, posterior, random_seed=None, **kwargs):
        """The sums of ``n`` simulated headings for each group, from a new mean
        direction in every draw. ``n`` is the observed number."""
        data = kwargs.get("data")
        term = model.response_term
        n = np.asarray(term.data if data is None else term.evaluate_new_data(data))[:, 0].astype(int)
        params, coords = self._make_dist_kwargs_and_coords(model, posterior)
        rng = np.random.default_rng(random_seed)
        shape = np.broadcast_shapes(*(np.shape(v) for v in params.values()), (len(n),))
        mu, kappa, kappa_mu = (np.broadcast_to(params[k], shape) for k in ("mu", "kappa", "kappa_mu"))
        direction = rng.vonmises(mu, kappa_mu)
        out = np.empty(shape + (3,))
        out[..., 0] = n
        for i, size in enumerate(n):
            heading = rng.vonmises(direction[..., i, None], kappa[..., i, None],
                                   shape[:-1] + (size,))
            out[..., i, 1] = np.cos(heading).sum(axis=-1)
            out[..., i, 2] = np.sin(heading).sum(axis=-1)
        name = term.alias or term.name
        dim = f"{name}_extra_dim_0"
        return xr.DataArray(out, dims=[*coords, dim], coords={**coords, dim: np.arange(3)})


def _family(name, likelihood, dist, links, link, family=bmb.Family):
    """A Bambi family whose first parameter takes the response formula."""
    unknown = set(link or {}) - set(links)
    if unknown:
        raise ValueError(f"unknown parameters in link: {sorted(unknown)}; "
                         f"this family has {sorted(links)}")
    return family(name, bmb.Likelihood(likelihood, params=list(links),
                                       parent=next(iter(links)), dist=dist),
                  {**links, **(link or {})})
