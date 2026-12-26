"""Bambi families for circular data beyond the built-in ``"vonmises"``.

- :func:`VonMisesUniform` is the von Mises–uniform mixture (vMU), for data in
  which only some headings are directed.
- :func:`VonMisesMixture` is a mixture of two von Mises components, for
  headings around two directions.
- :func:`MarginalVonMises` is for groups of headings, with the mean direction
  of every group integrated out of the likelihood.

Pass a family to ``bmb.Model(family=...)``. Every parameter of a family can have
a formula with predictors and group-specific terms.
"""
import bambi as bmb
import numpy as np
import pytensor.tensor as pt
import xarray as xr

from unwrap import distributions
from unwrap.circular import wrap_pi
from unwrap.link.bambi import LINKS
from unwrap.prior import CircularUniformPrior

__all__ = ["VonMisesUniform", "VonMisesMixture", "MarginalVonMises",
           "draw_group_directions"]


def VonMisesUniform(link=None):
    """Bambi family of the von Mises–uniform mixture.

    A heading comes from the von Mises component with probability ``w``, its mixture
    weight, and otherwise from the uniform component. The von Mises component has the
    mean direction ``mu`` and the concentration ``kappa``, and describes the directed
    headings.

    Parameters
    ----------
    link : dict, optional
        Links that replace the default ones, for example ``{"kappa": "log"}``. The
        defaults are identity for ``mu``, softplus for ``kappa`` and logit for
        ``w``.

    Returns
    -------
    bambi.Family
        The family. Its parameters are ``mu`` (the formula of the response),
        ``kappa`` and ``w``. Without a formula, ``kappa`` has the prior
        ``HalfNormal(10)`` and ``w`` the prior ``Beta(2, 2)``.

    Raises
    ------
    ValueError
        If ``link`` names a parameter that the family does not have.

    See Also
    --------
    unwrap.mixture.summarize_directed : The probability that each heading is
        directed.
    unwrap.distributions.VonMisesUniformMixture : The same mixture for PyMC.

    Examples
    --------
    Each parameter depends on a predictor and differs among individuals:

    >>> import bambi as bmb
    >>> import numpy as np
    >>> import pandas as pd
    >>> from unwrap.families import VonMisesUniform
    >>> rng = np.random.default_rng(1)
    >>> data = pd.DataFrame({
    ...     "heading": rng.vonmises(0.0, 2.0, size=60),
    ...     "x": rng.normal(size=60),
    ...     "individual": np.repeat(["a", "b", "c"], 20),
    ... })
    >>> model = bmb.Model(
    ...     bmb.Formula("heading ~ x + (1 | individual)",
    ...                 "kappa ~ x + (1 | individual)",
    ...                 "w ~ x + (1 | individual)"),
    ...     data, family=VonMisesUniform())
    >>> idata = model.fit()  # doctest: +SKIP
    """
    family = _family("vonmises_uniform", "VonMisesUniformMixture",
                     distributions.VonMisesUniformMixture,
                     {"mu": "identity", "kappa": LINKS["softplus"], "w": "logit"}, link)
    family.set_default_priors({"kappa": bmb.Prior("HalfNormal", sigma=10.0),
                               "w": bmb.Prior("Beta", alpha=2.0, beta=2.0)})
    return family


def VonMisesMixture(link=None):
    """Bambi family of a mixture of two von Mises components.

    Parameters
    ----------
    link : dict, optional
        Links that replace the default ones, for example ``{"kappa1": "log"}``.
        The defaults are identity for the directions, softplus for the
        concentrations and logit for ``w``.

    Returns
    -------
    bambi.Family
        The family. Its parameters are the mean directions ``mu1`` (the formula of
        the response) and ``mu2``, the concentrations ``kappa1`` and ``kappa2``,
        and the mixture weight ``w`` of component 1. Without a formula, ``mu2`` has
        a uniform prior, ``kappa1`` and ``kappa2`` have the prior
        ``HalfNormal(10)`` and ``w`` has the prior ``Beta(2, 2)``.

    Raises
    ------
    ValueError
        If ``link`` names a parameter that the family does not have.

    See Also
    --------
    unwrap.mixture.sort_vonmises_mixture : Puts the components of a fit in one
        order.
    unwrap.distributions.VonMisesMixture : Any number of components, for PyMC.

    Notes
    -----
    The likelihood stays the same when the two components swap. Unless the priors
    distinguish them, sort the components of a fit before checking or summarizing
    it.

    Examples
    --------
    >>> import bambi as bmb
    >>> import numpy as np
    >>> import pandas as pd
    >>> from unwrap.families import VonMisesMixture
    >>> rng = np.random.default_rng(1)
    >>> side = rng.choice([-1.0, 1.0], size=100)
    >>> data = pd.DataFrame({
    ...     "heading": rng.vonmises(side, 8.0),
    ...     "x": rng.normal(size=100),
    ... })
    >>> model = bmb.Model(bmb.Formula("heading ~ 1", "w ~ x"), data,
    ...                   family=VonMisesMixture())
    >>> idata = model.fit()  # doctest: +SKIP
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
    parameter of each component, as Bambi passes them. ``w`` is the mixture
    weight of component 1."""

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
    """Bambi family of groups of headings, with their mean directions integrated out.

    A group is a set of headings with a common mean direction, such as the headings
    of one individual in one condition. The mean directions of the groups have a
    von Mises distribution around ``mu`` with concentration ``kappa_mu``, and the
    headings of a group a von Mises distribution around its mean direction with
    concentration ``kappa``.

    Parameters
    ----------
    link : dict, optional
        Links that replace the default ones, for example ``{"kappa": "log"}``. The
        defaults are identity for ``mu`` and softplus for both concentrations.

    Returns
    -------
    bambi.Family
        The family. Its parameters are ``mu`` (the formula of the response),
        ``kappa`` and ``kappa_mu``. Without a formula, ``kappa`` and ``kappa_mu``
        have the prior ``HalfNormal(10)``.

    Raises
    ------
    ValueError
        If ``link`` names a parameter that the family does not have.

    See Also
    --------
    unwrap.circular.resultant_vectors : Makes the table of groups.
    draw_group_directions : Draws the mean directions after sampling.
    unwrap.distributions.MarginalVonMises : The same distribution for PyMC.

    Notes
    -----
    Every row of the data is one group. The response is ``c(n, C, S)``: the number
    of headings, and the sums of their cosines and sines. A predictor has one value
    per group, so it cannot differ between the headings of one group.

    The sampler does not have to draw the mean directions of the groups, which
    makes sampling easier when ``kappa_mu`` is large or uncertain.
    `Marginal von Mises models
    <https://circularstats.org/unwrap/math/marginal-von-mises/>`_ explains when
    to use the family.

    Examples
    --------
    >>> import bambi as bmb
    >>> import numpy as np
    >>> import pandas as pd
    >>> from unwrap.circular import resultant_vectors
    >>> from unwrap.families import MarginalVonMises
    >>> rng = np.random.default_rng(1)
    >>> data = pd.DataFrame({
    ...     "individual": np.repeat(np.arange(8), 10),
    ...     "treatment": np.repeat(["control", "treated"], 40),
    ...     "heading": rng.vonmises(np.repeat(rng.vonmises(0.0, 4.0, size=8), 10), 3.0),
    ... })
    >>> groups = resultant_vectors(data, "heading", by=["individual", "treatment"])
    >>> model = bmb.Model(
    ...     bmb.Formula("c(n, C, S) ~ treatment", "kappa ~ treatment",
    ...                 "kappa_mu ~ treatment"),
    ...     groups, family=MarginalVonMises())
    >>> idata = model.fit()  # doctest: +SKIP
    """
    family = _family("marginal_vonmises", "MarginalVonMises", distributions.MarginalVonMises,
                     {"mu": "identity", "kappa": LINKS["softplus"],
                      "kappa_mu": LINKS["softplus"]}, link, _MarginalFamily)
    family.set_default_priors({"kappa": bmb.Prior("HalfNormal", sigma=10.0),
                               "kappa_mu": bmb.Prior("HalfNormal", sigma=10.0)})
    return family


def draw_group_directions(mu, kappa, kappa_mu, C, S, seed=None):
    """Draw the mean direction of each group after fitting a marginal model.

    A model with the family :func:`MarginalVonMises` does not sample the mean
    directions of the groups. This function draws them from their distribution,
    given the headings of the group and the parameters of the model.

    Parameters
    ----------
    mu, kappa, kappa_mu : array_like
        Posterior draws of the parameters, with the groups on the last axis.
    C, S : array_like
        Sums of the cosines and sines of the headings of every group, as in the
        table of :func:`unwrap.circular.resultant_vectors`.
    seed : int, optional
        Seed of the random numbers.

    Returns
    -------
    numpy.ndarray
        One mean direction per draw and group, in ``[-π, π)``.

    Examples
    --------
    Two groups and three posterior draws:

    >>> import numpy as np
    >>> from unwrap.families import draw_group_directions
    >>> mu = np.zeros((3, 2))
    >>> kappa = np.full((3, 2), 4.0)
    >>> kappa_mu = np.full((3, 2), 1.0)
    >>> draws = draw_group_directions(mu, kappa, kappa_mu, C=[9.0, 0.5], S=[1.0, 8.0], seed=1)
    >>> draws.round(1)
    array([[-0.1,  1.3],
           [ 0.3,  1.7],
           [ 0. ,  1.3]])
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
