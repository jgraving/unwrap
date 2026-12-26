"""Densities and component probabilities of von Mises mixtures, from posterior draws.

:func:`vonmises_uniform_logpdf` and :func:`vonmises_mixture_logpdf` are the
two mixtures' densities.

For a mixture of several von Mises components, :func:`sort_components` puts
the components in the same order in every draw (:func:`sort_vonmises_mixture` for
a Bambi model with two components), :func:`mixture_log_density`
and :func:`mixture_alignment` measure how well the mixture fits a direction
that a hypothesis predicts, and :func:`compare_directions` puts several
hypotheses in one table.

For the von Mises–uniform mixture,
:func:`directed_log_ratio` compares how well its two components explain a
heading, :func:`directed_probability` adds the mixture weight and gives the
posterior component probability of the von Mises component (the probability that
the heading came from it, given its angle), and :func:`summarize_directed`
summarizes both over the draws of any fit.

The matching distributions for a model are in :mod:`unwrap.distributions`,
and the Bambi family in :mod:`unwrap.families`.
"""
import numpy as np
import pandas as pd
from scipy.special import ive, logsumexp
import xarray as xr

from unwrap.intervals import linear_hdi
from unwrap.link import inverse_logit
from unwrap.vonmises import log_i0, vonmises_logpdf

__all__ = [
    "LOG_UNIFORM",
    "vonmises_uniform_logpdf",
    "vonmises_mixture_logpdf",
    "sort_components",
    "sort_vonmises_mixture",
    "mixture_log_density",
    "mixture_alignment",
    "compare_directions",
    "directed_log_ratio",
    "directed_probability",
    "summarize_directed",
]

#: Log density of the uniform circle, ``-log(2 pi)``.
LOG_UNIFORM = -np.log(2 * np.pi)


def vonmises_uniform_logpdf(y, mu, kappa, w):
    """Log density at ``y`` of ``w * VonMises(mu, kappa) + (1 - w) * Uniform``.

    ``w`` is the mixture weight of the von Mises component. The arguments
    broadcast against each other.
    """
    w = np.asarray(w, float)
    with np.errstate(divide="ignore"):   # a weight of 0 or 1 drops a component
        return np.logaddexp(np.log(w) + vonmises_logpdf(y, mu, kappa),
                            np.log1p(-w) + LOG_UNIFORM)


def vonmises_mixture_logpdf(y, mu, kappa, w):
    """Log density at ``y`` of a mixture of von Mises components.

    The components are the last axis of ``mu``, ``kappa`` and ``w``; ``y``
    broadcasts against the axes before it. ``w`` is rescaled to sum to one.
    """
    w = np.asarray(w, float)
    w = w / w.sum(axis=-1, keepdims=True)
    y = np.asarray(y, float)[..., None]
    with np.errstate(divide="ignore"):
        return np.logaddexp.reduce(np.log(w) + vonmises_logpdf(y, mu, kappa), axis=-1)


def sort_components(fit, by, dim="component", *, start=-np.pi):
    """Put the components of a mixture in the same order in every draw.

    Swapping two components leaves a mixture's likelihood unchanged, so
    chains can settle with them in different orders, and a chain can switch.
    R-hat, means and intervals of one component then mix two. Sorting every
    draw by one parameter gives each component the same meaning throughout.

    Parameters
    ----------
    fit : fit with a ``posterior`` group, or xarray.Dataset
        A fit, or its posterior alone. The components are along the dimension ``dim`` (with PyMC,
        ``dims="component"``).
    by : str
        Variable to sort by, with the dimensions ``chain``, ``draw`` and
        ``dim`` only, such as the population's mean directions.
    dim : str
        Dimension of the components.
    start : float or None
        ``by`` is an angle, and components are ordered counterclockwise from
        ``start`` (radians). Choose a direction far from every component, so
        that none crosses it from draw to draw. ``None`` sorts by the plain
        value, for a concentration or a weight.

    Returns
    -------
    fit or xarray.Dataset
        A copy of ``fit`` in which every posterior variable along ``dim`` is
        sorted. The other variables are as they were. A parameter that belongs to the components but
        has no ``dim``, such as the logit of the first weight, cannot be
        sorted: leave it out of convergence checks and summaries, and store
        the weights of all components instead.
    """
    if not isinstance(fit, xr.Dataset):
        out = fit.copy()
        group = fit["posterior"]
        out["posterior"] = type(group)(sort_components(
            group.to_dataset() if hasattr(group, "to_dataset") else group,
            by, dim, start=start))
        return out
    posterior = fit
    if set(posterior[by].dims) != {"chain", "draw", dim}:
        raise ValueError(f"{by!r} must have the dimensions chain, draw and {dim}, "
                         f"not {posterior[by].dims}")
    key = posterior[by]
    if start is not None:
        key = (key - start) % (2 * np.pi)
    order = xr.apply_ufunc(np.argsort, key, input_core_dims=[[dim]],
                           output_core_dims=[[dim]])

    def reorder(values):
        others = [d for d in values.dims if d not in order.dims]
        index = order.expand_dims({d: values.sizes[d] for d in others}).transpose(*values.dims)
        return values.copy(data=np.take_along_axis(
            values.to_numpy(), index.to_numpy(), values.get_axis_num(dim)))

    return posterior.assign({name: reorder(values) for name, values in posterior.items()
                             if dim in values.dims})


def sort_vonmises_mixture(fit, by="Intercept", *, start=-np.pi):
    """Put the two components of a Bambi fit in the same order in every draw.

    For a model with the family :func:`unwrap.families.VonMisesMixture`. In the
    draws where the second component comes first, every coefficient of
    ``mu1`` and ``kappa1`` changes places with the same one of ``mu2`` and
    ``kappa2``, and the coefficients of the weight change sign, because
    ``w`` becomes ``1 - w``. The result is a fit of the same model, so
    ``model.predict`` works on it.

    Parameters
    ----------
    fit : fit with a ``posterior`` group
    by : str
        Coefficient of the mean direction to sort by, such as ``"Intercept"``,
        by its name in the response formula. It must be a single number per draw.
    start : float
        Components are ordered counterclockwise from this direction
        (radians). Choose one far from both, so that neither crosses it from
        draw to draw.

    Returns
    -------
    A copy of ``fit`` with sorted ``posterior`` draws. The log-likelihood and
    the predicted headings are the same for either order.

    Both components need the same terms in their formulas, and ``w`` its
    default logit link.
    """
    group = fit["posterior"]
    posterior = group.to_dataset() if hasattr(group, "to_dataset") else group
    swapped = _swapped_names(posterior)
    if posterior[by].ndim != 2:
        raise ValueError(f"{by!r} has the dimensions {posterior[by].dims}; sort by a "
                         "coefficient with one value per draw")
    first, second = posterior[by], posterior[swapped[by]]
    swap = (second - start) % (2 * np.pi) < (first - start) % (2 * np.pi)

    def sort(name, values):
        if name in swapped:
            # the same term of the other component, whose dimensions have its name
            other = values.copy(data=posterior[swapped[name]].transpose(
                "chain", "draw", ...).to_numpy())
        elif "|" in name and name.endswith("_sigma"):      # the spread of the groups' weights
            return values
        else:
            other = 1 - values if name == "w" else -values
        return xr.where(swap, other, values, keep_attrs=True).transpose(*values.dims)

    out = fit.copy()
    out["posterior"] = type(group)(posterior.assign(
        {name: sort(name, values.transpose("chain", "draw", ...))
         for name, values in posterior.items()}))
    return out


def _swapped_names(posterior):
    """The variable of the other component for each variable of a two-component fit."""
    names = set(posterior.data_vars)
    pairs = {}
    for name in names:
        if name.startswith("mu2_"):
            pairs[name] = name.removeprefix("mu2_")
        elif name == "mu2":                    # predicted, or a direction without a formula
            pairs[name] = "mu1" if "mu1" in names else "Intercept"
        elif name == "kappa2" or name.startswith("kappa2_"):
            pairs[name] = "kappa1" + name.removeprefix("kappa2")
    pairs |= {first: second for second, first in pairs.items()}
    unpaired = [name for name in names
                if name != "w" and not name.startswith("w_") and pairs.get(name) not in names]
    if unpaired or not pairs or set(pairs) - names:
        raise ValueError("the two components need the same terms in their formulas; "
                         f"without a counterpart: {sorted(unpaired + list(set(pairs) - names))}")
    return pairs


def mixture_log_density(directions, mu, kappa, w):
    """Log density of a von Mises mixture at one direction, or its average
    density over several.

    Give a hypothesis that predicts two directions, such as left or right,
    both of them: ``[-np.pi / 2, np.pi / 2]``. The components are the last
    axis of ``mu``, ``kappa`` and ``w``, and the result has the axes before
    it, such as posterior draws and individuals.
    """
    log_density = [vonmises_mixture_logpdf(direction, mu, kappa, w)
                   for direction in np.atleast_1d(directions)]
    return logsumexp(log_density, axis=0) - np.log(len(log_density))


def mixture_alignment(direction, mu, w, kappa=None, *, axial=False):
    """Expected cosine between ``direction`` and the headings of a von Mises
    mixture: 1 when all point there and 0 for uniform headings.

    Without ``kappa``, the cosine is taken at the components' mean directions,
    which ignores how much headings scatter around them. ``axial=True``
    counts ``direction`` and its opposite as the same, by doubling the angles.
    The components are the last axis of ``mu``, ``w`` and ``kappa``.
    """
    order = 2 if axial else 1
    cosine = np.cos(order * (np.asarray(mu, float) - direction))
    if kappa is not None:
        cosine = cosine * ive(order, kappa) / ive(0, kappa)
    return np.sum(w * cosine, axis=-1)


def compare_directions(log_densities, *, prob=0.90):
    """Compare the directions that several hypotheses predict.

    ``log_densities`` maps each hypothesis to the log density that the model
    gives its direction, with the posterior draws along the first axis and,
    optionally, one column per group. :func:`mixture_log_density` computes it
    for a mixture and :func:`unwrap.vonmises.vonmises_logpdf` for a single von
    Mises.

    Returns a table with one row per hypothesis (and group): the median
    ``density`` and its ``prob`` HDI (``lo``, ``hi``), both computed on the
    log scale, ``above_uniform``, the posterior probability that the density
    is higher than that of uniform headings, and ``highest``, the probability
    that it is the highest among the hypotheses.
    """
    names = list(log_densities)
    values = np.stack([np.asarray(log_densities[name], float) for name in names])
    by_group = values.ndim == 3
    values = values.reshape(*values.shape[:2], -1)
    best = np.argmax(values, axis=0)
    tables = []
    for i, name in enumerate(names):
        lo, hi = linear_hdi(values[i], prob, axis=0)
        tables.append(pd.DataFrame({
            "group": np.arange(values.shape[2]), "hypothesis": name,
            "density": np.exp(np.median(values[i], axis=0)),
            "lo": np.exp(lo), "hi": np.exp(hi),
            "above_uniform": (values[i] > LOG_UNIFORM).mean(axis=0),
            "highest": (best == i).mean(axis=0)}))
    table = pd.concat(tables, ignore_index=True)
    return table if by_group else table.drop(columns="group")


def directed_log_ratio(y, mu, kappa):
    """Log density of ``y`` under the von Mises component minus its log
    density under the uniform one: ``kappa * cos(y - mu) - log I0(kappa)``.

    Zero means that both explain the heading equally well, and a positive
    value favours the von Mises component. The mixture weight does not enter.
    """
    kappa = np.asarray(kappa, float)
    return kappa * np.cos(np.asarray(y, float) - np.asarray(mu, float)) - log_i0(kappa)


def directed_probability(y, mu, kappa, w=0.5):
    """Probability that heading ``y`` came from the von Mises component of a
    von Mises–uniform mixture, whose mixture weight is ``w``.

    This is the posterior component probability, also called the responsibility,
    when ``w`` is the fitted mixture weight. The default ``w=0.5`` gives the
    components equal prior odds. The result then compares only how well they
    explain the heading, so animals or groups with different mixture weights can
    be compared.
    """
    w = np.asarray(w, float)
    with np.errstate(divide="ignore"):
        return inverse_logit(np.log(w) - np.log1p(-w) + directed_log_ratio(y, mu, kappa))


def summarize_directed(y, mu, kappa, w=0.5, *, prob=0.90):
    """Summary of :func:`directed_probability` over posterior draws.

    ``mu``, ``kappa`` and ``w`` have the draws along the first axis and one
    column per heading in ``y`` (or a single column that all headings share).
    The probability is computed within each draw and then summarized, so the
    parameters' uncertainty and their correlations carry through.

    Returns ``(table, draws)``. The table has a row per heading: ``mean``,
    the ``prob`` HDI as ``lo`` and ``hi``, and ``favoured``, the posterior
    probability that the von Mises component explains the heading better than
    the uniform one. ``draws`` has shape ``(draws, headings)``.
    """
    y = np.asarray(y, float).reshape(-1)
    draws = np.asarray(directed_probability(y[None, :], mu, kappa, w))
    favoured = np.asarray(directed_log_ratio(y[None, :], mu, kappa)) > 0
    lo, hi = linear_hdi(draws, prob, axis=0, skipna=True)
    table = pd.DataFrame({"mean": draws.mean(axis=0), "lo": lo, "hi": hi,
                          "favoured": favoured.mean(axis=0)})
    return table, draws
