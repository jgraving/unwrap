"""Densities and component probabilities of von Mises mixtures.

The functions take posterior draws of the parameters, from any model. Two
mixtures are covered. The von Mises-uniform mixture (vMU) has a von Mises
component for directed headings and a uniform one, and
:func:`directed_probability` computes the probability that a heading came from the
von Mises component. A mixture of several von Mises components needs its
components in the same order in every draw (:func:`sort_components`,
:func:`sort_vonmises_mixture`) before they are summarized.

The mixtures as model likelihoods are in :mod:`unwrap.families` (Bambi) and
:mod:`unwrap.distributions` (PyMC).
"""
import numpy as np
import pandas as pd
from scipy.special import ive, logsumexp
import xarray as xr

from unwrap.intervals import linear_hdi
from unwrap.link import inverse_logit
from unwrap.vonmises import log_i0, vonmises_logpdf

__all__ = [
    "directed_probability",
    "summarize_directed",
    "directed_log_ratio",
    "sort_components",
    "sort_vonmises_mixture",
    "mixture_log_density",
    "mixture_alignment",
    "compare_directions",
    "vonmises_uniform_logpdf",
    "vonmises_mixture_logpdf",
    "LOG_UNIFORM",
]

LOG_UNIFORM = -np.log(2 * np.pi)
"""Log density of the uniform distribution on the circle, ``-log(2 * pi)``."""


def vonmises_uniform_logpdf(y, mu, kappa, w):
    """Log density of the von Mises-uniform mixture (vMU).

    The density is ``w * VonMises(mu, kappa) + (1 - w) * Uniform``.

    Parameters
    ----------
    y : array_like
        Headings in radians.
    mu : array_like
        Mean direction of the von Mises component, in radians.
    kappa : array_like
        Concentration of the von Mises component.
    w : array_like
        Mixture weight of the von Mises component, from 0 to 1.

    Returns
    -------
    numpy.ndarray
        The log density. The arguments are broadcast against each other.

    See Also
    --------
    unwrap.families.VonMisesUniform : The mixture as a Bambi family.
    unwrap.distributions.VonMisesUniformMixture : The mixture in PyMC.

    Examples
    --------
    A uniform component keeps the density away from zero on the far side of the
    mean direction:

    >>> import numpy as np
    >>> from unwrap.mixture import vonmises_uniform_logpdf
    >>> np.exp(vonmises_uniform_logpdf([0, np.pi], mu=0, kappa=5, w=0.8)).round(4)
    array([0.7255, 0.0319])
    """
    w = np.asarray(w, float)
    with np.errstate(divide="ignore"):   # a weight of 0 or 1 drops a component
        return np.logaddexp(np.log(w) + vonmises_logpdf(y, mu, kappa),
                            np.log1p(-w) + LOG_UNIFORM)


def vonmises_mixture_logpdf(y, mu, kappa, w):
    """Log density of a mixture of von Mises components.

    Parameters
    ----------
    y : array_like
        Headings in radians.
    mu : array_like
        Mean directions in radians, with the components along the last axis.
    kappa : array_like
        Concentrations, with the components along the last axis.
    w : array_like
        Weights, with the components along the last axis. They are divided by their
        sum.

    Returns
    -------
    numpy.ndarray
        The log density. ``y`` is broadcast against the axes of the parameters
        before the last one.

    See Also
    --------
    mixture_log_density : The average density over several directions.
    unwrap.families.VonMisesMixture : Two components as a Bambi family.

    Examples
    --------
    Two components at 0° and 90°, at three headings:

    >>> import numpy as np
    >>> from unwrap.mixture import vonmises_mixture_logpdf
    >>> y = np.radians([0, 45, 90])
    >>> np.exp(vonmises_mixture_logpdf(y, mu=[0, np.pi / 2], kappa=[4, 4], w=[0.7, 0.3])).round(3)
    array([0.542, 0.238, 0.241])
    """
    w = np.asarray(w, float)
    w = w / w.sum(axis=-1, keepdims=True)
    y = np.asarray(y, float)[..., None]
    with np.errstate(divide="ignore"):
        return np.logaddexp.reduce(np.log(w) + vonmises_logpdf(y, mu, kappa), axis=-1)


def sort_components(fit, by, dim="component", *, start=-np.pi):
    """Put the components of a mixture in the same order in every draw.

    Swapping two components leaves the likelihood of a mixture unchanged. Chains
    can therefore settle with the components in different orders, and one chain can
    switch between them (label switching). R-hat, means and intervals of a single
    component then mix the draws of two. Sorting every draw by one parameter gives
    each component the same meaning in all of them.

    Parameters
    ----------
    fit : DataTree or xarray.Dataset
        A fit with a ``posterior`` group, or the posterior alone.
    by : str
        Variable to sort by, such as the mean directions of the population. It must
        have the dimensions ``chain``, ``draw`` and ``dim``, and no others.
    dim : str
        Dimension of the components.
    start : float, optional
        ``by`` is an angle, and the components are ordered counterclockwise from
        ``start``, in radians. Choose a direction far from every component, so that
        none crosses it from one draw to the next. With ``None``, they are ordered
        by the plain value, for a concentration or a weight.

    Returns
    -------
    DataTree or xarray.Dataset
        A copy of ``fit`` with every posterior variable that has the dimension
        ``dim`` sorted. The other variables are unchanged.

    Raises
    ------
    ValueError
        If ``by`` has other dimensions than ``chain``, ``draw`` and ``dim``.

    See Also
    --------
    sort_vonmises_mixture : The same for a Bambi fit with two components.

    Notes
    -----
    A parameter that belongs to the components but has no dimension ``dim``, such
    as the logit of the first weight, cannot be sorted. Leave it out of convergence
    checks and summaries, and store the weights of all components instead.

    Examples
    --------
    The second draw has the two components in the other order:

    >>> import numpy as np, xarray as xr
    >>> from unwrap.mixture import sort_components
    >>> dims = ("chain", "draw", "component")
    >>> posterior = xr.Dataset({"mu": (dims, [[[0.1, 2.0], [2.1, 0.2]]]),
    ...                         "w": (dims, [[[0.7, 0.3], [0.4, 0.6]]])})
    >>> ordered = sort_components(posterior, by="mu")
    >>> ordered["mu"].values
    array([[[0.1, 2. ],
            [0.2, 2.1]]])
    >>> ordered["w"].values
    array([[[0.7, 0.3],
            [0.6, 0.4]]])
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
    draws where the second component comes first, the coefficients of ``mu1`` and
    ``kappa1`` change places with those of ``mu2`` and ``kappa2``, and the
    coefficients of the weight change their sign, because ``w`` becomes ``1 - w``.
    The result is a fit of the same model, so ``model.predict`` works on it.

    Parameters
    ----------
    fit : DataTree
        The fit, with a ``posterior`` group.
    by : str
        Coefficient of the first mean direction to sort by, under its name in the
        formula of the response. It must be a single number per draw.
    start : float
        The components are ordered counterclockwise from this direction, in
        radians. Choose one far from both components, so that neither crosses it
        from one draw to the next.

    Returns
    -------
    DataTree
        A copy of ``fit`` with sorted posterior draws. The other groups, such as the
        log-likelihood, are the same for either order.

    Raises
    ------
    ValueError
        If the components have different terms in their formulas, or ``by`` has more
        than one value per draw.

    See Also
    --------
    sort_components : For components along a dimension, as in a PyMC model.
    unwrap.families.VonMisesMixture : The family.

    Notes
    -----
    Both components need the same terms in their formulas, and ``w`` its default
    logit link.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.mixture import sort_vonmises_mixture
    >>> fit = model.fit()  # doctest: +SKIP
    >>> fit = sort_vonmises_mixture(fit, by="Intercept", start=-np.pi / 2)  # doctest: +SKIP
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
    """Log density of a von Mises mixture at the directions a hypothesis predicts.

    With several directions, it is the logarithm of the average density over them.

    Parameters
    ----------
    directions : float or sequence of float
        The predicted direction in radians, or all of them if the hypothesis
        predicts several, such as ``[-np.pi / 2, np.pi / 2]`` for left or right.
    mu : array_like
        Mean directions in radians, with the components along the last axis.
    kappa : array_like
        Concentrations, with the components along the last axis.
    w : array_like
        Weights, with the components along the last axis.

    Returns
    -------
    numpy.ndarray
        The log density, with the axes of the parameters before the last one, such
        as posterior draws and groups.

    See Also
    --------
    compare_directions : A table that compares several hypotheses.
    mixture_alignment : The expected cosine instead of the density.

    Examples
    --------
    Two draws of a mixture with components near -90° and 90°:

    >>> import numpy as np
    >>> from unwrap.mixture import mixture_log_density
    >>> mu = np.radians([[-85, 92], [-95, 90]])
    >>> kappa, w = np.full((2, 2), 6.0), np.full((2, 2), 0.5)
    >>> mixture_log_density([-np.pi / 2, np.pi / 2], mu, kappa, w).round(3)
    array([-0.752, -0.751])
    >>> mixture_log_density(0.0, mu, kappa, w).round(3)
    array([-5.824, -6.274])
    """
    log_density = [vonmises_mixture_logpdf(direction, mu, kappa, w)
                   for direction in np.atleast_1d(directions)]
    return logsumexp(log_density, axis=0) - np.log(len(log_density))


def mixture_alignment(direction, mu, w, kappa=None, *, axial=False):
    """Expected cosine between a direction and the headings of a von Mises mixture.

    It is 1 when all headings point in the direction, 0 for uniform headings and -1
    when all point the opposite way.

    Parameters
    ----------
    direction : float or array_like
        The direction in radians.
    mu : array_like
        Mean directions in radians, with the components along the last axis.
    w : array_like
        Weights, with the components along the last axis. They must sum to one.
    kappa : array_like, optional
        Concentrations, with the components along the last axis. Without them, the
        cosine is taken at the mean directions of the components and ignores how
        much the headings scatter around them.
    axial : bool
        Count ``direction`` and its opposite as the same, by doubling the angles.

    Returns
    -------
    numpy.ndarray
        The expected cosine, with the axes of the parameters before the last one.

    See Also
    --------
    mixture_log_density : The density at a direction.
    unwrap.predictive.alignment : The mean cosine of observed headings.

    Examples
    --------
    Two components at 0° and 180° have no alignment with 0°, but they lie along the
    same axis:

    >>> import numpy as np
    >>> from unwrap.mixture import mixture_alignment
    >>> mu, w, kappa = [0, np.pi], [0.5, 0.5], [10, 10]
    >>> round(float(mixture_alignment(0.0, mu, w, kappa)), 3)
    0.0
    >>> round(float(mixture_alignment(0.0, mu, w, kappa, axial=True)), 3)
    0.81
    """
    order = 2 if axial else 1
    cosine = np.cos(order * (np.asarray(mu, float) - direction))
    if kappa is not None:
        cosine = cosine * ive(order, kappa) / ive(0, kappa)
    return np.sum(w * cosine, axis=-1)


def compare_directions(log_densities, *, prob=0.90):
    """Compare the directions that several hypotheses predict.

    A hypothesis has support if the fitted model gives its direction a higher
    density than uniform headings would.

    Parameters
    ----------
    log_densities : dict of str to array_like
        The log density of the model at the direction of each hypothesis, with the
        shape ``(draws,)`` or ``(draws, groups)``. Compute it with
        :func:`mixture_log_density` for a mixture and with
        :func:`unwrap.vonmises.vonmises_logpdf` for a single von Mises.
    prob : float
        Probability mass of the highest density interval (HDI).

    Returns
    -------
    pandas.DataFrame
        One row per hypothesis, or per hypothesis and group:

        - ``group``: position of the group, if the densities have groups;
        - ``hypothesis``: its name;
        - ``density``, ``lo``, ``hi``: posterior median and HDI of the density. The
          HDI is computed on the log scale;
        - ``above_uniform``: posterior probability that the density is higher than
          that of uniform headings, ``1 / (2 * pi)``;
        - ``highest``: posterior probability that the density is the highest of all
          hypotheses.

    See Also
    --------
    mixture_log_density : Log density of a mixture at one or several directions.

    Examples
    --------
    Draws of a von Mises with a mean direction near 20°, compared with two
    hypotheses:

    >>> import numpy as np
    >>> from unwrap.mixture import compare_directions
    >>> from unwrap.vonmises import vonmises_logpdf
    >>> rng = np.random.default_rng(1)
    >>> mu, kappa = rng.normal(np.radians(20), 0.1, 1000), rng.normal(3, 0.3, 1000)
    >>> table = compare_directions({"north": vonmises_logpdf(0.0, mu, kappa),
    ...                             "east": vonmises_logpdf(np.pi / 2, mu, kappa)})
    >>> print(table.round(2).to_string(index=False))
    hypothesis  density   lo   hi  above_uniform  highest
         north     0.54 0.47 0.65           1.00      1.0
          east     0.09 0.05 0.14           0.02      0.0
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
    """Log ratio of the von Mises density to the uniform density at a heading.

    It equals ``kappa * cos(y - mu) - log(I0(kappa))``. The mixture weight does not
    enter.

    Parameters
    ----------
    y : array_like
        Headings in radians.
    mu : array_like
        Mean direction of the von Mises component, in radians.
    kappa : array_like
        Concentration of the von Mises component.

    Returns
    -------
    numpy.ndarray
        The log ratio. Above zero the von Mises component explains the heading
        better, below zero the uniform component does.

    See Also
    --------
    directed_probability : The ratio and the mixture weight as a probability.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.mixture import directed_log_ratio
    >>> directed_log_ratio(np.radians([0, 45, 90]), mu=0.0, kappa=4.0).round(2)
    array([ 1.58,  0.4 , -2.42])
    """
    kappa = np.asarray(kappa, float)
    return kappa * np.cos(np.asarray(y, float) - np.asarray(mu, float)) - log_i0(kappa)


def directed_probability(y, mu, kappa, w=0.5):
    """Posterior probability that a heading came from the von Mises component of a vMU.

    With the fitted mixture weight ``w``, this is the posterior component
    probability, also called the responsibility. The default ``w=0.5`` gives the
    components equal prior odds. The result then compares only how well they explain
    the heading, and is 0.5 when they explain it equally well.

    Parameters
    ----------
    y : array_like
        Headings in radians.
    mu : array_like
        Mean direction of the von Mises component, in radians.
    kappa : array_like
        Concentration of the von Mises component.
    w : array_like
        Mixture weight of the von Mises component. The default 0.5 makes the headings
        of groups with different weights comparable. Give the fitted weight to include
        how often headings are directed.

    Returns
    -------
    numpy.ndarray
        The probability, from 0 to 1.

    See Also
    --------
    summarize_directed : The probability with its uncertainty, for each heading.
    unwrap.segmentation.find_segments : Runs of steps that are probably directed.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.mixture import directed_probability
    >>> directed_probability(np.radians([0, 45, 90, 180]), mu=0.0, kappa=4.0, w=0.8).round(2)
    array([0.95, 0.86, 0.26, 0.01])
    """
    w = np.asarray(w, float)
    with np.errstate(divide="ignore"):
        return inverse_logit(np.log(w) - np.log1p(-w) + directed_log_ratio(y, mu, kappa))


def summarize_directed(y, mu, kappa, w=0.5, *, prob=0.90):
    """Summarize the probability that each heading is directed over posterior draws.

    The probability (:func:`directed_probability`) is computed in each draw and then
    summarized, so the result includes the uncertainty of the parameters and their
    correlations.

    Parameters
    ----------
    y : array_like
        One heading per observation, in radians.
    mu, kappa : array_like
        Mean direction and concentration of the von Mises component, with the
        draws along the first axis and one column per heading, or a single column that
        all headings share.
    w : array_like
        Mixture weight of the von Mises component, in the same shape, or one number.
        The default 0.5 gives the components equal prior odds.
    prob : float
        Probability mass of the highest density interval (HDI).

    Returns
    -------
    table : pandas.DataFrame
        One row per heading:

        - ``mean``, ``lo``, ``hi``: posterior mean and HDI of the probability;
        - ``favoured``: posterior probability that the von Mises component explains
          the heading better than the uniform one.
    draws : numpy.ndarray
        The probability in every draw, ``(draws, headings)``.

    See Also
    --------
    unwrap.segmentation.find_segments : Runs of consecutive directed steps, from the
        column ``favoured``.
    unwrap.posterior.graph_response_params : ``mu``, ``kappa`` and ``w`` of a Bambi
        fit.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.mixture import summarize_directed
    >>> rng = np.random.default_rng(1)
    >>> mu = rng.normal(0.0, 0.1, (1000, 1))
    >>> kappa = rng.normal(4.0, 0.4, (1000, 1))
    >>> table, draws = summarize_directed(np.radians([0, 60, 180]), mu, kappa)
    >>> print(table.round(2).to_string(index=False))
     mean   lo   hi  favoured
     0.83 0.81 0.84      1.00
     0.39 0.25 0.52      0.09
     0.00 0.00 0.00      0.00
    >>> draws.shape
    (1000, 3)
    """
    y = np.asarray(y, float).reshape(-1)
    draws = np.asarray(directed_probability(y[None, :], mu, kappa, w))
    favoured = np.asarray(directed_log_ratio(y[None, :], mu, kappa)) > 0
    lo, hi = linear_hdi(draws, prob, axis=0, skipna=True)
    table = pd.DataFrame({"mean": draws.mean(axis=0), "lo": lo, "hi": hi,
                          "favoured": favoured.mean(axis=0)})
    return table, draws
