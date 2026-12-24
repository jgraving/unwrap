"""Densities and component membership of von Mises mixtures, from posterior draws.

:func:`vonmises_uniform_logpdf` and :func:`vonmises_mixture_logpdf` are the
two mixtures' densities. The rest is for the von Mises–uniform mixture:
:func:`directed_log_ratio` compares how well its two components explain a
heading, :func:`directed_probability` adds the mixture weight and gives the
probability that a heading is directed, and :func:`summarize_directed`
summarizes both over the draws of any fit.

The matching distributions for a model are in :mod:`unwrap.distributions`,
and the Bambi family in :mod:`unwrap.families`.
"""
import numpy as np
import pandas as pd

from unwrap.intervals import linear_hdi
from unwrap.link import inverse_logit
from unwrap.vonmises import log_i0, vonmises_logpdf

__all__ = [
    "LOG_UNIFORM",
    "vonmises_uniform_logpdf",
    "vonmises_mixture_logpdf",
    "directed_log_ratio",
    "directed_probability",
    "summarize_directed",
]

#: Log density of the uniform circle, ``-log(2 pi)``.
LOG_UNIFORM = -np.log(2 * np.pi)


def vonmises_uniform_logpdf(y, mu, kappa, w):
    """Log density at ``y`` of ``w * VonMises(mu, kappa) + (1 - w) * Uniform``.

    ``w`` is the weight of the directed (von Mises) component. The arguments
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


def directed_log_ratio(y, mu, kappa):
    """Log density of ``y`` under the von Mises component minus its log
    density under the uniform one: ``kappa * cos(y - mu) - log I0(kappa)``.

    Zero means that both explain the heading equally well, and a positive
    value favours the directed component. The mixture weight does not enter.
    """
    kappa = np.asarray(kappa, float)
    return kappa * np.cos(np.asarray(y, float) - np.asarray(mu, float)) - log_i0(kappa)


def directed_probability(y, mu, kappa, w=0.5):
    """Probability that heading ``y`` came from the directed component of a
    von Mises–uniform mixture with directed weight ``w``.

    This is the component's responsibility. With the default ``w=0.5`` it
    compares the components alone, which makes headings of animals or groups
    with different weights comparable.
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
    probability that the directed component explains the heading better than
    the uniform one. ``draws`` has shape ``(draws, headings)``.
    """
    y = np.asarray(y, float).reshape(-1)
    draws = np.asarray(directed_probability(y[None, :], mu, kappa, w))
    favoured = np.asarray(directed_log_ratio(y[None, :], mu, kappa)) > 0
    lo, hi = linear_hdi(draws, prob, axis=0, skipna=True)
    table = pd.DataFrame({"mean": draws.mean(axis=0), "lo": lo, "hi": hi,
                          "favoured": favoured.mean(axis=0)})
    return table, draws
