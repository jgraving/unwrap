"""A hidden Markov model of headings that switch between directed and undirected movement.

This module is experimental: its functions and their arguments may still change.

The von Mises-uniform mixture (:class:`unwrap.families.VonMisesUniform`) says that
each step of a trajectory is directed (von Mises) or undirected (uniform),
independently of the other steps. In the hidden Markov model (HMM), a step keeps the
component of the previous step with the probability ``persistence``, and otherwise
draws a new one, which is the von Mises component with the probability ``w``. So
``w`` is the long-run share of directed steps, the same quantity as the weight of the
mixture, and with a persistence of 0 the HMM is the mixture.

The functions sum over every possible sequence of components. They are written in
JAX, so that a model in `NumPyro <https://num.pyro.ai>`_ can add
:func:`log_likelihood` with ``numpyro.factor``. The `check of the bat
study <https://github.com/jgraving/unwrap/tree/main/notebooks/bat_homing/checks/hmm>`_
has such a model, with effects of a treatment and of the individual on all four
parameters.

The posterior can have several modes, because a long stretch of steps in one
direction can be explained as directed movement with another mean direction. Check
the convergence of every fit (:func:`unwrap.diagnostics.check_convergence`), and start
each mean direction near the mean of the headings.
"""
from __future__ import annotations

from typing import NamedTuple

import numpy as np

try:
    import jax
    import jax.numpy as jnp
except ImportError as error:
    raise ImportError("unwrap.hmm needs JAX: pip install jax") from error

__all__ = ["Runs", "pack_runs", "log_likelihood", "predict_directed", "smooth_directed",
           "simulate_switching"]

LOG_2PI = float(np.log(2 * np.pi))


class Runs(NamedTuple):
    """The order of the steps, as :func:`pack_runs` returns it.

    The runs are packed into columns of equal length, so that one pass goes along all
    columns at once.

    Attributes
    ----------
    cell : numpy.ndarray
        The position of the step in each cell, ``(length, columns)``, and -1 in cells
        without a step.
    start : numpy.ndarray
        Whether a cell holds the first step of a run, ``(length, columns)``.
    """

    cell: np.ndarray
    start: np.ndarray


def pack_runs(run):
    """Prepare the order of the steps for the functions of this module.

    Parameters
    ----------
    run : array_like
        The run of each step, ``(steps,)``: an uninterrupted stretch of steps of one
        trajectory. The steps of a run must be in consecutive rows, in the order they
        were recorded. The first step of a run does not depend on earlier steps, so
        start a new run at every gap and for every trajectory.

    Returns
    -------
    Runs
        The layout of the steps. The longest run sets its length, and shorter runs share
        columns.

    Raises
    ------
    ValueError
        If the steps of a run are not in consecutive rows.

    Examples
    --------
    >>> from unwrap.hmm import pack_runs
    >>> pack_runs([0, 0, 0, 1, 2, 2]).cell
    array([[0, 4],
           [1, 5],
           [2, 3]])
    """
    run = np.asarray(run)
    if run.ndim != 1 or len(run) == 0:
        raise ValueError(f"run needs one value per step, got the shape {run.shape}")
    first = np.flatnonzero(np.r_[True, run[1:] != run[:-1]])
    size = np.diff(np.r_[first, len(run)])
    if len(first) != len(np.unique(run)):
        raise ValueError("the steps of a run must be in consecutive rows")
    # each run goes whole into the first column with enough room, longest first
    length, columns, used = size.max(), [], []
    for k in np.argsort(-size, kind="stable"):
        column = next((c for c, n in enumerate(used) if n + size[k] <= length), None)
        if column is None:
            column = len(columns)
            columns.append([])
            used.append(0)
        columns[column].append(k)
        used[column] += size[k]
    cell = np.full((length, len(columns)), -1)
    start = np.zeros_like(cell, dtype=bool)
    for c, members in enumerate(columns):
        at = 0
        for k in members:
            cell[at:at + size[k], c] = np.arange(first[k], first[k] + size[k])
            start[at, c] = True
            at += size[k]
    return Runs(cell, start)


def directed_ratio(y, mu, kappa):
    """The von Mises density of each heading over the uniform density."""
    log_i0 = jnp.log(jax.scipy.special.i0e(kappa)) + kappa
    return jnp.exp(kappa * jnp.cos(y - mu) - log_i0)


def per_step(y, *parameters):
    """The headings and the parameters as JAX arrays with one value per step."""
    y = jnp.asarray(y, float)
    return y, *(jnp.broadcast_to(jnp.asarray(p, float), y.shape) for p in parameters)


def to_steps(values, runs, n):
    """The values of the cells in the order of the steps."""
    # cells without a step get an index beyond the end, which mode="drop" ignores
    cell = jnp.ravel(runs.cell)
    index = jnp.where(cell >= 0, cell, n)
    return jnp.zeros(n, values.dtype).at[index].set(values.ravel(), mode="drop")


def forward(ratio, w, persistence, runs):
    """The forward algorithm along every column of ``runs``.

    Returns, for each cell, the probability that the step is directed given the
    earlier steps of its run, and the density of the step given them, relative to a
    uniform heading (1 in cells without a step).
    """
    empty = runs.cell < 0
    ratio, w, persistence = (jnp.where(empty, fill, v[runs.cell])
                             for v, fill in ((ratio, 1.0), (w, 0.5), (persistence, 0.0)))

    def step(filtered, now):
        ratio, w, persistence, start = now
        directed = jnp.where(start, w, persistence * filtered[0] + (1 - persistence) * w)
        undirected = jnp.where(start, 1 - w,
                               persistence * filtered[1] + (1 - persistence) * (1 - w))
        density = directed * ratio + undirected
        return (directed * ratio / density, undirected / density), (directed, density)

    half = jnp.full(runs.cell.shape[1], 0.5, ratio.dtype)
    _, (directed, density) = jax.lax.scan(step, (half, half),
                                          (ratio, w, persistence, runs.start | empty))
    return directed, density


def log_likelihood(y, mu, kappa, w, persistence, runs):
    """Log-likelihood of the headings under the hidden Markov model.

    Parameters
    ----------
    y : array_like
        Heading of each step in radians, ``(steps,)``.
    mu : array_like
        Mean direction of the von Mises component, in radians: one number, or one per
        step. For one value per individual, index it with the individual of each step,
        as in ``mu[individual]``.
    kappa : array_like
        Concentration of the von Mises component, one number or one per step.
    w : array_like
        Mixture weight of the von Mises component, which is the long-run share of
        directed steps, one number or one per step.
    persistence : array_like
        Probability that a step keeps the component of the previous step without
        drawing a new one, one number or one per step. With 0 the steps are
        independent.
    runs : Runs
        The order of the steps, from :func:`pack_runs`.

    Returns
    -------
    jax.Array
        The log-likelihood of all steps together, one number.

    See Also
    --------
    unwrap.mixture.vonmises_uniform_logpdf : The same without dependence between steps.

    Notes
    -----
    A new draw can give the same component again. A directed bout therefore ends at a
    step with the probability ``(1 - persistence) * (1 - w)``, and an undirected one
    with ``(1 - persistence) * w``. The mean length of a bout in steps is one over
    this.

    JAX uses single precision by default. Sample with double precision
    (``jax.config.update("jax_enable_x64", True)``).

    Examples
    --------
    Undirected steps followed by directed ones are more likely if the components
    persist:

    >>> import numpy as np
    >>> from unwrap.hmm import log_likelihood, pack_runs
    >>> y = np.radians([170, -120, 95, 140, 5, -10, 0, 15])
    >>> runs = pack_runs(np.zeros(8))
    >>> [round(float(log_likelihood(y, 0.0, 5.0, 0.5, p, runs)), 2) for p in (0.0, 0.8)]
    [-12.99, -11.56]
    """
    y, mu, kappa, w, persistence = per_step(y, mu, kappa, w, persistence)
    _, density = forward(directed_ratio(y, mu, kappa), w, persistence, runs)
    return jnp.log(density).sum() - len(y) * LOG_2PI


def predict_directed(y, mu, kappa, w, persistence, runs):
    """Probability that each step is directed, given the earlier steps of its run.

    It does not use the heading of the step itself, so it is the mixture weight that
    the model predicts for the step. Use it for residuals and one-step predictions.

    Parameters
    ----------
    y : array_like
        Heading of each step in radians, ``(steps,)``.
    mu : array_like
        Mean direction of the von Mises component, in radians, one number or one per
        step.
    kappa : array_like
        Concentration of the von Mises component, one number or one per step.
    w : array_like
        Mixture weight of the von Mises component, one number or one per step.
    persistence : array_like
        Probability that a step keeps the component of the previous step without
        drawing a new one, one number or one per step.
    runs : Runs
        The order of the steps, from :func:`pack_runs`.

    Returns
    -------
    jax.Array
        One probability per step. It is ``w`` for the first step of a run.

    See Also
    --------
    smooth_directed : The probability given all steps of the run.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.hmm import pack_runs, predict_directed
    >>> y = np.radians([170, -120, 95, 140, 5, -10, 0, 15])
    >>> p = predict_directed(y, 0.0, 5.0, 0.5, 0.8, pack_runs(np.zeros(8)))
    >>> np.asarray(p, float).round(2)
    array([0.5 , 0.1 , 0.1 , 0.1 , 0.1 , 0.4 , 0.72, 0.85])
    """
    y, mu, kappa, w, persistence = per_step(y, mu, kappa, w, persistence)
    directed, _ = forward(directed_ratio(y, mu, kappa), w, persistence, runs)
    return to_steps(directed, runs, len(y))


def smooth_directed(y, mu, kappa, w, persistence, runs):
    """Probability that each step is directed, given all steps of its run.

    It uses the steps before and after each step (forward-backward algorithm). There is
    no smoothing window: the persistence sets how much the neighboring steps count.

    Parameters
    ----------
    y : array_like
        Heading of each step in radians, ``(steps,)``.
    mu : array_like
        Mean direction of the von Mises component, in radians, one number or one per
        step.
    kappa : array_like
        Concentration of the von Mises component, one number or one per step.
    w : array_like
        Mixture weight of the von Mises component, one number or one per step.
    persistence : array_like
        Probability that a step keeps the component of the previous step without
        drawing a new one, one number or one per step.
    runs : Runs
        The order of the steps, from :func:`pack_runs`.

    Returns
    -------
    jax.Array
        One probability per step.

    See Also
    --------
    predict_directed : The probability given only the earlier steps.
    unwrap.mixture.directed_probability : The same from the heading of the step alone.
    unwrap.segmentation.find_segments : Runs of steps with a high probability.

    Notes
    -----
    To summarize a fit, calculate the probabilities in every posterior draw, for
    example with ``jax.vmap``, and average them.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.hmm import pack_runs, smooth_directed
    >>> y = np.radians([170, -120, 95, 140, 5, -10, 0, 15])
    >>> p = smooth_directed(y, 0.0, 5.0, 0.5, 0.8, pack_runs(np.zeros(8)))
    >>> np.asarray(p, float).round(2)
    array([0.  , 0.  , 0.  , 0.  , 0.8 , 0.95, 0.98, 0.96])
    """
    y, mu, kappa, w, persistence = per_step(y, mu, kappa, w, persistence)
    ratio = directed_ratio(y, mu, kappa)
    predicted, _ = forward(ratio, w, persistence, runs)
    empty = runs.cell < 0
    here, w, persistence = (jnp.where(empty, fill, v[runs.cell])
                            for v, fill in ((ratio, 1.0), (w, 0.5), (persistence, 0.0)))
    # a run ends where the next cell starts another one or is empty
    ends = jnp.concatenate([(runs.start | empty)[1:], jnp.ones((1, empty.shape[1]), bool)])

    def step(later, now):
        """``later`` is proportional to the density of the later steps of the run
        given each component at the next step, times the next step's own density."""
        ratio, w, persistence, ends = now
        fresh = w * later[0] + (1 - w) * later[1]
        directed = jnp.where(ends, 1.0, persistence * later[0] + (1 - persistence) * fresh)
        undirected = jnp.where(ends, 1.0, persistence * later[1] + (1 - persistence) * fresh)
        total = directed * ratio + undirected
        return (directed * ratio / total, undirected / total), directed / (directed + undirected)

    half = jnp.full(empty.shape[1], 0.5, here.dtype)
    _, after = jax.lax.scan(step, (half, half), (here, w, persistence, ends), reverse=True)
    directed, undirected = predicted * here * after, (1 - predicted) * (1 - after)
    return to_steps(directed / (directed + undirected), runs, len(y))


def simulate_switching(run, mu, kappa, w, persistence, rng):
    """Simulate headings from the hidden Markov model.

    Parameters
    ----------
    run : array_like
        The run of each step, ``(steps,)``, as in :func:`pack_runs`.
    mu : array_like
        Mean direction of the von Mises component, in radians, one number or one per
        step.
    kappa : array_like
        Concentration of the von Mises component, one number or one per step.
    w : array_like
        Mixture weight of the von Mises component, one number or one per step.
    persistence : array_like
        Probability that a step keeps the component of the previous step without
        drawing a new one, one number or one per step.
    rng : numpy.random.Generator
        Random number generator.

    Returns
    -------
    y : numpy.ndarray
        Heading of each step in radians, from -pi to pi.
    directed : numpy.ndarray
        Whether each step came from the von Mises component.

    Examples
    --------
    >>> import numpy as np
    >>> from unwrap.hmm import simulate_switching
    >>> rng = np.random.default_rng(1)
    >>> y, directed = simulate_switching(np.zeros(5000), 0.0, 5.0, 0.7, 0.9, rng)
    >>> bool(abs(directed.mean() - 0.7) < 0.05)
    True
    """
    run = np.asarray(run)
    n = len(run)
    mu, kappa, w, persistence = (np.broadcast_to(p, n) for p in (mu, kappa, w, persistence))
    first = np.r_[True, run[1:] != run[:-1]]
    fresh = first | (rng.random(n) >= persistence)
    drawn = rng.random(n) < w
    # a step without a new draw keeps the component of the last one
    directed = drawn[np.maximum.accumulate(np.where(fresh, np.arange(n), 0))]
    heading = np.where(directed, rng.vonmises(mu, kappa), rng.uniform(-np.pi, np.pi, n))
    return np.angle(np.exp(1j * heading)), directed
