"""Integrals of a group's likelihood over its own effects (leave-one-group-out).

The public entry points are :func:`unwrap.loo.group_marginal_log_likelihood`
and :func:`unwrap.loo.loo_group_marginal`, which take a list of
:class:`GroupEffect`. This package holds the pieces.

For one von Mises component with a direction offset and concentration
effects:

* ``single_vonmises``: the headings by group, the chunks of draws, and the
  integral on a fixed grid over the prior;
* ``adaptive``: the log integrand, its modes and the rules around them
  (``adaptive_jax`` is the JAX version);
* ``normal_direction``: a Normal direction offset, integrated over the circle.

For general group effects:

* ``general``: the public arguments as arrays of one shape and a list of
  effects;
* ``effects``: :class:`GroupEffect`, the specification of one effect;
* ``likelihood``: the log integrand (von Mises, von Mises-uniform and
  K-component von Mises mixtures);
* ``rules``: mode finding and the integration rules (nested sinh-trapezoid /
  Gauss-Hermite, quasi-Monte Carlo importance sampling);
* ``backend``: the JAX (compiled, GPU) and NumPy array backends;
* ``engine``: batching over (draw, group) pairs and rule selection.
"""
from .effects import GroupEffect  # noqa: F401
from .engine import marginal_log_likelihood  # noqa: F401
