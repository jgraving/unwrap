"""Circular distributions for PyMC models.

A distribution is a random variable inside a model context:
``VonMisesMixture("y", w, mu, kappa, observed=y)``. Its method ``dist``
returns the distribution without a name or a model, for ``pm.draw`` and
``pm.logp``. Angles are in radians.

:mod:`unwrap.families` has the mixtures and the marginal von Mises
distribution as families for Bambi formulas.
"""
import pymc as pm
import pytensor
import pytensor.tensor as pt
import numpy as np

__all__ = ["CircularUniform", "VonMisesUniformMixture", "VonMisesMixture", "MarginalVonMises",
           "log_i0"]

# A very small concentration, which makes a von Mises uniform on the circle.
EPS = np.finfo(float).eps


def log_i0(kappa):
    """Logarithm of the modified Bessel function of order zero, for PyTensor.

    Use it in a von Mises log-likelihood that is written as a ``pm.Potential``.

    Parameters
    ----------
    kappa : tensor_like
        Concentration, zero or positive.

    Returns
    -------
    pytensor.tensor.TensorVariable
        ``log(I0(kappa))``, finite at any concentration.

    See Also
    --------
    unwrap.vonmises.log_i0 : The same function for NumPy arrays.

    Examples
    --------
    >>> from unwrap.distributions import log_i0
    >>> round(float(log_i0(1000.0).eval()), 3)
    995.627
    """
    return pt.log(pt.ive(0, kappa)) + kappa


def CircularUniform(name, *args, dims=None, **kwargs):
    """Uniform distribution on the circle.

    Parameters
    ----------
    name : str
        Name of the variable.
    *args
        Not used.
    dims : str or tuple of str, optional
        Names of the dimensions of the variable.
    **kwargs
        Other arguments of ``pm.VonMises``, such as ``shape`` or ``observed``.

    Returns
    -------
    pytensor.tensor.TensorVariable
        A von Mises variable with ``mu = 0`` and a concentration of about 2.2e-16
        (machine epsilon), which gives every direction the same density.

    See Also
    --------
    unwrap.prior.CircularUniformPrior : The same prior for Bambi models.

    Examples
    --------
    A mean direction without prior information:

    >>> import pymc as pm
    >>> from unwrap.distributions import CircularUniform
    >>> headings = [0.1, -0.3, 0.4]
    >>> with pm.Model():
    ...     mu = CircularUniform("mu")
    ...     kappa = pm.HalfNormal("kappa", 10)
    ...     y = pm.VonMises("y", mu=mu, kappa=kappa, observed=headings)
    """
    return pm.VonMises(name, mu=0, kappa=EPS, *args, dims=dims, **kwargs)


class VonMisesMixture:
    r"""Mixture of von Mises components, for headings around several directions.

    .. math::

        f(x \mid w, \mu, \kappa) = \sum_{i = 1}^{K} w_i \,
        \frac{\exp\bigl(\kappa_i \cos(x - \mu_i)\bigr)}{2\pi I_0(\kappa_i)}

    Parameters
    ----------
    name : str
        Name of the variable.
    w : tensor_like
        Mixture weights of the K components, in ``[0, 1]`` and with a sum of 1. The
        components are the last axis.
    mu : tensor_like
        Mean directions of the components, in radians.
    kappa : tensor_like
        Concentrations of the components.
    **kwargs
        Other arguments of ``pm.Mixture``, such as ``observed`` or ``dims``.

    See Also
    --------
    unwrap.families.VonMisesMixture : Two components, with formulas.
    unwrap.mixture.sort_components : Puts the components of a fit in one order.

    Notes
    -----
    The likelihood stays the same when two components swap, so the chains of a fit
    can number them differently. Sort the components before summarizing them.

    Examples
    --------
    Two opposite directions with different weights:

    >>> import numpy as np
    >>> import pymc as pm
    >>> from unwrap.distributions import CircularUniform, VonMisesMixture
    >>> headings = VonMisesMixture.dist(
    ...     w=[0.7, 0.3], mu=[0.0, np.pi], kappa=[5.0, 5.0], shape=200)
    >>> y = pm.draw(headings, random_seed=1)
    >>> with pm.Model():
    ...     mu = CircularUniform("mu")
    ...     w = pm.Dirichlet("w", a=[1.0, 1.0])
    ...     kappa = pm.HalfNormal("kappa", 10, shape=2)
    ...     obs = VonMisesMixture(
    ...         "y", w=w, mu=pm.math.stack([mu, mu + np.pi]), kappa=kappa, observed=y)
    """

    def __new__(cls, name, w, mu, kappa, **kwargs):
        # This creates a new Mixture distribution in a model context.
        return pm.Mixture(name, w, pm.VonMises.dist(mu=mu, kappa=kappa), **kwargs)

    @classmethod
    def dist(cls, w, mu, kappa, **kwargs):
        # This creates a free (standalone) random variable.
        """The distribution without a name or a model.

        Parameters
        ----------
        w, mu, kappa : tensor_like
            As for the class.
        **kwargs
            Other arguments of ``pm.Mixture.dist``, such as ``shape``.

        Returns
        -------
        pytensor.tensor.TensorVariable
            A random variable for ``pm.draw`` and ``pm.logp``.
        """
        return pm.Mixture.dist(w, pm.VonMises.dist(mu=mu, kappa=kappa), **kwargs)


class VonMisesUniformMixture:
    r"""Mixture of a von Mises and a uniform component (vMU).

    A heading comes from the von Mises component with probability ``w``, and otherwise
    from the uniform component. The von Mises component describes the directed
    headings.

    .. math::

        f(x \mid w, \mu, \kappa) = w \,
        \frac{\exp\bigl(\kappa \cos(x - \mu)\bigr)}{2\pi I_0(\kappa)}
        + (1 - w) \frac{1}{2\pi}

    Parameters
    ----------
    name : str
        Name of the variable.
    w : tensor_like
        Mixture weight of the von Mises component, in ``[0, 1]``.
    mu : tensor_like
        Mean direction of the von Mises component, in radians.
    kappa : tensor_like
        Concentration of the von Mises component.
    **kwargs
        Other arguments of ``pm.Mixture``, such as ``observed`` or ``dims``.

    See Also
    --------
    unwrap.families.VonMisesUniform : The same mixture, with formulas.
    unwrap.mixture.directed_probability : The probability that a heading is
        directed.

    Examples
    --------
    >>> import pymc as pm
    >>> from unwrap.distributions import CircularUniform, VonMisesUniformMixture
    >>> headings = VonMisesUniformMixture.dist(w=0.6, mu=0.5, kappa=8.0, shape=200)
    >>> y = pm.draw(headings, random_seed=1)
    >>> with pm.Model():
    ...     mu = CircularUniform("mu")
    ...     kappa = pm.HalfNormal("kappa", 10)
    ...     w = pm.Beta("w", 2, 2)
    ...     obs = VonMisesUniformMixture("y", w=w, mu=mu, kappa=kappa, observed=y)
    """

    def __new__(cls, name, w, mu, kappa, **kwargs):
        return pm.Mixture(name, *cls._weights_and_components(w, mu, kappa), **kwargs)

    @classmethod
    def dist(cls, w, mu, kappa, **kwargs):
        """The distribution without a name or a model.

        Parameters
        ----------
        w, mu, kappa : tensor_like
            As for the class.
        **kwargs
            Other arguments of ``pm.Mixture.dist``, such as ``shape``.

        Returns
        -------
        pytensor.tensor.TensorVariable
            A random variable for ``pm.draw`` and ``pm.logp``.
        """
        return pm.Mixture.dist(*cls._weights_and_components(w, mu, kappa), **kwargs)

    @staticmethod
    def _weights_and_components(w, mu, kappa):
        # pm.Mixture needs the weights and the components in one shape.
        w, mu, kappa = pt.broadcast_arrays(w, mu, kappa)
        # A von Mises with near-zero concentration is uniform to machine
        # precision and, unlike pm.Uniform, has density at every angle.
        return (pt.stack([w, 1 - w], axis=-1),
                [pm.VonMises.dist(mu=mu, kappa=kappa), pm.VonMises.dist(mu=0.0, kappa=EPS)])


class MarginalVonMises:
    r"""Headings of a group, with the mean direction of the group integrated out.

    The mean direction of the group has a von Mises distribution with mean
    direction ``mu`` and concentration ``kappa_mu``. The headings of the group have
    a von Mises distribution around it, with concentration ``kappa``. This
    distribution is the density of all headings of the group together, after
    integrating over its mean direction:

    .. math::

        \frac{I_0\left(\left|\kappa (C, S) + \kappa_\mu (\cos\mu, \sin\mu)\right|\right)}
             {(2\pi I_0(\kappa))^n \, I_0(\kappa_\mu)}

    Here :math:`n` is the number of headings, and :math:`C` and :math:`S` are the
    sums of their cosines and sines. An observed value is ``(n, C, S)``, on the
    last axis.

    Parameters
    ----------
    name : str
        Name of the variable.
    mu : tensor_like
        Mean direction of the population, in radians.
    kappa : tensor_like
        Concentration of the headings within a group.
    kappa_mu : tensor_like
        Concentration of the mean directions between groups.
    **kwargs
        Other arguments of ``pm.CustomDist``, such as ``observed`` or ``dims``.

    See Also
    --------
    unwrap.families.MarginalVonMises : The same distribution, with formulas.
    unwrap.circular.resultant_vectors : Calculates n, C and S from headings.

    Notes
    -----
    The distribution has a density but no random draws, so ``pm.draw`` and
    ``pm.sample_posterior_predictive`` do not work with it.
    `Marginal von Mises models
    <https://circularstats.org/unwrap/math/marginal-von-mises/>`_ derives the
    density.

    Examples
    --------
    Three groups of headings:

    >>> import numpy as np
    >>> import pymc as pm
    >>> from unwrap.distributions import CircularUniform, MarginalVonMises
    >>> groups = np.array([[10, 8.5, 1.2], [12, 9.0, -3.1], [8, 7.1, 0.4]])
    >>> with pm.Model():
    ...     mu = CircularUniform("mu")
    ...     kappa = pm.HalfNormal("kappa", 10)
    ...     kappa_mu = pm.HalfNormal("kappa_mu", 10)
    ...     obs = MarginalVonMises("groups", mu, kappa, kappa_mu, observed=groups)
    """

    def __new__(cls, name, mu, kappa, kappa_mu, **kwargs):
        return pm.CustomDist(name, mu, kappa, kappa_mu, logp=cls._logp,
                             signature="(),(),()->(3)", **kwargs)

    @classmethod
    def dist(cls, mu, kappa, kappa_mu, **kwargs):
        """The distribution without a name or a model.

        Parameters
        ----------
        mu, kappa, kappa_mu : tensor_like
            As for the class.
        **kwargs
            Other arguments of ``pm.CustomDist.dist``, such as ``shape``.

        Returns
        -------
        pytensor.tensor.TensorVariable
            A random variable for ``pm.logp``.
        """
        return pm.CustomDist.dist(mu, kappa, kappa_mu, logp=cls._logp,
                                  signature="(),(),()->(3)", **kwargs)

    @staticmethod
    def _logp(value, mu, kappa, kappa_mu):
        n, C, S = value[..., 0], value[..., 1], value[..., 2]
        # Older PyTensor versions store a Python number such as 2.0 in single precision.
        mu, kappa, kappa_mu = (pt.cast(p, pytensor.config.floatX) for p in (mu, kappa, kappa_mu))
        # The small constant keeps the gradient finite when the length is 0.
        length = pt.sqrt((kappa * C + kappa_mu * pt.cos(mu)) ** 2
                         + (kappa * S + kappa_mu * pt.sin(mu)) ** 2 + 1e-12)
        return log_i0(length) - log_i0(kappa_mu) - n * (log_i0(kappa) + np.log(2 * np.pi))
