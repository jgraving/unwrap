import pymc as pm
import pytensor
import pytensor.tensor as pt
import numpy as np

# Define a very small concentration value (effectively uniform on the circle)
EPS = np.finfo(float).eps


def log_i0(kappa):
    """``log(I0(kappa))`` of a tensor ``kappa >= 0``, stable at any concentration.

    The PyTensor version of :func:`unwrap.vonmises.log_i0`, for a von Mises
    log-likelihood written as a ``pm.Potential``.
    """
    return pt.log(pt.ive(0, kappa)) + kappa


def CircularUniform(name, *args, dims=None, **kwargs):
    """
    Defines a circular uniform prior using the Von Mises distribution with a near-zero concentration (kappa).

    This effectively approximates a uniform distribution on the circle by setting the concentration
    parameter (kappa) of the Von Mises distribution to a very small value. The location parameter
    (mu) is set to 0, which can be considered an arbitrary reference point on the circle.
    """
    return pm.VonMises(name, mu=0, kappa=EPS, *args, dims=dims, **kwargs)


class VonMisesMixture:
    r"""
    Von Mises mixture log-likelihood.

    .. math::

        f(x \mid w, \mu, \kappa) = \sum_{i = 1}^{n} w_i \, \text{VM}(x \mid \mu_i, \kappa_i)

    where the Von Mises density is given by

    .. math::

        \text{VM}(x \mid \mu, \kappa) = \frac{\exp\bigl(\kappa \cos(x - \mu)\bigr)}{2\pi I_0(\kappa)}

    Parameters
    ----------
    w : tensor_like of float
        The mixture weights, with each element in [0, 1] and sum(w) = 1.
    mu : tensor_like of float
        The component means (angles, in radians).
    kappa : tensor_like of float
        The concentration parameters for the components.
    """

    def __new__(cls, name, w, mu, kappa, **kwargs):
        # This creates a new Mixture distribution in a model context.
        return pm.Mixture(name, w, pm.VonMises.dist(mu=mu, kappa=kappa), **kwargs)

    @classmethod
    def dist(cls, w, mu, kappa, **kwargs):
        # This creates a free (standalone) random variable.
        return pm.Mixture.dist(w, pm.VonMises.dist(mu=mu, kappa=kappa), **kwargs)


class VonMisesUniformMixture:
    r"""
    Mixture of a von Mises and a uniform component (vMU), for headings of
    which only some are directed.

    .. math::

        f(x \mid w, \mu, \kappa) = w \, \text{VM}(x \mid \mu, \kappa)
        + (1 - w) \frac{1}{2\pi}

    Parameters
    ----------
    w : tensor_like of float
        Weight of the directed component, in [0, 1].
    mu : tensor_like of float
        Mean direction of the directed component, in radians.
    kappa : tensor_like of float
        Concentration of the directed component.

    ``VonMisesUniformMixture(name, w, mu, kappa)`` is a variable in a model
    context, and ``VonMisesUniformMixture.dist(w, mu, kappa)`` the unnamed
    distribution. :func:`unwrap.families.VonMisesUniform` is the same mixture
    as a Bambi family.
    """

    def __new__(cls, name, w, mu, kappa, **kwargs):
        return pm.Mixture(name, *cls._weights_and_components(w, mu, kappa), **kwargs)

    @classmethod
    def dist(cls, w, mu, kappa, **kwargs):
        return pm.Mixture.dist(*cls._weights_and_components(w, mu, kappa), **kwargs)

    @staticmethod
    def _weights_and_components(w, mu, kappa):
        # pm.Mixture needs the weights and the components in one shape.
        w, mu, kappa = pt.broadcast_arrays(w, mu, kappa)
        # A von Mises with near-zero concentration is uniform to machine
        # precision and, unlike pm.Uniform, has density at every angle.
        return (pt.stack([w, 1 - w], axis=-1),
                [pm.VonMises.dist(mu=mu, kappa=kappa), pm.VonMises.dist(mu=0.0, kappa=EPS)])


class TwoVonMisesMixture:
    r"""
    Mixture of two von Mises components, with one argument per parameter.

    .. math::

        f(x \mid w, \mu, \kappa) = w \, \text{VM}(x \mid \mu_1, \kappa_1)
        + (1 - w) \, \text{VM}(x \mid \mu_2, \kappa_2)

    Parameters
    ----------
    w : tensor_like of float
        Weight of the first component, in [0, 1].
    mu1, mu2 : tensor_like of float
        Mean directions of the components, in radians.
    kappa1, kappa2 : tensor_like of float
        Concentrations of the components.

    :class:`VonMisesMixture` takes the same parameters as arrays with one
    entry per component, for any number of them.
    :func:`unwrap.families.TwoVonMises` is this mixture as a Bambi family.
    """

    def __new__(cls, name, w, mu1, mu2, kappa1, kappa2, **kwargs):
        return VonMisesMixture(name, *cls._by_component(w, mu1, mu2, kappa1, kappa2), **kwargs)

    @classmethod
    def dist(cls, w, mu1, mu2, kappa1, kappa2, **kwargs):
        return VonMisesMixture.dist(*cls._by_component(w, mu1, mu2, kappa1, kappa2), **kwargs)

    @staticmethod
    def _by_component(w, mu1, mu2, kappa1, kappa2):
        w, mu1, mu2, kappa1, kappa2 = pt.broadcast_arrays(w, mu1, mu2, kappa1, kappa2)
        return [pt.stack(pair, axis=-1) for pair in ((w, 1 - w), (mu1, mu2), (kappa1, kappa2))]


class GroupedVonMisesDistribution:
    r"""
    The headings of a group, with the group's mean direction integrated out.

    The group's headings are von Mises with concentration :math:`\kappa`
    around the group's own mean direction, which is von Mises around
    :math:`\mu` with concentration :math:`\kappa_\mu`. With :math:`C` and
    :math:`S` the sums of the cosines and sines of the group's :math:`n`
    headings, their joint density is

    .. math::

        \frac{I_0\left(\left|\kappa (C, S) + \kappa_\mu (\cos\mu, \sin\mu)\right|\right)}
             {(2\pi I_0(\kappa))^n \, I_0(\kappa_\mu)}

    Parameters
    ----------
    mu : tensor_like of float
        Mean direction of the groups' mean directions, in radians.
    kappa : tensor_like of float
        Concentration of the headings within a group.
    kappa_mu : tensor_like of float
        Concentration of the mean directions between groups.

    A value is ``(n, C, S)``, on the last axis.
    :func:`unwrap.families.GroupedVonMises` is this distribution as a Bambi family.
    """

    def __new__(cls, name, mu, kappa, kappa_mu, **kwargs):
        return pm.CustomDist(name, mu, kappa, kappa_mu, logp=cls._logp,
                             signature="(),(),()->(3)", **kwargs)

    @classmethod
    def dist(cls, mu, kappa, kappa_mu, **kwargs):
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
