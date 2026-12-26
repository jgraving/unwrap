"""Circular priors for Bambi models."""
import bambi as bmb
from unwrap.distributions import CircularUniform

__all__ = ["CircularUniformPrior"]


def CircularUniformPrior():
    """Uniform prior on the circle, for a mean direction in a Bambi model.

    Use it for a mean-direction intercept when every direction is plausible.

    Returns
    -------
    bambi.Prior
        A von Mises prior with ``mu = 0`` and a concentration of about 2.2e-16
        (machine epsilon), which gives every direction the same density.

    See Also
    --------
    unwrap.distributions.CircularUniform : The same prior for PyMC models.

    Notes
    -----
    A bounded uniform prior would have edges at ±π, where chains get stuck. This
    prior is periodic and has no edges.

    For the concentration, use a Normal prior on the intercept and map a plausible
    value to the predictor scale with :func:`unwrap.link.inverse_softplus`.
    `Choosing priors <https://circularstats.org/unwrap/priors/>`_ explains how to
    pick the values.

    Examples
    --------
    >>> import bambi as bmb
    >>> from unwrap.link import inverse_softplus
    >>> from unwrap.prior import CircularUniformPrior
    >>> priors = {
    ...     "Intercept": CircularUniformPrior(),
    ...     "x": bmb.Prior("Normal", mu=0, sigma=1),
    ...     "kappa": {"Intercept": bmb.Prior("Normal", mu=inverse_softplus(3.0), sigma=1)},
    ... }
    """
    return bmb.Prior("CircularUniform", dist=CircularUniform)
