"""Links for mean directions, concentrations and mixture weights.

An inverse link maps the linear predictor of a regression to a parameter of the
distribution: :func:`identity` for a mean direction, :func:`softplus` for a
concentration and :func:`inverse_logit` for a mixture weight. The link is the
map in the other direction. It puts a value of the parameter on the scale of
the predictor, for example to choose a prior.

The same functions exist for three uses:

- ``unwrap.link`` has NumPy functions, for posterior draws and prior values.
- ``unwrap.link.pymc`` has PyTensor functions with the same names, for models
  in PyMC.
- ``unwrap.link.bambi.LINKS`` has ``bambi.Link`` objects, for
  ``bmb.Model(link=...)``.

``NUMPY_LINKS``, ``PYMC_LINKS`` and ``BAMBI_LINKS`` are dictionaries of the
links by name. Each entry has ``link`` and ``linkinv``, its inverse:

==================== ======================================== ===============
Name                 Other names                              Use
==================== ======================================== ===============
``identity``                                                  Mean direction
``softplus``         ``logexpm1``, ``log1pexp``               Concentration
``logit``                                                     Mixture weight
``circular_modulo``  ``circ_mod``, ``shifted_modulo``,        Reported angles
                     ``shift_mod``, ``rotated_modulo``,
                     ``rot_mod``
``modulo``           ``mod``                                  Reported angles
``atan2``                                                     Reported angles
``rectifier``        ``relu``                                 Concentration
==================== ======================================== ===============

The functions that wrap angles have no inverse, and neither has ``rectifier``,
so their entries have the same function as ``link`` and ``linkinv``. As a link
for the mean direction, wrapping gives the same fit as ``identity``, because
the von Mises likelihood is periodic.

`Links and wrapping <https://circularstats.org/unwrap/links/>`_ compares the
links and their gradients.

Examples
--------
A Bambi model with the identity link for the mean direction and softplus for
the concentration:

>>> import bambi as bmb
>>> import pandas as pd
>>> from unwrap.link.bambi import LINKS
>>> data = pd.DataFrame({"y": [0.1, -0.3, 0.4], "x": [0.0, 1.0, 2.0]})
>>> model = bmb.Model(
...     bmb.Formula("y ~ x", "kappa ~ x"), data, family="vonmises",
...     link={"mu": "identity", "kappa": LINKS["softplus"]})
"""

# Default: NumPy backend functions
from .numpy import (
    identity,
    inverse_softplus,
    softplus,
    inv_softplus,
    logit,
    inverse_logit,
    inv_logit,
    modulo,
    shifted_modulo,
    rotated_modulo,
    circular_modulo,
    rectifier,
    atan2,
    LINKS as NUMPY_LINKS,
)

# Backend-specific LINKS
from .bambi import LINKS as BAMBI_LINKS
from .pymc import LINKS as PYMC_LINKS

__all__ = [
    # Default NumPy link functions
    "identity",
    "inverse_softplus",
    "softplus",
    "inv_softplus",
    "logit",
    "inverse_logit",
    "inv_logit",
    "modulo",
    "shifted_modulo",
    "rotated_modulo",
    "circular_modulo",
    "rectifier",
    "atan2",
    # Backend-specific LINKS dicts
    "NUMPY_LINKS",
    "BAMBI_LINKS",
    "PYMC_LINKS",
]
