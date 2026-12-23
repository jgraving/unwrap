"""Links for circular means, positive concentrations and mixture weights.

The functions imported from ``unwrap.link`` use NumPy. For symbolic model
expressions use ``unwrap.link.pymc``; for Bambi use ``unwrap.link.bambi.LINKS``.
Importing this package currently loads all three backends.

Registry conventions
--------------------
``NUMPY_LINKS`` and ``PYMC_LINKS`` map names to ``LinksContainer(link, linkinv)``.
``BAMBI_LINKS`` maps the same names to Bambi Link objects; each combines NumPy
forward/inverse functions with a symbolic ``linkinv_backend`` for fitting.

Names and aliases
-----------------
* ``identity``: the default inverse link for the von Mises mean ``mu``. The
  likelihood depends on ``mu`` only through ``cos(theta - mu)``, so ``mu``
  needs no constraint; wrap reported values with ``circular_modulo``.
* ``softplus``: aliases ``logexpm1``, ``log1pexp``. Its forward ``link`` is
  ``inverse_softplus`` (function alias ``inv_softplus``), the mathematical
  inverse, for putting a positive value such as a prior ``kappa`` on the
  predictor scale.
* ``logit``: for a mixture weight between 0 and 1. Its ``linkinv`` is
  ``inverse_logit`` (function alias ``inv_logit``).
* ``modulo``: alias ``mod``; range [0, 2*pi).
* ``circular_modulo``: aliases ``circ_mod``, ``shifted_modulo``, ``shift_mod``,
  ``rotated_modulo``, ``rot_mod``; range [-pi, pi).
* ``rectifier``: alias ``relu``; floor at float64 machine epsilon.
* ``atan2``: unary angle wrapper with range [-pi, pi].

Aliases here are registry keys; not every key is a standalone NumPy function.
For softplus and logit, ``link`` takes a response parameter in its valid range
and ``linkinv`` takes an unconstrained predictor. Circular wrappers and rectifier
use the same function in both slots and have no mathematical inverse.

Examples
--------
>>> import numpy as np
>>> circular_modulo(np.array([0.0, 2 * np.pi]))
array([0., 0.])

Pass Bambi link objects to its existing von Mises family. Bambi's own
``"identity"`` link is the default for ``mu``::

    from unwrap.link.bambi import LINKS
    links = {"mu": "identity", "kappa": LINKS["softplus"]}
    # bmb.Model(..., family="vonmises", link=links)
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
