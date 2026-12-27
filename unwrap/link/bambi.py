"""Links for Bambi models.

``LINKS[name]`` is the ``bambi.Link`` of that name, with the NumPy functions of
:mod:`unwrap.link` and the PyTensor functions of ``unwrap.link.pymc``. Every link
is also a variable of this module. These variables are ``bambi.Link`` objects, not
functions.
"""
import bambi as bmb
from unwrap.link.numpy import LINKS as NP_LINKS
from unwrap.link.pymc import LINKS as PYMC_LINKS

common_keys = NP_LINKS.keys() & PYMC_LINKS.keys()

LINKS = {
    name: bmb.Link(
        name=name,
        link=NP_LINKS[name].link,
        linkinv=NP_LINKS[name].linkinv,
        linkinv_backend=PYMC_LINKS[name].linkinv,
    )
    for name in common_keys
}

# Export each link as a module-level variable
globals().update(LINKS)

# Optional: define __all__ for clean imports
__all__ = list(LINKS.keys()) + ["LINKS"]
