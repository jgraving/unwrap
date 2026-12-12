"""Compatibility alias: the fit cache moved to :mod:`unwrap.fit_cache`.

``import fit_cache`` from the notebooks directory still works and returns the
package module itself, so attribute access and monkeypatching behave exactly
as before.
"""
import sys

from unwrap import fit_cache as _fit_cache

sys.modules[__name__] = _fit_cache
