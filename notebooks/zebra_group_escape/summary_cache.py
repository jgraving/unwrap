"""Disk cache of the summaries the zebra figure computes from its fits.

Rebuilding them takes minutes and needs no sampling, so a change of style
only should not repeat it. Each result is stored under a key made from
everything it depends on: the function and its arguments, the hashes of the
fits, the contents of the step table, the source of the modules that do the
computing, and the versions of the numerical libraries. Change any of them and the
result is computed again; there is nothing to clear by hand.
"""
import hashlib
import importlib.metadata
import json
import os
import pickle
import tempfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]

#: Modules whose source is part of every key: the summaries and what they call.
CODE_FILES = ("notebooks/zebra_group_escape/posthoc.py",
              "notebooks/zebra_group_escape/step_terms.py",
              "notebooks/zebra_group_escape/directions.py",
              "notebooks/zebra_group_escape/model_comparison.py",
              "notebooks/zebra_group_escape/response_curves.py",
              "notebooks/zebra_group_escape/joint_density.py",
              "notebooks/zebra_group_escape/ppc.py",
              "notebooks/zebra_group_escape/decomposition.py",
              "notebooks/zebra_group_escape/data.py",
              "notebooks/zebra_group_escape/models.py",
              "unwrap/_decomposition_jax.py", "unwrap/group_integral/adaptive_jax.py",
              "unwrap/bootstrap.py", "unwrap/cells.py", "unwrap/circular.py", "unwrap/diagnostics.py",
              "unwrap/group_integral/adaptive.py", "unwrap/group_integral/backend.py",
              "unwrap/group_integral/effects.py", "unwrap/group_integral/single_vonmises.py",
              "unwrap/group_integral/normal_direction.py",
              "unwrap/intervals.py", "unwrap/loo.py", "unwrap/mediation.py",
              "unwrap/posterior.py", "unwrap/predictive.py",
              "unwrap/vonmises.py",
              "unwrap/link/__init__.py", "unwrap/link/numpy.py")

#: Libraries whose version is part of every key (None when not installed:
#: the JAX and NumPy backends agree only to rounding error).
LIBRARIES = ("numpy", "scipy", "pandas", "arviz", "xarray", "jax", "jaxlib")


def _version(name):
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return None


def table_hash(df):
    """Hash of a table's column names, types and values."""
    h = hashlib.sha256(repr([(c, str(t)) for c, t in df.dtypes.items()]).encode())
    h.update(pd.util.hash_pandas_object(df, index=True).to_numpy().tobytes())
    return h.hexdigest()


def code_hash(files=CODE_FILES, root=ROOT):
    """Hash of the source of the modules that compute the summaries."""
    h = hashlib.sha256()
    for name in files:
        h.update(name.encode() + b"\0")
        h.update((Path(root) / name).read_bytes() + b"\0")
    return h.hexdigest()


class SummaryCache:
    """Call functions through a disk cache: ``cache(func, *args, **kwargs)``.

    ``inputs`` (JSON-serialisable, such as file hashes) identify ``args``,
    the fits and the step table, which are not hashed themselves; ``kwargs``
    are part of the key. ``directory=None`` turns the cache off.
    """

    def __init__(self, directory, inputs):
        self.directory = None if directory is None else Path(directory)
        self.base = {"inputs": inputs, "code": code_hash(),
                     "versions": {n: _version(n) for n in LIBRARIES}}
        self.hits, self.misses = [], []

    def path(self, func, kwargs):
        key = {**self.base, "function": f"{func.__module__}.{func.__qualname__}",
               "kwargs": kwargs}
        digest = hashlib.sha256(json.dumps(key, sort_keys=True).encode()).hexdigest()
        return self.directory / f"{func.__name__}-{digest[:24]}.pkl"

    def __call__(self, func, *args, **kwargs):
        if self.directory is None:
            return func(*args, **kwargs)
        path = self.path(func, kwargs)
        if path.is_file():
            try:
                with path.open("rb") as f:
                    out = pickle.load(f)
                self.hits.append(path.name)
                return out
            except (EOFError, pickle.UnpicklingError):
                pass            # a damaged file is computed again
        out = func(*args, **kwargs)
        self.misses.append(path.name)
        self.directory.mkdir(parents=True, exist_ok=True)
        # Written whole, then moved into place, so an interrupted run or two
        # runs at once cannot leave half a file.
        fd, tmp = tempfile.mkstemp(dir=self.directory, suffix=".tmp")
        try:
            with os.fdopen(fd, "wb") as f:
                pickle.dump(out, f, protocol=pickle.HIGHEST_PROTOCOL)
            os.replace(tmp, path)
        except BaseException:
            Path(tmp).unlink(missing_ok=True)
            raise
        return out
