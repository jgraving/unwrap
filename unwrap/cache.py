"""Save model fits to disk, and reuse them while the model and the data are the same.

:func:`load_or_fit` runs a fit once and loads it from then on. The cache is off by
default, so that a notebook always samples unless you ask it not to. These
environment variables control it:

- ``UNWRAP_PY_FIT_CACHE``: set it to ``1`` to turn the cache on.
- ``UNWRAP_PY_FIT_CACHE_DIR``: the folder of the saved fits. The default is
  ``fit_cache`` in a checkout of the repository.
- ``UNWRAP_PY_FIT_CACHE_ADOPT_DATA_HASH``: set it to ``1`` to reuse fits that were
  saved without a fingerprint of their data, and to add the current one to them. Do
  this only if you know that they were fitted to the data you have now.

A fit called ``name`` is saved in up to three files:

- ``name.nc``: the complete fit, in netCDF format.
- ``name.meta.json``: the checksum of that file, the settings in ``meta``, the shapes
  of the posterior and the fingerprint of the data.
- ``name.rows.json.gz``: the rows of the data, if they are a DataFrame.

A saved fit is reused only if the checksum, the settings and the fingerprint of the
data all match. Otherwise the model is fitted again, with a message. The same
preprocessing can give values that differ in the last digit on another computer, and
then a different fingerprint. In that case the current data are compared with the
saved rows, and the fit is reused if every number agrees to about nine digits and
everything else is identical.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
from collections.abc import Mapping
from pathlib import Path

import numpy as np
import xarray

# What the API reference lists. The other functions check the pinned fits of the
# examples (docs/development.md).
__all__ = ["load_or_fit", "load_snapshot", "save_snapshot", "slim_snapshot", "enabled",
           "cache_dir", "data_fingerprint", "stamp_data_hash", "CacheMismatch",
           "MissingDataHash"]

ENV_ENABLE = "UNWRAP_PY_FIT_CACHE"
ENV_DIR = "UNWRAP_PY_FIT_CACHE_DIR"
ENV_ADOPT = "UNWRAP_PY_FIT_CACHE_ADOPT_DATA_HASH"

#: <repo>/fit_cache in a source checkout (this file lives in unwrap/)
DEFAULT_DIR = Path(__file__).resolve().parent.parent / "fit_cache"
#: Absolute and relative tolerance of the row-by-row comparison that stands
#: in for the exact input-data fingerprint when only floating-point drift
#: between machines changed it (see :func:`compare_data_rows`).
DATA_ROW_ATOL = 1e-9
DATA_ROW_RTOL = 1e-9

_TRUTHY = {"1", "true", "yes", "on"}


class CacheMismatch(RuntimeError):
    """A saved fit exists, but its checksum, settings or data do not match."""


class MissingDataHash(CacheMismatch):
    """A saved fit has no fingerprint of its data, so the data cannot be checked."""


def _truthy(var: str) -> bool:
    return str(os.environ.get(var, "")).strip().lower() in _TRUTHY


def enabled() -> bool:
    """Whether the cache is turned on.

    Returns
    -------
    bool
        True if the environment variable ``UNWRAP_PY_FIT_CACHE`` is ``1``, ``true``,
        ``yes`` or ``on``.

    Examples
    --------
    >>> import os
    >>> from unwrap import cache
    >>> os.environ["UNWRAP_PY_FIT_CACHE"] = "1"  # doctest: +SKIP
    >>> cache.enabled()                          # doctest: +SKIP
    """
    return _truthy(ENV_ENABLE)


def enable_for_refit() -> None:
    """Turn the cache on for a refit command, which saves its fits through it.

    Raises ``SystemExit`` when ``UNWRAP_PY_FIT_CACHE`` is set to a value that
    turns the cache off, instead of letting the command load pinned fits and
    report success without refitting."""
    value = os.environ.get(ENV_ENABLE)
    if value is not None and not enabled():
        raise SystemExit(f"{ENV_ENABLE}={value!r} turns the fit cache off, "
                         "but refitting saves through it: unset it or set it to 1")
    os.environ[ENV_ENABLE] = "1"


def cache_dir() -> Path:
    """The folder of the saved fits.

    Returns
    -------
    pathlib.Path
        The folder in ``UNWRAP_PY_FIT_CACHE_DIR``, or ``fit_cache`` in the repository.

    Examples
    --------
    >>> from unwrap.cache import cache_dir
    >>> cache_dir()  # doctest: +SKIP
    PosixPath('/home/me/fits')
    """
    override = os.environ.get(ENV_DIR, "").strip()
    return Path(override).expanduser() if override else DEFAULT_DIR


def _snapshot_files(name: str, directory=None):
    # Not with_suffix, which would take the end of a name such as "prior_0.5" off.
    root = Path(directory) if directory is not None else cache_dir()
    return root / f"{name}.nc", root / f"{name}.meta.json"


def _plain(meta):
    """``meta`` as it reads back from JSON: NumPy values as numbers and lists,
    and tuples as lists."""
    def convert(value):
        if isinstance(value, (np.generic, np.ndarray)):
            return value.tolist()
        raise TypeError(f"meta values need to be numbers, strings or lists, not {type(value)}")

    return json.loads(json.dumps(dict(meta or {}), default=convert))


def _rows_file(name: str, directory=None) -> Path:
    return ((Path(directory) if directory is not None else cache_dir())
            / f"{name}.rows.json.gz")


def _digest(blob: bytes) -> str:
    return hashlib.sha256(blob).hexdigest()


def _feed(h, obj) -> None:
    """Feed a canonical, type-tagged encoding of ``obj`` into hash ``h``."""
    import pandas as pd

    def tag(kind: str, payload: bytes = b"") -> None:
        h.update(kind.encode() + b":" + str(len(payload)).encode() + b":")
        h.update(payload)

    if obj is None:
        tag("none")
    elif isinstance(obj, pd.DataFrame):
        tag("frame", str(obj.shape).encode())
        for col in obj.columns:
            tag("col", repr(col).encode())
            _feed(h, obj[col])
    elif isinstance(obj, pd.Series):
        if isinstance(obj.dtype, pd.CategoricalDtype):
            tag("categorical", str(obj.cat.ordered).encode())
            _feed(h, list(obj.cat.categories))
            _feed(h, obj.cat.codes.to_numpy())
        else:
            tag("series", str(obj.dtype).encode())
            vals = obj.to_numpy()
            if obj.dtype.kind in "biufcmM" and isinstance(obj.dtype, np.dtype):
                _feed(h, vals)
            else:
                _feed(h, vals.astype(object))
    elif isinstance(obj, np.ndarray):
        tag("array", f"{obj.dtype.str}{obj.shape}".encode())
        if obj.dtype.kind in "biufcmM":
            h.update(np.ascontiguousarray(obj).tobytes())
        else:
            for item in obj.ravel(order="C"):
                _feed(h, item)
    elif isinstance(obj, Mapping):
        tag("map", str(len(obj)).encode())
        for key in sorted(obj, key=repr):
            _feed(h, key)
            _feed(h, obj[key])
    elif isinstance(obj, (list, tuple)):
        tag("seq", str(len(obj)).encode())
        for item in obj:
            _feed(h, item)
    elif isinstance(obj, (bytes, bytearray)):
        tag("bytes", bytes(obj))
    elif isinstance(obj, str):
        tag("str", obj.encode("utf-8"))
    elif isinstance(obj, (bool, np.bool_)):
        tag("bool", str(bool(obj)).encode())
    elif isinstance(obj, (int, np.integer)):
        tag("int", str(int(obj)).encode())
    elif isinstance(obj, (float, np.floating)):
        tag("float", np.float64(obj).tobytes())
    elif obj is pd.NA or obj is pd.NaT:
        tag("na")
    else:
        tag(type(obj).__name__, repr(obj).encode("utf-8"))


def data_fingerprint(data) -> str:
    """Compute a fingerprint of the data that a model is fitted to.

    Parameters
    ----------
    data : pandas.DataFrame, pandas.Series, numpy.ndarray, dict, list or tuple
        The data. A dict or list may hold any of the others, for a model that is built
        from several arrays.

    Returns
    -------
    str
        The SHA-256 of the column names, data types, values and their order. The index of
        a DataFrame does not count.

    Examples
    --------
    >>> import pandas as pd
    >>> from unwrap.cache import data_fingerprint
    >>> table = pd.DataFrame({"heading": [0.1, 0.2]})
    >>> data_fingerprint(table) == data_fingerprint(table.iloc[::-1])
    False
    """
    h = hashlib.sha256()
    _feed(h, data)
    return h.hexdigest()


def data_summary(frame) -> dict:
    """A machine-independent summary of a DataFrame, for pinned-input checks.

    :func:`data_fingerprint` hashes every bit, so a table derived with
    floating-point maths (``arctan2``, ``log2``, interpolation) can hash
    differently on another CPU or NumPy build although no value differs by
    more than an ulp or two. This summary keeps the exact fingerprint for
    the columns that are not floating point (categories, integers,
    strings) and replaces each float column with exactly summed moments:
    the sum, the sum of absolute values, the sum of squares, a
    position-weighted sum (which a reordering changes), and the minimum
    and maximum. Compare two summaries with :func:`compare_data_summary`.
    Integer columns are compared as int64 and text columns as Python
    strings, so the summary does not depend on the pandas version's
    string dtype either.
    """
    import pandas as pd

    columns = {}
    for col in frame.columns:
        series = frame[col]
        dtype = series.dtype
        if isinstance(dtype, np.dtype) and dtype.kind == "f":
            x = series.to_numpy(dtype=np.float64)
            w = np.arange(1, x.size + 1, dtype=np.float64) / max(x.size, 1)
            columns[str(col)] = {
                "dtype": str(dtype),
                "nan": int(np.isnan(x).sum()),
                "sum": math.fsum(np.nan_to_num(x).tolist()),
                "abs_sum": math.fsum(np.abs(np.nan_to_num(x)).tolist()),
                "sum_sq": math.fsum((np.nan_to_num(x) ** 2).tolist()),
                "weighted_sum": math.fsum((np.nan_to_num(x) * w).tolist()),
                "min": float(np.nanmin(x)) if x.size else None,
                "max": float(np.nanmax(x)) if x.size else None,
            }
        elif isinstance(dtype, pd.CategoricalDtype):
            columns[str(col)] = {"dtype": "category",
                                 "sha256": data_fingerprint(series)}
        elif isinstance(dtype, np.dtype) and dtype.kind in "biu":
            columns[str(col)] = {"dtype": "integer",
                                 "sha256": data_fingerprint(series.to_numpy(np.int64))}
        else:
            # text: pandas 2 stores it as ``object``, pandas 3 as ``str``
            values = [None if v is None or v is pd.NA or (isinstance(v, float) and v != v)
                      else v for v in series.astype(object).tolist()]
            columns[str(col)] = {"dtype": "text", "sha256": data_fingerprint(values)}
    return {"rows": int(len(frame)), "columns": columns}


def compare_data_summary(found: dict, expected: dict, *, rtol: float = 1e-9) -> list:
    """Differences between two :func:`data_summary` results.

    Non-float columns must match exactly. Float moments must agree to
    ``rtol`` relative to the column's scale (its sum of absolute values,
    or its sum of squares for that moment), which absorbs last-bit drift
    between machines and still catches a changed value well below the
    data's precision. Returns a list of messages, empty when they agree.
    """
    problems = []
    if found["rows"] != expected["rows"]:
        problems.append(f"rows: {found['rows']} != {expected['rows']}")
    # Column order is not compared: a summary stored in a snapshot's
    # metadata file has its keys sorted.
    if sorted(found["columns"]) != sorted(expected["columns"]):
        problems.append(f"columns: {sorted(found['columns'])} != {sorted(expected['columns'])}")
        return problems
    for col, exp in expected["columns"].items():
        got = found["columns"][col]
        if "sha256" in exp or "sha256" in got:
            if got.get("sha256") != exp.get("sha256") or got["dtype"] != exp["dtype"]:
                problems.append(f"{col}: values differ")
            continue
        if got["nan"] != exp["nan"]:
            problems.append(f"{col}: {got['nan']} missing values, expected {exp['nan']}")
        scale = max(abs(exp["abs_sum"]), 1.0)
        for key in ("sum", "abs_sum", "weighted_sum", "sum_sq", "min", "max"):
            a, b = got[key], exp[key]
            if a is None or b is None:
                if a is not b:
                    problems.append(f"{col}.{key}: {a} != {b}")
                continue
            tol = rtol * (max(abs(exp["sum_sq"]), 1.0) if key == "sum_sq"
                          else scale if key in ("sum", "abs_sum", "weighted_sum")
                          else max(abs(b), 1.0))
            if abs(a - b) > tol:
                problems.append(f"{col}.{key}: {a!r} != {b!r}")
    return problems


# --- stored input rows -------------------------------------------------------

_JSON_SCALARS = (str, bool, int, float)


def _encode_column(series):
    """One DataFrame column as JSON-able data, or None if it can't be."""
    import pandas as pd

    dtype = series.dtype
    if isinstance(dtype, pd.CategoricalDtype):
        cats = list(dtype.categories)
        if not all(isinstance(c, _JSON_SCALARS) for c in cats):
            return None
        return {"kind": "category", "categories": cats, "ordered": bool(dtype.ordered),
                "codes": series.cat.codes.to_numpy().tolist()}
    if isinstance(dtype, np.dtype) and dtype.kind == "f":
        x = series.to_numpy()
        return {"kind": "float", "dtype": dtype.str,
                "values": [None if v != v else float(v) for v in x.tolist()]}
    if isinstance(dtype, np.dtype) and dtype.kind in "biu":
        return {"kind": "number", "dtype": dtype.str, "values": series.to_numpy().tolist()}
    values = []
    for v in series.astype(object).tolist():
        if v is None or v is pd.NA or (isinstance(v, float) and v != v):
            values.append(None)
        elif isinstance(v, _JSON_SCALARS) and not isinstance(v, np.generic):
            values.append(v)
        else:
            return None
    return {"kind": "other", "dtype": str(dtype), "values": values}


def _decode_column(spec):
    import pandas as pd

    kind = spec["kind"]
    if kind == "category":
        return pd.Series(pd.Categorical.from_codes(
            np.asarray(spec["codes"], dtype=np.int64),
            categories=spec["categories"], ordered=spec["ordered"]))
    if kind == "float":
        return pd.Series(np.array([np.nan if v is None else v for v in spec["values"]],
                                  dtype=np.float64).astype(np.dtype(spec["dtype"])))
    if kind == "number":
        return pd.Series(np.array(spec["values"], dtype=np.dtype(spec["dtype"])))
    return pd.Series(spec["values"], dtype=spec["dtype"])


def save_data_rows(path, frame) -> bool:
    """Write the rows of ``frame`` to ``path`` (gzipped JSON).

    Column names, dtypes, row order and every value are kept, so that
    :func:`load_data_rows` rebuilds a frame with the same
    :func:`data_fingerprint`. Returns False, and writes nothing, when a
    column can't be stored that way (e.g. datetimes or non-string names).
    """
    columns = []
    for col in frame.columns:
        if not isinstance(col, str):
            return False
        spec = _encode_column(frame[col])
        if spec is None:
            return False
        columns.append({"name": col, **spec})
    payload = json.dumps({"rows": int(len(frame)), "columns": columns},
                         separators=(",", ":")).encode()
    Path(path).write_bytes(gzip.compress(payload, mtime=0))
    return True


def load_data_rows(path):
    """The DataFrame stored by :func:`save_data_rows`."""
    import pandas as pd

    stored = json.loads(gzip.decompress(Path(path).read_bytes()))
    frame = pd.DataFrame({c["name"]: _decode_column(c) for c in stored["columns"]})
    if len(frame) != stored["rows"]:
        raise ValueError(f"{path}: {len(frame)} rows, header says {stored['rows']}")
    return frame


def compare_data_rows(found, expected, *, atol: float = DATA_ROW_ATOL,
                      rtol: float = DATA_ROW_RTOL) -> list:
    """Row-by-row differences between two DataFrames.

    The columns (names and order) and the row count must be the same. In
    every row, non-float values must be equal and float values must agree
    to ``atol + rtol * abs(expected)``, with missing values in the same
    rows. That absorbs last-bit drift between machines but not a changed,
    moved or swapped value. Returns a list of messages, empty when the
    tables agree.
    """
    import pandas as pd

    problems = []
    if list(found.columns) != list(expected.columns):
        return [f"columns: {list(found.columns)} != {list(expected.columns)}"]
    if len(found) != len(expected):
        return [f"rows: {len(found)} != {len(expected)}"]
    for col in expected.columns:
        got, exp = found[col], expected[col]
        floats = [isinstance(s.dtype, np.dtype) and s.dtype.kind == "f" for s in (got, exp)]
        if floats[0] != floats[1]:
            problems.append(f"{col}: dtype {got.dtype} != {exp.dtype}")
            continue
        if floats[0]:
            a = got.to_numpy(dtype=np.float64)
            b = exp.to_numpy(dtype=np.float64)
            na, nb = np.isnan(a), np.isnan(b)
            with np.errstate(invalid="ignore"):
                bad = (na != nb) | (~na & ~nb & ~(np.abs(a - b) <= atol + rtol * np.abs(b)))
        else:
            if (isinstance(got.dtype, pd.CategoricalDtype)
                    != isinstance(exp.dtype, pd.CategoricalDtype)):
                problems.append(f"{col}: dtype {got.dtype} != {exp.dtype}")
                continue

            def norm(s):
                return [None if v is None or v is pd.NA or (isinstance(v, float) and v != v)
                        else v for v in s.astype(object).tolist()]
            a, b = norm(got), norm(exp)
            bad = np.array([x != y for x, y in zip(a, b)], dtype=bool)
        if bad.any():
            i = int(np.flatnonzero(bad)[0])
            problems.append(f"{col}: {int(bad.sum())} of {len(bad)} rows differ, "
                            f"first row {i}: {a[i]!r} != {b[i]!r}")
    return problems


def data_rows_path(data_sha256: str, directory=None) -> Path:
    """Where the rows of a table with fingerprint ``data_sha256`` are kept:
    ``<directory>/data_rows/<data_sha256>.json.gz``, named by content so
    that the fits sharing one table share one file. ``directory`` is a
    fit-cache directory (default :func:`cache_dir`), such as the
    ``fit_cache/`` folder of unwrap-fits."""
    return ((Path(directory) if directory is not None else cache_dir())
            / "data_rows" / f"{data_sha256}.json.gz")


def _text_variants(frame):
    """``frame`` as read, then with its text columns in the other pandas
    text dtype (``object`` vs ``str``), since the fingerprint records it."""
    import pandas as pd

    yield frame
    text = [c for c in frame.columns
            if not isinstance(frame[c].dtype, (np.dtype, pd.CategoricalDtype))
            or frame[c].dtype == object]
    if not text:
        return
    for target in ("object", "str"):
        try:
            yield frame.assign(**{c: frame[c].astype(target) for c in text})
        except (TypeError, ValueError):
            continue


def _read_rows(path, data_sha256):
    """The rows stored at ``path`` if they reproduce ``data_sha256``
    exactly; else (None, reason)."""
    path = Path(path)
    if not path.exists():
        return None, "no input rows are stored for it"
    try:
        frame = load_data_rows(path)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        return None, f"its stored input rows can't be read ({exc})"
    for variant in _text_variants(frame):
        if data_fingerprint(variant) == data_sha256:
            return variant, None
    return None, "its stored input rows don't match its stored data hash"


def _stored_rows(name, directory, stored_sha256):
    """The input rows of snapshot ``name``: ``<name>.rows.json.gz`` beside
    it, else :func:`data_rows_path`; (None, reason) when neither holds rows
    that reproduce ``stored_sha256``."""
    rows, why = _read_rows(_rows_file(name, directory), stored_sha256)
    if rows is None:
        shared, _ = _read_rows(data_rows_path(stored_sha256, directory), stored_sha256)
        if shared is not None:
            return shared, None
    return rows, why


def _drift_note(what, stored, current):
    print(f"FIT-CACHE note: {what}: the input-data hash differs "
          f"(stored {stored[:12]}, current {current[:12]}), but every "
          f"row of the input agrees with the stored rows to within "
          f"{DATA_ROW_ATOL:g} + {DATA_ROW_RTOL:g}*|x|, so the difference is "
          f"floating-point drift between machines")


def check_data(data, data_sha256: str, *, rows_path=None, label: str = "data") -> None:
    """Check ``data`` against the table a pinned fit was sampled on.

    Passes when ``data`` has exactly the fingerprint ``data_sha256``.
    Otherwise ``data`` must be a DataFrame and ``rows_path`` a file of
    rows (:func:`save_data_rows`) that reproduce ``data_sha256``, and
    every row must agree with them (:func:`compare_data_rows`); a note is
    printed. Raises :class:`CacheMismatch` with the differences otherwise.
    """
    current = data_fingerprint(data)
    if current == data_sha256:
        return
    changed = (f"{label}: input data differ from the table the fit was sampled on "
               f"(its data hash {data_sha256[:12]}, current {current[:12]}")
    rows, why = ((None, "no input rows are stored for it") if rows_path is None
                 else _read_rows(rows_path, data_sha256))
    if rows is None or not _is_frame(data):
        raise CacheMismatch(changed + (f"; {why}" if rows is None else "") + ")")
    problems = compare_data_rows(data, rows)
    if problems:
        raise CacheMismatch(changed + "; " + "; ".join(problems[:5]) + ")")
    _drift_note(label, data_sha256, current)


def write_data_rows(data, directory=None) -> Path:
    """Store the rows of ``data`` at :func:`data_rows_path` of its own
    fingerprint (for pinned tables; see :func:`check_data`). Refuses
    columns that can't be stored or rows that don't read back to the same
    fingerprint. Returns the path written."""
    digest = data_fingerprint(data)
    path = data_rows_path(digest, directory)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    if not save_data_rows(tmp, data):
        raise TypeError("the table has columns that can't be stored as rows")
    back, _ = _read_rows(tmp, digest)
    if back is None:
        tmp.unlink()
        raise CacheMismatch("the stored rows don't reproduce the table's data hash")
    tmp.replace(path)
    return path


def _describe(idata) -> dict:
    post = idata.posterior
    return {
        "n_posterior_vars": len(post.data_vars),
        "posterior_vars": sorted(map(str, post.data_vars)),
        "posterior_shapes": {
            str(k): list(v.shape) for k, v in post.items()
        },
    }


def load_snapshot(name: str, *, expect: dict | None = None,
                  data_sha256: str | None = None, adopt: bool = False,
                  directory=None, data=None):
    """Load a saved fit, and check it.

    :func:`load_or_fit` calls it. Use it directly to load a fit without fitting the model
    if that fails. It works whether or not the cache is turned on.

    Parameters
    ----------
    name : str
        Name of the fit.
    expect : dict, optional
        Settings that the fit must have been saved with.
    data_sha256 : str, optional
        The :func:`data_fingerprint` of the current data, which must match.
    adopt : bool
        Accept a fit without a fingerprint, and add the current one to it.
    directory : str or pathlib.Path, optional
        The folder of the fit. The default is :func:`cache_dir`.
    data : pandas.DataFrame, optional
        The current data. If the fingerprint differs, they are compared with the saved
        rows.

    Returns
    -------
    DataTree
        The fit.

    Raises
    ------
    FileNotFoundError
        If there is no fit of that name.
    CacheMismatch
        If the checksum, the settings or the data do not match.
    MissingDataHash
        If the fit has no fingerprint and ``adopt`` is false.

    See Also
    --------
    save_snapshot : Save a fit.

    Examples
    --------
    >>> from unwrap.cache import load_snapshot
    >>> idata = load_snapshot("heading_by_cue", expect={"seed": 1})  # doctest: +SKIP
    """
    snap, meta_path = _snapshot_files(name, directory)
    if not (snap.exists() and meta_path.exists()):
        raise FileNotFoundError(
            f"no saved fit snapshot for '{name}' in {snap.parent}"
        )
    info = json.loads(meta_path.read_text())
    blob = snap.read_bytes()
    if info.get("sha256") != _digest(blob):
        raise CacheMismatch(f"snapshot '{name}': netCDF file sha256 does not match the metadata")
    if expect:
        stored = info.get("extra", {})
        bad = {k: (stored.get(k), v) for k, v in _plain(expect).items() if stored.get(k) != v}
        if bad:
            raise CacheMismatch(f"snapshot '{name}': fit metadata mismatch {bad}")
    stored_data = info.get("data_sha256")
    if data_sha256 is not None and stored_data is not None and stored_data != data_sha256:
        changed = (f"snapshot '{name}': input data changed since it was fit "
                   f"(stored data hash {stored_data[:12]}, current {data_sha256[:12]}")
        rows, why = _stored_rows(name, directory, stored_data)
        if data is None or rows is None:
            raise CacheMismatch(changed + (f"; {why}" if rows is None else "") + ")")
        problems = compare_data_rows(data, rows)
        if problems:
            raise CacheMismatch(changed + "; " + "; ".join(problems[:5]) + ")")
        _drift_note(f"'{name}'", stored_data, data_sha256)
        print(f"FIT-CACHE note: reusing the snapshot '{name}'")
    if data_sha256 is not None and stored_data is None and not adopt:
        raise MissingDataHash(
            f"snapshot '{name}' predates input-data hashing, so it can't be "
            f"checked against the current data. If you know it was fit to "
            f"this data, keep it with cache.stamp_data_hash('{name}', "
            f"data) or {ENV_ADOPT}=1; otherwise it is refit"
        )
    obj = xarray.open_datatree(snap)
    try:
        obj = obj.load()
    finally:
        # Release the file handle so a later refit can overwrite the file.
        obj.close()
    if _describe(obj) != {k: info[k] for k in
                          ("n_posterior_vars", "posterior_vars", "posterior_shapes")}:
        raise CacheMismatch(f"snapshot '{name}': posterior layout does not match the metadata")
    # Last, so a snapshot is only adopted once everything else has passed.
    if data_sha256 is not None and stored_data is None:
        info["data_sha256"] = data_sha256
        meta_path.write_text(json.dumps(info, indent=2, sort_keys=True) + "\n")
        print(f"FIT-CACHE adopt: '{name}' had no input-data hash; trusting it "
              f"and stamping the current data hash {data_sha256[:12]} "
              f"({ENV_ADOPT} is set)")
    return obj


def save_snapshot(name: str, idata, *, meta: dict | None = None,
                  data_sha256: str | None = None, data=None) -> None:
    """Save a fit.

    Parameters
    ----------
    name : str
        Name of the fit. An existing fit of that name is overwritten.
    idata : DataTree
        The fit.
    meta : dict, optional
        Settings to save with it, as numbers, strings or lists.
    data_sha256 : str, optional
        The :func:`data_fingerprint` of the data.
    data : pandas.DataFrame, optional
        The data, to save their rows too.

    See Also
    --------
    load_snapshot : Load it.
    slim_snapshot : Leave out large parts first.

    Examples
    --------
    >>> from unwrap.cache import load_snapshot, save_snapshot
    >>> save_snapshot("heading_by_cue", idata, meta={"seed": 1})  # doctest: +SKIP
    >>> idata = load_snapshot("heading_by_cue", expect={"seed": 1})  # doctest: +SKIP
    """
    snap, meta_path = _snapshot_files(name)
    extra = _plain(meta)
    snap.parent.mkdir(parents=True, exist_ok=True)
    idata.to_netcdf(snap)
    blob = snap.read_bytes()
    info = _describe(idata)
    info["sha256"] = _digest(blob)
    info["extra"] = extra
    if data_sha256 is not None:
        info["data_sha256"] = data_sha256
    meta_path.write_text(json.dumps(info, indent=2, sort_keys=True) + "\n")
    rows = _rows_file(name)
    rows.unlink(missing_ok=True)
    if _is_frame(data):
        save_data_rows(rows, data)


def _is_frame(data):
    import pandas as pd

    return isinstance(data, pd.DataFrame)


def stamp_data_rows(name: str, data, *, directory=None) -> Path:
    """Store the input rows beside an existing snapshot, without a refit.

    For snapshots saved before input rows were stored: run it with the
    DataFrame the snapshot was fit to, on a machine where that frame has
    exactly the stored :func:`data_fingerprint`. Other machines, whose
    fingerprint can differ by floating-point drift, can then reuse the
    snapshot after a row-by-row comparison (:func:`load_snapshot`). Only
    ``<name>.rows.json.gz`` is written; the netCDF and metadata files are
    unchanged. Refuses unless ``data`` has the stored fingerprint and its
    rows round-trip to it. Returns the path written.
    """
    _, meta_path = _snapshot_files(name, directory)
    if not meta_path.exists():
        raise FileNotFoundError(f"no saved fit snapshot for '{name}' in {meta_path.parent}")
    info = json.loads(meta_path.read_text())
    digest = data_fingerprint(data)
    if info.get("data_sha256") != digest:
        raise CacheMismatch(
            f"snapshot '{name}' records data hash {str(info.get('data_sha256'))[:12]}, "
            f"not this data's ({digest[:12]}); not storing its rows")
    path = _rows_file(name, directory)
    tmp = path.with_name(path.name + ".tmp")
    if not save_data_rows(tmp, data):
        raise TypeError(f"the input of '{name}' has columns that can't be stored as rows")
    if data_fingerprint(load_data_rows(tmp)) != digest:
        tmp.unlink()
        raise CacheMismatch(f"the stored rows of '{name}' don't reproduce its data hash")
    tmp.replace(path)
    return path


def stamp_data_hash(name: str, data) -> str:
    """Add the fingerprint of the data to a fit that was saved without one.

    Parameters
    ----------
    name : str
        Name of the fit.
    data : pandas.DataFrame, pandas.Series, numpy.ndarray, dict, list or tuple
        The data that the model was fitted to.

    Returns
    -------
    str
        The fingerprint.

    Raises
    ------
    FileNotFoundError
        If there is no fit of that name.
    CacheMismatch
        If the fit has a different fingerprint already.

    Examples
    --------
    >>> from unwrap.cache import stamp_data_hash
    >>> stamp_data_hash("heading_by_cue", data)  # doctest: +SKIP
    """
    _, meta_path = _snapshot_files(name)
    if not meta_path.exists():
        raise FileNotFoundError(
            f"no saved fit snapshot for '{name}' in {cache_dir()}"
        )
    info = json.loads(meta_path.read_text())
    digest = data_fingerprint(data)
    stored = info.get("data_sha256")
    if stored is not None and stored != digest:
        raise CacheMismatch(
            f"snapshot '{name}' already records data hash {stored[:12]}, which "
            f"differs from this data ({digest[:12]}); not overwriting"
        )
    info["data_sha256"] = digest
    meta_path.write_text(json.dumps(info, indent=2, sort_keys=True) + "\n")
    return digest


def slim_snapshot(idata, *, drop_groups=(), drop_posterior=()):
    """Leave large groups or variables out of a fit before it is saved.

    The log-likelihood and the predicted parameters of every observation are often much
    larger than the rest of a fit, and can be computed again from the posterior draws
    (:mod:`unwrap.posterior`).

    Parameters
    ----------
    idata : DataTree
        The fit.
    drop_groups : iterable of str
        Groups to leave out, such as ``log_likelihood``. Names that the fit does not have
        are ignored.
    drop_posterior : iterable of str
        Variables of the posterior to leave out, such as ``mu``.

    Returns
    -------
    DataTree
        The fit without them.

    Examples
    --------
    >>> from unwrap import cache
    >>> small = cache.slim_snapshot(idata, drop_groups=["log_likelihood"],  # doctest: +SKIP
    ...                             drop_posterior=["mu", "kappa"])
    """
    drop_groups = {g for g in drop_groups if g in idata.children}
    drop_posterior = set(drop_posterior)

    dt = idata
    if drop_groups:
        dt = dt.drop_nodes(sorted(drop_groups))
    if drop_posterior:
        present = [v for v in dt.posterior.data_vars if v in drop_posterior]
        if present:
            post_ds = dt.posterior.to_dataset().drop_vars(present)
            dt["posterior"] = xarray.DataTree(name="posterior", dataset=post_ds)
    return dt


def load_or_fit(name: str, fit_fn, *, meta: dict | None = None,
                data=None, pick=None, label: str | None = None):
    """Load a saved fit, or run the fit and save it.

    If the cache is off, which is the default, this only calls ``fit_fn()``. See the top
    of this page for how to turn it on and when a fit is reused.

    Parameters
    ----------
    name : str
        Name of the fit. It has to identify the model: if you change the formula or the
        priors, change the name or ``meta``.
    fit_fn : callable
        A function without arguments that runs the fit and returns it.
    meta : dict, optional
        Settings to save and to compare, such as the seed, the number of draws and a
        version of the model.
    data : pandas.DataFrame, numpy.ndarray, dict or list, optional
        The data that the model is fitted to. Without them, a change in the data is not
        noticed.
    pick : callable, optional
        Takes the result of ``fit_fn`` and returns the fit to save, if ``fit_fn`` returns
        more than the fit.
    label : str, optional
        Name for the messages. The default is ``name``.

    Returns
    -------
    object
        The saved fit, or the result of ``fit_fn``.

    See Also
    --------
    load_snapshot : Load a fit without the option to run it.

    Examples
    --------
    >>> from unwrap import cache
    >>> idata = cache.load_or_fit(  # doctest: +SKIP
    ...     "heading_by_treatment",
    ...     lambda: model.fit(draws=1000, random_seed=1),
    ...     meta={"draws": 1000, "seed": 1, "version": 1},
    ...     data=table)
    """
    if not enabled():
        return fit_fn()

    _plain(meta)                       # refuse what can't be saved before the fit runs
    lbl = label or name
    pick = pick or (lambda r: r)
    data_sha256 = None if data is None else data_fingerprint(data)
    if data_sha256 is None:
        print(f"FIT-CACHE warning: {lbl} has no input-data hash (pass data=), "
              f"so a change in its data will not be detected")
    try:
        obj = load_snapshot(name, expect=meta, data_sha256=data_sha256,
                            adopt=_truthy(ENV_ADOPT),
                            data=data if _is_frame(data) else None)
        print(f"FIT-CACHE hit: {lbl} <- {_snapshot_files(name)[0].name}")
        return obj
    except FileNotFoundError:
        print(f"FIT-CACHE miss: {lbl}; fitting now and saving "
              f"{_snapshot_files(name)[0]}")
    except CacheMismatch as exc:
        print(f"FIT-CACHE mismatch ({exc}); refitting and overwriting the snapshot")

    res = fit_fn()
    save_snapshot(name, pick(res), meta=meta, data_sha256=data_sha256, data=data)
    print(f"FIT-CACHE saved: {lbl}")
    return res
