"""Load-or-save fit cache for model fits (issue #130, bats part).

Used by the example notebooks and the paper figure scripts:
``from unwrap import fit_cache``.

Environment control
-------------------
``UNWRAP_PY_FIT_CACHE``
    When unset or not a truthy value (``1``/``true``/``yes``/``on``), this
    module is a complete no-op: :func:`load_or_fit` just calls ``fit_fn``
    and performs no file I/O. This is the default, so every existing
    notebook run behaves exactly as before.

``UNWRAP_PY_FIT_CACHE_DIR``
    Directory holding the snapshots (default: ``<repo>/fit_cache``,
    mirroring the R fit caches in the unwrap-fits repo).

``UNWRAP_PY_FIT_CACHE_ADOPT_DATA_HASH``
    Migration switch for snapshots saved before input-data hashing
    existed. When truthy, a snapshot that has no stored data hash but
    passes every other check is reused once and the current data hash is
    written into its metadata (loudly). Only set it when you know the
    snapshot was fit to the data you have now. A snapshot whose stored
    hash differs from the current data is never adopted.

Snapshots
---------
A fit named ``name`` is stored as two files:

* ``<name>.nc``         the xarray ``DataTree`` in the netCDF format the
                        array package natively saves and loads
                        (``DataTree.to_netcdf`` / ``xarray.open_datatree``,
                        a netCDF-4 file): the whole object, including
                        ``log_likelihood`` when it was requested; in slim
                        snapshots the variables listed under
                        ``extra["stripped"]`` are absent and recomputed
                        from the stored draws on load
* ``<name>.meta.json``  sha256 of the netCDF file plus validation
                       metadata: the posterior variable list and shapes,
                       the caller-supplied fit parameters (seed, tune,
                       draws, model id, library versions) and
                       ``data_sha256``, a fingerprint of the model's input
                       data (see :func:`data_fingerprint`).

A snapshot is reused only when the sha256 matches, every caller-supplied
metadata value equals the stored one and, when the caller passes
``data=``, the stored data fingerprint equals the fingerprint of the
current data. Any mismatch refits and overwrites the snapshot (loudly, on
the console). The data check is what catches a stale or changed
unwrap-data checkout: name, seed and settings alone cannot.

When ``data`` is a DataFrame its rows are stored too, as a third file:

* ``<name>.rows.json.gz`` the input table itself (column names, dtypes and
                         every value; see :func:`save_data_rows`)

The exact fingerprint can differ between machines by last-bit
floating-point drift in derived columns. Only then, and only when the
stored rows reproduce the snapshot's ``data_sha256`` exactly, is the
current table compared with them row by row: same columns, dtypes and row
count, non-float values equal in every row, float values equal to within
:data:`DATA_ROW_ATOL` + :data:`DATA_ROW_RTOL` times their size in every
row. A snapshot that passes is reused with a printed note; anything else
(no stored rows, a reordered or edited table) is a mismatch. Snapshots fit
before rows were stored can get them with :func:`stamp_data_rows`, run on
data that has the exact stored fingerprint; no refit is needed.

Snapshots saved before data hashing have no ``data_sha256``. With
``data=`` they count as a mismatch and are refit, unless
``UNWRAP_PY_FIT_CACHE_ADOPT_DATA_HASH`` is set or
:func:`stamp_data_hash` is run on them first.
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

__all__ = ["CacheMismatch", "MissingDataHash", "enabled", "enable_for_refit", "cache_dir",
           "data_fingerprint", "data_summary", "compare_data_summary",
           "compare_data_rows", "save_data_rows", "load_data_rows",
           "data_rows_path", "check_data", "write_data_rows",
           "stamp_data_hash", "stamp_data_rows", "load_or_fit"]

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
    """A snapshot exists but fails sha256 or metadata validation."""


class MissingDataHash(CacheMismatch):
    """A snapshot predates input-data hashing, so its data can't be checked."""


def _truthy(var: str) -> bool:
    return str(os.environ.get(var, "")).strip().lower() in _TRUTHY


def enabled() -> bool:
    """True when the caller opted into the cache via the environment."""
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
    """The folder of saved fits: the environment variable's, or the default."""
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
    """sha256 fingerprint of a model's input data.

    ``data`` is whatever the model is fit to: a pandas DataFrame or
    Series, a NumPy array, or a dict / list / tuple of those (for PyMC
    models built from several arrays). Column names, dtypes, row order and
    values all count; the DataFrame index does not, because the models
    never see it. The encoding is canonical rather than pickled, so the
    fingerprint is stable across library versions for the same values.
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
    """Load the cached fit ``name``, validating sha256 and metadata.

    With ``data_sha256`` (from :func:`data_fingerprint`), the stored input
    data fingerprint must match too. A snapshot saved before data hashing
    raises :class:`MissingDataHash`, unless ``adopt`` is true, in which
    case the current fingerprint is written into its metadata.

    The exact fingerprint changes with last-bit floating-point drift
    between machines. When it differs and ``data`` (the current input
    DataFrame) is given, it is compared row by row
    (:func:`compare_data_rows`) with the input rows stored beside the
    snapshot, which must themselves reproduce the stored fingerprint. The
    snapshot is reused, with a printed note, only when every row agrees.

    ``directory`` reads the snapshot from there instead of
    :func:`cache_dir` (e.g. the ``fit_cache/`` folder of a pinned
    unwrap-data checkout); it works whether or not the cache is enabled.

    Raises ``FileNotFoundError`` (nothing saved) or ``CacheMismatch``
    (corrupted or stale snapshot).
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
            f"this data, keep it with fit_cache.stamp_data_hash('{name}', "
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
    """Write snapshot ``name``; with ``data`` (the input DataFrame) its rows
    are stored too (:func:`save_data_rows`) for :func:`load_snapshot`."""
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
    """Backfill the input-data fingerprint of an existing snapshot.

    For snapshots saved before data hashing: run it once with the data the
    snapshot was fit to, and later ``load_or_fit(..., data=data)`` calls
    reuse it instead of refitting. Only the metadata file changes. Refuses
    to overwrite a different fingerprint that is already stored, since that
    means the data really did change. Returns the fingerprint.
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
    """Return a copy of ``idata`` without the named large groups and/or
    posterior variables, for small fit snapshots (issue #130): the bats
    vMU snapshot strips the per-observation deterministics (``mu``, ``kappa``,
    ``p_goal``) and the ``log_likelihood`` group, which are cheaply
    recomputed from the stored latent draws when a snapshot is loaded
    (notebook cell 53 / posthoc.restore_per_obs_deterministics).

    Only strips what is actually present; other groups and variables pass
    through untouched.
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
    """Reuse a saved fit, or run ``fit_fn()`` and save its snapshot.

    With the cache disabled (the default) this returns ``fit_fn()``
    unchanged and touches no files. With it enabled:

    * a valid snapshot is loaded and returned (``fit_fn`` is not called);
    * a missing or mismatched snapshot refits via ``fit_fn`` and overwrites
      the snapshot, printing exactly what happened.

    ``meta`` (fit parameters such as seed/tune/draws/model id) is validated
    on load and stored on save. ``data`` is the model's input data (any
    object :func:`data_fingerprint` accepts); its fingerprint is validated
    on load and stored on save, so a fit to different data is a miss.
    Without ``data`` a data change goes unnoticed, and a warning says so.
    ``pick`` maps ``fit_fn``'s return value to
    the ``az.InferenceData`` that gets snapshotted (identity by default);
    the full ``fit_fn`` return value is returned to the caller on refits.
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
        print(f"FIT-CACHE hit: {lbl} <- {_snapshot_files(name)[0]}")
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
