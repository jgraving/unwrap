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
    mirroring the R fit caches pushed to the unwrap-data repo).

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

When ``data`` is a DataFrame its :func:`data_summary` is stored too. The
exact fingerprint can differ between machines by last-bit floating-point
drift in derived columns; a snapshot whose fingerprint differs but whose
summary agrees to :data:`DATA_SUMMARY_RTOL` is reused, with a printed note.

Snapshots saved before data hashing have no ``data_sha256``. With
``data=`` they count as a mismatch and are refit, unless
``UNWRAP_PY_FIT_CACHE_ADOPT_DATA_HASH`` is set or
:func:`stamp_data_hash` is run on them first.
"""

from __future__ import annotations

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
           "stamp_data_hash", "stamp_data_summary", "load_or_fit"]

ENV_ENABLE = "UNWRAP_PY_FIT_CACHE"
ENV_DIR = "UNWRAP_PY_FIT_CACHE_DIR"
ENV_ADOPT = "UNWRAP_PY_FIT_CACHE_ADOPT_DATA_HASH"

#: <repo>/fit_cache in a source checkout (this file lives in unwrap/)
DEFAULT_DIR = Path(__file__).resolve().parent.parent / "fit_cache"
#: Relative tolerance of the data-summary check that stands in for the exact
#: input-data fingerprint when it differs (see :func:`load_snapshot`).
DATA_SUMMARY_RTOL = 1e-9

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
    override = os.environ.get(ENV_DIR, "").strip()
    return Path(override).expanduser() if override else DEFAULT_DIR


def _snapshot_files(name: str, directory=None):
    root = (Path(directory) if directory is not None else cache_dir()) / name
    return root.with_suffix(".nc"), root.with_suffix(".meta.json")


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
                  directory=None, data_summary: dict | None = None,
                  rtol: float = DATA_SUMMARY_RTOL):
    """Load the cached fit ``name``, validating sha256 and metadata.

    With ``data_sha256`` (from :func:`data_fingerprint`), the stored input
    data fingerprint must match too. A snapshot saved before data hashing
    raises :class:`MissingDataHash`, unless ``adopt`` is true, in which
    case the current fingerprint is written into its metadata.

    The exact fingerprint changes with last-bit floating-point drift
    between machines. When it differs, ``data_summary`` (the
    :func:`data_summary` of the current data) is compared with the summary
    stored with the snapshot, and the snapshot is reused, with a printed
    note, when they agree to ``rtol`` (:func:`compare_data_summary`).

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
        bad = {k: (stored.get(k), v) for k, v in expect.items() if stored.get(k) != v}
        if bad:
            raise CacheMismatch(f"snapshot '{name}': fit metadata mismatch {bad}")
    stored_data = info.get("data_sha256")
    if data_sha256 is not None and stored_data is not None and stored_data != data_sha256:
        stored_summary = info.get("data_summary")
        if data_summary is None or stored_summary is None:
            raise CacheMismatch(
                f"snapshot '{name}': input data changed since it was fit "
                f"(stored data hash {stored_data[:12]}, current {data_sha256[:12]})"
            )
        problems = compare_data_summary(data_summary, stored_summary, rtol=rtol)
        if problems:
            raise CacheMismatch(
                f"snapshot '{name}': input data changed since it was fit "
                f"(stored data hash {stored_data[:12]}, current {data_sha256[:12]}; "
                + "; ".join(problems[:5]) + ")"
            )
        print(f"FIT-CACHE note: '{name}': the input-data hash differs "
              f"(stored {stored_data[:12]}, current {data_sha256[:12]}), but the data "
              f"summary agrees to rtol {rtol:g}, so the difference is floating-point "
              f"drift between machines; reusing the snapshot")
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
                  data_sha256: str | None = None,
                  data_summary: dict | None = None) -> None:
    snap, meta_path = _snapshot_files(name)
    snap.parent.mkdir(parents=True, exist_ok=True)
    idata.to_netcdf(snap)
    blob = snap.read_bytes()
    info = _describe(idata)
    info["sha256"] = _digest(blob)
    info["extra"] = dict(meta or {})
    if data_sha256 is not None:
        info["data_sha256"] = data_sha256
    if data_summary is not None:
        info["data_summary"] = data_summary
    meta_path.write_text(json.dumps(info, indent=2, sort_keys=True) + "\n")


def _summary_of(data):
    """:func:`data_summary` of ``data`` when it is a DataFrame, else None."""
    import pandas as pd

    return data_summary(data) if isinstance(data, pd.DataFrame) else None


def stamp_data_summary(name: str, data, *, directory=None) -> dict:
    """Backfill the :func:`data_summary` of a snapshot's input data.

    For snapshots saved with a data fingerprint but no summary: run it on
    the machine (and data) the snapshot was fit on, so that other machines,
    whose exact fingerprint can differ by floating-point drift, can reuse
    it. Only the metadata file changes. Refuses unless ``data`` has the
    stored fingerprint. Returns the summary.
    """
    _, meta_path = _snapshot_files(name, directory)
    if not meta_path.exists():
        raise FileNotFoundError(f"no saved fit snapshot for '{name}' in {meta_path.parent}")
    info = json.loads(meta_path.read_text())
    digest = data_fingerprint(data)
    if info.get("data_sha256") != digest:
        raise CacheMismatch(
            f"snapshot '{name}' records data hash {str(info.get('data_sha256'))[:12]}, "
            f"not this data's ({digest[:12]}); not stamping a summary")
    summary = data_summary(data)
    info["data_summary"] = summary
    meta_path.write_text(json.dumps(info, indent=2, sort_keys=True) + "\n")
    return summary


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

    lbl = label or name
    pick = pick or (lambda r: r)
    data_sha256 = None if data is None else data_fingerprint(data)
    summary = None if data is None else _summary_of(data)
    if data_sha256 is None:
        print(f"FIT-CACHE warning: {lbl} has no input-data hash (pass data=), "
              f"so a change in its data will not be detected")
    try:
        obj = load_snapshot(name, expect=meta, data_sha256=data_sha256,
                            adopt=_truthy(ENV_ADOPT), data_summary=summary)
        print(f"FIT-CACHE hit: {lbl} <- {(cache_dir() / name).with_suffix('.nc')}")
        return obj
    except FileNotFoundError:
        print(f"FIT-CACHE miss: {lbl}; fitting now and saving "
              f"{(cache_dir() / name).with_suffix('.nc')}")
    except CacheMismatch as exc:
        print(f"FIT-CACHE mismatch ({exc}); refitting and overwriting the snapshot")

    res = fit_fn()
    save_snapshot(name, pick(res), meta=meta, data_sha256=data_sha256,
                  data_summary=summary)
    print(f"FIT-CACHE saved: {lbl}")
    return res
