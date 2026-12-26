"""Pinned inputs from the ``jgraving/unwrap-data`` and ``jgraving/unwrap-fits``
repositories.

A figure or analysis that must be reproducible names the unwrap-data
revision it reads and the SHA-256 of every file. :func:`fetch` downloads
missing files at that revision and checks every file, new or existing,
against its hash. Existing files are never overwritten, so a mismatch is an
error, never a silent refresh::

    from unwrap import pinned

    root = pinned.fetch(".cache/beetles", BEETLE_HASHES, revision=REVISION,
                        download=True)

The model fit snapshots (``fit_cache/``) that the notebooks pin are in
:data:`FITS_REPO`. Whichever revision a pin names, a ``fit_cache/`` file is
tried there first, at :data:`FITS_REVISION`, then in
:data:`ARCHIVE_FITS_REPO`, the read-only repository of every earlier fit, and
last at the pinned repository and revision (unwrap-data's history holds the
oldest fits). The checksum decides, so the bytes are the same either way.
"""
from __future__ import annotations

import hashlib
import os
import subprocess
import urllib.error
import urllib.request
from collections.abc import Mapping
from pathlib import Path

import numpy as np

__all__ = ["DATA_REPO", "FITS_REPO", "FITS_REVISION", "ARCHIVE_FITS_REPO",
           "ARCHIVE_FITS_REVISION", "FITS_PREFIX", "raw_url", "sha256",
           "check_files", "fetch", "find_root", "rows_relpath", "check_table",
           "load_fit", "check_same_model", "code_revision", "code_changed"]

DATA_REPO = "jgraving/unwrap-data"
#: Repository holding the model fits the notebooks pin (jgraving/unwrap#549;
#: named unwrap-fits-slim until 2026-12-22).
FITS_REPO = "jgraving/unwrap-fits"
#: Commit of :data:`FITS_REPO` tried first for every file under :data:`FITS_PREFIX`.
FITS_REVISION = "ebe93af553e574ded85f48b0c941d979f8405346"
#: Read-only repository with every fit made up to 2026-12-22, including
#: superseded and sensitivity fits. It was named unwrap-fits until then, so
#: unwrap-fits commits recorded before that date are in its history.
ARCHIVE_FITS_REPO = "jgraving/unwrap-fits-archive"
#: Commit of :data:`ARCHIVE_FITS_REPO` tried second.
ARCHIVE_FITS_REVISION = "0022b6bbdedd3397f4c4ad8dcb5c0caf30cc2458"
#: Paths under these prefixes are fit snapshots and the leave-one-individual-out
#: tables made from them.
FITS_PREFIX = ("fit_cache/", "loio/")


def raw_url(revision: str, relative: str, repo: str = DATA_REPO) -> str:
    """URL of one file of ``repo`` at ``revision``."""
    return f"https://raw.githubusercontent.com/{repo}/{revision}/{relative}"


def sha256(path) -> str:
    """Hex SHA-256 of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def check_files(root, hashes: Mapping[str, str], label: str) -> dict[str, str]:
    """Hash every pinned file under ``root``; raise on a missing or changed file.

    Unlike :func:`fetch`, this never downloads. It is for inputs that ship
    with the repository (fonts, artwork). A failure raises ``SystemExit``
    listing every bad file, since the callers are figure scripts. Returns
    ``hashes`` sorted by path, for the provenance record.
    """
    root = Path(root)
    bad = []
    for rel, expected in hashes.items():
        path = root / rel
        if not path.is_file():
            bad.append(f"missing {path}")
        elif sha256(path) != expected:
            bad.append(f"checksum mismatch {path}")
    if bad:
        raise SystemExit(f"{label}: pinned inputs failed ({len(bad)}):\n  " + "\n  ".join(bad))
    return {rel: hashes[rel] for rel in sorted(hashes)}


def _git(repo, *args) -> str | None:
    """Output of a git command in ``repo``; None without git or a checkout."""
    try:
        return subprocess.run(["git", "-C", str(repo), *args], check=True,
                              capture_output=True, text=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def code_revision(repo) -> str | None:
    """Commit checked out in ``repo``, for the provenance record of a figure;
    None when there is no git checkout."""
    return _git(repo, "rev-parse", "HEAD") or None


def code_changed(repo, *paths, untracked: bool = True) -> bool | None:
    """Whether ``paths`` (default: the whole checkout) differ from the commit
    :func:`code_revision` names. Naming a figure's own sources keeps unrelated
    work in the checkout out of its record. None when there is no git
    checkout."""
    status = _git(repo, "status", "--porcelain",
                  *([] if untracked else ["--untracked-files=no"]), "--", *paths)
    return None if status is None else bool(status)


def find_root(hashes: Mapping[str, str], revision: str, fallback, *,
              repo: str = DATA_REPO, include_data_root: bool = False) -> Path:
    """A local checkout that already holds the pinned files, or ``fallback``.

    Tries ``$UNWRAP_DATA_ROOT/unwrap-data`` (and, with
    ``include_data_root``, ``$UNWRAP_DATA_ROOT`` itself first), then the
    data cache ``~/.cache/unwrap-data/unwrap-data``. The first one where
    every file of ``hashes`` is present and matches (:func:`fetch` without
    downloading) wins. Otherwise ``fallback`` is returned, which is where
    the study downloads them.
    """
    data_root = os.environ.get("UNWRAP_DATA_ROOT")
    candidates = []
    if data_root:
        if include_data_root:
            candidates.append(Path(data_root))
        candidates.append(Path(data_root) / "unwrap-data")
    candidates.append(Path.home() / ".cache" / "unwrap-data" / "unwrap-data")
    for root in candidates:
        try:
            return fetch(root, hashes, revision, repo=repo)
        except (FileNotFoundError, ValueError):
            continue
    return Path(fallback)


def fetch(root, hashes: Mapping[str, str], revision: str, *, download: bool = False,
          revisions: Mapping[str, str] | None = None, repo: str = DATA_REPO,
          timeout: float = 60) -> Path:
    """Check (and with ``download``, fetch) pinned files under ``root``.

    Parameters
    ----------
    root:
        Local directory mirroring the repository layout.
    hashes:
        ``{relative path: sha256}`` of every file to check.
    revision:
        Commit the files are fetched from.
    download:
        Fetch missing files. Without it a missing file raises
        :class:`FileNotFoundError`.
    revisions:
        Per-file revision overrides, for files added to the data repository
        after ``revision``.

    Returns ``root`` as a :class:`~pathlib.Path`.
    """
    root = Path(root)
    revisions = revisions or {}
    for relative, expected in hashes.items():
        path = root / relative
        if not path.exists():
            if not download:
                raise FileNotFoundError(f"Missing {path}; supply --download or --data-root")
            data = _download(relative, expected, revisions.get(relative, revision),
                             repo, timeout)
            path.parent.mkdir(parents=True, exist_ok=True)
            # Move the finished file into place, so another process never reads half of it.
            part = path.with_name(f"{path.name}.{os.getpid()}.part")
            part.write_bytes(data)
            os.replace(part, path)
        if sha256(path) != expected:
            raise ValueError(f"Checksum mismatch: {path}; expected the {repo} file at "
                             f"{revisions.get(relative, revision)}, and existing files "
                             "are never overwritten")
    return root


def _sources(relative: str, revision: str, repo: str) -> list[tuple[str, str]]:
    """``(repo, revision)`` pairs to try, in order, for one pinned file."""
    sources = [(repo, revision)]
    if relative.startswith(FITS_PREFIX):
        fits = [(FITS_REPO, FITS_REVISION), (ARCHIVE_FITS_REPO, ARCHIVE_FITS_REVISION)]
        sources = fits + [s for s in sources if s not in fits]
    return sources


def _download(relative: str, expected: str, revision: str, repo: str,
              timeout: float) -> bytes:
    """The bytes of ``relative`` with SHA-256 ``expected``, from the first
    source (:func:`_sources`) that serves them. Only the last source may
    raise a network error; any mismatch raises ``ValueError``."""
    sources = _sources(relative, revision, repo)
    for i, (src_repo, src_revision) in enumerate(sources):
        last = i == len(sources) - 1
        try:
            with urllib.request.urlopen(raw_url(src_revision, relative, src_repo),
                                        timeout=timeout) as response:
                data = response.read()
        except urllib.error.URLError:
            if last:
                raise
            continue
        if hashlib.sha256(data).hexdigest() == expected:
            return data
    raise ValueError(f"Downloaded checksum mismatch: {relative}")


def rows_relpath(data_sha256: str) -> str:
    """Path, within unwrap-fits (and unwrap-data's history), of the stored
    rows of the table with fingerprint ``data_sha256`` (see :func:`unwrap.fit_cache.data_rows_path`)."""
    return f"fit_cache/data_rows/{data_sha256}.json.gz"


def check_table(root, data, data_sha256: str, *, rows_hashes: Mapping[str, str],
                revision: str, download: bool = False, label: str = "data",
                repo: str = DATA_REPO) -> None:
    """Check a model's input table against the one a pinned fit was sampled on.

    Passes when ``data`` has exactly the fingerprint ``data_sha256``
    (:func:`unwrap.fit_cache.data_fingerprint`). Otherwise the stored rows
    of that table (:func:`rows_relpath`, pinned in ``rows_hashes`` and
    fetched from ``revision`` of ``repo``) are compared with ``data`` row by row
    (:func:`unwrap.fit_cache.check_data`), which lets through last-bit
    floating-point drift between machines and nothing else. Raises
    :class:`unwrap.fit_cache.CacheMismatch`.
    """
    from unwrap import fit_cache

    root = Path(root)
    relative = rows_relpath(data_sha256)
    rows_path = None
    if fit_cache.data_fingerprint(data) != data_sha256 and relative in rows_hashes:
        fetch(root, {relative: rows_hashes[relative]}, revision, download=download,
              repo=repo)
        rows_path = root / relative
    fit_cache.check_data(data, data_sha256, rows_path=rows_path, label=label)


def load_fit(name: str, *, root, meta: Mapping, hashes: Mapping[str, str], revision: str,
             repo: str = DATA_REPO, data=None, data_sha256: str | None = None,
             rows_hashes: Mapping[str, str] | None = None, rows_revision: str = "",
             rows_repo: str | None = None, saved_rows: bool = False,
             download: bool = True, label: str | None = None):
    """Load the pinned fit snapshot ``name``; never refits.

    ``hashes`` lists the study's pinned files. Those of ``name`` are fetched
    from ``revision`` of ``repo`` into ``root`` and checked. The settings the
    snapshot was sampled with must equal ``meta``. With ``data_sha256``, the
    model's input ``data`` is checked first (:func:`check_table`, with the
    stored rows from ``rows_revision`` of ``rows_repo``); with
    ``saved_rows=True`` it is checked against the fingerprint and rows saved
    beside the snapshot instead. Raises
    ``ValueError`` for other data, and
    :class:`unwrap.fit_cache.CacheMismatch` for other settings.
    """
    from unwrap import fit_cache

    files = {k: v for k, v in hashes.items() if Path(k).name.startswith(name + ".")}
    if not files:
        raise FileNotFoundError(f"{name} is not a pinned fit; fit it with UNWRAP_PY_FIT_CACHE=1")
    if data_sha256 is not None:
        if data is None:
            raise ValueError(f"{name}: pass the model's input data to check it "
                             "against the pinned fit")
        try:
            check_table(root, data, data_sha256, rows_hashes=rows_hashes or {},
                        revision=rows_revision, download=download, label=name,
                        repo=rows_repo or repo)
        except fit_cache.CacheMismatch as exc:
            raise ValueError(
                f"{name}: the model's input data differ from the data the pinned fit was "
                f"sampled on ({exc}). Restore the pinned data, or refit with "
                "UNWRAP_PY_FIT_CACHE=1.") from None
    fetch(root, files, revision, download=download, repo=repo)
    own = {"data": data, "data_sha256": fit_cache.data_fingerprint(data)} if saved_rows else {}
    idata = fit_cache.load_snapshot(name, expect=dict(meta), directory=Path(root) / "fit_cache",
                                    **own)
    print(f"Pinned fit: {label or name} <- {repo.split('/')[-1]} {revision[:8]}")
    return idata


def check_same_model(model, reference, name: str = "", *,
                     same_as: Mapping[str, str] | None = None,
                     n_points: int = 3, seed: int = 0):
    """Raise ``ValueError`` unless ``model`` is the same model as ``reference``.

    The notebooks write their models out. This checks one against the model
    that the pinned fit ``name`` was sampled from. Bambi models must print
    the same formula, family, links and priors. PyMC models must have the
    same free, observed and deterministic variables with the same shapes,
    and the same joint log density at the initial point and at ``n_points``
    random points around it.

    ``same_as`` compares a Bambi model with the same model written in PyMC,
    where the variables have other names: ``{Bambi name: PyMC name}`` for
    every free and observed variable. Deterministics are then not compared,
    because the two define different ones.
    """
    if same_as is not None:
        model.build()
        model = model.backend.model
    if not hasattr(model, "compile_logp"):
        if str(model) != str(reference):
            raise ValueError(f"The model differs from the one the pinned fit {name} was "
                             f"sampled from:\n{model}\n-- expected --\n{reference}")
        return

    def names(m, kind, renamed=None):
        return sorted((renamed or {}).get(v.name, v.name) for v in getattr(m, kind))

    kinds = ("free_RVs", "observed_RVs") + (("deterministics",) if same_as is None else ())
    for kind in kinds:
        ours, theirs = names(model, kind, same_as), names(reference, kind)
        if ours != theirs:
            raise ValueError(f"{kind} differ: {ours} vs {theirs}")

    def value_name(m, rv_name):
        return m.rvs_to_values[m[rv_name]].name

    # Name of each free variable's (transformed) value in the reference.
    ref_name = {value_name(model, v.name): value_name(reference, (same_as or {}).get(v.name, v.name))
                for v in model.free_RVs}
    start = model.initial_point(random_seed=seed)
    ref_start = reference.initial_point(random_seed=seed)
    for key in start:
        if np.shape(start[key]) != np.shape(ref_start[ref_name[key]]):
            raise ValueError(f"{key} has shape {np.shape(start[key])}, "
                             f"expected {np.shape(ref_start[ref_name[key]])}")
    logp, ref_logp = model.compile_logp(), reference.compile_logp()
    rng = np.random.default_rng(seed)
    points = [start] + [{k: v + rng.normal(scale=0.3, size=np.shape(v)) for k, v in start.items()}
                        for _ in range(n_points)]
    for point in points:
        a, b = float(logp(point)), float(ref_logp({ref_name[k]: v for k, v in point.items()}))
        if not np.isclose(a, b, rtol=1e-9, atol=1e-6):
            raise ValueError(f"log density differs: {a} vs {b}")
