"""Pinned inputs from the ``jgraving/unwrap-data``, ``jgraving/unwrap-fits-slim``
and ``jgraving/unwrap-fits`` repositories.

A figure or analysis that must be reproducible names the unwrap-data
revision it reads and the SHA-256 of every file. :func:`fetch` downloads
missing files at that revision and checks every file, new or existing,
against its hash. Existing files are never overwritten, so a mismatch is an
error, never a silent refresh::

    from unwrap import pinned

    root = pinned.fetch(".cache/beetles", BEETLE_HASHES, revision=REVISION,
                        download=True)

The model fit snapshots (``fit_cache/``) moved from unwrap-data to
:data:`FITS_REPO`, at the same relative paths and byte for byte. Pins keep
naming unwrap-data revisions; a ``fit_cache/`` file is downloaded from
unwrap-fits at :data:`FITS_REVISION` when its checksum matches there, and
otherwise from unwrap-data's history at the pinned revision. The checksum
decides, so the bytes are the same either way.

Every ``fit_cache/`` file is tried first in :data:`SLIM_FITS_REPO` at
:data:`SLIM_FITS_REVISION`, which holds byte-identical copies of the fits the
notebooks pin (jgraving/unwrap#549). Pins keep naming unwrap-fits and
unwrap-data revisions, which stay the fallbacks, so a fit left out of the slim
repository still downloads.
"""
from __future__ import annotations

import hashlib
import os
import urllib.error
import urllib.request
from collections.abc import Mapping
from pathlib import Path

__all__ = ["DATA_REPO", "FITS_REPO", "FITS_REVISION", "SLIM_FITS_REPO",
           "SLIM_FITS_REVISION", "FITS_PREFIX", "raw_url", "sha256",
           "check_files", "fetch", "find_root", "rows_relpath", "check_table"]

DATA_REPO = "jgraving/unwrap-data"
#: Repository holding the model fit snapshots, split out of unwrap-data
#: (jgraving/unwrap#467). Same ``fit_cache/`` layout.
FITS_REPO = "jgraving/unwrap-fits"
#: unwrap-fits commit tried first for every ``fit_cache/`` file: it must hold
#: every fit a script pins to an unwrap-data revision or to unwrap-fits (the
#: zebra ``_log`` fits of jgraving/unwrap#485, branch zebra-log-fits).
FITS_REVISION = "e213b853c11325b9bad5ec210550c613d48734eb"
#: Repository holding only the fits the notebooks pin, copied byte for byte
#: from unwrap-fits 0022b6b (jgraving/unwrap#549). Tried first for every
#: ``fit_cache/`` file, whichever repository the pin names.
SLIM_FITS_REPO = "jgraving/unwrap-fits-slim"
#: Commit of :data:`SLIM_FITS_REPO` tried first.
SLIM_FITS_REVISION = "09e686cf130356d34f2d95b5b2e31eaa21b964c4"
#: Paths under this prefix are fit snapshots.
FITS_PREFIX = "fit_cache/"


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
            path.write_bytes(data)
        if sha256(path) != expected:
            raise ValueError(f"Checksum mismatch: {path}; expected the {repo} file at "
                             f"{revisions.get(relative, revision)}, and existing files "
                             "are never overwritten")
    return root


def _sources(relative: str, revision: str, repo: str) -> list[tuple[str, str]]:
    """``(repo, revision)`` pairs to try, in order, for one pinned file."""
    sources = [(repo, revision)]
    if relative.startswith(FITS_PREFIX):
        if repo == DATA_REPO:
            sources.insert(0, (FITS_REPO, FITS_REVISION))
        sources.insert(0, (SLIM_FITS_REPO, SLIM_FITS_REVISION))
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
    """Path, within unwrap-fits-slim, unwrap-fits (and unwrap-data's history), of the stored rows of the table with
    fingerprint ``data_sha256`` (see :func:`unwrap.fit_cache.data_rows_path`)."""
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
