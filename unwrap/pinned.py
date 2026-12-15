"""Pinned inputs from the ``jgraving/unwrap-data`` repository.

A figure or analysis that must be reproducible names the unwrap-data
revision it reads and the SHA-256 of every file. :func:`fetch` downloads
missing files at that revision and checks every file, new or existing,
against its hash. Existing files are never overwritten, so a mismatch is an
error, never a silent refresh::

    from unwrap import pinned

    root = pinned.fetch(".cache/beetles", BEETLE_HASHES, revision=REVISION,
                        download=True)
"""
from __future__ import annotations

import hashlib
import urllib.request
from collections.abc import Mapping
from pathlib import Path

__all__ = ["DATA_REPO", "raw_url", "sha256", "fetch", "rows_relpath", "check_table"]

DATA_REPO = "jgraving/unwrap-data"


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
            url = raw_url(revisions.get(relative, revision), relative, repo)
            with urllib.request.urlopen(url, timeout=timeout) as response:
                data = response.read()
            if hashlib.sha256(data).hexdigest() != expected:
                raise ValueError(f"Downloaded checksum mismatch: {relative}")
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
        if sha256(path) != expected:
            raise ValueError(f"Checksum mismatch: {path}; expected the {repo} file at "
                             f"{revisions.get(relative, revision)}, and existing files "
                             "are never overwritten")
    return root


def rows_relpath(data_sha256: str) -> str:
    """Path, within unwrap-data, of the stored rows of the table with
    fingerprint ``data_sha256`` (see :func:`unwrap.fit_cache.data_rows_path`)."""
    return f"fit_cache/data_rows/{data_sha256}.json.gz"


def check_table(root, data, data_sha256: str, *, rows_hashes: Mapping[str, str],
                revision: str, download: bool = False, label: str = "data") -> None:
    """Check a model's input table against the one a pinned fit was sampled on.

    Passes when ``data`` has exactly the fingerprint ``data_sha256``
    (:func:`unwrap.fit_cache.data_fingerprint`). Otherwise the stored rows
    of that table (:func:`rows_relpath`, pinned in ``rows_hashes`` and
    fetched from ``revision``) are compared with ``data`` row by row
    (:func:`unwrap.fit_cache.check_data`), which lets through last-bit
    floating-point drift between machines and nothing else. Raises
    :class:`unwrap.fit_cache.CacheMismatch`.
    """
    from unwrap import fit_cache

    root = Path(root)
    relative = rows_relpath(data_sha256)
    rows_path = None
    if fit_cache.data_fingerprint(data) != data_sha256 and relative in rows_hashes:
        fetch(root, {relative: rows_hashes[relative]}, revision, download=download)
        rows_path = root / relative
    fit_cache.check_data(data, data_sha256, rows_path=rows_path, label=label)
