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

The model fit snapshots (``fit_cache/``) moved from unwrap-data to
:data:`FITS_REPO`, at the same relative paths and byte for byte. Pins keep
naming unwrap-data revisions; a ``fit_cache/`` file is downloaded from
unwrap-fits at :data:`FITS_REVISION` when its checksum matches there, and
otherwise from unwrap-data's history at the pinned revision. The checksum
decides, so the bytes are the same either way.

Files can also come from local copies of those repositories, such as their
extracted release archives, listed in the environment variable
:data:`MIRRORS_ENV`. A missing file is copied from the first mirror that
holds it with the pinned checksum, before any download, so the pinned
inputs can be read without Git or a network connection.
"""
from __future__ import annotations

import hashlib
import os
import shutil
import subprocess
import urllib.error
import urllib.request
from collections.abc import Mapping
from pathlib import Path

__all__ = ["DATA_REPO", "FITS_REPO", "FITS_REVISION", "FITS_PREFIX", "MIRRORS_ENV",
           "NO_DOWNLOAD_ENV",
           "raw_url", "sha256", "git_blob_sha1", "mirrors", "fetch", "rows_relpath",
           "check_table", "code_revision"]

DATA_REPO = "jgraving/unwrap-data"
#: Repository holding the model fit snapshots, split out of unwrap-data
#: (jgraving/unwrap#467). Same ``fit_cache/`` layout.
FITS_REPO = "jgraving/unwrap-fits"
#: unwrap-fits commit tried first for every ``fit_cache/`` file: it must hold
#: every fit a script pins to an unwrap-data revision or to unwrap-fits (the
#: zebra ``_log`` fits of jgraving/unwrap#485, branch zebra-log-fits).
FITS_REVISION = "e213b853c11325b9bad5ec210550c613d48734eb"
#: Paths under this prefix are fit snapshots.
FITS_PREFIX = "fit_cache/"
#: Environment variable listing local mirrors of unwrap-data and unwrap-fits
#: (directories with the repository layout, such as extracted release
#: archives), separated by :data:`os.pathsep`.
MIRRORS_ENV = "UNWRAP_PINNED_MIRRORS"
#: Environment variable that, set to ``1``, makes every download an error,
#: so a run can show that it read only local files.
NO_DOWNLOAD_ENV = "UNWRAP_PINNED_NO_DOWNLOAD"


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


def git_blob_sha1(path) -> str:
    """Git's object ID of a file's contents (SHA-1 of ``blob <size>\\0`` and
    the bytes), the hash a Git tree lists for it."""
    path = Path(path)
    h = hashlib.sha1(b"blob %d\0" % path.stat().st_size)
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def mirrors() -> list[Path]:
    """The directories listed in :data:`MIRRORS_ENV`, in order."""
    value = os.environ.get(MIRRORS_ENV, "")
    return [Path(p) for p in value.split(os.pathsep) if p]


def _from_mirror(relative: str, expected: str, path: Path) -> bool:
    """Copy ``relative`` to ``path`` from the first mirror whose copy has
    SHA-256 ``expected``. Returns whether a copy was made."""
    for mirror in mirrors():
        source = mirror / relative
        if source.is_file() and sha256(source) == expected:
            path.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, path)
            return True
    return False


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
        Fetch missing files. Without it a missing file that no mirror
        (:data:`MIRRORS_ENV`) holds raises :class:`FileNotFoundError`.
    revisions:
        Per-file revision overrides, for files added to the data repository
        after ``revision``.

    Returns ``root`` as a :class:`~pathlib.Path`.
    """
    root = Path(root)
    revisions = revisions or {}
    for relative, expected in hashes.items():
        path = root / relative
        if not path.exists() and not _from_mirror(relative, expected, path):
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
    if repo == DATA_REPO and relative.startswith(FITS_PREFIX):
        sources.insert(0, (FITS_REPO, FITS_REVISION))
    return sources


def _download(relative: str, expected: str, revision: str, repo: str,
              timeout: float) -> bytes:
    """The bytes of ``relative`` with SHA-256 ``expected``, from the first
    source (:func:`_sources`) that serves them. Only the last source may
    raise a network error; any mismatch raises ``ValueError``."""
    if os.environ.get(NO_DOWNLOAD_ENV) == "1":
        raise FileNotFoundError(f"{relative} is not on disk or in a mirror, and downloads "
                                f"are off ({NO_DOWNLOAD_ENV}=1)")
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
    """Path, within unwrap-fits (and unwrap-data's history), of the stored rows of the table with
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


#: File that ``git archive`` (and so GitHub's release archives) fills with
#: the commit ID through the ``export-subst`` attribute (``.gitattributes``).
ARCHIVE_REVISION_FILE = "unwrap/ARCHIVE_REVISION"


def code_revision(repo) -> str | None:
    """Commit of the unwrap source tree at ``repo``: ``git rev-parse HEAD``
    in a checkout, else the commit recorded in an archive's
    :data:`ARCHIVE_REVISION_FILE`, else ``None``."""
    repo = Path(repo)
    try:
        return subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"], check=True,
                              capture_output=True, text=True).stdout.strip() or None
    except (OSError, subprocess.CalledProcessError):
        pass
    try:
        text = (repo / ARCHIVE_REVISION_FILE).read_text().strip()
    except OSError:
        return None
    return text if len(text) == 40 and all(c in "0123456789abcdef" for c in text) else None
