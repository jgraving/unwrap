"""unwrap.pinned: checksummed inputs from jgraving/unwrap-data."""
import hashlib
import io
from unittest.mock import patch

import pytest

from unwrap import pinned


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def test_raw_url():
    assert pinned.raw_url("abc", "fit_cache/x.nc") == (
        "https://raw.githubusercontent.com/jgraving/unwrap-data/abc/fit_cache/x.nc")


def test_existing_files_are_checked_and_never_overwritten(tmp_path):
    (tmp_path / "a.txt").write_bytes(b"pinned")
    hashes = {"a.txt": _digest(b"pinned")}
    assert pinned.fetch(tmp_path, hashes, "rev") == tmp_path
    (tmp_path / "a.txt").write_bytes(b"tampered")
    with patch.object(pinned.urllib.request, "urlopen") as download:
        with pytest.raises(ValueError, match="Checksum mismatch"):
            pinned.fetch(tmp_path, hashes, "rev", download=True)
        download.assert_not_called()
    assert (tmp_path / "a.txt").read_bytes() == b"tampered"


def test_missing_file_needs_download(tmp_path):
    with pytest.raises(FileNotFoundError, match="--download"):
        pinned.fetch(tmp_path, {"a.txt": _digest(b"x")}, "rev")


def test_download_checks_hash_and_uses_per_file_revision(tmp_path):
    urls = []

    def fake_urlopen(url, timeout):
        urls.append(url)
        return io.BytesIO(b"later" if url.endswith("b.txt") else b"first")

    hashes = {"a.txt": _digest(b"first"), "sub/b.txt": _digest(b"later")}
    with patch.object(pinned.urllib.request, "urlopen", fake_urlopen):
        pinned.fetch(tmp_path, hashes, "rev1", download=True, revisions={"sub/b.txt": "rev2"})
    assert urls == [pinned.raw_url("rev1", "a.txt"), pinned.raw_url("rev2", "sub/b.txt")]
    assert (tmp_path / "sub" / "b.txt").read_bytes() == b"later"
    with patch.object(pinned.urllib.request, "urlopen", lambda url, timeout: io.BytesIO(b"bad")):
        with pytest.raises(ValueError, match="Downloaded checksum mismatch"):
            pinned.fetch(tmp_path / "new", {"c.txt": _digest(b"good")}, "rev1", download=True)
    assert not (tmp_path / "new" / "c.txt").exists()


def test_sha256_matches_hashlib(tmp_path):
    path = tmp_path / "f.bin"
    path.write_bytes(b"\x00" * (3 << 20) + b"tail")
    assert pinned.sha256(path) == _digest(path.read_bytes())


def test_resolve_fonts_never_substitutes():
    pytest.importorskip("matplotlib")
    from unwrap.plots import resolve_fonts

    with pytest.raises(ValueError, match="unavailable"):
        resolve_fonts(family="AnIntentionallyMissingFigureFont")


def test_fit_snapshots_come_from_unwrap_fits_first(tmp_path):
    urls = []

    def fake_urlopen(url, timeout):
        urls.append(url)
        return io.BytesIO(b"fit")

    hashes = {"fit_cache/x.nc": _digest(b"fit")}
    with patch.object(pinned.urllib.request, "urlopen", fake_urlopen):
        pinned.fetch(tmp_path, hashes, "rev", download=True)
    assert urls == [pinned.raw_url(pinned.FITS_REVISION, "fit_cache/x.nc", pinned.FITS_REPO)]
    assert (tmp_path / "fit_cache" / "x.nc").read_bytes() == b"fit"


def test_fit_snapshot_falls_back_to_unwrap_data_history(tmp_path):
    urls = []

    def fake_urlopen(url, timeout):
        urls.append(url)
        if pinned.FITS_REPO in url:
            return io.BytesIO(b"newer fit")
        return io.BytesIO(b"old fit")

    hashes = {"fit_cache/x.nc": _digest(b"old fit")}
    with patch.object(pinned.urllib.request, "urlopen", fake_urlopen):
        pinned.fetch(tmp_path, hashes, "rev", download=True)
    assert urls == [pinned.raw_url(pinned.FITS_REVISION, "fit_cache/x.nc", pinned.FITS_REPO),
                    pinned.raw_url("rev", "fit_cache/x.nc")]
    assert (tmp_path / "fit_cache" / "x.nc").read_bytes() == b"old fit"

    def missing_in_fits(url, timeout):
        if pinned.FITS_REPO in url:
            raise pinned.urllib.error.HTTPError(url, 404, "Not Found", None, None)
        return io.BytesIO(b"old fit")

    with patch.object(pinned.urllib.request, "urlopen", missing_in_fits):
        pinned.fetch(tmp_path / "b", hashes, "rev", download=True)
    assert (tmp_path / "b" / "fit_cache" / "x.nc").read_bytes() == b"old fit"


def test_data_files_never_come_from_unwrap_fits(tmp_path):
    urls = []

    def fake_urlopen(url, timeout):
        urls.append(url)
        return io.BytesIO(b"data")

    with patch.object(pinned.urllib.request, "urlopen", fake_urlopen):
        pinned.fetch(tmp_path, {"directional/a.csv": _digest(b"data")}, "rev", download=True)
    assert urls == [pinned.raw_url("rev", "directional/a.csv")]


def test_missing_file_is_copied_from_a_mirror_with_the_pinned_hash(tmp_path, monkeypatch):
    stale, good = tmp_path / "stale", tmp_path / "good"
    for mirror, data in ((stale, b"old"), (good, b"pinned")):
        (mirror / "sub").mkdir(parents=True)
        (mirror / "sub" / "a.txt").write_bytes(data)
    monkeypatch.setenv(pinned.MIRRORS_ENV, f"{stale}{pinned.os.pathsep}{good}")
    root = tmp_path / "root"
    with patch.object(pinned.urllib.request, "urlopen") as download:
        pinned.fetch(root, {"sub/a.txt": _digest(b"pinned")}, "rev")
        download.assert_not_called()
    assert (root / "sub" / "a.txt").read_bytes() == b"pinned"
    with pytest.raises(FileNotFoundError, match="--download"):
        pinned.fetch(root, {"sub/b.txt": _digest(b"x")}, "rev")


def test_no_download_env_blocks_downloads(tmp_path, monkeypatch):
    monkeypatch.setenv(pinned.NO_DOWNLOAD_ENV, "1")
    with patch.object(pinned.urllib.request, "urlopen") as download:
        with pytest.raises(FileNotFoundError, match="downloads are off"):
            pinned.fetch(tmp_path, {"a.txt": _digest(b"x")}, "rev", download=True)
        download.assert_not_called()


def test_git_blob_sha1_matches_git(tmp_path):
    import subprocess

    path = tmp_path / "f.bin"
    path.write_bytes(b"\x00" * (3 << 20) + b"tail")
    expected = subprocess.check_output(["git", "hash-object", str(path)], text=True).strip()
    assert pinned.git_blob_sha1(path) == expected


def test_code_revision_from_an_archive(tmp_path):
    rev = "0123456789abcdef0123456789abcdef01234567"
    (tmp_path / "unwrap").mkdir()
    assert pinned.code_revision(tmp_path) is None
    (tmp_path / pinned.ARCHIVE_REVISION_FILE).write_text("$Format:%H$\n")
    assert pinned.code_revision(tmp_path) is None
    (tmp_path / pinned.ARCHIVE_REVISION_FILE).write_text(rev + "\n")
    assert pinned.code_revision(tmp_path) == rev


def test_git_archive_fills_the_archive_revision():
    """The export-subst attribute is set, so archives record the commit."""
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    attributes = (root / ".gitattributes").read_text().split()
    assert pinned.ARCHIVE_REVISION_FILE in attributes and "export-subst" in attributes
    assert (root / pinned.ARCHIVE_REVISION_FILE).read_text().strip() == "$Format:%H$"
