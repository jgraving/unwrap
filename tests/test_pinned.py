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
