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


def _fits_url(relative):
    return pinned.raw_url(pinned.FITS_REVISION, relative, pinned.FITS_REPO)


def _archive_url(relative):
    return pinned.raw_url(pinned.ARCHIVE_FITS_REVISION, relative, pinned.ARCHIVE_FITS_REPO)


def test_fit_snapshots_come_from_unwrap_fits_first(tmp_path):
    urls = []

    def fake_urlopen(url, timeout):
        urls.append(url)
        return io.BytesIO(b"fit")

    hashes = {"fit_cache/x.nc": _digest(b"fit")}
    with patch.object(pinned.urllib.request, "urlopen", fake_urlopen):
        pinned.fetch(tmp_path, hashes, "rev", download=True)
    assert urls == [_fits_url("fit_cache/x.nc")]
    assert (tmp_path / "fit_cache" / "x.nc").read_bytes() == b"fit"


def test_fit_snapshot_falls_back_to_the_archive_then_unwrap_data_history(tmp_path):
    fits, archive = _fits_url("fit_cache/x.nc"), _archive_url("fit_cache/x.nc")
    urls = []

    def fake_urlopen(url, timeout):
        urls.append(url)
        if url == fits:
            raise pinned.urllib.error.HTTPError(url, 404, "Not Found", None, None)
        if url == archive:
            return io.BytesIO(b"newer fit")
        return io.BytesIO(b"old fit")

    hashes = {"fit_cache/x.nc": _digest(b"old fit")}
    with patch.object(pinned.urllib.request, "urlopen", fake_urlopen):
        pinned.fetch(tmp_path, hashes, "rev", download=True)
    assert urls == [fits, archive, pinned.raw_url("rev", "fit_cache/x.nc")]
    assert (tmp_path / "fit_cache" / "x.nc").read_bytes() == b"old fit"

    def missing_in_both(url, timeout):
        if url in (fits, archive):
            raise pinned.urllib.error.HTTPError(url, 404, "Not Found", None, None)
        return io.BytesIO(b"old fit")

    with patch.object(pinned.urllib.request, "urlopen", missing_in_both):
        pinned.fetch(tmp_path / "b", hashes, "rev", download=True)
    assert (tmp_path / "b" / "fit_cache" / "x.nc").read_bytes() == b"old fit"


def test_pin_to_an_old_unwrap_fits_commit_resolves(tmp_path):
    urls = []

    def fake_urlopen(url, timeout):
        urls.append(url)
        if url != _archive_url("fit_cache/x.nc"):
            raise pinned.urllib.error.HTTPError(url, 404, "Not Found", None, None)
        return io.BytesIO(b"fit")

    hashes = {"fit_cache/x.nc": _digest(b"fit")}
    with patch.object(pinned.urllib.request, "urlopen", fake_urlopen):
        pinned.fetch(tmp_path, hashes, "abc123", download=True, repo=pinned.FITS_REPO)
    assert urls == [_fits_url("fit_cache/x.nc"), _archive_url("fit_cache/x.nc")]


def test_data_files_never_come_from_unwrap_fits(tmp_path):
    urls = []

    def fake_urlopen(url, timeout):
        urls.append(url)
        return io.BytesIO(b"data")

    with patch.object(pinned.urllib.request, "urlopen", fake_urlopen):
        pinned.fetch(tmp_path, {"directional/a.csv": _digest(b"data")}, "rev", download=True)
    assert urls == [pinned.raw_url("rev", "directional/a.csv")]


def test_check_files_lists_every_bad_file(tmp_path):
    (tmp_path / "a.txt").write_bytes(b"a")
    (tmp_path / "b.txt").write_bytes(b"changed")
    hashes = {"b.txt": _digest(b"b"), "a.txt": _digest(b"a"), "c.txt": _digest(b"c")}
    with pytest.raises(SystemExit, match=r"inputs: pinned inputs failed \(2\)") as err:
        pinned.check_files(tmp_path, hashes, "inputs")
    assert "checksum mismatch" in str(err.value) and "missing" in str(err.value)
    ok = {"b.txt": _digest(b"changed"), "a.txt": _digest(b"a")}
    assert list(pinned.check_files(tmp_path, ok, "inputs")) == ["a.txt", "b.txt"]


def test_find_root_prefers_a_complete_checkout(tmp_path, monkeypatch):
    monkeypatch.setattr(pinned.Path, "home", lambda: tmp_path / "home")
    data_root = tmp_path / "data"
    checkout = data_root / "unwrap-data"
    checkout.mkdir(parents=True)
    (checkout / "a.txt").write_bytes(b"pinned")
    hashes = {"a.txt": _digest(b"pinned")}
    fallback = tmp_path / "cache"
    monkeypatch.delenv("UNWRAP_DATA_ROOT", raising=False)
    assert pinned.find_root(hashes, "rev", fallback) == fallback
    monkeypatch.setenv("UNWRAP_DATA_ROOT", str(data_root))
    assert pinned.find_root(hashes, "rev", fallback) == checkout
    # A checkout with a changed file is skipped.
    (checkout / "a.txt").write_bytes(b"changed")
    assert pinned.find_root(hashes, "rev", fallback) == fallback
    # include_data_root also looks in $UNWRAP_DATA_ROOT itself, first.
    (data_root / "a.txt").write_bytes(b"pinned")
    assert pinned.find_root(hashes, "rev", fallback, include_data_root=True) == data_root


def test_code_state_of_a_checkout(tmp_path):
    import subprocess

    def git(*args):
        subprocess.run(["git", "-C", str(tmp_path), "-c", "user.name=t",
                        "-c", "user.email=t@example.org", *args], check=True, capture_output=True)

    assert pinned.code_revision(tmp_path) is None
    assert pinned.code_changed(tmp_path) is None
    git("init")
    for name in ("a.py", "b.py"):
        (tmp_path / name).write_text("1\n")
    git("add", ".")
    git("commit", "-m", "x")
    assert len(pinned.code_revision(tmp_path)) == 40
    assert pinned.code_changed(tmp_path) is False
    (tmp_path / "b.py").write_text("2\n")
    assert pinned.code_changed(tmp_path, "a.py") is False
    assert pinned.code_changed(tmp_path, "a.py", "b.py") is True
    git("checkout", "b.py")
    (tmp_path / "new.py").write_text("3\n")
    assert pinned.code_changed(tmp_path) is True
    assert pinned.code_changed(tmp_path, untracked=False) is False
