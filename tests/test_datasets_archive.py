"""``ensure_clone`` accepts an extracted unwrap-data release archive."""
import pytest

from unwrap.datasets import ensure_clone


def test_archive_without_git_is_used_in_place(tmp_path):
    root = tmp_path / "unwrap-data"
    (root / "directional").mkdir(parents=True)
    repo = ensure_clone(data_root=tmp_path)
    assert repo.root == root
    assert (root / "directional").is_dir()


def test_archive_without_git_cannot_update(tmp_path):
    (tmp_path / "unwrap-data" / "directional").mkdir(parents=True)
    with pytest.raises(RuntimeError, match="update=True needs one"):
        ensure_clone(data_root=tmp_path, update=True)


def test_non_data_directory_still_refused(tmp_path):
    (tmp_path / "unwrap-data" / "something-else").mkdir(parents=True)
    with pytest.raises(RuntimeError, match="not a git checkout"):
        ensure_clone(data_root=tmp_path)
