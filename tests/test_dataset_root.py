"""Where the loaders look for the study data when no ``data_root`` is given."""

import subprocess

import pytest

from unwrap import datasets


@pytest.fixture
def no_git(monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError("tried to run git")
    monkeypatch.setattr(subprocess, "run", refuse)


def test_environment_variable_sets_the_checkout(tmp_path, monkeypatch, no_git):
    checkout = tmp_path / "unwrap-data"
    (checkout / "density_order").mkdir(parents=True)
    (checkout / ".git").mkdir()
    monkeypatch.setenv("UNWRAP_DATA_ROOT", str(tmp_path))
    assert datasets.ensure_clone().root == checkout
    assert datasets._resolve_dir("density_order", None) == checkout / "density_order"


def test_cache_is_the_default(monkeypatch):
    monkeypatch.delenv("UNWRAP_DATA_ROOT", raising=False)
    assert datasets.default_data_root() == datasets.DEFAULT_DATA_ROOT


def test_argument_wins_over_the_environment(tmp_path, monkeypatch, no_git):
    (tmp_path / "a" / "unwrap-data" / ".git").mkdir(parents=True)
    monkeypatch.setenv("UNWRAP_DATA_ROOT", str(tmp_path / "b"))
    assert datasets.ensure_clone(data_root=tmp_path / "a").root == tmp_path / "a" / "unwrap-data"
