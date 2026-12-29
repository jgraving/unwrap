"""Where the loaders look for the study data when no ``data_root`` is given."""

import os
from pathlib import Path
import subprocess
import sys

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
    assert datasets._resolve_dir("locust_marching", None) == checkout / "density_order"


@pytest.mark.parametrize("example, former", datasets._FORMER_FOLDERS.items())
def test_current_and_former_folder_names(tmp_path, example, former):
    (tmp_path / former).mkdir()
    assert datasets._resolve_dir(example, tmp_path) == tmp_path / former
    assert datasets._resolve_dir(example, tmp_path / former) == tmp_path / former
    (tmp_path / example).mkdir()
    assert datasets._resolve_dir(example, tmp_path) == tmp_path / example
    assert datasets._resolve_dir(example, tmp_path / example) == tmp_path / example


def test_folders_of_a_copy(tmp_path):
    repo = datasets.UnwrapDataRepo(root=tmp_path)
    assert repo.directional_dir == tmp_path / "locust_decision"
    (tmp_path / "directional").mkdir()
    assert repo.directional_dir == tmp_path / "directional"


def test_cache_is_the_default(monkeypatch):
    monkeypatch.delenv("UNWRAP_DATA_ROOT", raising=False)
    assert datasets.default_data_root() == datasets.DEFAULT_DATA_ROOT


def test_argument_wins_over_the_environment(tmp_path, monkeypatch, no_git):
    (tmp_path / "a" / "unwrap-data" / ".git").mkdir(parents=True)
    monkeypatch.setenv("UNWRAP_DATA_ROOT", str(tmp_path / "b"))
    assert datasets.ensure_clone(data_root=tmp_path / "a").root == tmp_path / "a" / "unwrap-data"


def test_importing_the_bat_plots_needs_no_dataset(tmp_path):
    for package in ("arviz", "joblib", "seaborn", "shapely", "tqdm"):
        pytest.importorskip(package)
    notebooks = Path(__file__).resolve().parents[1] / "notebooks"
    empty = tmp_path / "data"
    subprocess.run([sys.executable, "-c",
                    "from bat_homing import figures, layout_data, plots"], check=True, cwd=notebooks,
                   env={**os.environ, "UNWRAP_DATA_ROOT": str(empty), "MPLBACKEND": "Agg"})
    assert not empty.exists()
