"""``website/hooks/checks.yml`` lists every script of the examples' ``checks/`` folders."""
from pathlib import Path

import pytest

yaml = pytest.importorskip("yaml")

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOKS = ROOT / "notebooks"
CHECKS = yaml.safe_load((ROOT / "website/hooks/checks.yml").read_text(encoding="utf-8"))
#: Scripts without a card: comparing two implementations of the same model says
#: nothing about the study. The folder's README describes them.
WITHOUT_CARD = ("locust_marching/checks/stan_vs_pymc/",)
ENTRIES = [(study, entry) for study, entries in CHECKS.items() for entry in entries]


def test_every_example_has_a_notebook():
    stems = {path.stem for path in NOTEBOOKS.rglob("*.ipynb")}
    assert set(CHECKS) <= stems


@pytest.mark.parametrize("study, entry", ENTRIES, ids=lambda x: x if isinstance(x, str) else x["script"])
def test_listed_files_exist(study, entry):
    script = NOTEBOOKS / entry["script"]
    assert script.is_dir() if entry["script"].endswith("/") else script.is_file()
    for path in entry.get("results", []):
        assert (NOTEBOOKS / path).is_file(), path
    assert entry["question"].strip().endswith("?")
    assert entry["answer"].strip()


def test_every_check_is_listed():
    listed = [entry["script"] for _, entry in ENTRIES]
    folders = tuple(path for path in listed if path.endswith("/")) + WITHOUT_CARD
    scripts = [path.relative_to(NOTEBOOKS).as_posix()
               for path in NOTEBOOKS.glob("*/checks/**/*.py")]
    assert scripts
    missing = [path for path in scripts if path not in listed and not path.startswith(folders)]
    assert not missing, f"add these to website/hooks/checks.yml: {missing}"
