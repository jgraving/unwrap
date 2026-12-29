"""Names that the package and the examples should not use (AGENTS.md)."""
import ast
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
FOLDERS = ("unwrap", "notebooks", "paper_figures", "simulations", "website", "tools", "tests")
#: Loader named after the data it reads.
ALLOWED = {"load_bat_homing_tracks"}


def _python_sources():
    for folder in FOLDERS:
        for path in sorted((ROOT / folder).rglob("*.py")):
            yield path, path.read_text(encoding="utf-8")
    for path in sorted((ROOT / "notebooks").rglob("*.ipynb")):
        if ".ipynb_checkpoints" in path.parts:
            continue
        for cell in json.loads(path.read_text(encoding="utf-8"))["cells"]:
            if cell["cell_type"] == "code":
                lines = "".join(cell["source"]).split("\n")
                # shell and magic lines are not Python
                yield path, "\n".join("" if line.startswith(("%", "!")) else line
                                      for line in lines)


@pytest.fixture(scope="module")
def nodes():
    return [(path.relative_to(ROOT).as_posix(), node) for path, source in _python_sources()
            for node in ast.walk(ast.parse(source))]


def test_imports_keep_their_names(nodes):
    """Import a function under its own name, not as ``_name``."""
    found = [f"{path}: {alias.name} as {alias.asname}" for path, node in nodes
             if isinstance(node, (ast.Import, ast.ImportFrom))
             for alias in node.names if (alias.asname or "").startswith("_")]
    assert not found, found


def _says_track(name):
    return "track" in re.sub("tracking|untracked", "", name.lower()) and name not in ALLOWED


def test_functions_say_group_or_trajectory_not_track(nodes):
    """``group`` is the sampling unit and ``trajectory`` a path, in Python and R."""
    found = [f"{path}: {node.name}" for path, node in nodes
             if isinstance(node, (ast.FunctionDef, ast.ClassDef)) and _says_track(node.name)
             and not path.startswith("tests/")]
    for folder in ("R", "notebooks_r"):
        for path in sorted((ROOT / folder).rglob("*.R")):
            for name in re.findall(r"^\s*([\w.]+) *<- *function", path.read_text(encoding="utf-8"),
                                   re.MULTILINE):
                if _says_track(name):
                    found.append(f"{path.relative_to(ROOT).as_posix()}: {name}")
    assert not found, found
