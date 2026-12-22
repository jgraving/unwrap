"""Every notebook's Colab setup cell fetches the sibling modules it needs.

Colab receives only the ``.ipynb``, so ``install_colab(scripts=[...])`` must
name every study module that the listed ones import. This follows the relative
imports in the source and runs nothing, so it needs no optional dependency.
"""
import ast
import json
from pathlib import Path

import pytest

NOTEBOOKS = Path(__file__).resolve().parents[1] / "notebooks"


def _colab_scripts(notebook):
    """The ``scripts`` list of the notebook's ``install_colab`` call."""
    for cell in json.loads(notebook.read_text(encoding="utf-8"))["cells"]:
        source = "".join(cell["source"])
        if cell["cell_type"] != "code" or "install_colab" not in source:
            continue
        for node in ast.walk(ast.parse(source)):
            if (isinstance(node, ast.Call)
                    and getattr(node.func, "id", None) == "install_colab"):
                for keyword in node.keywords:
                    if keyword.arg == "scripts":
                        # A literal list, or a comprehension over literals.
                        expression = ast.Expression(keyword.value)
                        return list(eval(compile(expression, notebook.name, "eval")))
    return []


def _sibling_modules(path):
    """Files named by ``from .x import y`` and ``from . import x``."""
    names = set()
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(node, ast.ImportFrom) and node.level == 1:
            names.update([node.module] if node.module
                         else [alias.name for alias in node.names])
    return {path.parent / f"{name.replace('.', '/')}.py" for name in names}


@pytest.mark.parametrize(
    "notebook", sorted(NOTEBOOKS.rglob("*.ipynb")), ids=lambda path: path.stem)
def test_setup_cell_lists_every_imported_sibling(notebook):
    scripts = _colab_scripts(notebook)
    listed = {NOTEBOOKS / name for name in scripts}
    assert not [name for name in scripts if not (NOTEBOOKS / name).is_file()]
    needed = set().union(*(_sibling_modules(path) for path in listed
                           if path.suffix == ".py"))
    missing = sorted(str(path.relative_to(NOTEBOOKS)) for path in needed - listed)
    assert not missing, f"not fetched in Colab: {missing}"
