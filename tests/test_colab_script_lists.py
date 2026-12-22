"""Every notebook's Colab setup cell fetches the modules the notebook needs.

Colab receives only the ``.ipynb``, so ``install_colab(scripts=[...])`` must
name every file of ``notebooks/`` that the notebook imports, directly or
through another file, at the top of a module or inside a function. This reads
the source and runs nothing, so it needs no optional dependency. It cannot see
data files that the code opens.
"""
import ast
import json
from pathlib import Path

import pytest

NOTEBOOKS = Path(__file__).resolve().parents[1] / "notebooks"


def _code_cells(notebook):
    """The source of each code cell, without ``%`` and ``!`` lines."""
    cells = json.loads(notebook.read_text(encoding="utf-8"))["cells"]
    return ["".join(line for line in cell["source"]
                    if not line.lstrip().startswith(("%", "!")))
            for cell in cells if cell["cell_type"] == "code"]


def _colab_scripts(notebook):
    """The ``scripts`` list of the notebook's ``install_colab`` call."""
    for source in _code_cells(notebook):
        for node in ast.walk(ast.parse(source)):
            if (isinstance(node, ast.Call)
                    and getattr(node.func, "id", None) == "install_colab"):
                for keyword in node.keywords:
                    if keyword.arg == "scripts":
                        # A literal list, or a comprehension over literals.
                        expression = ast.Expression(keyword.value)
                        return list(eval(compile(expression, notebook.name, "eval")))
    return []


def _imported_files(source, folder=NOTEBOOKS):
    """Files of ``notebooks/`` that ``source``, a module in ``folder``, imports."""
    names = []
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Import):
            names += [NOTEBOOKS / alias.name.replace(".", "/") for alias in node.names]
        elif isinstance(node, ast.ImportFrom):
            base = [NOTEBOOKS, folder, *folder.parents][node.level]
            module = base / (node.module or "").replace(".", "/")
            names += [module, *(module / alias.name for alias in node.names)]
    files = [path for name in names for path in (name.with_suffix(".py"), name / "__init__.py")]
    return {path for path in files if path.is_file()}


def _needed_files(notebook):
    """Every file the notebook imports, following the imports of each one."""
    needed = set()
    found = set().union(*map(_imported_files, _code_cells(notebook)))
    while found:
        needed |= found
        found = set().union(*(_imported_files(path.read_text(encoding="utf-8"), path.parent)
                              for path in found)) - needed
    return needed


@pytest.mark.parametrize(
    "notebook", sorted(NOTEBOOKS.rglob("*.ipynb")), ids=lambda path: path.stem)
def test_setup_cell_lists_every_imported_file(notebook):
    scripts = _colab_scripts(notebook)
    assert not [name for name in scripts if not (NOTEBOOKS / name).is_file()]
    missing = sorted(str(path.relative_to(NOTEBOOKS)) for path in
                     _needed_files(notebook) - {NOTEBOOKS / name for name in scripts})
    assert not missing, f"not fetched in Colab: {missing}"
