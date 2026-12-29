"""Every name an example script or notebook imports from the package or from
another example script exists there.

The scripts are read, not run, so this also covers the ones that need data,
fits or optional packages.
"""
import ast
import importlib
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOKS = ROOT / "notebooks"
PAPER_FIGURES = ROOT / "paper_figures"
SIMULATIONS = ROOT / "simulations"
FILES = sorted(p for pattern in ("*.py", "*.ipynb") for folder in (NOTEBOOKS, PAPER_FIGURES, SIMULATIONS)
               for p in folder.rglob(pattern)
               if ".ipynb_checkpoints" not in p.parts)


def parse(path):
    if path.suffix == ".py":
        return ast.parse(path.read_text(encoding="utf-8"))
    cells = json.loads(path.read_text(encoding="utf-8"))["cells"]
    lines = "\n".join("".join(c["source"]) for c in cells
                      if c["cell_type"] == "code").splitlines()
    # a shell or magic line becomes a statement, so its block stays valid
    lines = [line[:len(line) - len(line.lstrip())] + "pass"
             if line.lstrip().startswith(("%", "!")) else line for line in lines]
    return ast.parse("\n".join(lines))


def example_module(path, node):
    """The example script that ``node`` imports from, or None."""
    if node.level:
        roots = [path.parents[node.level - 1]]
    else:
        roots = [path.parent, PAPER_FIGURES, NOTEBOOKS, ROOT,
                 *(p for p in path.parents if NOTEBOOKS in [p, *p.parents])]
    parts = (node.module or "").split(".") if node.module else []
    for root in roots:
        target = root.joinpath(*parts)
        for candidate in (target.with_suffix(".py") if parts else None, target / "__init__.py"):
            if candidate is not None and candidate.is_file():
                return candidate
    return None


def defined_names(path):
    """Names bound anywhere at module level, including in ``if`` and ``try``."""
    names, stack = set(), list(parse(path).body)
    while stack:
        node = stack.pop()
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            names.add(node.name)
            continue
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            names |= {(a.asname or a.name).split(".")[0] for a in node.names}
        elif isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store):
            names.add(node.id)
        stack.extend(ast.iter_child_nodes(node))
    if path.name == "__init__.py":
        names |= {p.stem for p in path.parent.glob("*.py")}
        names |= {p.name for p in path.parent.iterdir() if p.is_dir()}
    return names


@pytest.mark.parametrize("path", FILES, ids=lambda p: str(p.relative_to(ROOT)))
def test_imported_names_exist(path):
    missing, tree = [], parse(path)
    # names that some function reuses for a variable of its own
    variables = {n.id for n in ast.walk(tree)
                 if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store)}
    variables |= {n.arg for n in ast.walk(tree) if isinstance(n, ast.arg)}
    for node in ast.walk(tree):
        if not isinstance(node, ast.ImportFrom):
            continue
        wanted = [a.name for a in node.names if a.name != "*"]
        if not node.level and (node.module or "").split(".")[0] == "unwrap":
            try:
                module = importlib.import_module(node.module)
            except ImportError as error:   # or an optional package is missing
                if "unwrap" in (error.name or ""):
                    missing.append(node.module)
                continue
            for name in wanted:
                if not hasattr(module, name):
                    try:
                        importlib.import_module(f"{node.module}.{name}")
                    except ImportError as error:   # or an optional package is missing
                        if "unwrap" in (error.name or ""):
                            missing.append(f"{node.module}.{name}")
            continue
        source = example_module(path, node)
        if source is not None and "*" not in defined_names(source):
            missing += [f"{source.relative_to(ROOT)}: {name}"
                        for name in wanted if name not in defined_names(source)]
        # a script imported as a module (``from bat_homing import posthoc``)
        for alias in node.names if source is not None else ():
            script = source.parent / f"{alias.name}.py"
            if (source.name == "__init__.py" and script.is_file()
                    and (alias.asname or alias.name) not in variables):
                used = {n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)
                        and isinstance(n.value, ast.Name)
                        and n.value.id == (alias.asname or alias.name)}
                missing += [f"{script.relative_to(ROOT)}: {name}"
                            for name in sorted(used - defined_names(script))
                            if not name.startswith("__")]
    assert not missing, f"names that do not exist: {missing}"
