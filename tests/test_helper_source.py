"""Every unwrap and study function that a notebook cell calls opens its source
on the website (website/hooks/helper_source.py), so notebooks need not print it."""
from __future__ import annotations

import ast
import json
import re
import sys
import types
from pathlib import Path

import pytest

pytest.importorskip("pygments")
try:
    import mkdocs.plugins  # noqa: F401
except ImportError:  # the hook needs only this decorator from MkDocs
    plugins = types.ModuleType("mkdocs.plugins")
    plugins.event_priority = lambda priority: lambda f: f
    sys.modules.setdefault("mkdocs", types.ModuleType("mkdocs"))
    sys.modules["mkdocs.plugins"] = plugins

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "website" / "hooks"))

import helper_source as hook  # noqa: E402


def _notebooks(folder):
    return sorted(p for p in (ROOT / folder).rglob("*.ipynb") if ".ipynb_checkpoints" not in p.parts)


def _code(notebook):
    return [(c.get("id"), "".join(c["source"])) for c in notebook["cells"] if c["cell_type"] == "code"]


def _package_imports(tree):
    """Names that the notebook's imports bind to unwrap or a study: {name: is a module}."""
    studies = {p.stem for p in (ROOT / "notebooks").iterdir()} | {"unwrap"}
    out = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and (node.module or "").split(".")[0] in studies:
            for a in node.names:
                out[a.asname or a.name] = hook.PyIndex().find(f"{node.module}.{a.name}") is not None
        elif isinstance(node, ast.Import):
            for a in node.names:
                if a.name.split(".")[0] in studies:
                    out[a.asname or a.name] = True
    return out


@pytest.mark.parametrize("path", _notebooks("notebooks"), ids=lambda p: p.stem)
def test_python_calls_open_their_source(path):
    notebook = json.loads(path.read_text("utf-8"))
    cells = hook._python_cells(notebook, hook.PyIndex())
    trees = {i: ast.parse(hook._MAGIC.sub("", source)) for i, source in _code(notebook)}
    imported = {}
    for tree in trees.values():
        imported.update(_package_imports(tree))
    missing = []
    for cell, tree in trees.items():
        links = cells.get(cell, ((), {}))[1]
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            f = node.func
            if isinstance(f, ast.Name) and imported.get(f.id) is False and ("name", f.id) not in links:
                missing.append(f.id)
            elif (isinstance(f, ast.Attribute) and isinstance(f.value, ast.Name) and imported.get(f.value.id)
                  and ("attr", f.value.id, f.attr) not in links):
                missing.append(f"{f.value.id}.{f.attr}")
    assert not missing


@pytest.mark.parametrize("path", _notebooks("notebooks_r"), ids=lambda p: p.stem)
def test_r_calls_open_their_source(path):
    notebook = json.loads(path.read_text("utf-8"))
    files = hook._r_files(notebook)
    cells = hook._r_cells(notebook, hook.RIndex(files))
    defined = {name for f in files for name in hook._r_definitions(f)}
    stan = {p.name for f in files if hook.R_ROOT in f.parents for p in f.parent.glob("*.stan")}
    missing = []
    for cell, source in _code(notebook):
        source = re.sub(r"(?m)#.*$", "", source)
        links = {name for _, name in cells.get(cell, ((), {}))[1]}
        called = set(re.findall(r"(?<![\w.$:])([A-Za-z][\w.]*)\(", source)) & defined
        named = {name for name in stan if f'"{name}"' in source}
        local = set(re.findall(r"([A-Za-z][\w.]*)\s*<-\s*function", source))
        missing += sorted((called | named) - links - local)
    assert not missing


def test_popover_shows_a_package_function_and_a_stan_program():
    index = hook.PyIndex()
    helper = index.find("unwrap.circular").helper("wrap_pi")
    assert helper.code.startswith("def wrap_pi") and "wrap_pi()" in hook.render_helper(helper, "blob")
    folder = hook.R_ROOT / "locust_marching"
    r = hook.RIndex([folder / "posthoc.R"])
    found, links = r.references('x <- file.path("a", "direction_agreement.stan")')
    assert found[0].lang == "stan" and "log_i0" in hook.render_helper(found[0], "blob")
    from pygments import highlight
    html = highlight('f("direction_agreement.stan")', hook.SLexer(), hook._FORMATTER)
    assert "uw-src-ref" in hook.linkify(html, links, "r")
