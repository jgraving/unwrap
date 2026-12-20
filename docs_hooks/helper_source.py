"""Show the source of the example helpers a notebook cell calls.

The example notebooks stay short by calling plotting and data-prep
functions from their study's helper modules (``notebooks/<study>/plots.py``,
``notebooks/circular_regression_plots.py``, ``notebooks_r/<study>/posthoc.R``
and so on). This hook lets a reader open that code without leaving the page:

- Under every code cell that calls a helper, a collapsed "Helper code"
  block lists the helpers. Opening it shows each function's source, with a
  link to the same lines on GitHub.
- Helper names in the cell's code (and in the helper source itself, for
  the functions it calls in turn) become buttons that open the source in a
  popover (``docs/javascripts/helper-source.js``).

Everything is resolved at build time from the source notebook and the
helper files, without importing or running either:

- Python: the notebook's ``import`` and ``from ... import`` statements that
  name a module under ``notebooks/`` (a study package such as
  ``bat_homing`` or a sibling script such as ``circular_regression_plots``)
  map each alias to its file. A cell's references to ``alias.function`` or
  to an imported function are looked up as top-level ``def``/``class``
  statements in that file, following re-exports. Inside a helper, calls to
  other functions of the same module or of modules it imports from the
  study are linked the same way.
- R: the files under ``notebooks_r/`` that the notebook ``source()``s
  (named as ``"notebooks_r", "<study>", "<file>.R"`` or
  ``"notebooks_r/<study>/<file>.R"``) define the helpers as top-level
  ``name <- function(...)``; a call is a function-name token with that name.

Each function's source is rendered once per page, inside ``<template>``
elements at the end of the page, so it is neither shown nor searched until
a reader asks for it. Package code (``unwrap``, ``R/``) is documented in
the API pages and is not attached.
"""

from __future__ import annotations

import ast
import html
import json
import logging
import re
from dataclasses import dataclass, field
from pathlib import Path

from mkdocs.plugins import event_priority
from pygments import highlight
from pygments.formatters import HtmlFormatter
from pygments.lexers import PythonLexer, SLexer
from pygments.token import Name

_LOG = logging.getLogger("mkdocs.hooks.helper_source")
ROOT = Path(__file__).resolve().parent.parent
PY_ROOT = ROOT / "notebooks"
R_ROOT = ROOT / "notebooks_r"

# Most helpers a page may carry (direct ones plus the ones they call).
MAX_HELPERS = 600


@dataclass
class Helper:
    key: str
    name: str
    path: Path
    start: int  # 1-based, inclusive
    end: int
    lang: str
    code: str
    refs: list[Helper] = field(default_factory=list)
    links: dict = field(default_factory=dict)
    resolved: bool = False
    module: object = None  # PyModule of a Python helper
    node: object = None  # its ast definition

    @property
    def rel(self) -> str:
        return self.path.relative_to(ROOT).as_posix()


def _key(path: Path, name: str) -> str:
    slug = re.sub(r"[^A-Za-z0-9]+", "-", path.relative_to(ROOT).with_suffix("").as_posix())
    return f"uw-src-{slug}--{name}"


# ---------------------------------------------------------------- Python


class PyModule:
    """One helper file: its top-level definitions and imported names."""

    def __init__(self, path: Path, index: PyIndex):
        self.path = path
        self.index = index
        self.source = path.read_text(encoding="utf-8")
        self.lines = self.source.splitlines()
        self.tree = ast.parse(self.source, filename=str(path))
        self.defs = {}
        for node in self.tree.body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                self.defs[node.name] = node
        self.package = path.parent
        self._namespace = None

    @property
    def namespace(self):
        if self._namespace is None:
            self._namespace = {}  # guards against import cycles
            self._namespace = self.index.namespace(self.tree.body, self.package)
        return self._namespace

    def helper(self, name: str, seen=None):
        """The helper ``name`` refers to in this module, following re-exports."""
        if name in self.defs:
            return self.index.helper_for(self, name)
        seen = seen or set()
        if (self.path, name) in seen:
            return None
        seen.add((self.path, name))
        target = self.namespace.get(name)
        if target and target[0] == "func":
            return target[1].helper(target[2], seen)
        return None


class PyIndex:
    """Helper modules under notebooks/, parsed on first use."""

    def __init__(self):
        self.modules: dict[Path, PyModule | None] = {}
        self.helpers: dict[str, Helper] = {}

    def module(self, path: Path):
        if path not in self.modules:
            try:
                self.modules[path] = PyModule(path, self)
            except (OSError, SyntaxError, UnicodeDecodeError) as err:
                _LOG.info("helper_source: cannot read %s (%s)", path, err)
                self.modules[path] = None
        return self.modules[path]

    def find(self, dotted: str, base: Path = PY_ROOT):
        """The file of module ``dotted`` under ``base``, if it is one."""
        if not dotted:
            init = base / "__init__.py"
            return self.module(init) if init.is_file() else None
        parts = dotted.split(".")
        for candidate in (base.joinpath(*parts).with_suffix(".py"),
                          base.joinpath(*parts, "__init__.py")):
            if candidate.is_file() and PY_ROOT in candidate.parents:
                return self.module(candidate)
        return None

    def namespace(self, statements, package: Path):
        """Names bound by the import statements among ``statements``:
        ``("module", PyModule)`` or ``("func", PyModule, name)``."""
        names = {}
        for node in statements:
            if isinstance(node, ast.Import):
                for alias in node.names:
                    module = self.find(alias.name)
                    if module is None:
                        continue
                    if alias.asname:
                        names[alias.asname] = ("module", module)
                    elif "." not in alias.name:
                        names[alias.name] = ("module", module)
            elif isinstance(node, ast.ImportFrom):
                if node.level:
                    base = package
                    for _ in range(node.level - 1):
                        base = base.parent
                    dotted = node.module or ""
                else:
                    base, dotted = PY_ROOT, node.module or ""
                parent = self.find(dotted, base)
                for alias in node.names:
                    if alias.name == "*":
                        continue
                    bound = alias.asname or alias.name
                    sub = self.find(".".join(p for p in (dotted, alias.name) if p), base)
                    if sub is not None:
                        names[bound] = ("module", sub)
                    elif parent is not None:
                        names[bound] = ("func", parent, alias.name)
        return names

    def helper_for(self, module: PyModule, name: str) -> Helper:
        key = _key(module.path, name)
        if key not in self.helpers:
            node = module.defs[name]
            start = min([node.lineno] + [d.lineno for d in node.decorator_list])
            code = "\n".join(module.lines[start - 1:node.end_lineno])
            self.helpers[key] = Helper(key, name, module.path, start, node.end_lineno,
                                       "python", code, module=module, node=node)
        return self.helpers[key]

    def references(self, tree, namespace, local_defs=None, skip=None):
        """Helpers referenced in ``tree`` in order of first use, and the token
        links: ``{("attr", alias, attr) | ("name", name): key}``."""
        excluded = set()
        for node in ast.walk(tree):
            # print(inspect.getsource(models.f)) already shows the source.
            if (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                    and node.func.attr == "getsource"):
                excluded.update(id(n) for arg in node.args for n in ast.walk(arg))
        found, links = [], {}

        def add(helper, token):
            if helper is None or helper is skip:
                return
            links[token] = helper.key
            if helper not in found:
                found.append(helper)

        nodes = sorted(
            (n for n in ast.walk(tree) if isinstance(n, (ast.Attribute, ast.Name))),
            key=lambda n: (getattr(n, "lineno", 0), getattr(n, "col_offset", 0)),
        )
        for node in nodes:
            if id(node) in excluded:
                continue
            if isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name):
                target = namespace.get(node.value.id)
                if target and target[0] == "module":
                    add(target[1].helper(node.attr), ("attr", node.value.id, node.attr))
            elif isinstance(node, ast.Name) and isinstance(node.ctx, ast.Load):
                target = namespace.get(node.id)
                if target and target[0] == "func":
                    add(target[1].helper(target[2]), ("name", node.id))
                elif local_defs is not None:
                    add(local_defs(node.id), ("name", node.id))
        return found, links

    def resolve(self, helper: Helper):
        if helper.resolved:
            return
        helper.resolved = True
        module = helper.module
        helper.refs, helper.links = self.references(
            helper.node, module.namespace,
            local_defs=lambda n: module.helper(n) if n in module.defs else None,
            skip=helper,
        )


_MAGIC = re.compile(r"^[ \t]*[%!].*$", re.MULTILINE)


def _python_cells(notebook, index: PyIndex):
    """``{cell_id: (helpers, links)}`` for a Python notebook."""
    trees = []
    for cell in notebook["cells"]:
        if cell["cell_type"] != "code":
            continue
        source = "".join(cell["source"])
        try:
            tree = ast.parse(_MAGIC.sub("", source))
        except SyntaxError:
            continue
        trees.append((cell.get("id"), tree))
    statements = [node for _, tree in trees for node in ast.walk(tree)
                  if isinstance(node, (ast.Import, ast.ImportFrom))]
    namespace = index.namespace(statements, PY_ROOT)
    cells = {}
    for cell_id, tree in trees:
        found, links = index.references(tree, namespace)
        if found:
            cells[cell_id] = (found, links)
    return cells


# ---------------------------------------------------------------- R

_R_SOURCE = (
    re.compile(r'"notebooks_r"\s*,\s*((?:"[\w.-]+"\s*,\s*)*)"([\w.-]+\.R)"'),
    re.compile(r'"(notebooks_r/[\w./-]+\.R)"'),
)
_R_DEF = re.compile(r"^([A-Za-z.][\w.]*)[ \t]*(?:<-|=)[ \t]*function\b", re.MULTILINE)


def _r_files(notebook):
    files = []
    for cell in notebook["cells"]:
        if cell["cell_type"] != "code":
            continue
        source = "".join(cell["source"])
        for match in _R_SOURCE[0].finditer(source):
            parts = re.findall(r'"([\w.-]+)"', match.group(1)) + [match.group(2)]
            files.append(R_ROOT.joinpath(*parts))
        for match in _R_SOURCE[1].finditer(source):
            files.append(ROOT / match.group(1))
    out = []
    for path in files:
        if path.is_file() and path not in out:
            out.append(path)
    return out


def _r_skip(text: str, i: int) -> int:
    """Index after the string or comment starting at ``text[i]``."""
    ch = text[i]
    if ch == "#":
        j = text.find("\n", i)
        return len(text) if j < 0 else j
    j = i + 1
    while j < len(text):
        if text[j] == "\\":
            j += 2
            continue
        if text[j] == ch:
            return j + 1
        j += 1
    return j


def _r_match(text: str, i: int, open_ch: str, close_ch: str) -> int:
    """Index after the bracket that closes ``text[i] == open_ch``."""
    depth = 0
    while i < len(text):
        ch = text[i]
        if ch in "#\"'`":
            i = _r_skip(text, i)
            continue
        if ch == open_ch:
            depth += 1
        elif ch == close_ch:
            depth -= 1
            if depth == 0:
                return i + 1
        i += 1
    return len(text)


def _r_definitions(path: Path):
    """``{name: (start_line, end_line)}`` of the top-level functions in an R
    file, each with the comment block right above it."""
    text = path.read_text(encoding="utf-8")
    lines = text.splitlines()
    defs = {}
    for match in _R_DEF.finditer(text):
        paren = text.find("(", match.end())
        if paren < 0:
            continue
        i = _r_match(text, paren, "(", ")")
        while i < len(text) and text[i] in " \t\r\n":
            i += 1
        if i < len(text) and text[i] == "{":
            end = _r_match(text, i, "{", "}")
        else:
            end = text.find("\n", i)
            end = len(text) if end < 0 else end
        start_line = text.count("\n", 0, match.start()) + 1
        end_line = text.count("\n", 0, max(end - 1, match.start())) + 1
        while start_line > 1 and lines[start_line - 2].lstrip().startswith("#"):
            start_line -= 1
        defs[match.group(1)] = (start_line, end_line, lines)
    return defs


class RIndex:
    def __init__(self, files):
        self.helpers: dict[str, Helper] = {}
        for path in files:  # later files win, as with source()
            for name, (start, end, lines) in _r_definitions(path).items():
                code = "\n".join(lines[start - 1:end])
                self.helpers[name] = Helper(_key(path, name), name, path, start, end, "r", code)

    def references(self, code, skip=None):
        found, links = [], {}
        for token, value in SLexer().get_tokens(code):
            if token in Name.Function and value in self.helpers:
                helper = self.helpers[value]
                if helper is skip:
                    continue
                links[("name", value)] = helper.key
                if helper not in found:
                    found.append(helper)
        return found, links

    def resolve(self, helper: Helper):
        if not helper.resolved:
            helper.resolved = True
            helper.refs, helper.links = self.references(helper.code, skip=helper)


def _r_cells(notebook, index: RIndex):
    cells = {}
    for cell in notebook["cells"]:
        if cell["cell_type"] != "code":
            continue
        found, links = index.references("".join(cell["source"]))
        if found:
            cells[cell.get("id")] = (found, links)
    return cells


# ---------------------------------------------------------------- HTML

_SPAN = r'<span class="{cls}">{name}</span>'
_DOT = '<span class="o">.</span>'


def _button(key: str, inner: str) -> str:
    return (f'<button type="button" class="uw-src-ref" data-uw-src="{key}" '
            f'title="Show the source of this helper">{inner}</button>')


def linkify(code_html: str, links: dict, lang: str) -> str:
    """Wrap the highlighted tokens named in ``links`` in popover buttons."""
    for token, key in links.items():
        if token[0] == "attr":
            _, alias, attr = token
            pattern = re.compile(
                "(" + re.escape(_SPAN.format(cls="n", name=alias) + _DOT) + ")"
                "(" + re.escape(_SPAN.format(cls="n", name=attr)) + ")"
            )
            code_html = pattern.sub(lambda m, key=key: m.group(1) + _button(key, m.group(2)), code_html)
        else:
            name = token[1]
            cls = "nf" if lang == "r" else "n"
            pattern = re.compile(
                "(?<!" + re.escape(_DOT) + ")"
                "(" + re.escape(_SPAN.format(cls=cls, name=html.escape(name))) + ")"
            )
            code_html = pattern.sub(lambda m, key=key: _button(key, m.group(1)), code_html)
    return code_html


_FORMATTER = HtmlFormatter(nowrap=True)


def render_helper(helper: Helper, blob: str) -> str:
    lexer = PythonLexer() if helper.lang == "python" else SLexer()
    code_html = linkify(highlight(helper.code, lexer, _FORMATTER), helper.links, helper.lang)
    url = f"{blob}/{helper.rel}#L{helper.start}-L{helper.end}"
    lines = f"line {helper.start}" if helper.start == helper.end else f"lines {helper.start}\u2013{helper.end}"
    lang_class = "hl-python" if helper.lang == "python" else "hl-R"
    return (
        f'<template id="{helper.key}">'
        f'<div class="uw-src-block" data-uw-name="{html.escape(helper.name)}">'
        f'<div class="uw-src-head"><code class="uw-src-name">{html.escape(helper.name)}</code>'
        f'<a class="uw-src-file" href="{url}" target="_blank" rel="noopener" '
        f'title="Open these lines on GitHub">{helper.rel}, {lines}</a></div>'
        f'<div class="highlight-ipynb {lang_class} uw-src-code"><pre>{code_html}</pre></div>'
        f'</div></template>'
    )


def render_details(helpers) -> str:
    # Each name keeps its comma, so a wrapped list never starts a line with one.
    names = " ".join(
        f'<span class="uw-src-item"><code>{html.escape(h.name)}()</code>{"," if i < len(helpers) - 1 else ""}</span>'
        for i, h in enumerate(helpers)
    )
    slots = "".join(
        f'<div class="uw-src-slot" data-uw-src="{h.key}">'
        f'<code>{html.escape(h.name)}</code> in <code>{h.rel}</code></div>'
        for h in helpers
    )
    return (
        f'<details class="uw-src-details"><summary><span class="uw-src-label">Helper code</span> '
        f'<span class="uw-src-names">{names}</span></summary>{slots}</details>'
    )


def _source_notebook(src_uri: str):
    top, name = src_uri.split("/", 1) if "/" in src_uri else ("", src_uri)
    if top not in ("notebooks", "notebooks_r") or "/" in name:
        return None
    base = ROOT / top
    for candidate in [base / name, *sorted(base.glob(f"*/{name}"))]:
        if candidate.is_file():
            return candidate
    return None


def _cell_spans(page_html: str):
    """``{cell_id: (pre_start, pre_end, insert_at)}`` of the rendered code cells."""
    spans = {}
    for match in re.finditer(r'<div class="jp-Cell jp-CodeCell[^"]*" id="cell-id=([^"]+)">', page_html):
        start = match.end()
        pre = re.compile(r'<div class="highlight-ipynb[^"]*"><pre>').search(page_html, start)
        if pre is None:
            continue
        pre_end = page_html.find("</pre>", pre.end())
        txt = re.compile(r'<div class="clipboard-copy-txt" id="cell-\d+">').search(page_html, pre_end)
        if txt is None:
            continue
        # The copy text, editor, input area and input wrapper close in turn.
        close = page_html.find("</div>", txt.end())
        tail = re.compile(r"</div>(?:\s*</div>){4}").match(page_html, close)
        if tail is None:
            continue
        spans[match.group(1)] = (pre.end(), pre_end, tail.end())
    return spans


def _blob_url(config) -> str:
    repo = (config.get("repo_url") or "").rstrip("/")
    edit = config.get("edit_uri") or "blob/main/"
    branch = edit.strip("/").split("/")
    branch = branch[1] if len(branch) > 1 and branch[0] in ("blob", "edit") else "main"
    return f"{repo}/blob/{branch}"


@event_priority(-20)  # after mkdocs-jupyter and the other notebook hooks
def on_page_content(html_text, page, config, **kwargs):
    if not page.file.src_uri.endswith(".ipynb"):
        return html_text
    source = _source_notebook(page.file.src_uri)
    if source is None:
        return html_text
    notebook = json.loads(source.read_text(encoding="utf-8"))
    language = notebook.get("metadata", {}).get("kernelspec", {}).get("language", "python").lower()
    if language == "r":
        index = RIndex(_r_files(notebook))
        cells = _r_cells(notebook, index)
    else:
        index = PyIndex()
        cells = _python_cells(notebook, index)
    if not cells:
        return html_text

    # Every helper reachable from the cells, for the popovers.
    reachable, queue = {}, [h for found, _ in cells.values() for h in found]
    while queue and len(reachable) < MAX_HELPERS:
        helper = queue.pop(0)
        if helper.key in reachable:
            continue
        reachable[helper.key] = helper
        index.resolve(helper)
        queue.extend(h for h in helper.refs if h.key not in reachable)
    for helper in reachable.values():  # links only to helpers on the page
        helper.links = {t: k for t, k in helper.links.items() if k in reachable}

    spans = _cell_spans(html_text)
    edits = []
    for cell_id, (found, links) in cells.items():
        if cell_id not in spans:
            continue
        pre_start, pre_end, insert_at = spans[cell_id]
        lang = "r" if language == "r" else "python"
        edits.append((pre_start, pre_end, linkify(html_text[pre_start:pre_end], links, lang)))
        edits.append((insert_at, insert_at, render_details(found)))
    for start, end, text in sorted(edits, key=lambda e: e[0], reverse=True):
        html_text = html_text[:start] + text + html_text[end:]

    blob = _blob_url(config)
    store = "".join(render_helper(h, blob) for h in reachable.values())
    return html_text + f'\n<div class="uw-src-store" hidden>{store}</div>\n'
