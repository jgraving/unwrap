"""Show the source of the functions a notebook cell calls.

The example notebooks stay short by calling plotting and data-prep
functions from their study's helper modules (``notebooks/<study>/plots.py``,
``notebooks/circular_regression_plots.py``, ``notebooks_r/<study>/posthoc.R``
and so on) and from the packages (``unwrap/`` and ``R/``). This hook lets a
reader open that code without leaving the page, so a notebook does not have to
print a function's source:

- Helper names in a cell's code become buttons that open the function's
  source in a popover (``docs/javascripts/helper-source.js``), with a link to
  the same lines on GitHub.
- Helper names in that source are buttons too, so a reader can follow a
  helper into the functions it calls.

Everything is resolved at build time from the source notebook and the
helper files, without importing or running either:

- Python: the notebook's ``import`` and ``from ... import`` statements that
  name a module under ``notebooks/`` (a study package such as
  ``bat_homing`` or a sibling script such as ``circular_regression_plots``)
  or a module of ``unwrap`` map each alias to its file. A cell's references to ``alias.function`` or
  to an imported function are looked up as top-level ``def``/``class``
  statements in that file (or lowercase names assigned from a call),
  following re-exports. Inside a helper, calls to
  other functions of the same module or of modules it imports from the
  study or from ``unwrap`` are linked the same way.
- R: the files under ``notebooks_r/`` that the notebook ``source()``s
  (named as ``"notebooks_r", "<study>", "<file>.R"`` or
  ``"notebooks_r/<study>/<file>.R"``), and the package files under ``R/``
  define the helpers as top-level ``name <- function(...)``; a call is a
  function-name token with that name. The name of a Stan file of the study
  (``"direction_agreement.stan"``) opens the whole program.

Each function's source is a small file of its own in the built site
(``assets/source/<key>.html``), which the page loads when a reader opens the
popover, so the pages stay small. The build writes the files; nothing under
``docs/`` changes.

``docs_source.py`` does the same for the code on the other pages of the site.
"""

from __future__ import annotations

import ast
import html
import json
import logging
import posixpath
import re
from dataclasses import dataclass, field
from pathlib import Path
from urllib.parse import urlsplit

from mkdocs.plugins import event_priority
from pygments import highlight
from pygments.formatters import HtmlFormatter
from pygments.lexers import MatlabLexer, PythonLexer, SLexer, StanLexer
from pygments.token import Name, String

_LOG = logging.getLogger("mkdocs.hooks.helper_source")
ROOT = Path(__file__).resolve().parents[2]
PY_ROOT = ROOT / "notebooks"
R_ROOT = ROOT / "notebooks_r"
PY_PACKAGE = ROOT / "unwrap"
R_PACKAGE = ROOT / "R"
MATLAB_ROOT = ROOT / "Matlab"

# Where the built site keeps the source of each helper.
SOURCE_DIR = "assets/source"
_ALIAS = re.compile(r"^sys\.modules\[__name__\] = (\w+)$", re.M)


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

    @property
    def at(self) -> str:
        """The file and lines, as at the end of a GitHub link."""
        return f"{self.rel}#L{self.start}-L{self.end}"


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
        self.aliases = {}  # ``inv_softplus = inverse_softplus``
        for node in self.tree.body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                self.defs[node.name] = node
            elif isinstance(node, ast.Assign) and isinstance(node.value, ast.Call):
                # Functions made by a call: ``set_style, _save = plots.study_style(...)``.
                for target in node.targets:
                    for name in getattr(target, "elts", [target]):
                        if isinstance(name, ast.Name) and name.id.islower():
                            self.defs[name.id] = node
            elif isinstance(node, ast.Assign) and isinstance(node.value, ast.Name):
                self.aliases.update({t.id: node.value.id for t in node.targets if isinstance(t, ast.Name)})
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
        if name in self.aliases:
            return self.helper(self.aliases[name], seen)
        target = self.namespace.get(name)
        if target and target[0] == "func":
            return target[1].helper(target[2], seen)
        # A compatibility alias: ``sys.modules[__name__] = <package module>``.
        alias = _ALIAS.search(self.source)
        target = self.namespace.get(alias.group(1)) if alias else None
        if target and target[0] == "module":
            return target[1].helper(name, seen)
        return None


class PyIndex:
    """Modules under notebooks/ and unwrap/, parsed on first use."""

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
        if parts[0] == "unwrap" and base == PY_ROOT:
            base = ROOT
        for candidate in (base.joinpath(*parts).with_suffix(".py"),
                          base.joinpath(*parts, "__init__.py")):
            if candidate.is_file() and {PY_ROOT, PY_PACKAGE} & set(candidate.parents):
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
            start = min([node.lineno] + [d.lineno for d in getattr(node, "decorator_list", ())])
            code = "\n".join(module.lines[start - 1:node.end_lineno])
            self.helpers[key] = Helper(key, name, module.path, start, node.end_lineno,
                                       "python", code, module=module, node=node)
        return self.helpers[key]

    def references(self, tree, namespace, local_defs=None, skip=None):
        """Helpers referenced in ``tree`` in order of first use, and the token
        links: ``{("attr", alias, attr) | ("name", name): key}``."""
        found, links = [], {}

        def add(helper, token):
            if helper is None or helper is skip:
                return
            links[token] = helper
            if helper not in found:
                found.append(helper)

        nodes = sorted(
            (n for n in ast.walk(tree) if isinstance(n, (ast.Attribute, ast.Name))),
            key=lambda n: (getattr(n, "lineno", 0), getattr(n, "col_offset", 0)),
        )
        for node in nodes:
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
    """The package files and the study files that the notebook sources."""
    files = sorted(R_PACKAGE.glob("*.R"))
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
        for path in sorted({p for f in files if R_ROOT in f.parents for p in f.parent.glob("*.stan")}):
            code = path.read_text(encoding="utf-8").rstrip("\n")
            self.helpers[path.name] = Helper(_key(path, "stan"), path.name, path, 1,
                                             code.count("\n") + 1, "stan", code, resolved=True)

    def references(self, code, skip=None):
        found, links = [], {}
        for token, value in SLexer().get_tokens(code):
            if token in String:
                value = value.strip("\"'")
            elif token not in Name.Function:
                continue
            if value in self.helpers and (token in String) == (self.helpers[value].lang == "stan"):
                helper = self.helpers[value]
                if helper is skip:
                    continue
                links[("string" if token in String else "name", value)] = helper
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


# ---------------------------------------------------------------- MATLAB

_MATLAB_DEF = re.compile(r"^function\b[ \t]*(?:[^=\n(]*=[ \t]*)?(\w+)", re.MULTILINE)


class MatlabIndex:
    """The functions in ``Matlab/unwrap_functions/`` (one per file) and the
    local functions of the scripts in ``Matlab/``."""

    def __init__(self):
        self.files: dict[str, dict[str, Helper]] = {}  # {file name: {function name: helper}}
        self.helpers: dict[str, Helper] = {}  # the shared functions
        for path in sorted(MATLAB_ROOT.glob("*.m")):
            self.files[path.name] = self._definitions(path)
        for path in sorted((MATLAB_ROOT / "unwrap_functions").glob("*.m")):
            self.helpers.update(self._definitions(path))

    @staticmethod
    def _definitions(path: Path) -> dict[str, Helper]:
        text = path.read_text(encoding="utf-8")
        lines = text.splitlines()
        starts = [(text.count("\n", 0, m.start()) + 1, m.group(1)) for m in _MATLAB_DEF.finditer(text)]
        out = {}
        for i, (first, name) in enumerate(starts):
            end = starts[i + 1][0] - 1 if i + 1 < len(starts) else len(lines)
            # The comments before the next function belong to that function.
            while end > first and (not lines[end - 1].strip() or lines[end - 1].startswith("%")):
                end -= 1
            start = first
            while start > 1 and lines[start - 2].startswith("%"):
                start -= 1
            out[name] = Helper(_key(path, name), name, path, start, end, "matlab",
                               "\n".join(lines[start - 1:end]))
        return out

    def references(self, code, skip=None, local=None):
        """Helpers named in ``code``. ``local`` holds the functions of the
        same script, which win over the shared ones."""
        known = {**self.helpers, **(local or {})}
        found, links = [], {}
        for token, value in MatlabLexer().get_tokens(code):
            helper = known.get(value) if token is Name else None
            if helper is None or helper is skip:
                continue
            links[("name", value)] = helper
            if helper not in found:
                found.append(helper)
        return found, links

    def resolve(self, helper: Helper):
        if not helper.resolved:
            helper.resolved = True
            helper.refs, helper.links = self.references(
                helper.code, skip=helper, local=self.files.get(helper.path.name))


# ---------------------------------------------------------------- HTML

_SPAN = r'<span class="{cls}">{name}</span>'
_DOT = '<span class="o">.</span>'


def _button(helper: Helper, inner: str) -> str:
    return (f'<button type="button" class="uw-src-ref" data-uw-src="{helper.key}" '
            f'data-uw-at="{helper.at}" '
            f'title="Show the source code">{inner}</button>')


def linkify(code_html: str, links: dict, lang: str) -> str:
    """Wrap the highlighted tokens named in ``links`` in popover buttons."""
    for token, helper in links.items():
        if token[0] == "attr":
            _, alias, attr = token
            pattern = re.compile(
                "(" + re.escape(_SPAN.format(cls="n", name=alias) + _DOT) + ")"
                "(" + re.escape(_SPAN.format(cls="n", name=attr)) + ")"
            )
            code_html = pattern.sub(lambda m, helper=helper: m.group(1) + _button(helper, m.group(2)), code_html)
        elif token[0] == "string":
            pattern = re.compile(r'<span class="s\w*">(?:"|&quot;)' + re.escape(token[1]) + r'(?:"|&quot;)</span>')
            code_html = pattern.sub(lambda m, helper=helper: _button(helper, m.group(0)), code_html)
        else:
            name = token[1]
            cls = "nf" if lang == "r" else "n"
            pattern = re.compile(
                "(?<!" + re.escape(_DOT) + ")"
                "(" + re.escape(_SPAN.format(cls=cls, name=html.escape(name))) + ")"
            )
            code_html = pattern.sub(lambda m, helper=helper: _button(helper, m.group(1)), code_html)
    return code_html


_FORMATTER = HtmlFormatter(nowrap=True)


def _reference_link(helper: Helper, site: str) -> str:
    """A link to the entry of ``helper`` in the reference, if it has one."""
    import reference_index  # which reads the packages with the classes above

    entry = reference_index.entry(helper)
    return f'<a class="uw-src-doc" href="{site}{entry.url}">Reference</a>' if entry else ""


def render_helper(helper: Helper, blob: str, site: str = "/") -> str:
    """What the popover shows for ``helper``. ``site`` is the path of the home page."""
    lexer = {"python": PythonLexer, "r": SLexer, "stan": StanLexer, "matlab": MatlabLexer}[helper.lang]()
    code_html = linkify(highlight(helper.code, lexer, _FORMATTER), helper.links, helper.lang)
    url = f"{blob}/{helper.at}"
    lines = f"line {helper.start}" if helper.start == helper.end else f"lines {helper.start}\u2013{helper.end}"
    lang_class = {"python": "hl-python", "matlab": "hl-matlab"}.get(helper.lang, "hl-R")
    return (
        f'<div class="uw-src-block" data-uw-name="{html.escape(helper.name)}{'' if helper.lang == 'stan' else '()'}">'
        f'<div class="uw-src-head"><code class="uw-src-name">{html.escape(helper.name)}</code>'
        f'{_reference_link(helper, site)}'
        f'<a class="uw-src-file" href="{url}" target="_blank" rel="noopener" '
        f'title="Open these lines on GitHub">{helper.rel}, {lines}</a></div>'
        f'<div class="highlight-ipynb {lang_class} uw-src-code"><pre>{code_html}</pre></div>'
        f'</div>'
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
    """``{cell_id: (pre_start, pre_end)}`` of the rendered code cells."""
    spans = {}
    for match in re.finditer(r'<div class="jp-Cell jp-CodeCell[^"]*" id="cell-id=([^"]+)">', page_html):
        start = match.end()
        pre = re.compile(r'<div class="highlight-ipynb[^"]*"><pre>').search(page_html, start)
        if pre is None:
            continue
        pre_end = page_html.find("</pre>", pre.end())
        spans[match.group(1)] = (pre.end(), pre_end)
    return spans


def _blob_url(config) -> str:
    repo = (config.get("repo_url") or "").rstrip("/")
    edit = config.get("edit_uri") or "blob/main/"
    branch = edit.strip("/").split("/")
    branch = branch[1] if len(branch) > 1 and branch[0] in ("blob", "edit") else "main"
    return f"{repo}/blob/{branch}"


def reachable_helpers(helpers, resolve) -> dict[str, Helper]:
    """``helpers`` and every helper they call, directly or not, by key.
    ``resolve(helper)`` fills in the references of one helper."""
    reachable, queue = {}, list(helpers)
    while queue:
        helper = queue.pop(0)
        if helper.key in reachable:
            continue
        reachable[helper.key] = helper
        resolve(helper)
        queue.extend(h for h in helper.refs if h.key not in reachable)
    return reachable


def publish_helpers(helpers, resolve, page, config) -> str:
    """Write the source of ``helpers``, and of every helper they call, to one
    file each in the built site. Returns the element that tells the page's
    script where the files are, to append to the page."""
    blob, site = _blob_url(config), urlsplit(config.get("site_url") or "/").path
    folder = Path(config["site_dir"], SOURCE_DIR)
    folder.mkdir(parents=True, exist_ok=True)
    for helper in reachable_helpers(helpers, resolve).values():
        path = folder / f"{helper.key}.html"
        if not path.exists():  # a helper is the same on every page
            path.write_text(render_helper(helper, blob, site), encoding="utf-8")
    sources = posixpath.relpath(SOURCE_DIR, posixpath.dirname(page.url) or ".") + "/"
    return f'\n<div class="uw-src-store" hidden data-uw-files="{sources}" data-uw-blob="{blob}/"></div>\n'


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

    spans = _cell_spans(html_text)
    edits = []
    for cell_id, (_, links) in cells.items():
        if cell_id not in spans:
            continue
        pre_start, pre_end = spans[cell_id]
        lang = "r" if language == "r" else "python"
        edits.append((pre_start, pre_end, linkify(html_text[pre_start:pre_end], links, lang)))
    for start, end, text in sorted(edits, key=lambda e: e[0], reverse=True):
        html_text = html_text[:start] + text + html_text[end:]

    helpers = [h for found, _ in cells.values() for h in found]
    return html_text + publish_helpers(helpers, index.resolve, page, config)
