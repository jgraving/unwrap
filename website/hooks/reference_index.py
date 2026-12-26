"""The documented functions of the Python and the R package.

``api_reference.py`` makes the pages of the reference from this, and
``helper_source.py`` links a function's pop-up to its entry.

The Python functions are the names in ``__all__`` of every module that has a
page in ``docs/reference/python/``. The R functions are the exported ones, read
from the help files in ``man/``, which roxygen2 writes from the comments in
``R/``. Neither package is imported or run.
"""

from __future__ import annotations

import ast
import functools
import logging
import re
from dataclasses import dataclass
from html import escape
from pathlib import Path

import helper_source

log = logging.getLogger("mkdocs.hooks.reference_index")
ROOT = Path(__file__).resolve().parents[2]
SITE = "https://circularstats.org/unwrap/"
PYTHON_PAGES = ROOT / "docs" / "reference" / "python"


@dataclass(frozen=True)
class Entry:
    """One function, class or constant in the reference."""

    name: str
    page: str  # its page in the built site, such as "reference/r/circular/"
    anchor: str
    summary: str
    key: str = ""  # of its source in helper_source.py

    @property
    def url(self) -> str:
        return f"{self.page}#{self.anchor}"


def _sentence(text: str) -> str:
    """``text`` on one line, with a period at its end."""
    text = " ".join(text.split())
    return text if text.endswith((".", "?")) else text + "."


# ---------------------------------------------------------------- Python


class PythonReference:
    """The names in ``__all__`` of the documented modules."""

    def __init__(self):
        index = helper_source.PyIndex()
        self.pages: dict[str, list[Entry]] = {}
        self.intros: dict[str, str] = {}
        for path in sorted(PYTHON_PAGES.glob("*.md")):
            page = path.stem
            module = index.find(f"unwrap.{page}")
            self.intros[page] = self._first_paragraph(ast.get_docstring(module.tree))
            self.pages[page] = [
                Entry(name, f"reference/python/{page}/", f"unwrap.{page}.{name}",
                      self._first_paragraph(docstring), getattr(module.helper(name), "key", ""))
                for name in self._exported(module) if (docstring := self._docstring(module, name))]
        self.where = {entry.name: page for page, entries in self.pages.items() for entry in entries}

    @staticmethod
    def _assigned(module, name: str):
        """The position of ``name = ...`` in the module, and its value."""
        for i, node in enumerate(module.tree.body):
            targets = node.targets if isinstance(node, ast.Assign) else [getattr(node, "target", None)]
            if any(isinstance(t, ast.Name) and t.id == name for t in targets):
                return i, node.value
        return None, None

    def _exported(self, module) -> list[str]:
        _, value = self._assigned(module, "__all__")
        return ast.literal_eval(value)

    def _docstring(self, module, name: str) -> str:
        """The docstring of a function or class, or the string below a constant
        or an alias. Empty for a name without one, which gets no entry."""
        helper = module.helper(name)
        if helper is not None and isinstance(helper.node, (ast.FunctionDef, ast.ClassDef)) and helper.name == name:
            return ast.get_docstring(helper.node) or ""
        if module.namespace.get(name, ("",))[0] == "func":  # imported from another module
            module = module.namespace[name][1]
        i, _ = self._assigned(module, name)
        after = module.tree.body[i + 1:i + 2] if i is not None else []
        if after and isinstance(after[0], ast.Expr) and isinstance(after[0].value, ast.Constant):
            return after[0].value.value
        return ""

    @staticmethod
    def _first_paragraph(docstring: str | None) -> str:
        """As Markdown: ``code`` with single backticks, and roles as code."""
        text = " ".join((docstring or "").strip().split("\n\n")[0].split())
        text = re.sub(r":\w+:`~?(?:[\w.]*\.)?(\w+)`", r"`\1`", text)
        return text.replace("``", "`")


# ---------------------------------------------------------------- Rd files


def _parse(text: str, i: int = 0, verbatim: bool = False):
    """Rd source as nested nodes: strings and ``(macro, option, arguments)``.
    Returns the nodes and the index after the closing brace."""
    nodes, buffer = [], []

    def flush():
        if buffer:
            nodes.append("".join(buffer))
            buffer.clear()

    depth = 0
    while i < len(text):
        ch = text[i]
        if ch == "\\":
            macro = re.compile(r"\\([A-Za-z]+)").match(text, i)
            if macro is None:  # an escaped character: \\, \%, \{
                buffer.append(text[i + 1])
                i += 2
                continue
            name, j = macro.group(1), macro.end()
            option, arguments = None, []
            if text[j:j + 1] == "[":
                end = text.index("]", j)
                option, j = text[j + 1:end], end + 1
            while text[j:j + 1] == "{":
                inner, j = _parse(text, j + 1, name in VERBATIM)
                arguments.append(inner)
                if name in ONE_ARGUMENT:
                    break
            flush()
            nodes.append((name, option, arguments))
            i = j
        elif ch == "%" and not verbatim:
            i = text.find("\n", i)
            i = len(text) if i < 0 else i
        elif ch == "{":
            depth += 1
            buffer.append(ch)
            i += 1
        elif ch == "}":
            if depth == 0:
                flush()
                return nodes, i + 1
            depth -= 1
            buffer.append(ch)
            i += 1
        else:
            buffer.append(ch)
            i += 1
    flush()
    return nodes, i


VERBATIM = {"examples", "usage", "dontshow", "dontrun", "donttest", "code", "verb"}
ONE_ARGUMENT = {"code", "verb", "name", "alias", "title", "description", "usage",
                "value", "arguments", "examples", "details", "seealso", "strong",
                "emph", "url", "keyword", "docType", "format", "itemize"}


def _plain(nodes) -> str:
    """The text of nodes without markup, for code."""
    out = []
    for node in nodes:
        if isinstance(node, str):
            out.append(node)
        elif node[0] == "dots":
            out.append("...")
        elif node[0] == "dontshow":
            continue
        elif node[0] == "method":
            out.append(_plain(node[2][0]))
        else:
            out.append(_plain(node[2][-1]) if node[2] else "")
    return "".join(out)


# Opens its page, although the file defines what it needs before it.
_FIRST = {"unwrap_von_mises"}


class RReference:
    """The help files of the R package, grouped by the file in ``R/`` that
    documents them."""

    def __init__(self):
        exported = set(re.findall(r"^export\((.+)\)$", (ROOT / "NAMESPACE").read_text(), re.M))
        self.pages, self.where = {}, {}
        for path in sorted((ROOT / "man").glob("*.Rd")):
            text = path.read_text(encoding="utf-8")
            source = re.search(r"documentation in R/([\w-]+)\.R", text)
            nodes, _ = _parse(text)
            sections = {}
            for node in nodes:
                if not isinstance(node, str):
                    sections.setdefault(node[0], []).append(node[2][0])
            names = [n for n in map(_plain, sections.get("alias", [])) if n in exported]
            if not names or source is None:
                continue
            page = source.group(1)
            self.pages.setdefault(page, []).append((names, sections))
            for name in names:
                self.where[name] = page
        for page, topics in self.pages.items():
            code = (ROOT / "R" / f"{page}.R").read_text(encoding="utf-8")
            topics.sort(key=lambda t: (not _FIRST & set(t[0]), min(self._position(code, n) for n in t[0])))

    @staticmethod
    def _position(code: str, name: str) -> int:
        match = re.search(rf"^{re.escape(name)}\s*(<-|=)", code, re.M)
        return match.start() if match else len(code)

    # ---- Rd to Markdown

    def markdown(self, nodes) -> str:
        out = []
        for node in nodes:
            if isinstance(node, str):
                out.append(node.replace("*", r"\*").replace("_", r"\_"))
                continue
            name, option, arguments = node
            if name in ("code", "verb"):
                out.append(self._code(arguments[0]))
            elif name == "link":
                out.append(self._link(arguments[0], option, self.markdown(arguments[0])))
            elif name == "itemize":
                out.append(self._items(arguments[0]))
            elif name == "url":
                out.append(f"<{_plain(arguments[0])}>")
            elif name == "href":
                out.append(self._href(_plain(arguments[0]), self.markdown(arguments[1])))
            elif name == "strong":
                out.append(f"**{self.markdown(arguments[0])}**")
            elif name == "emph":
                out.append(f"*{self.markdown(arguments[0])}*")
            elif name == "dots":
                out.append("...")
            else:
                log.warning("reference_index: Rd macro \\%s is not supported.", name)
        return "".join(out)

    def _code(self, nodes) -> str:
        if len(nodes) == 1 and not isinstance(nodes[0], str) and nodes[0][0] == "link":
            _, option, arguments = nodes[0]
            return self._link(arguments[0], option, f"`{_plain(arguments[0])}`")
        return f"`{_plain(nodes)}`"

    def _link(self, target, option, text: str) -> str:
        """A link to a function of this package. Other packages stay plain."""
        name = option.removeprefix("=") if option else _plain(target).removesuffix("()")
        if name in self.where:
            return f"[{text}]({self.where[name]}.md#{name})"
        return text

    @staticmethod
    def _href(url: str, text: str) -> str:
        if url.startswith(SITE):
            page, _, anchor = url.removeprefix(SITE).partition("#")
            url = f"../../{page.rstrip('/')}.md" + (f"#{anchor}" if anchor else "")
        return f"[{text}]({url})"

    def _items(self, nodes) -> str:
        items, current = [], None
        for node in nodes:
            if not isinstance(node, str) and node[0] == "item":
                current = []
                items.append(current)
            elif current is not None:
                current.append(node)
        return "\n\n" + "\n".join(f"- {' '.join(self.markdown(i).split())}" for i in items) + "\n\n"

    def _arguments(self, nodes) -> str:
        rows = []
        for node in nodes:
            if not isinstance(node, str) and node[0] == "item":
                name = _plain(node[2][0])
                text = self.markdown(node[2][1]).strip()
                rows.append(f'<li class="doc-section-item field-body" markdown="1"><b><code>{escape(name)}</code></b> –\n'
                            f'<div class="doc-md-description" markdown="1">\n\n{text}\n\n</div></li>')
        return '<ul markdown="1">\n' + "\n".join(rows) + "\n</ul>\n"

    def topic(self, names, sections) -> str:
        """One help file as Markdown."""
        def section(key):
            return self.markdown(sections[key][0]).strip() if key in sections else ""

        anchors = "".join(f'<a id="{n}"></a>' for n in names[1:])
        def heading(text):
            return f'<p><span class="doc-section-title">{text}:</span></p>\n'

        out = [f'## {", ".join(f"`{n}`" for n in names)} {{ #{names[0]} .doc-heading }}\n',
               f'{anchors}<div class="uw-api-row" data-names="{" ".join(names)}"></div>\n']
        if "usage" in sections:
            out.append(f"``` {{ .r .doc-signature }}\n{_plain(sections['usage'][0]).strip()}\n```\n")
        out += [f"{section('title')}.\n", section("description") + "\n"]
        if "arguments" in sections:
            out.append(heading("Arguments"))
            out.append(self._arguments(sections["arguments"][0]))
        if "format" in sections:
            out.append(heading("Format") + f'\n{section("format")}\n')
        if "value" in sections:
            out.append(heading("Returns") + f'\n{section("value")}\n')
        if "details" in sections:
            out.append(heading("Details") + f'\n{section("details")}\n')
        if "seealso" in sections:
            out.append(heading("See also") + f'\n{section("seealso")}\n')
        if "examples" in sections:
            code = _plain(sections["examples"][0]).strip()
            out.append(heading("Examples") + f"\n```r\n{code}\n```\n")
        return "\n".join(out)

    def intro(self, page: str) -> str:
        """The first paragraph of the comment at the top of a file in ``R/``."""
        lines = []
        for line in (ROOT / "R" / f"{page}.R").read_text(encoding="utf-8").splitlines():
            if not line.startswith("# "):
                break
            lines.append(line.removeprefix("# ").strip())
        return " ".join(lines)

    def page(self, name: str) -> str:
        """The page of the functions in one file of ``R/``, as Markdown."""
        body = "\n".join(self.topic(*topic) for topic in self.pages[name])
        return f"---\ntitle: {name}\n---\n\n# {name} (R)\n\n{self.intro(name)}\n\n{body}"

    def entries(self, page: str) -> list[Entry]:
        """The functions of one page, in the order of the file."""
        return [Entry(name, f"reference/r/{page}/", name, _sentence(self.markdown(sections["title"][0])))
                for names, sections in self.pages[page] for name in names]


@functools.cache
def python() -> PythonReference:
    return PythonReference()


@functools.cache
def r() -> RReference:
    return RReference()


def reload():
    """Read the packages again, for the next build."""
    python.cache_clear()
    r.cache_clear()
    _by_key.cache_clear()


@functools.cache
def _by_key() -> dict:
    return {entry.key: entry for entries in python().pages.values() for entry in entries if entry.key}


def entry(helper) -> Entry | None:
    """The entry of a function whose source is ``helper``."""
    if helper.lang == "r":
        page = r().where.get(helper.name) if helper.path.parent == ROOT / "R" else None
        return next((e for e in r().entries(page) if e.name == helper.name), None) if page else None
    return _by_key().get(helper.key) if helper.lang == "python" else None
