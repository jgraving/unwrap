"""Pages of the R reference, and the links between the two languages.

The Python pages (``docs/reference/python/``) are filled by mkdocstrings from
the docstrings in ``unwrap/``. The R pages are generated here from the help
files in ``man/``, which roxygen2 writes from the comments in ``R/``. There is
one page per file in ``R/``, with the markup of the Python pages, so both look
the same.

Every entry in either language gets a row under its name with a button that
opens its source (``helper_source.py``) and, when the other language has the
same function, a link to it.
"""

from __future__ import annotations

import logging
import re
from html import escape
from pathlib import Path

import helper_source
from mkdocs.plugins import event_priority
from mkdocs.structure.files import File

log = logging.getLogger("mkdocs.hooks.api_reference")
ROOT = Path(__file__).resolve().parents[2]
SITE = "https://circularstats.org/unwrap/"

# Functions that do the same under different names: Python, then R.
SAME = {
    "diagnostics.check_convergence": "diagnostics.diagnose_fit",
}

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
            topics.sort(key=lambda t: min(self._position(code, n) for n in t[0]))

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
                log.warning("api_reference: Rd macro \\%s is not supported.", name)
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

    def page(self, name: str) -> str:
        first = (ROOT / "R" / f"{name}.R").read_text(encoding="utf-8").splitlines()[0]
        intro = first.lstrip("# ").strip()
        body = "\n".join(self.topic(*topic) for topic in self.pages[name])
        return f"---\ntitle: {name}\n---\n\n# {name} (R)\n\n{intro}\n\n{body}"


REFERENCE = RReference()


def on_files(files, config):
    for name in REFERENCE.pages:
        files.append(File.generated(config, f"reference/r/{name}.md", content=REFERENCE.page(name)))
    return files


# ---------------------------------------------------------------- the row under a name

_PY_HEADING = re.compile(r'(<h[23] id="unwrap\.([\w.]+)" class="doc doc-heading">.*?</h[23]>)', re.S)
# mkdocstrings folds the "Notes" and "See Also" sections into a box.
_NOTES = re.compile(r'<details class="(?:notes?|see-also|references)" open>\s*<summary>(.*?)</summary>(.*?)</details>', re.S)
# ``{"bulk", "tail"}`` as a type arrives as a tuple.
_CHOICES = re.compile(r"<code>\(((?:&#39;[^&]*&#39;(?:, )?)+)\)</code>")
_ITEM = '<li class="doc-section-item field-body">'
_ITEM_NAME = re.compile(r"\s*<b><code>(.*?)</code></b>(.*)", re.S)
_R_ROW = re.compile(r'<div class="uw-api-row" data-names="([^"]*)"></div>')


def _row(helper, others: list, language: str, blob: str, store: dict) -> str:
    parts = []
    if helper is not None:
        store[helper.key] = helper
        parts.append(f'<button type="button" class="uw-src-ref" data-uw-src="{helper.key}">Source</button>')
    for other in others:
        page, name = other.rsplit(".", 1)
        href = (f"../../r/{page}/#{name}" if language == "R"
                else f"../../python/{page.split('.')[0]}/#unwrap.{page}.{name}")
        parts.append(f'<a href="{href}">{language}: <code>{escape(name)}</code></a>')
    return f'<p class="uw-api-row">{"".join(parts)}</p>' if parts else ""


def _merge_items(html: str) -> str:
    """Parameters documented together, as in ``lo, hi : float``, in one item
    again. Griffe gives each its own item with the same text."""
    first, *items = html.split(_ITEM)
    out = [first]
    for item in items:
        match, previous = _ITEM_NAME.match(item), _ITEM_NAME.match(out[-1])
        if match and previous and match.group(2).startswith(previous.group(2).rstrip()):
            out[-1] = f"<b><code>{previous.group(1)}, {match.group(1)}</code></b>{match.group(2)}"
        else:
            out.append(item)
    return _ITEM.join(out)


def _python_names() -> dict:
    """``{function: module}`` of the documented Python modules."""
    names = {}
    index = helper_source.PyIndex()
    for path in sorted((ROOT / "docs/reference/python").glob("*.md")):
        module = index.find(f"unwrap.{path.stem}")
        for name in module.defs if module else ():
            if not name.startswith("_"):
                names.setdefault(name, path.stem)
    return names


@event_priority(-30)
def on_page_content(html, page, config, files):
    uri = page.file.src_uri
    if not uri.startswith("reference/") or uri.count("/") != 2:
        return html
    blob = helper_source._blob_url(config)
    store = {}
    if uri.startswith("reference/python/"):
        index = helper_source.PyIndex()

        def row(match):
            module, _, name = match.group(2).rpartition(".")
            found = index.find(f"unwrap.{module}") if module else None
            if found is None:  # a method or a property of a class
                return match.group(1)
            same = [f"{REFERENCE.where[name]}.{name}"] if name in REFERENCE.where else []
            same += [SAME[f"{module}.{name}"]] if f"{module}.{name}" in SAME else []
            return match.group(1) + _row(found.helper(name), same, "R", blob, store)

        html = _PY_HEADING.sub(row, html)
        html = _NOTES.sub(lambda m: f'<p><span class="doc-section-title">{m.group(1).capitalize()}:</span></p>'
                                    f'<div class="doc-notes">{m.group(2)}</div>', html)
        html = _merge_items(html)
        html = _CHOICES.sub(lambda m: f"<code>{m.group(1).replace(', ', ' or ')}</code>", html)
    else:
        index = helper_source.RIndex(sorted((ROOT / "R").glob("*.R")))
        python, back = _python_names(), {r: p for p, r in SAME.items()}

        def row(match):
            names = match.group(1).split()
            same = [f"{python[n]}.{n}" for n in names if n in python]
            same += [back[f"{REFERENCE.where[n]}.{n}"] for n in names if f"{REFERENCE.where[n]}.{n}" in back]
            return _row(index.helpers.get(names[0]), same, "Python", blob, store)

        html = _R_ROW.sub(row, html)
    queue = list(store.values())
    while queue:
        helper = queue.pop(0)
        index.resolve(helper)
        for other in helper.refs:
            if other.key not in store:
                store[other.key] = other
                queue.append(other)
    templates = "".join(helper_source.render_helper(h, blob) for h in store.values())
    return html + f'\n<div class="uw-src-store" hidden>{templates}</div>\n'
