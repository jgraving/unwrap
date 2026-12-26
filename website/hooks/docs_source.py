"""Show the source of the functions named on the guide and reference pages.

``helper_source.py`` makes the names of our functions in a notebook's code
open their source in a popover. This hook does the same for the pages written
in Markdown, so their text needs no markup for it:

- Code blocks in Python, R and MATLAB. A Python block is read with its own
  imports. An import in an earlier block of the page also counts, but only
  where the name is called, because a later block may use the same name for
  something else.
- Function names in the text and in tables, such as ``circular_mean`` or
  ``unwrap.loo.compare_elpd(fits)``. A plain word such as ``softplus`` or
  ``identity`` can also be the name of a link or an argument, so it opens a
  source only when it is written as a call (``softplus(x)``) or with its
  module. Names in headings and links are left as they are.

A name in the text can exist in more than one language. The last "In R" or
"In Python" of the section decides, then a heading that names the language,
then the page: a page whose code blocks are all R is an R page, and any other
page is a Python page. A name that the language does not have is looked up in
the other one.
"""

from __future__ import annotations

import ast
import html
import re
from dataclasses import dataclass, field

import helper_source as source
from mkdocs.plugins import event_priority

_BLOCK = re.compile(
    r'(<div class="language-(python|r|matlab) highlight">.*?<code>)(.*?)(</code></pre></div>)', re.S)
_TAG = re.compile(r"<[^>]+>")
_NAME = re.compile(r"((?:[A-Za-z_]\w*\.)*)([A-Za-z_][\w.]*)(\(.*\))?", re.S)
_R_LOCAL = re.compile(r"([\w.]+)\s*(?:<-|=)\s*function\b")

# "In R, ..." and "... and in R ...", but not a passing "(x in R)".
_IN_LANGUAGE = re.compile(r"\b(?:In|and in) (Python|R|MATLAB)\b(?!-)")

# Inline code is not linked inside these elements.
_CLOSED = ("a", "button", "h1", "h2", "h3", "h4", "h5", "h6", "label", "pre", "script",
           "style", "summary", "svg", "template")
_PIECE = re.compile(rf"<(/?)({'|'.join(_CLOSED)})\b[^>]*>|<code>([^<]+)</code>")


def _text(fragment: str) -> str:
    return html.unescape(_TAG.sub("", fragment))


def section_language(text: str) -> str | None:
    """The language that the text of a section last turned to, if any."""
    named = _IN_LANGUAGE.findall(text)
    return named[-1].lower() if named else None


def heading_language(text: str) -> str | None:
    """The language that a heading names, if it names one."""
    for lang, word in (("python", "Python"), ("matlab", "MATLAB"), ("r", "R")):
        if re.search(rf"(?<![\w-]){word}(?![\w-])", text):
            return lang
    return None


@dataclass
class Sources:
    """The functions of the three packages, read when a page first needs them."""

    python: source.PyIndex = field(default_factory=source.PyIndex)
    _r: source.RIndex | None = None
    _matlab: source.MatlabIndex | None = None

    @property
    def r(self) -> source.RIndex:
        if self._r is None:
            self._r = source.RIndex(sorted(source.R_PACKAGE.glob("*.R")))
        return self._r

    @property
    def matlab(self) -> source.MatlabIndex:
        if self._matlab is None:
            self._matlab = source.MatlabIndex()
        return self._matlab

    def resolve(self, helper):
        getattr(self, helper.lang).resolve(helper)

    # ---- code blocks

    def python_block(self, code: str, earlier: dict):
        """Helpers and links of a Python block. Adds its imports to ``earlier``."""
        try:
            tree = ast.parse(code)
        except SyntaxError:
            return [], {}
        imports = [n for n in ast.walk(tree) if isinstance(n, (ast.Import, ast.ImportFrom))]
        own = self.python.namespace(imports, source.PY_ROOT)
        called = {n.func.id for n in ast.walk(tree)
                  if isinstance(n, ast.Call) and isinstance(n.func, ast.Name)}
        called |= {n.func.value.id for n in ast.walk(tree)
                   if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
                   and isinstance(n.func.value, ast.Name)}
        assigned = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store)}
        names = {k: v for k, v in earlier.items() if k in called - assigned} | own
        earlier.update(own)
        return self.python.references(tree, names)

    def block(self, code: str, lang: str, earlier: dict):
        if lang == "python":
            return self.python_block(code, earlier)
        found, links = getattr(self, lang).references(code)
        if lang == "r":  # a function defined in the block hides ours
            local = set(_R_LOCAL.findall(code))
            links = {t: k for t, k in links.items() if t[1] not in local}
            found = [h for h in found if h.name not in local]
        return found, links

    # ---- names in the text

    def python_name(self, module: str, name: str, heading: str, imported: dict):
        """The function ``name``, of ``module`` if the text gives one.
        ``imported`` holds what the code blocks of the page import."""
        module = module.rstrip(".")
        if module:
            for dotted in (module, f"unwrap.{module}"):
                target = self.python.find(dotted) if dotted.startswith("unwrap") else None
                if target is not None:
                    return target.helper(name)
            return None
        # The module that the section is about, then the one that the page
        # imports it from, then the only one that has it.
        for dotted in re.findall(r"unwrap(?:\.\w+)+", heading):
            target = self.python.find(dotted)
            helper = target.helper(name) if target else None
            if helper:
                return helper
        if imported.get(name, ("",))[0] == "func":
            return imported[name][1].helper(imported[name][2])
        defined = {}
        for path in sorted(source.PY_PACKAGE.rglob("*.py")):
            target = self.python.module(path)
            if target and (name in target.defs or name in target.aliases):
                defined[path] = target
        if len(defined) > 1:  # the NumPy version of a link
            defined = {p: m for p, m in defined.items() if p == source.PY_PACKAGE / "link" / "numpy.py"}
        return next(iter(defined.values())).helper(name) if len(defined) == 1 else None

    def name(self, text: str, lang: str, heading: str, imported: dict):
        """The helper that inline code names, and where its name starts in ``text``."""
        match = _NAME.fullmatch(text)
        if not match:
            return None, 0, 0
        module, name, call = match.groups()
        if not (module or call or "_" in name or re.search(r"[a-z][A-Z]", name)):
            return None, 0, 0
        if lang == "matlab":
            local = next((f for n, f in self.matlab.files.items() if n in heading), {})
            helper = local.get(name) or (None if module else self.matlab.helpers.get(name))
        elif lang == "r":
            helper = (self.r.helpers.get(module + name)
                      or self.python_name(module, name, heading, imported))
        else:
            helper = self.python_name(module, name, heading, imported) or self.r.helpers.get(module + name)
        return helper, match.start(2), match.end(2)


def link_blocks(page_html: str, sources: Sources):
    """The page with its code blocks linked, the helpers they use, and the
    names that its Python blocks import."""
    helpers, earlier = [], {}

    def block(match):
        found, links = sources.block(_text(match[3]), match[2], earlier)
        helpers.extend(found)
        return match[1] + source.linkify(match[3], links, match[2]) + match[4]

    return _BLOCK.sub(block, page_html), helpers, earlier


def link_names(page_html: str, sources: Sources, imported: dict):
    """The page with the function names in its text linked, and those helpers."""
    languages = {m[2] for m in _BLOCK.finditer(page_html)}
    page_lang = languages.pop() if len(languages) == 1 else "python"
    helpers, out, last = [], [], 0
    headings: dict[int, str] = {}  # the headings above this point, by level
    closed, heading_start, section_start = [], 0, 0

    for match in _PIECE.finditer(page_html):
        slash, tag, code = match.groups()
        if tag:
            if not slash:
                closed.append(tag)
                heading_start = match.end() if re.fullmatch(r"h\d", tag) else heading_start
            elif tag in closed:
                del closed[len(closed) - 1 - closed[::-1].index(tag):]
                if re.fullmatch(r"h\d", tag):
                    level = int(tag[1])
                    headings = {k: v for k, v in headings.items() if k < level}
                    headings[level] = _text(page_html[heading_start:match.start()])
                    section_start = match.end()
            continue
        if closed:
            continue
        above = [headings[k] for k in sorted(headings, reverse=True)]
        lang = (section_language(_text(page_html[section_start:match.start()]))
                or next(filter(None, map(heading_language, above)), page_lang))
        text = html.unescape(code)
        helper, start, end = sources.name(text, lang, " ".join(above), imported)
        if helper is None:
            continue
        helpers.append(helper)
        button = source._button(helper.key, html.escape(text[start:end]))
        out += [page_html[last:match.start(3)], html.escape(text[:start], quote=False), button,
                html.escape(text[end:], quote=False)]
        last = match.end(3)
    return "".join(out) + page_html[last:], helpers


@event_priority(-20)  # after the hooks that write parts of a page
def on_page_content(html_text, page, config, **kwargs):
    if not page.file.src_uri.endswith(".md"):
        return html_text
    sources = Sources()
    linked, in_blocks, imported = link_blocks(html_text, sources)
    linked, in_text = link_names(linked, sources, imported)
    helpers = in_blocks + in_text
    if not helpers:
        return html_text
    reachable = source.reachable_helpers(helpers, sources.resolve)
    return linked + source.helper_store(reachable.values(), config)
