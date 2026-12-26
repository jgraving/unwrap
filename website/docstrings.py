"""Read the docstrings of ``unwrap`` for the API reference.

A Griffe extension, listed under ``mkdocstrings`` in ``mkdocs.yml``. The
docstrings follow the NumPy standard and use the reStructuredText of Sphinx,
which ``help()`` and editors show as it is. The site is written in Markdown,
so this turns each docstring's

- ``:func:`name``` (also ``:class:``, ``:meth:``, ``:mod:``) into a link to
  the entry of ``name`` in the reference,
- links to a page of this site into links relative to the reference pages, so
  that the strict build checks them,
- other links into Markdown links, and
- "See Also" section into a list of links.

The properties of a class are documented under "Attributes" in the docstring
of the class, so they get no entry of their own.
"""

from __future__ import annotations

import re

import griffe

SITE = "https://circularstats.org/unwrap/"
_ROLE = re.compile(r":(?:func|class|meth|mod|attr|data):`~?([\w.]+)`")
_LINK = re.compile(r"`([^`<]+?)\s*<(https?://[^>]+)>`_")
_SEE_ALSO = re.compile(r"^See Also\n-{3,}\n(.*?)(?=\n\n[^\n]+\n-{3,}\n|\Z)", re.M | re.S)


def _path(name: str, obj) -> str:
    """The full path of ``name`` as the docstring of ``obj`` refers to it."""
    if name.startswith("unwrap."):
        return name
    scope = obj if obj.is_class or obj.is_module else obj.parent
    while scope is not None:
        head, _, rest = name.partition(".")
        if head in scope.members:
            member = scope.members[head]
            path = member.target_path if member.is_alias else member.path
            return f"{path}.{rest}" if rest else path
        scope = scope.parent
    return name


def _reference(name: str, obj) -> str:
    return f"[`{name.rsplit('.', 1)[-1]}`][{_path(name, obj)}]"


def _link(match: re.Match) -> str:
    text, url = " ".join(match.group(1).split()), match.group(2)
    if url.startswith(SITE):
        page, _, anchor = url.removeprefix(SITE).partition("#")
        url = f"../../{page.rstrip('/')}.md" + (f"#{anchor}" if anchor else "")
    return f"[{text}]({url})"


def _see_also(match: re.Match, obj) -> str:
    items = []
    for line in match.group(1).splitlines():
        if line[:1].strip():
            names, _, text = line.partition(" : ")
            links = ", ".join(_reference(n.strip(), obj) for n in names.split(","))
            items.append(f"- {links}" + (f": {text.strip()}" if text else ""))
        elif line.strip():
            items[-1] += " " + line.strip()
    return "See Also\n--------\n" + "\n".join(items)


def to_markdown(text: str, obj) -> str:
    text = _SEE_ALSO.sub(lambda m: _see_also(m, obj), text)
    text = _ROLE.sub(lambda m: _reference(m.group(1), obj), text)
    return _LINK.sub(_link, text)


class MarkdownDocstrings(griffe.Extension):
    def on_package(self, *, pkg, **kwargs):
        self._convert(pkg)

    def _convert(self, obj):
        if obj.docstring:
            obj.docstring.value = to_markdown(obj.docstring.value, obj)
        for name, member in list(obj.members.items()):
            if member.is_alias:
                continue
            if obj.is_class and "property" in member.labels:
                del obj.members[name]
            else:
                self._convert(member)
