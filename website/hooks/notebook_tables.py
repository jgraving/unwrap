"""Show ``|`` in the code of a notebook table without its backslash.

A Markdown table cell needs a backslash before a ``|`` that does not divide
cells, also in code: ``1\\|individual``. GitHub and Jupyter remove the backslash,
but the renderer of the website keeps it in code, so this hook removes it.
"""

import re

from mkdocs.plugins import event_priority

_CELL = re.compile(r"<(t[dh])\b[^>]*>.*?</\1>", re.DOTALL)
_CODE = re.compile(r"<code>[^<]*</code>")


def unescape_pipes(html: str) -> str:
    """Replace ``\\|`` by ``|`` in the inline code of every table cell."""
    return _CELL.sub(
        lambda cell: _CODE.sub(lambda code: code.group().replace("\\|", "|"), cell.group()), html
    )


@event_priority(-10)  # after mkdocs-jupyter has rendered the notebook
def on_page_content(html, page, **kwargs):
    return unescape_pipes(html) if page.file.src_uri.endswith(".ipynb") else html
