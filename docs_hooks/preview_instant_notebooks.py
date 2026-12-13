"""Redesign preview only: keep notebook pages working with in-place page
loads (``navigation.instant``).

When Material swaps a page in, it re-creates every ``<script>`` in the new
content as JavaScript. A notebook page carries its ipywidgets state as a
``<script type="application/vnd.jupyter.widget-state+json">`` data block,
which is JSON, so re-creating it raises a syntax error in the page. The
state only feeds progress-bar widgets saved in the outputs, so the preview
drops the block. The /unwrap/ build is unchanged.
"""

import re

from mkdocs.plugins import event_priority

_WIDGET_STATE = re.compile(
    r'<script type="application/vnd\.jupyter\.widget-state\+json">[\s\S]*?</script>'
)


@event_priority(-10)  # after mkdocs-jupyter has rendered the notebook
def on_page_content(html, page, **kwargs):
    if page.file.src_uri.endswith(".ipynb"):
        return _WIDGET_STATE.sub("", html)
    return html
