"""Keep the code and the output of the notebooks out of the search index.

The search box finds the text of the notebooks and the entries of the
reference. Every reader downloads the index, and the code would make it
half as large again.
"""

import re

from mkdocs.plugins import event_priority

# The attribute must be on elements that do not contain another of the same
# tag, because the search plugin tells elements apart by their tag only.
_CODE = re.compile(r'<(?=(?:pre|table)\b|div class="[^"]*\b(?:jp-InputPrompt|jp-OutputPrompt|clipboard-copy-txt)\b)(\w+)')


@event_priority(-60)  # after the hooks that look for the cells
def on_page_content(html, page, **kwargs):
    if page.file.src_uri.endswith(".ipynb"):
        return _CODE.sub(r"<\1 data-search-exclude", html)
    return html
