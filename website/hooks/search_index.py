"""Keep the search box from slowing the pages down.

The search box finds the text of all pages and the entries of the reference.
Its index is one file of about 0.3 MB (compressed), so

- the code and the output of the notebooks are left out of it, which would make
  it half as large again, and
- a page loads it when the reader points at or enters the search box. Material
  for MkDocs requests it with every page. If a later version requests it in
  another way than with ``XMLHttpRequest``, the script has no effect and the
  search box still works.
"""

import re

from mkdocs.plugins import event_priority

# The attribute must be on elements that do not contain another of the same
# tag, because the search plugin tells elements apart by their tag only.
_CODE = re.compile(r'<(?=(?:pre|table)\b|div class="[^"]*\b(?:jp-InputPrompt|jp-OutputPrompt|clipboard-copy-txt)\b)(\w+)')

# A link with ?q= opens the page with a search, so it loads the index at once.
_WAIT_FOR_SEARCH = """<script>(function () {
  if (/[?&]q=/.test(location.search)) return;
  var request = XMLHttpRequest.prototype, open = request.open, send = request.send;
  request.open = function (method, url) {
    this.uwSearchIndex = /\\/search_index\\.json$/.test(url);
    return open.apply(this, arguments);
  };
  request.send = function () {
    var index = this, events = ["focusin", "pointerover", "touchstart"];
    if (!index.uwSearchIndex) return send.apply(index, arguments);
    function used(event) {
      if (!event.target.closest || !event.target.closest(".md-search, [for=__search]")) return;
      events.forEach(function (name) { document.removeEventListener(name, used); });
      send.call(index);
    }
    events.forEach(function (name) { document.addEventListener(name, used, { passive: true }); });
  };
})();</script>"""


@event_priority(-60)  # after the hooks that look for the cells
def on_page_content(html, page, **kwargs):
    if page.file.src_uri.endswith(".ipynb"):
        return _CODE.sub(r"<\1 data-search-exclude", html)
    return html


def on_post_page(output, page, config):
    return output.replace("</head>", _WAIT_FOR_SEARCH + "</head>", 1)
