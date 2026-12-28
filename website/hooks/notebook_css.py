"""Share the notebook stylesheet between pages, and remove the broken CSS
footer appended by mkdocs-jupyter 0.27.

The notebook template writes the same 590 KB of CSS into every notebook page.
This hook moves it to one file that all of them link to, so the browser
downloads it once. The other pages fetch it when they are idle, and
``docs/javascripts/notebook-styles.js`` keeps it ready, so that a notebook that
is opened from one of them is drawn with its styles at once.
"""

import hashlib
import re
from pathlib import Path

from mkdocs.plugins import event_priority
from mkdocs.utils import get_relative_url

# mkdocs-jupyter 0.27's nbconvert pass appends a <style> block at the end
# of each notebook page whose content is not CSS but the Python repr of
# the page's list of styles, e.g. "['pre { line-height: 125%; }', ...]".
# The block is dead markup: browsers ignore it, and the highlight styles
# the page actually needs already come from the custom template. Under
# markdown_cell_processor: mkdocs the same footer goes through the
# markdown pipeline instead and renders as a visible code block.

# The strip has to run on the rendered page: with
# markdown_cell_processor: jupyter the plugin renders notebook pages
# through nbconvert's HTML (it replaces page.render) and never passes
# them through on_page_markdown, which is why an earlier
# on_page_markdown strip was inert. Priority 0 runs after the
# plugin's own default-priority on_page_content. The rendered page has
# scripts appended after the footer, so the match cannot anchor at end
# of file; the list-repr content is the signature. The match is at most
# one per page, so stripping is idempotent.
_CSS_FOOTER = re.compile(
    r"\n *<style>\n *\[['\"]pre \{ line-height: 125%; \}[\s\S]*?\]\n"
    r" *</style>\n ?"
)


# The template's styles come before the page's toolbar. Styles after it belong to
# an output, such as a table, and stay where they are.
_TOOLBAR = '<div class="unwrap-nb-toolbar">'
_STYLE = re.compile(r'<style type="text/css">(.*?)</style>\s*', re.S)

_stylesheets: dict[str, str] = {}  # {page: stylesheet}


@event_priority(0)  # Late enough for the plugin's on_page_content to run first.
def on_page_content(html, page, config, **kwargs):
    if not page.file.src_uri.endswith(".ipynb"):
        return html
    html = _CSS_FOOTER.sub("", html)
    header, toolbar, body = html.partition(_TOOLBAR)
    css = "\n".join(style.strip() for style in _STYLE.findall(header))
    if not toolbar or not css:
        return html
    name = f"assets/stylesheets/notebook.{hashlib.sha1(css.encode()).hexdigest()[:8]}.css"
    path = Path(config["site_dir"], name)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(css, encoding="utf-8")
    _stylesheets[page.file.src_uri] = name
    return _STYLE.sub("", header) + toolbar + body


def on_post_page(output, page, config):
    own = _stylesheets.get(page.file.src_uri)
    names = [own] if own else sorted(set(_stylesheets.values()))
    rel = 'rel="stylesheet"' if own else 'rel="prefetch" as="style"'
    # Last in the head, after the site's own stylesheets, as when it was in the page.
    links = "".join(f'<link {rel} data-uw-notebook-styles href="{get_relative_url(name, page.url)}">' for name in names)
    return output.replace("</head>", links + "</head>", 1)
