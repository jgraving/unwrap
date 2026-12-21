"""Size notebook figures, and mark them for the figure viewer.

Matplotlib and R save the notebook figures at their print size (figsize in
inches, 72 pt per inch), and a browser draws an SVG at that size: 1 pt is
1.33 CSS px, so 7 pt axis labels come out at about 9 px, and a 3-inch panel
is under 300 px wide. Raster outputs carry their own width.

The notebook template embeds every SVG output as an ``<img>`` with a base64
``data:`` URI. This hook reads the ``width`` of each SVG and gives the image
a CSS width of ``FIGURE_SCALE`` times that size. The stylesheet caps it at
the column width (``max-width: 100%``, see ``expressive.css``). Figures are
shown at their print size, the size they have in the paper, so they stay
compact on the page; the figure viewer below shows the vector version at any
zoom for reading the details.

Every figure output (SVG, PNG, JPEG) also gets the ``uw-nbfig`` class,
which ``docs/javascripts/figure-zoom.js`` picks up: clicking a figure opens
it full screen, where it can be zoomed and panned. SVGs stay sharp at any
zoom.
"""

import base64
import re

from mkdocs.plugins import event_priority

# Display size relative to the figure's print size. 1.0 shows the figure at
# its print size (7-8 pt figure text at about 9-11 px); click to zoom.
FIGURE_SCALE = 1.0
PT_TO_PX = 4 / 3

_OUTPUT_IMG = re.compile(
    r'(<div class="jp-Rendered(?:SVG|Image) jp-OutputArea-output"[^>]*>\s*)<img ([^>]*?)>'
)
_SVG_SRC = re.compile(r'src="data:image/svg\+xml;base64,([A-Za-z0-9+/=]+)"')
_SVG_WIDTH = re.compile(r'<svg\b[^>]*?\bwidth="([0-9.]+)(pt|px)?"')


def svg_width_px(b64: str) -> float | None:
    """Width in CSS px of a base64-encoded SVG, read from its root element."""
    head = b64[:4096]
    head = head[: len(head) - len(head) % 4]
    try:
        text = base64.b64decode(head).decode("utf-8", "ignore")
    except ValueError:
        return None
    match = _SVG_WIDTH.search(text)
    if not match:
        return None
    value = float(match.group(1))
    return value * PT_TO_PX if match.group(2) in (None, "pt") else value


def _figure(match: re.Match) -> str:
    opening, attrs = match.group(1), match.group(2)
    style = ""
    src = _SVG_SRC.search(attrs)
    if src:
        width = svg_width_px(src.group(1))
        if width:
            style = f' style="width: {width * FIGURE_SCALE:.0f}px"'
    if 'class="' in attrs:
        attrs = attrs.replace('class="', 'class="uw-nbfig ', 1).replace('uw-nbfig "', 'uw-nbfig"', 1)
    else:
        attrs = 'class="uw-nbfig" ' + attrs
    return f"{opening}<img {attrs}{style}>"


@event_priority(-10)  # after mkdocs-jupyter has rendered the notebook
def on_page_content(html, page, **kwargs):
    if page.file.src_uri.endswith(".ipynb"):
        return _OUTPUT_IMG.sub(_figure, html)
    return html
