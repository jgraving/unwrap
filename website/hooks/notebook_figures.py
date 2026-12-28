"""Save notebook figures as files, size them, and mark them for the figure viewer.

Matplotlib and R save the notebook figures at their print size (figsize in
inches, 72 pt per inch), and a browser draws an SVG at that size: 1 pt is
1.33 CSS px, so 7 pt axis labels come out at about 9 px, and a 3-inch panel
is under 300 px wide. Raster outputs carry their own width.

The notebook template embeds every figure as an ``<img>`` with a base64
``data:`` URI, which was up to 90% of the size of a page. This hook writes each
figure to a file in ``assets/notebook-figures/``, which the browser loads when
the reader scrolls near it. The file name has a hash of the figure, so a changed
figure gets a new address. Each image carries its size, so that the text does
not move when the figure arrives.

The hook reads the size of each SVG and gives the image
a CSS width of ``FIGURE_SCALE`` times that width. The stylesheet caps it at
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
import hashlib
import posixpath
import re
import struct
from pathlib import Path

from mkdocs.plugins import event_priority

# Display size relative to the figure's print size. 1.0 shows the figure at
# its print size (7-8 pt figure text at about 9-11 px); click to zoom.
FIGURE_SCALE = 1.0
PT_TO_PX = 4 / 3

_OUTPUT_IMG = re.compile(
    r'(<div class="jp-Rendered(?:SVG|Image) jp-OutputArea-output[^"]*"[^>]*>\s*)<img ([^>]*?)>'
)
_DATA_SRC = re.compile(r'src="data:(image/(?:svg\+xml|png|jpeg));base64,([A-Za-z0-9+/=\s]+)"')
_SVG_ROOT = re.compile(r"<svg\b[^>]*>")
_EXTENSIONS = {"image/svg+xml": "svg", "image/png": "png", "image/jpeg": "jpg"}

# Where the built site keeps the figures.
FIGURE_DIR = "assets/notebook-figures"


def svg_size_px(svg: bytes) -> tuple[float, float] | None:
    """Width and height in CSS px of an SVG, read from its root element."""
    root = _SVG_ROOT.search(svg[:4096].decode("utf-8", "ignore"))
    if not root:
        return None
    size = []
    for name in ("width", "height"):
        match = re.search(rf'\s{name}="([0-9.]+)(pt|px)?"', root.group(0))
        if not match:
            return None
        size.append(float(match.group(1)) * (PT_TO_PX if match.group(2) in (None, "pt") else 1))
    return size[0], size[1]


def raster_size_px(data: bytes) -> tuple[int, int] | None:
    """Width and height in pixels of a PNG or JPEG."""
    if data.startswith(b"\x89PNG"):
        return struct.unpack(">II", data[16:24])
    if not data.startswith(b"\xff\xd8"):
        return None
    at = 2
    while at + 9 <= len(data):  # the segments of a JPEG, up to the one with the size
        _, marker, length = struct.unpack(">BBH", data[at:at + 4])
        if 0xC0 <= marker <= 0xCF and marker not in (0xC4, 0xC8, 0xCC):
            height, width = struct.unpack(">HH", data[at + 5:at + 9])
            return width, height
        at += 2 + length
    return None


def _figure(match: re.Match, page, site_dir: Path) -> str:
    opening, attrs = match.group(1), match.group(2).rstrip("/ ")
    source = _DATA_SRC.search(attrs)
    if source:
        mime, data = source.group(1), base64.b64decode(source.group(2))
        stem = Path(page.file.src_uri).with_suffix("").as_posix().replace("/", "-")
        name = f"{FIGURE_DIR}/{stem}-{hashlib.sha1(data).hexdigest()[:10]}.{_EXTENSIONS[mime]}"
        path = site_dir / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        url = posixpath.relpath(name, posixpath.dirname(page.url) or ".")
        attrs = attrs.replace(source.group(0), f'src="{url}" loading="lazy"')
        size = svg_size_px(data) if mime == "image/svg+xml" else None
        if size:
            width, height = size
            # "auto" uses the figure's own proportions once it has loaded.
            attrs += f' style="width: {width * FIGURE_SCALE:.0f}px; aspect-ratio: auto {width:.2f} / {height:.2f}"'
        elif mime != "image/svg+xml" and 'height="' not in attrs:
            size = raster_size_px(data)
            if size:
                attrs += f' style="aspect-ratio: auto {size[0]} / {size[1]}"'
                if 'width="' not in attrs:
                    attrs += f' width="{size[0]}"'
    if 'class="' in attrs:
        attrs = attrs.replace('class="', 'class="uw-nbfig ', 1).replace('uw-nbfig "', 'uw-nbfig"', 1)
    else:
        attrs = 'class="uw-nbfig" ' + attrs
    return f"{opening}<img {attrs}>"


@event_priority(-10)  # after mkdocs-jupyter has rendered the notebook
def on_page_content(html, page, config, **kwargs):
    if page.file.src_uri.endswith(".ipynb"):
        return _OUTPUT_IMG.sub(lambda m: _figure(m, page, Path(config["site_dir"])), html)
    return html
