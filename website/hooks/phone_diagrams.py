"""Phone versions of the wide documentation figures.

On a narrow screen a figure with panels side by side shrinks until its labels
cannot be read. This hook gives those figures a second version with the panels
one below the other, and the browser picks it on screens up to 600 px wide.

- The panels are cut out of the committed SVG while the site builds, following
  ``phone_diagrams.json`` (written and checked by
  ``website/diagrams/phone_layouts.py``). Nothing is redrawn, so the phone
  version always shows the same drawing.
- A figure with a panel as wide as the page has a narrower drawing, committed as
  ``docs/assets/<name>-phone.svg`` by its script, and that file is used.
"""

import json
import logging
import re
from pathlib import Path

from mkdocs.structure.files import File

ASSETS = Path(__file__).resolve().parents[2] / "docs" / "assets"
_LAYOUTS = json.loads(Path(__file__).with_name("phone_diagrams.json").read_text(encoding="utf-8"))
_QUERY = "(max-width: 600px)"
_WIDTH = 250  # units across a phone screen; a row narrower than this is centred
_MAX_SCALE = 1.15  # narrow rows grow by at most this much
_LEGEND_HEIGHT = 50  # rows lower than this hold a legend, not panels
_GAP_X, _GAP_Y, _AXIS_GAP = 12, 20, 4.5
_IMG = re.compile(r'<img\b[^>]*\bsrc="([^"]*?assets/)([\w-]+)\.svg(#only-(?:light|dark))?"[^>]*>')
_AVAILABLE = set()
log = logging.getLogger("mkdocs.hooks.phone_diagrams")


def _panel(box, x, y, scale):
    x0, y0, x1, y1 = box
    w, h = x1 - x0, y1 - y0
    return (
        f'<svg x="{x:.2f}" y="{y:.2f}" width="{w * scale:.2f}" height="{h * scale:.2f}" '
        f'viewBox="{x0} {y0} {w:.2f} {h:.2f}"><use xlink:href="#uw-figure"/></svg>'
    )


def _boxes(cells):
    return [box for cell in cells for box in (cell.get("axis"), cell["box"]) if box]


def _widths(cells):
    return [
        cell["box"][2] - cell["box"][0]
        + (cell["axis"][2] - cell["axis"][0] + _AXIS_GAP if "axis" in cell else 0)
        for cell in cells
    ]


def _total(cells):
    return sum(_widths(cells)) + _GAP_X * (len(cells) - 1)


def _scales(rows):
    """One scale per row. All rows of panels share theirs, so that panels stay
    comparable; legend rows are scaled on their own."""
    scales = [min(_WIDTH / _total(cells), _MAX_SCALE) for cells in rows]
    panels = [max(b[3] - b[1] for b in _boxes(cells)) > _LEGEND_HEIGHT for cells in rows]
    shared = min(s for s, is_panel in zip(scales, panels) if is_panel)
    return [shared if is_panel else s for s, is_panel in zip(scales, panels)]


def _row(cells, y, scale):
    """The panels of one row at height ``y``, and the height the row takes."""
    # Panels cut from the same band keep their relative heights, so circles
    # and axes stay level.
    boxes = _boxes(cells)
    top = min(box[1] for box in boxes)
    x = (_WIDTH - _total(cells) * scale) / 2
    out = []
    for cell, width in zip(cells, _widths(cells)):
        left = x
        if "axis" in cell:
            axis = cell["axis"]
            out.append(_panel(axis, left, y + (axis[1] - top) * scale, scale))
            left += (axis[2] - axis[0] + _AXIS_GAP) * scale
        box = cell["box"]
        out.append(_panel(box, left, y + (box[1] - top) * scale, scale))
        x += (width + _GAP_X) * scale
    return out, (max(box[3] for box in boxes) - top) * scale


def stack(svg, rows):
    """The figure in ``svg`` with its panels arranged in ``rows``."""
    opening = re.search(r"<svg\b[^>]*>", svg)
    body = svg[opening.end() : svg.rindex("</svg>")]
    # The title and description stay outside <defs>, where they are read.
    texts = "".join(re.findall(r"<title\b.*?</title>|<desc\b.*?</desc>", body, re.S))
    body = re.sub(r"<title\b.*?</title>|<desc\b.*?</desc>", "", body, flags=re.S)
    paper = re.search(r'id="patch_1">.*?fill: (#[0-9a-f]{6})', body, re.S)
    panels, y = [], 4.0
    for cells, scale in zip(rows, _scales(rows)):
        row, height = _row(cells, y, scale)
        panels += row
        y += height + _GAP_Y
    height = y - _GAP_Y + 4
    tag = re.sub(r'\s(?:width|height|viewBox)="[^"]*"', "", opening.group())
    tag = tag[:-1] + f' width="{_WIDTH}pt" height="{height:.1f}pt" viewBox="0 0 {_WIDTH} {height:.1f}">'
    return (
        svg[: opening.start()] + tag + texts
        + f'<defs><g id="uw-figure">{body}</g></defs>'
        + f'<rect width="100%" height="100%" fill="{paper.group(1) if paper else "none"}"/>'
        + "".join(panels) + "</svg>\n"
    )


def on_files(files, config, **kwargs):
    _AVAILABLE.clear()
    for name, rows in _LAYOUTS.items():
        for stem in (name, f"{name}-dark"):
            source = ASSETS / f"{stem}.svg"
            if not source.is_file():
                log.warning("phone_diagrams.json lists %s, which has no %s", name, source.name)
                continue
            files.append(File.generated(
                config, f"assets/{stem}-phone.svg", content=stack(source.read_text(encoding="utf-8"), rows)))
            _AVAILABLE.add(stem)
    for path in ASSETS.glob("*-phone*.svg"):
        _AVAILABLE.add(path.stem.replace("-phone", ""))
    return files


def on_page_content(html, page, **kwargs):
    def picture(match):
        base, stem = match.group(1), match.group(2)
        if stem not in _AVAILABLE:
            return match.group()
        return (
            f'<picture><source media="{_QUERY}" srcset="{base}{stem}-phone.svg">'
            f"{match.group()}</picture>"
        )

    return _IMG.sub(picture, html)
