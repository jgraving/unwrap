"""Redraw the "unwrap" wordmark in the logo SVGs from Google Sans Flex.

The docs set the wordmark in Google Sans Flex (weight 650, width 103,
roundness 45, letter spacing -0.025 em, 112 px, baseline at x=228, y=139 in
the logo's 640 x 220 view box; see ``.uw-brand-word`` in
``docs/stylesheets/expressive.css`` and ``animateBrand`` in
``docs/javascripts/lab/circle-lab.js``). This script shapes the same text with
HarfBuzz from the self-hosted font in ``docs/assets/fonts/``, outlines it to a
single path, and replaces the wordmark path (the only ``<path fill=...>``) in
``docs/assets/unwrap-logo.svg`` and ``docs/assets/unwrap-logo-dark.svg``. The
mark and the colors are left as they are.

Requires ``fonttools``, ``brotli`` and ``uharfbuzz``::

    uv run --with fonttools --with brotli --with uharfbuzz \
        python website/diagrams/draw_logo_wordmark.py
"""

from __future__ import annotations

import io
import re
from pathlib import Path

import uharfbuzz as hb
from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.pens.transformPen import TransformPen
from fontTools.ttLib import TTFont

ROOT = Path(__file__).resolve().parents[2]
FONT = ROOT / "docs/assets/fonts/google-sans-flex-v5-web.woff2"
LOGOS = [ROOT / "docs/assets/unwrap-logo.svg", ROOT / "docs/assets/unwrap-logo-dark.svg"]

TEXT = "unwrap"
SIZE = 112.0  # px
LETTER_SPACING = -0.025 * SIZE  # px, after each letter, as CSS applies it
ORIGIN = (228.0, 139.0)  # baseline start, in the logo's root coordinates
# Browsers set opsz from the font size (font-optical-sizing: auto), clamped
# to the font's 10-72 range.
AXES = {"wght": 650, "wdth": 103, "ROND": 45, "opsz": 72, "slnt": 0}


def wordmark_path() -> str:
    tt = TTFont(FONT)
    tt.flavor = None
    buf = io.BytesIO()
    tt.save(buf)
    upem = tt["head"].unitsPerEm

    font = hb.Font(hb.Face(buf.getvalue()))
    font.set_variations(AXES)
    hb_buf = hb.Buffer()
    hb_buf.add_str(TEXT)
    hb_buf.guess_segment_properties()
    hb.shape(font, hb_buf, {"kern": True, "liga": True})

    scale = SIZE / upem
    svg_pen = SVGPathPen(None, ntos=lambda v: f"{v:.3f}".rstrip("0").rstrip("."))
    x = 0.0
    for info, pos in zip(hb_buf.glyph_infos, hb_buf.glyph_positions):
        gx = ORIGIN[0] + x + pos.x_offset * scale
        gy = ORIGIN[1] - pos.y_offset * scale
        # Font units are y-up; SVG is y-down.
        pen = TransformPen(svg_pen, (scale, 0, 0, -scale, gx, gy))
        font.draw_glyph_with_pen(info.codepoint, pen)
        x += pos.x_advance * scale + LETTER_SPACING
    return svg_pen.getCommands()


def main() -> None:
    d = wordmark_path()
    for logo in LOGOS:
        svg = logo.read_text()
        m = re.search(r'<path fill="(#[0-9a-fA-F]{6})"[^>]*/>', svg)
        if m is None:
            raise SystemExit(f"{logo}: wordmark path not found")
        # The mark sits in a translated group; the wordmark is placed in root
        # coordinates, where the animated docs hero sets its text.
        new = f'<path fill="{m.group(1)}" d="{d}"/>'
        svg = svg[: m.start()] + svg[m.end() :]
        svg = svg.replace("</svg>", f"  {new}\n</svg>")
        logo.write_text(svg)
        print(f"wrote {logo.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
