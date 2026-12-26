"""How the wide documentation figures stack on a phone.

A figure 7 inches wide has labels a third of their size on a phone. Most of the
figures are side-by-side panels, so a phone can show the same panels one below
the other. This script says which panels go where; the page build then cuts them
out of the committed SVG (``website/hooks/phone_diagrams.py``), so there is one
drawing to maintain and the two layouts cannot disagree.

``LAYOUTS`` gives each figure's rows, top to bottom. A row is a list of boxes
``(left, top, right, bottom)`` in the SVG's own units, drawn side by side. The
boxes only need to separate the panels: they are trimmed to what is drawn
inside them. ``shared_axis`` joins the y axis labels of the first panel to a
panel that has none.

Run it after a figure's layout changes (``draw_docs_figures.py`` does):

    python website/diagrams/phone_layouts.py

It writes ``website/hooks/phone_diagrams.json`` and stops if a box cuts through
something or a part of the figure is in no box. A figure with a panel as wide
as the page cannot be stacked this way; its script draws a second, narrower
version with ``save(..., phone=True)``.
"""

from __future__ import annotations

import json
import re
from io import BytesIO
from pathlib import Path

import cairosvg
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
ASSETS = ROOT / "docs" / "assets"
OUT = ROOT / "website" / "hooks" / "phone_diagrams.json"
END = 9999  # the right or bottom edge of the figure
MARGIN = 1.0  # units kept around the ink
SCALE = 2  # pixels per unit when looking for ink


def columns(*cuts, top=0, bottom=END):
    """Boxes between the vertical ``cuts``, from ``top`` to ``bottom``."""
    edges = (0, *cuts, END)
    return [(a, top, b, bottom) for a, b in zip(edges, edges[1:])]


def shared_axis(labels, panel):
    return {"axis": labels, "panel": panel}


def stacked(*cuts, **kw):
    return [[box] for box in columns(*cuts, **kw)]


LAYOUTS = {
    "angle-basics": stacked(325),
    "angle-conventions": [columns(190, 367)[:1], columns(190, 367)[1:]],
    "angle-same-mrl": [columns(190, 372)[:2], columns(190, 372)[2:]],
    "mean-resultant": [columns(185, 365)[:2], columns(185, 365)[2:]],
    "link-circular": stacked(271),
    "link-positive": stacked(270),
    "diagnostics-rhat": stacked(270),
    "goal-individuals": [columns(215)],
    "goal-point-density": [
        [(0, 0, 270, END)],
        [shared_axis((0, 0, 40.5, 190), (270, 0, END, END))],
    ],
    "rediscretization-why": stacked(188, 374),
    "rediscretization-how": [columns(180, 380)[:2], columns(180, 380)[2:]],
    "rediscretization-step-length": stacked(181, 375.5),
    "rediscretization-correlation-measures": [
        [(0, 0, END, 169)],
        *stacked(186, 373.5, top=169),
    ],
    "mixture-vmu": [
        *stacked(240, bottom=240),
        columns(174, 338, 405, top=240)[:2],
        columns(174, 338, 405, top=240)[2:],
    ],
    "mixture-two-component": [
        *stacked(258, bottom=252),
        columns(217, 343, top=252)[:2],
        columns(217, 343, top=252)[2:],
    ],
    "regression-cue-effects": [*stacked(182, 377, bottom=215), columns(313, top=215)],
    "regression-within-between": [
        columns(144, 294, 444, bottom=195)[:2],
        columns(144, 294, 444, bottom=195)[2:],
        *stacked(270, top=195),
    ],
    "regression-treatment-interaction": [
        [(0, 0, 211, 240)],
        [shared_axis((0, 28, 43.5, 174), (211, 0, 386, 240))],
        [shared_axis((0, 28, 43.5, 174), (386, 0, END, 240))],
        columns(345, top=240),
    ],
    "regression-treatment-concentration": [
        *stacked(235, bottom=189),
        *stacked(219, top=189),
    ],
    "regression-partial-pooling": [*stacked(230, bottom=238), [(0, 238, END, END)]],
    "prior-angles": stacked(265),
    "prior-concentration": [
        *stacked(300, bottom=224),
        columns(214, 341, top=224)[:2],
        columns(214, 341, top=224)[2:],
    ],
    "prior-between-animals": [*stacked(300, bottom=237), *stacked(299, top=237)],
    "prior-mixture": [*stacked(300, bottom=224), [(0, 224, END, END)]],
    "bayes-heading-curves": stacked(222),
    "bayes-predictive-check": [
        *stacked(260, bottom=226),
        columns(201, 315, top=226)[:2],
        columns(201, 315, top=226)[2:],
    ],
    "glm-linear-predictors": [
        [(0, 0, 262, 190)], [(262, 0, END, 190)], [(0, 190, 262, END)], [(262, 190, END, END)],
    ],
    "glmm-two-concentrations": stacked(272),
    "glmm-before-after": [*stacked(237, bottom=225), [(0, 225, END, END)]],
    "glmm-within-between": [*stacked(257, bottom=272), *stacked(190, 341, top=272)],
}


class LayoutError(ValueError):
    pass


class Figure:
    """The figure's ink, found by rendering its SVG."""

    def __init__(self, name):
        png = cairosvg.svg2png(url=str(ASSETS / f"{name}.svg"), scale=SCALE)
        pixels = np.asarray(Image.open(BytesIO(png)).convert("RGB")).astype(int)
        self.ink = np.abs(pixels - pixels[0, 0]).max(axis=2) > 24
        width = float(re.search(r'viewBox="0 0 ([\d.]+)', (ASSETS / f"{name}.svg").read_text(encoding="utf-8")).group(1))
        self.scale = pixels.shape[1] / width
        self.seen = np.zeros_like(self.ink)
        self.name = name

    def trim(self, box):
        """``box`` cut down to its ink; an error if an inner edge cuts through some."""
        x0, y0, x1, y1 = box
        a, c = round(x0 * self.scale), round(y0 * self.scale)
        b = min(round(x1 * self.scale), self.ink.shape[1])
        d = min(round(y1 * self.scale), self.ink.shape[0])
        part = self.ink[c:d, a:b]
        inner = {"left": a > 0, "top": c > 0, "right": b < self.ink.shape[1], "bottom": d < self.ink.shape[0]}
        edges = {"left": part[:, 0], "top": part[0], "right": part[:, -1], "bottom": part[-1]}
        cut = [side for side, line in edges.items() if inner[side] and line.any()]
        if cut:
            raise LayoutError(f"{self.name}: box {box} cuts through something at its {', '.join(cut)}")
        if not part.any():
            raise LayoutError(f"{self.name}: box {box} is empty")
        self.seen[c:d, a:b] = True
        cols, rows = np.flatnonzero(part.any(axis=0)), np.flatnonzero(part.any(axis=1))
        s = self.scale
        out = [(a + cols[0]) / s - MARGIN, (c + rows[0]) / s - MARGIN,
               (a + cols[-1] + 1) / s + MARGIN, (c + rows[-1] + 1) / s + MARGIN]
        return [round(float(v), 1) for v in out]


def layout(name, rows):
    figure = Figure(name)
    out = []
    for row in rows:
        cells = []
        for cell in row:
            if isinstance(cell, dict):
                cells.append({"axis": figure.trim(cell["axis"]), "box": figure.trim(cell["panel"])})
            else:
                cells.append({"box": figure.trim(cell)})
        out.append(cells)
    if (figure.ink & ~figure.seen).any():
        raise LayoutError(f"{name}: part of the figure is in no box")
    return out


def main():
    layouts, errors = {}, []
    for name, rows in LAYOUTS.items():
        try:
            layouts[name] = layout(name, rows)
        except LayoutError as error:
            errors.append(str(error))
    if errors:
        raise SystemExit("\n".join(errors))
    lines = ",\n".join(f'  "{k}": {json.dumps(v)}' for k, v in layouts.items())
    OUT.write_text("{\n" + lines + "\n}\n", encoding="utf-8")
    for name, rows in layouts.items():
        widest = max(sum(c["box"][2] - c["box"][0] for c in row) for row in rows)
        print(f"{name:40s} {len(rows)} rows, widest {widest:.0f}")


if __name__ == "__main__":
    main()
