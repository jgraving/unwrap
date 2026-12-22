"""Cut the picture of each study's main finding out of its published figure.

``website/hooks/findings.yml`` names the figure (a committed PDF) and the box
around the panel, as fractions of the page. This script renders the page with
Poppler's ``pdftoppm`` and writes ``docs/assets/findings/<study>.png``. Run it
from anywhere after one of those figures is redrawn, look at the pictures, and
adjust the box if the panel moved:

    python website/diagrams/crop_findings.py
    python website/diagrams/crop_findings.py bat_homing   # one study

It needs Poppler, Pillow and PyYAML.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import yaml
from PIL import Image, ImageDraw

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "website" / "hooks" / "findings.yml"
OUT = ROOT / "docs" / "assets" / "findings"
WIDTH = 760  # px; twice the largest width of a square panel on the page


def crop(study, entry):
    figure = ROOT / entry["panel"]["figure"]
    left, top, right, bottom = entry["panel"]["box"]
    strips = entry["panel"].get("strips", [[left, right]])
    with tempfile.TemporaryDirectory() as tmp:
        page = Path(tmp) / "page"
        subprocess.run(
            ["pdftoppm", "-singlefile", "-png", "-scale-to-x", str(round(WIDTH / sum(b - a for a, b in strips))),
             "-scale-to-y", "-1", str(figure), str(page)],
            check=True,
        )
        image = Image.open(page.with_suffix(".png")).convert("RGB")
    w, h = image.size
    for x0, y0, x1, y1 in entry["panel"].get("erase", []):
        ImageDraw.Draw(image).rectangle((x0 * w, y0 * h, x1 * w, y1 * h), fill="white")
    pieces = [image.crop((round(a * w), round(top * h), round(b * w), round(bottom * h))) for a, b in strips]
    panel = Image.new("RGB", (sum(p.width for p in pieces), pieces[0].height), "white")
    x = 0
    for piece in pieces:
        panel.paste(piece, (x, 0))
        x += piece.width
    # Line art: a 256-colour palette is a third of the size and looks the same.
    panel = panel.quantize(256, dither=Image.Dither.NONE)
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"{study}.png"
    panel.save(path, optimize=True)
    print(f"{path.relative_to(ROOT)}  {panel.width}x{panel.height}  {path.stat().st_size // 1024} KB")


def main(studies):
    entries = yaml.safe_load(SOURCE.read_text(encoding="utf-8"))
    for study in studies or entries:
        crop(study, entries[study])


if __name__ == "__main__":
    main(sys.argv[1:])
