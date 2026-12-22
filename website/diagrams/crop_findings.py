"""Cut the picture of each study's main finding out of its published figure.

``website/hooks/findings.yml`` names the figure and the box around the panel, as
fractions of the page. The figure is a committed PDF, which is rendered with
Poppler's ``pdftoppm``, or a notebook with the number of the cell that saved it as
SVG. The script writes ``docs/assets/findings/<study>.png`` and
``<study>-dark.png``, the same picture recoloured for the dark theme. Run it
from anywhere after one of those figures is redrawn, look at the pictures, and
adjust the box if the panel moved:

    python website/diagrams/crop_findings.py
    python website/diagrams/crop_findings.py bat_homing   # one study

It needs Poppler, CairoSVG, NumPy, Pillow and PyYAML.
"""

import io
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import cairosvg
import numpy as np
import yaml
from PIL import Image, ImageColor, ImageDraw

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "website" / "hooks" / "findings.yml"
OUT = ROOT / "docs" / "assets" / "findings"
WIDTH = 760  # px; twice the largest width of a square panel on the page


# sRGB to OKLab and back (Ottosson 2020), to change lightness and keep the hue.
LMS = np.array([[0.4122214708, 0.5363325363, 0.0514459929],
                [0.2119034982, 0.6806995451, 0.1073969566],
                [0.0883024619, 0.2817188376, 0.6299787005]])
LAB = np.array([[0.2104542553, 0.7936177850, -0.0040720468],
                [1.9779984951, -2.4285922050, 0.4505937099],
                [0.0259040371, 0.0457520400, -0.0719563600]])


def to_oklab(rgb):
    linear = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
    return np.cbrt(linear @ LMS.T) @ LAB.T


def from_oklab(lab):
    linear = np.clip((lab @ np.linalg.inv(LAB).T) ** 3 @ np.linalg.inv(LMS).T, 0, 1)
    return np.where(linear <= 0.0031308, linear * 12.92, 1.055 * linear ** (1 / 2.4) - 0.055)


def recolour_for_dark(image, pale_inks=()):
    """The picture as light ink on a transparent page.

    Each pixel is split into the white page and the purest ink that gives its
    colour, so tints stay tints on any dark surface. Black ink becomes near
    white, and dark colours are lightened with their hue kept. ``pale_inks`` are
    the hex colours of solid lines that this would mistake for tints.
    """
    rgb = np.asarray(image, dtype=float) / 255
    alpha = 1 - rgb.min(axis=-1, keepdims=True)
    ink = np.clip(1 - (1 - rgb) / np.maximum(alpha, 1 / 255), 0, 1)
    for pale in pale_inks:
        pale = np.array(ImageColor.getrgb(pale)) / 255
        strength = 1 - pale.min()
        same_hue = np.abs(ink - (1 - (1 - pale) / strength)).max(axis=-1, keepdims=True) < 0.12
        ink = np.where(same_hue, pale, ink)
        alpha = np.where(same_hue, np.minimum(alpha / strength, 1), alpha)
    lab = to_oklab(ink)
    lightness, chroma = lab[..., :1], np.hypot(lab[..., 1:2], lab[..., 2:])
    coloured = np.clip(chroma / 0.08, 0, 1)
    lab[..., :1] = coloured * (0.53 + 0.33 * lightness) + (1 - coloured) * 0.92
    # Gray lines and labels need a little more ink on a dark page than on white.
    alpha = alpha ** (0.8 + 0.2 * coloured)
    rgba = np.concatenate([from_oklab(lab), alpha], axis=-1)
    return Image.fromarray(np.round(rgba * 255).astype(np.uint8), "RGBA")


def saved_figure(notebook, cell, width):
    """The first SVG output of a notebook cell, on white."""
    outputs = json.loads(notebook.read_text(encoding="utf-8"))["cells"][cell]["outputs"]
    svg = next(o["data"]["image/svg+xml"] for o in outputs if "image/svg+xml" in o.get("data", {}))
    png = cairosvg.svg2png("".join(svg).encode("utf-8"), output_width=width, background_color="white")
    return Image.open(io.BytesIO(png)).convert("RGB")


def rendered_page(figure, width):
    with tempfile.TemporaryDirectory() as tmp:
        page = Path(tmp) / "page"
        subprocess.run(
            ["pdftoppm", "-singlefile", "-png", "-scale-to-x", str(width),
             "-scale-to-y", "-1", str(figure), str(page)],
            check=True,
        )
        return Image.open(page.with_suffix(".png")).convert("RGB")


def crop(study, entry):
    figure = ROOT / entry["panel"]["figure"]
    left, top, right, bottom = entry["panel"]["box"]
    strips = entry["panel"].get("strips", [[left, right]])
    width = round(WIDTH / sum(b - a for a, b in strips))
    if figure.suffix == ".ipynb":
        image = saved_figure(figure, entry["panel"]["cell"], width)
    else:
        image = rendered_page(figure, width)
    w, h = image.size
    for x0, y0, x1, y1 in entry["panel"].get("erase", []):
        ImageDraw.Draw(image).rectangle((x0 * w, y0 * h, x1 * w, y1 * h), fill="white")
    pieces = [image.crop((round(a * w), round(top * h), round(b * w), round(bottom * h))) for a, b in strips]
    panel = Image.new("RGB", (sum(p.width for p in pieces), pieces[0].height), "white")
    x = 0
    for piece in pieces:
        panel.paste(piece, (x, 0))
        x += piece.width
    OUT.mkdir(parents=True, exist_ok=True)
    # Line art: a 256-colour palette is a third of the size and looks the same.
    # Only the octree method keeps transparency.
    save(panel.quantize(256, dither=Image.Dither.NONE), OUT / f"{study}.png")
    dark = recolour_for_dark(panel, entry["panel"].get("pale_inks", ()))
    save(dark.quantize(256, method=Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE), OUT / f"{study}-dark.png")


def save(image, path):
    image.save(path, optimize=True)
    print(f"{path.relative_to(ROOT)}  {image.width}x{image.height}  {path.stat().st_size // 1024} KB")


def main(studies):
    entries = yaml.safe_load(SOURCE.read_text(encoding="utf-8"))
    for study in studies or entries:
        crop(study, entries[study])


if __name__ == "__main__":
    main(sys.argv[1:])
