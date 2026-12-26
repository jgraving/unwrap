"""Draw the link preview images (Open Graph / Twitter cards) for the docs site.

Each page gets a 1200 x 630 PNG in docs/assets/social/, and
docs/assets/social/cards.json maps every page to its image, title and
description. The docs hook website/hooks/social_cards.py reads that file and
writes the ``og:`` and ``twitter:`` meta tags, so a link to any page shows a
preview in Slack, Mastodon, Bluesky, X, LinkedIn, email clients and so on.

Previews are shown a few hundred pixels wide, often on a phone, so a card
holds only what reads at that size: the logo, the page title in large type
and, where there is one, a bold graphic with no text (an example's drawing
from site_visuals.EXAMPLES, or a tile's icon from site_visuals.SECTIONS).
The description goes in the tags, which the preview shows as text. The home
card is the logo and the tagline. Type is Google Sans Flex, the site font,
from docs/assets/fonts/.

Rerun after adding a page or changing a page title, tile or example card.
Needs Google Chrome or Chromium and Pillow:

    python website/diagrams/draw_social_cards.py [path/to/chrome]
"""

from __future__ import annotations

import base64
import html
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "docs"
OUT = DOCS / "assets" / "social"
sys.path.insert(0, str(ROOT / "website" / "hooks"))

import drawings  # noqa: E402
import site_visuals  # noqa: E402

WIDTH, HEIGHT = 1200, 630

# Pages whose card is not drawn from a section tile or an example:
# page -> (card name, kicker, title, description, visual). The visual is as
# in site_visuals.SECTIONS (an icon name, or a figure, which the card leaves out).
EXTRA = {
    "index.md": (
        "home", "", "Bayesian circular regression in Python and R",
        "Model how the mean direction and concentration of animal headings change "
        "with conditions, and how much individuals differ. PyMC, Bambi and brms.",
        "",
    ),
    "sections/get-started.md": (
        "get-started", "Getting started", "Getting started",
        "Set up unwrap in Python or R, choose a model for your question, and report what it shows.",
        "rocket-launch-outline",
    ),
    "sections/foundations.md": (
        "foundations", "Foundations", "Foundations",
        "Circular data, Bayesian inference and circular regression, explained with pictures.",
        "compass-outline",
    ),
    "sections/math.md": (
        "math", "Mathematical guide", "Mathematical guide",
        "The von Mises likelihood, circular GLMs, multilevel models, mixtures and diagnostics.",
        "function-variant",
    ),
    "sections/reference.md": (
        "reference", "Reference", "Reference",
        "The Python, R and MATLAB APIs, and how to develop and test the package.",
        "code-braces",
    ),
    "examples.md": (
        "examples", "Examples", "Worked examples",
        "Analyses of animal headings and other periodic data, from the experiment to the "
        "reported result, each in Python and R.",
        "flask-outline",
    ),
    "datasets.md": (
        "datasets", "Examples", "Datasets and citations",
        "The citation, data deposit and licence of every dataset in the examples.",
        "database-outline",
    ),
    "faq.md": (
        "faq", "FAQ", "Frequently asked questions",
        "Short answers to common questions about circular models in unwrap, each linking to the full page.",
        "help-circle-outline",
    ),
}

KICKERS = {
    "get-started": "Getting started",
    "foundations": "Foundations",
    "math": "Mathematical guide",
    "reference": "Reference",
}

# Section tile -> page source, for the tiles that link to one.
def _src(href: str) -> str:
    return href.rstrip("/") + ".md"


def cards() -> dict[str, dict]:
    """Page source -> card spec."""
    out: dict[str, dict] = {}
    for src, (name, kicker, title, text, visual) in EXTRA.items():
        out[src] = dict(name=name, kicker=kicker, title=title, description=text, visual=visual)
    for key, tiles in site_visuals.SECTIONS.items():
        for title, href, text, visual in tiles:
            name = href.rstrip("/").replace("/", "-")
            out[_src(href)] = dict(name=name, kicker=KICKERS[key], title=title.split(". ", 1)[-1],
                                   description=text, visual=visual)
    for _art, title, question, model, _icon, stem, _anchor, has_r, _fig in site_visuals.EXAMPLES:
        spec = dict(name=f"example-{stem}", kicker=f"Example · {model}", title=title,
                    description=question, visual=f"example:{stem}:{_art}")
        out[f"notebooks/{stem}.ipynb"] = spec
        if has_r:
            out[f"notebooks_r/{stem}.ipynb"] = spec
    return out


def _data_uri(ext: str, data: bytes) -> str:
    mime = {"svg": "image/svg+xml", "png": "image/png", "jpg": "image/jpeg"}[ext]
    return f"data:{mime};base64,{base64.b64encode(data).decode()}"


def _asset(name: str, ext: str) -> str:
    return _data_uri(ext, (DOCS / "assets" / f"{name}.{ext}").read_bytes())


def visual_html(visual: str) -> str:
    """A bold graphic with no text: the example's drawing or the tile's icon.
    Figures with axis labels are left out, since a preview is shown a few
    hundred pixels wide and their text would be unreadable."""
    kind, _, name = visual.partition(":")
    if kind == "example":
        return f'<div class="art">{site_visuals.ART[name.partition(":")[2]]}</div>'
    if kind in ("fig", "pair", "row"):
        return ""
    svg = (drawings.ICON_DIR / f"{visual}.svg").read_text(encoding="utf-8")
    return f'<div class="icon">{svg}</div>'


CSS = """
@font-face { font-family: "Google Sans Flex"; src: url("{font}") format("woff2");
  font-weight: 100 1000; }
* { box-sizing: border-box; margin: 0; }
html, body { width: 1200px; height: 630px; overflow: hidden; }
body { font-family: "Google Sans Flex", sans-serif; background: #fbfbf9; color: #191c1b;
  display: flex; align-items: stretch; position: relative; padding: 64px 64px 64px 96px; gap: 40px; }
body::before { content: ""; position: absolute; left: 0; top: 0; bottom: 0; width: 28px; background: #087f7c; }
.text { flex: 1 1 0; min-width: 0; display: flex; flex-direction: column; justify-content: space-between; }
.logo { height: 120px; width: auto; align-self: flex-start; margin-left: -10px; }
h1 { font-weight: 650; font-size: 92px; line-height: 1.02; letter-spacing: -.02em; }
.visual { flex: 0 0 auto; display: flex; align-items: center; }
.visual:empty { display: none; }
body:not(.home):has(.visual:empty) h1 { font-size: 108px; }
.icon { width: 400px; height: 400px; border-radius: 48px; background: #cfeee4;
  display: flex; align-items: center; justify-content: center; }
.icon svg { width: 260px; height: 260px; fill: #087f7c; }
.art svg { width: 420px; height: 420px; display: block; }
.uw-art__ring { fill: none; stroke: #c9ccc7; stroke-width: 1.2; }
.uw-art__line { fill: none; stroke: #2f64ad; stroke-width: 2.4; stroke-linejoin: round; stroke-linecap: round; }
.uw-art__line--a1 { opacity: .35; } .uw-art__line--a2 { opacity: .6; }
.uw-art__line--b { stroke: #f4a300; } .uw-art__line--ref { stroke: #9e9e9e; }
.uw-art__line--axis { stroke: #c9ccc7; stroke-width: 1.2; }
.uw-art__band { fill: #2f64ad; opacity: .16; } .uw-art__dot { fill: #3a3a3a; }

/* Home: the logo, as large as the card allows, and the tagline. */
.home { padding: 0 64px 0 92px; justify-content: center; }
.home .text { flex: 1 1 0; justify-content: center; align-items: center; gap: 36px; }
.home .logo { height: 300px; align-self: center; margin: 0; }
.home h1 { font-size: 52px; white-space: nowrap; align-self: stretch; font-weight: 550; line-height: 1.15; color: #444947; letter-spacing: -.01em; text-align: center; }
"""


# Shrink the title until its longest word fits the width and it takes at most
# three lines.
FIT = """
const h = document.querySelector("h1");
let size = parseFloat(getComputedStyle(h).fontSize);
const lines = () => h.getBoundingClientRect().height / (size * 1.02);
while (size > 40 && (h.scrollWidth > h.clientWidth + 1 || lines() > 3.2)) {
  size -= 2; h.style.fontSize = size + "px";
}
"""


def page_html(spec: dict) -> str:
    """The card: the logo, the page title and, where there is one, a bold
    graphic. The description is left to the preview's own text
    (og:description), so the image stays legible at the size it is shown."""
    font = (DOCS / "assets" / "fonts" / "google-sans-flex-v5-web.woff2").as_uri()
    logo = _asset("unwrap-logo", "svg")
    home = spec["name"] == "home"
    visual = "" if home else visual_html(spec["visual"])
    return f"""<!DOCTYPE html><html><head><meta charset="utf-8">
<style>{CSS.replace("{font}", font)}</style></head><body class="{'home' if home else ''}">
<div class="text"><img class="logo" src="{logo}"><h1>{html.escape(spec["title"])}</h1></div>
<div class="visual">{visual}</div><script>{FIT}</script></body></html>"""


def render(chrome: str, page: Path, png: Path) -> None:
    # Chrome's window includes a little browser chrome even when headless, so
    # render taller and crop.
    subprocess.run(
        [chrome, "--headless=new", "--no-sandbox", "--disable-gpu", "--hide-scrollbars",
         "--allow-file-access-from-files", "--force-device-scale-factor=1",
         f"--window-size={WIDTH},{HEIGHT + 200}", "--virtual-time-budget=3000",
         f"--screenshot={png}", page.as_uri()],
        check=True, capture_output=True,
    )
    image = Image.open(png).convert("RGB").crop((0, 0, WIDTH, HEIGHT))
    image.save(png)


def main(chrome: str | None) -> None:
    chrome = chrome or next(
        (c for c in ("google-chrome", "chromium", "chromium-browser") if shutil.which(c)), None
    )
    if chrome is None:
        raise SystemExit("Chrome or Chromium is needed.")
    specs = cards()
    OUT.mkdir(parents=True, exist_ok=True)
    drawn = {}
    with tempfile.TemporaryDirectory() as tmp:
        for spec in specs.values():
            if spec["name"] in drawn:
                continue
            page = Path(tmp) / f"{spec['name']}.html"
            page.write_text(page_html(spec), encoding="utf-8")
            render(chrome, page, OUT / f"{spec['name']}.png")
            drawn[spec["name"]] = True
            print("drew", spec["name"])
    index = {
        src: {"image": f"assets/social/{s['name']}.png", "title": s["title"], "description": s["description"]}
        for src, s in sorted(specs.items())
    }
    (OUT / "cards.json").write_text(json.dumps(index, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else None)
