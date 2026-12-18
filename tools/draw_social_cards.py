"""Draw the link preview images (Open Graph / Twitter cards) for the docs site.

Each page gets a 1200 x 630 PNG in docs/assets/social/, and
docs/assets/social/cards.json maps every page to its image, title and
description. The docs hook docs_hooks/social_cards.py reads that file and
writes the ``og:`` and ``twitter:`` meta tags, so a link to any page shows a
preview in Slack, Mastodon, Bluesky, X, LinkedIn, email clients and so on.

The cards use the site's own pieces: the logo, Google Sans Flex (the site
font, from docs/assets/fonts/), the teal palette of expressive.css, the
figure on each page's overview tile (docs_hooks/site_visuals.py SECTIONS),
and the figure on each example's card (site_visuals.EXAMPLES). The figures
are drawn with their text outlined, so no other font is needed.

Rerun after changing a page title, a tile figure or an example's card
figure. Needs Google Chrome or Chromium and Pillow:

    python tools/draw_social_cards.py [path/to/chrome]
"""

from __future__ import annotations

import base64
import html
import io
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
OUT = DOCS / "assets" / "social"
sys.path.insert(0, str(ROOT / "docs_hooks"))

import site_visuals  # noqa: E402

WIDTH, HEIGHT = 1200, 630

# Pages whose card is not drawn from a section tile or an example:
# page -> (card name, kicker, title, description, visual). The visual is as
# in site_visuals.SECTIONS, "example:<stem>" for an example's card figure, or
# "row:<visual>,<visual>,..." for several figures side by side.
EXTRA = {
    "index.md": (
        "home", "", "Bayesian circular regression in Python and R",
        "Model how the mean direction and concentration of animal headings change "
        "with conditions, and how much individuals differ. PyMC, Bambi and brms.",
        "row:example:locust_decision,fig:von-mises-density,fig:goal-aim-scatter",
    ),
    "sections/get-started.md": (
        "get-started", "Getting started", "Getting started",
        "Set up unwrap in Python or R, choose a model for your question, and report what it shows.",
        "rocket-launch-outline",
    ),
    "sections/foundations.md": (
        "foundations", "Foundations", "Foundations",
        "Circular data, Bayesian inference and circular regression, explained with pictures.",
        "fig:regression-cue-effects",
    ),
    "sections/math.md": (
        "math", "Mathematical guide", "Mathematical guide",
        "The von Mises likelihood, circular GLMs, multilevel models, mixtures and diagnostics.",
        "fig:von-mises-density",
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
        "row:example:locust_decision,example:normative_mechanistic",
    ),
    "datasets.md": (
        "datasets", "Examples", "Datasets and citations",
        "The citation, data deposit and licence of every dataset in the examples.",
        "database-outline",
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


def _source(visual: str, figures: dict) -> tuple[str, bytes] | None:
    """``(extension, bytes)`` of a figure visual, or ``None`` for an icon or drawing."""
    kind, _, name = visual.partition(":")
    if kind == "fig":
        return "svg", (DOCS / "assets" / f"{name}.svg").read_bytes()
    if kind == "pair":
        return "png", (DOCS / "assets" / f"{name}.png").read_bytes()
    if kind == "example":
        return figures.get(name.partition(":")[0])
    return None


def aspect(source: tuple[str, bytes]) -> float:
    ext, data = source
    if ext == "svg":
        box = re.search(rb'viewBox="([-\d. ]+)"', data).group(1).split()
        return float(box[2]) / float(box[3])
    with Image.open(io.BytesIO(data)) as image:
        return image.width / image.height


def layout(visual: str, figures: dict) -> str:
    """"stack" (figure in a band under the text) for wide figures and rows,
    "side" (figure beside the text) for the rest."""
    if visual.startswith("row:"):
        return "stack"
    source = _source(visual, figures)
    return "stack" if source and aspect(source) > 1.5 else "side"


def visual_html(visual: str, figures: dict) -> str:
    kind, _, name = visual.partition(":")
    if kind == "fig":
        return f'<div class="fig"><img src="{_asset(name, "svg")}"></div>'
    if kind == "pair":
        return f'<div class="fig"><img src="{_asset(name, "png")}"></div>'
    if kind == "example":
        # The example card's figure, or its drawing when the notebook has no
        # saved figure where the card expects one (as on the examples page).
        stem, _, art = name.partition(":")
        if stem in figures:
            return f'<div class="fig"><img src="{_data_uri(*figures[stem])}"></div>'
        return f'<div class="fig art">{site_visuals.ART[art]}</div>'
    if kind == "row":
        cells = "".join(
            f'<div class="fig"><img src="{_data_uri(*_source(v, figures))}"></div>' for v in name.split(",")
        )
        return f'<div class="row">{cells}</div>'
    svg = (site_visuals.ICON_DIR / f"{visual}.svg").read_text(encoding="utf-8")
    return f'<div class="icon">{svg}</div>'


CSS = """
@font-face { font-family: "Google Sans Flex"; src: url("{font}") format("woff2");
  font-weight: 100 1000; }
* { box-sizing: border-box; margin: 0; }
html, body { width: 1200px; height: 630px; overflow: hidden; }
body { font-family: "Google Sans Flex", sans-serif; background: #fbfbf9; color: #191c1b;
  display: flex; position: relative; padding: 56px 56px 52px 72px; gap: 48px; }
body::before { content: ""; position: absolute; left: 0; top: 0; bottom: 0; width: 16px; background: #087f7c; }
.text { display: flex; flex-direction: column; min-width: 0; }
.logo { height: 64px; width: auto; align-self: flex-start; margin-left: -6px; }
.kicker { color: #087f7c; font-weight: 600; font-size: 26px; letter-spacing: .01em; }
h1 { font-weight: 600; font-size: 58px; line-height: 1.06; letter-spacing: -.015em; margin-top: 10px; }
p { margin-top: 18px; font-size: 26px; line-height: 1.35; color: #444947;
  display: -webkit-box; -webkit-line-clamp: 4; -webkit-box-orient: vertical; overflow: hidden; }
.url { font-size: 22px; color: #6f7975; font-weight: 500; }
.visual { display: flex; min-height: 0; }
.fig, .icon { flex: 1; min-width: 0; border-radius: 32px; background: #ffffff;
  box-shadow: 0 1px 2px rgba(0,0,0,.08), 0 4px 16px rgba(0,0,0,.06);
  display: flex; align-items: center; justify-content: center; padding: 24px; }
.fig img { max-width: 100%; max-height: 100%; object-fit: contain; }
.icon { background: #cfeee4; box-shadow: none; }
.icon svg { width: 220px; height: 220px; fill: #087f7c; }
.row { flex: 1; display: flex; gap: 20px; }
.art svg { width: 400px; height: 400px; }
.uw-art__ring { fill: none; stroke: #c9ccc7; stroke-width: 1; }
.uw-art__line { fill: none; stroke: #2f64ad; stroke-width: 1.6; stroke-linejoin: round; stroke-linecap: round; }
.uw-art__line--a1 { opacity: .35; } .uw-art__line--a2 { opacity: .6; }
.uw-art__line--b { stroke: #f4a300; } .uw-art__line--ref { stroke: #9e9e9e; }
.uw-art__line--axis { stroke: #c9ccc7; stroke-width: 1; }
.uw-art__band { fill: #2f64ad; opacity: .16; } .uw-art__dot { fill: #3a3a3a; }

/* Figure beside the text. */
.side .text { flex: 1 1 0; }
.side .kicker { margin-top: auto; }
.side .url { margin-top: auto; padding-top: 24px; }
.side .visual { flex: 0 0 480px; }

/* Wide figure in a band under the text. */
.stack { flex-direction: column; gap: 26px; padding-top: 48px; padding-bottom: 44px; }
.stack .text { flex: none; padding-right: 250px; }
.stack .logo { position: absolute; top: 48px; right: 56px; height: 52px; margin: 0; }
.stack .url { position: absolute; top: 108px; right: 58px; font-size: 20px; }
.stack h1 { font-size: 52px; margin-top: 6px; }
.stack p { font-size: 24px; margin-top: 12px; -webkit-line-clamp: 2; }
.stack .visual { flex: 1; }
.stack .fig { padding: 18px 28px; }

/* Home: the logo leads. */
.home .text { padding-right: 0; }
.home .logo { position: static; height: 92px; margin-left: -6px; }
.home h1 { font-size: 48px; margin-top: 18px; }
.home .url { top: 56px; }
"""


def page_html(spec: dict, figures: dict) -> str:
    font = (DOCS / "assets" / "fonts" / "google-sans-flex-v5-web.woff2").as_uri()
    logo = _asset("unwrap-logo", "svg")
    kicker = f'<div class="kicker">{html.escape(spec["kicker"])}</div>' if spec["kicker"] else ""
    classes = layout(spec["visual"], figures) + (" home" if spec["name"] == "home" else "")
    return f"""<!DOCTYPE html><html><head><meta charset="utf-8">
<style>{CSS.replace("{font}", font)}</style></head><body class="{classes}">
<div class="text"><img class="logo" src="{logo}">{kicker}
<h1>{html.escape(spec["title"])}</h1><p>{html.escape(spec["description"])}</p>
<div class="url">circularstats.org/unwrap</div></div>
<div class="visual">{visual_html(spec["visual"], figures)}</div></body></html>"""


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
    figures = site_visuals._notebook_figures({"docs_dir": str(DOCS)})
    specs = cards()
    OUT.mkdir(parents=True, exist_ok=True)
    drawn = {}
    with tempfile.TemporaryDirectory() as tmp:
        for spec in specs.values():
            if spec["name"] in drawn:
                continue
            page = Path(tmp) / f"{spec['name']}.html"
            page.write_text(page_html(spec, figures), encoding="utf-8")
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
