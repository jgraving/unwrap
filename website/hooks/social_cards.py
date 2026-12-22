"""Link previews: Open Graph and Twitter card tags on every page.

The images, titles and descriptions come from docs/assets/social/cards.json,
written by website/diagrams/draw_social_cards.py with the PNGs next to it. A page that
has no card of its own (a new page, before the cards are redrawn) gets the
home page's image with its own title, and the build logs which pages those are.
"""

from __future__ import annotations

import html
import json
import logging
from pathlib import Path

log = logging.getLogger("mkdocs.hooks.social_cards")

CARDS = "assets/social/cards.json"
WIDTH, HEIGHT = 1200, 630
_cards: dict[str, dict] = {}


def on_config(config):
    path = Path(config["docs_dir"]) / CARDS
    _cards.clear()
    _cards.update(json.loads(path.read_text(encoding="utf-8")))
    return config


def _meta(attr: str, key: str, value: str) -> str:
    return f'<meta {attr}="{key}" content="{html.escape(value, quote=True)}">'


def on_post_page(output, page, config):
    site = config["site_url"].rstrip("/") + "/"
    src = page.file.src_uri
    card = _cards.get(src)
    if card is None:
        log.info("social_cards: no card for %s; using the home page's image (rerun website/diagrams/draw_social_cards.py).", src)
        home = _cards["index.md"]
        card = {"image": home["image"], "title": page.title or config["site_name"], "description": None}
    # A description set in the page's front matter wins over the card's. The
    # home page keeps the site description (written for search results) in
    # its description tag; other pages get their card's instead of that.
    description = page.meta.get("description") or card["description"] or config["site_description"]
    if card["description"] and not page.meta.get("description") and src != "index.md":
        output = output.replace(
            f'<meta name="description" content="{html.escape(config["site_description"], quote=True)}">',
            _meta("name", "description", description),
            1,
        )
    name = config["site_name"]
    title = f"{name}: {card['title']}" if src == "index.md" else f"{card['title']} · {name}"
    image = site + card["image"]
    url = page.canonical_url or site
    tags = [
        _meta("property", "og:type", "website"),
        _meta("property", "og:site_name", name),
        _meta("property", "og:title", title),
        _meta("property", "og:description", description),
        _meta("property", "og:url", url),
        _meta("property", "og:image", image),
        _meta("property", "og:image:type", "image/png"),
        _meta("property", "og:image:width", str(WIDTH)),
        _meta("property", "og:image:height", str(HEIGHT)),
        _meta("property", "og:image:alt", f"{name}: {card['title']}"),
        _meta("name", "twitter:card", "summary_large_image"),
        _meta("name", "twitter:title", title),
        _meta("name", "twitter:description", description),
        _meta("name", "twitter:image", image),
    ]
    return output.replace("</head>", "".join(tags) + "</head>", 1)
