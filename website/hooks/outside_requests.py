"""Fail the build when a page would load something from another site.

A request to another site tells its owner the IP address of the reader and the page
that they read. So scripts, styles, fonts, images and frames come from this site. Links
that a reader clicks can go anywhere.

This hook reads the finished pages and stylesheets. It does not see requests that the
theme's own script makes. The one that it makes on every page is switched off in
``website/overrides/partials/source.html``.
"""

import re
from html import unescape
from pathlib import Path
from urllib.parse import urlsplit

from mkdocs.exceptions import PluginError

_TAG = re.compile(r"<(script|img|iframe|source|video|audio|embed|object|input|image|use|link)\b([^>]*)>", re.I)
_ADDRESS = re.compile(r"(?<![\w-])(?:src|srcset|poster|data|href)=(\"[^\"]*\"|'[^']*')", re.I)
_REL = re.compile(r"\brel=[\"']?([^\"'>]*)", re.I)
# The kinds of <link> that name a page and load nothing.
_NAMES_ONLY = {"canonical", "alternate", "prev", "next", "license", "author", "me"}
_SCRIPT = re.compile(r"<script\b.*?</script>", re.S | re.I)
_CSS = re.compile(r"(?:url\(\s*|@import\s+)[\"']?((?:https?:)?//[^\"')\s;]+)", re.I)
_STYLE = re.compile(r"<style\b[^>]*>(.*?)</style>", re.S | re.I)
_URL = re.compile(r"(?:https?:)?//[^\s\"'<>),]+")
_LIBRARY = re.compile(r"https?://[^\s\"'<>]+?(?:\.m?js|\.css|\.woff2?|\.wasm)\b")
_MERMAID = re.compile(r"<\w+ [^>]*class=[\"'][^\"']*\bmermaid\b")


def outside_addresses(text, is_page, own_host):
    """The addresses on other sites that a page or a stylesheet loads."""
    found = []
    if is_page:
        for tag, attributes in _TAG.findall(text):
            rel = _REL.search(attributes) if tag.lower() == "link" else None
            if rel and set(rel.group(1).lower().split()) <= _NAMES_ONLY:
                continue
            for value in _ADDRESS.findall(attributes):
                value = unescape(value[1:-1])
                if not value.startswith("data:"):
                    found += _URL.findall(value)
        for script in _SCRIPT.findall(text):
            found += _LIBRARY.findall(unescape(script))
        if _MERMAID.search(text):  # the theme loads it when a page has a diagram
            found.append("https://unpkg.com/mermaid")
        text = "\n".join(_STYLE.findall(text))
    found += _CSS.findall(text)
    return sorted({url for url in found if urlsplit(url).netloc not in ("", own_host)})


def on_post_build(config, **kwargs):
    site = Path(config["site_dir"])
    own_host = urlsplit(config["site_url"] or "").netloc
    problems = [
        f"  {path.relative_to(site).as_posix()}: {url}"
        for path in sorted([*site.rglob("*.html"), *site.rglob("*.css")])
        for url in outside_addresses(path.read_text(encoding="utf-8"), path.suffix == ".html", own_host)
    ]
    if problems:
        raise PluginError("These pages load something from another site, which tells that site who "
                          "reads them. Serve it from docs/ instead:\n" + "\n".join(problems))
