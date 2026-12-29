"""Fail the build when a page would load something from another site.

A request to another site tells its owner the IP address of the reader and the page
that they read. So scripts, styles, fonts, images and frames come from this site. Links
that a reader clicks can go anywhere.

This hook reads the finished pages and stylesheets, and the scripts that the theme's own
script loads by address. Its request for the star count of the repository is switched off
in ``website/overrides/partials/source.html``.

For browsers without ``ResizeObserver``, the theme loads a replacement from unpkg.com. The
hook points it to our copy, ``docs/javascripts/resize-observer.js``.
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
_THEME_LOAD = re.compile(r"""\w\(["'`](https?://[^"'`]+)["'`]\)""")
_RESIZE_OBSERVER = "https://unpkg.com/resize-observer-polyfill"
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


def own_theme_script(script, base):
    """The theme's script with our copy of the ResizeObserver replacement, and what it still loads."""
    script = script.replace(_RESIZE_OBSERVER, f"{base}javascripts/resize-observer.js")
    # Mermaid loads only on a page with a diagram, which outside_addresses reports.
    loads = [url for url in _THEME_LOAD.findall(script) if not url.startswith("https://unpkg.com/mermaid@")]
    return script, loads


def on_post_build(config, **kwargs):
    site = Path(config["site_dir"])
    site_url = urlsplit(config["site_url"] or "/")
    own_host = site_url.netloc
    problems = [
        f"  {path.relative_to(site).as_posix()}: {url}"
        for path in sorted([*site.rglob("*.html"), *site.rglob("*.css")])
        for url in outside_addresses(path.read_text(encoding="utf-8"), path.suffix == ".html", own_host)
    ]
    for path in sorted(site.glob("assets/javascripts/bundle.*.js")):
        script, loads = own_theme_script(path.read_text(encoding="utf-8"), site_url.path)
        path.write_text(script, encoding="utf-8")
        problems += [f"  {path.relative_to(site).as_posix()}: {url}" for url in loads]
    if problems:
        raise PluginError("These pages load something from another site, which tells that site who "
                          "reads them. Serve it from docs/ instead:\n" + "\n".join(problems))
