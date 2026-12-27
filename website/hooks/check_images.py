"""Fail the build when a page shows an image that is not in the site.

``mkdocs build --strict`` checks the images in the Markdown, but not those that
the hooks, templates and stylesheets add, such as the pictures on the example
cards. This hook reads every page and stylesheet of the finished site and looks
up each image they name.
"""

import re
from html import unescape
from pathlib import Path
from urllib.parse import unquote, urlsplit

from mkdocs.exceptions import PluginError

_IMAGE = r"[^\"'()\s,]+\.(?:svg|png|jpe?g|gif|webp|avif|ico)"
_TAG = re.compile(r"<(?:img|source|image|video|link|meta)\b[^>]*>", re.I)
_ATTRIBUTE = re.compile(r"\b(?:src|srcset|poster|href|content)=(\"[^\"]*\"|'[^']*'|[^\s>]+)", re.I)
_IN_ATTRIBUTE = re.compile(rf"(?<![^\s,]){_IMAGE}(?=[?#\s,]|$)", re.I)
_CSS_URL = re.compile(rf"url\(\s*[\"']?({_IMAGE})(?:[?#][^\"')]*)?[\"']?\s*\)", re.I)


def image_references(text, is_page):
    """The images that a page or a stylesheet names, as written there."""
    found = set(_CSS_URL.findall(text))
    for tag in _TAG.findall(text) if is_page else ():
        for value in _ATTRIBUTE.findall(tag):
            value = unescape(value.strip("\"'"))
            if not value.startswith("data:"):
                found.update(_IN_ATTRIBUTE.findall(value))
    return found


def missing_images(site_dir, site_url):
    """``(file, image)`` for every image of this site that does not exist."""
    site_dir = Path(site_dir)
    home = urlsplit(site_url or "/")
    root = home.path.rstrip("/") + "/"
    missing = []
    for path in sorted([*site_dir.rglob("*.html"), *site_dir.rglob("*.css")]):
        for image in sorted(image_references(path.read_text(encoding="utf-8"), path.suffix == ".html")):
            url = urlsplit(image)
            if url.netloc and url.netloc != home.netloc:
                continue
            name = unquote(url.path)
            if name.startswith("/"):
                target = site_dir / name.removeprefix(root) if name.startswith(root) else None
            else:
                target = path.parent / name
            if target is None or not target.is_file():
                missing.append((path.relative_to(site_dir).as_posix(), image))
    return missing


def on_post_build(config, **kwargs):
    missing = missing_images(config.site_dir, config.site_url)
    if missing:
        raise PluginError("Images that are not in the site:\n"
                          + "\n".join(f"  {page}: {image}" for page, image in missing))
