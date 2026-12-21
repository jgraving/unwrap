"""Keep links portable between the source notebooks and the published guide."""

import logging
import posixpath
import re
from pathlib import Path
from html import escape, unescape
from urllib.parse import unquote, urlsplit, urlunsplit

from mkdocs.utils import get_relative_url


# nbconvert emits quoted href attributes. Restrict substitutions to anchors
# so the original code, images, and saved output markup survive the build.
_ANCHOR = re.compile(r"""(<a\b[^<>]*?\shref=)(["'])(.*?)\2""", re.IGNORECASE)
_LOG = logging.getLogger("mkdocs.hooks.notebook_links")
_REPO_NOTEBOOK = re.compile(r'(\]\(|href=")\.\./(notebooks(?:_r)?/[\w.-]+\.ipynb)(?=[)#?"])')


def on_page_markdown(markdown, page, files, **kwargs):
    # Top-level docs pages link to notebooks in the repository. website/sync_notebooks.py
    # copies them inside docs/ for MkDocs. Markdown links go through MkDocs'
    # resolver; raw HTML buttons need the rendered relative URL directly.
    if not page.file.src_uri.endswith(".md") or "/" in page.file.src_uri:
        return markdown

    def replace(match):
        prefix, path = match.groups()
        if prefix == 'href="':
            target = files.get_file_from_path(path)
            if target is None:
                _LOG.warning("%s links to missing notebook %s", page.file.src_uri, path)
                return match[0]
            path = get_relative_url(target.url, page.file.url)
        return prefix + path

    return _REPO_NOTEBOOK.sub(replace, markdown)


def _source_file(page, href_path, config):
    """``href_path`` resolved from the notebook's source folder in the
    repository (``notebooks/<stem>/`` for a study notebook, else the docs
    folder's twin), if it names a file there."""
    root = Path(config.config_file_path).parent
    notebook_dir = posixpath.dirname(page.file.src_uri)
    stem = posixpath.splitext(posixpath.basename(page.file.src_uri))[0]
    for folder in (posixpath.join(notebook_dir, stem), notebook_dir):
        if not (root / folder).is_dir():
            continue
        path = posixpath.normpath(posixpath.join(folder, href_path))
        if not path.startswith("../") and (root / path).is_file():
            return path
    return None


def on_page_content(html, page, config, files):
    if not page.file.src_uri.endswith(".ipynb"):
        return html

    notebook_dir = posixpath.dirname(page.file.src_uri)

    def resolve(match):
        href = urlsplit(unescape(match[3]))
        if (href.scheme or href.netloc or href.path.startswith("/")
                or not href.path.endswith((".md", ".ipynb"))):
            return match[0]

        path = posixpath.normpath(posixpath.join(notebook_dir, unquote(href.path)))
        target = files.get_file_from_path(path)
        if target is None and path.endswith(".ipynb"):
            # a notebook in a study folder (notebooks/<study>/<study>.ipynb)
            # has a flat docs page (website/sync_notebooks.py)
            flat = posixpath.join(posixpath.dirname(posixpath.dirname(path)),
                                  posixpath.basename(path))
            target = files.get_file_from_path(flat)
        if target is not None:
            url = get_relative_url(target.url, page.file.url)
        elif (source := _source_file(page, unquote(href.path), config)) is not None:
            # A note that lives alongside the source notebook (such as a
            # study folder's FIGURE.md) and is not part of the site.
            url = f"{config.repo_url}/blob/main/{source}"
        else:
            _LOG.warning("%s links to missing notebook or documentation source %s",
                         page.file.src_uri, href.path)
            return match[0]

        result = urlunsplit(("", "", url, href.query, href.fragment))
        return f"{match[1]}{match[2]}{escape(result, quote=True)}{match[2]}"

    return _ANCHOR.sub(resolve, html)
