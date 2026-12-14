"""One sidebar entry per example, with a Python | R switch on the page.

``mkdocs.yml`` lists each example as a pair::

    - Locust marching:
        - Python: notebooks/locust_marching.ipynb
        - R: notebooks_r/locust_marching.ipynb

This hook turns each pair into a single navigation entry that opens the
Python notebook. The R notebook keeps its URL and stays in the build. Each
notebook page gets a Python | R switch in its toolbar that links to the
other version, and while an R page is rendered its example is marked active
so the sidebar and the top bar show where the reader is.
``docs/javascripts/motion.js`` remembers the language a reader chose and
points the sidebar entries at it.
"""

import logging
import re

from mkdocs.plugins import event_priority
from mkdocs.structure.nav import Section
from mkdocs.structure.pages import Page

_TWIN = {}      # src_uri of an R page -> (the R page, its Python page)
_PARTNER = {}   # src_uri -> (language of this page, url of the other version)
_TOOLBAR = '<div class="unwrap-nb-toolbar">'
_ACTIVE_LINK = re.compile(
    r'(<li class="md-nav__item md-nav__item--active">\s*<a href="[^"]*" class="md-nav__link)(")'
)
log = logging.getLogger("mkdocs.hooks.example_languages")


def _pair(section):
    kids = section.children
    if len(kids) != 2 or not all(isinstance(k, Page) for k in kids):
        return None
    if [k.title for k in kids] != ["Python", "R"]:
        return None
    return kids


def _flatten(items):
    for i, item in enumerate(items):
        if not isinstance(item, Section):
            continue
        pair = _pair(item)
        if pair is None:
            _flatten(item.children)
            continue
        py, r = pair
        py.title = item.title
        py.parent = r.parent = item.parent
        _TWIN[r.file.src_uri] = (r, py)
        items[i] = py


def on_nav(nav, config, files):
    _TWIN.clear()
    _PARTNER.clear()
    _flatten(nav.items)
    # Previous and next follow the visible entries; an R page gets the same
    # neighbours as its Python version.
    visible = [p for p in nav.pages if p.file.src_uri not in _TWIN]
    for before, page, after in zip([None, *visible[:-1]], visible, [*visible[1:], None]):
        page.previous_page, page.next_page = before, after
    for r, py in _TWIN.values():
        r.previous_page, r.next_page = py.previous_page, py.next_page
        _PARTNER[py.file.src_uri] = ("python", r)
        _PARTNER[r.file.src_uri] = ("r", py)
    return nav


def _switch(page):
    lang, other = _PARTNER[page.file.src_uri]
    here = page.url.count("/")
    there = "../" * here + other.url
    here_url = "../" * here + page.url
    py = (here_url, there)[lang == "r"]
    r = (here_url, there)[lang == "python"]

    def tab(name, key, href):
        on = key == lang
        cur = ' aria-current="page"' if on else ""
        cls = "uw-lang-switch__tab" + (" is-active" if on else "")
        return f'<a class="{cls}" data-lang="{key}" href="{href}"{cur}>{name}</a>'

    return (
        '<nav class="uw-lang-switch" aria-label="Language of this example">'
        f'{tab("Python", "python", py)}{tab("R", "r", r)}</nav>'
    )


@event_priority(-20)  # after mkdocs-jupyter has rendered the notebook
def on_page_content(html, page, **kwargs):
    if page.file.src_uri not in _PARTNER or _TOOLBAR not in html:
        return html
    return html.replace(_TOOLBAR, _TOOLBAR + _switch(page), 1)


def on_page_context(context, page, config, nav):
    pair = _TWIN.get(page.file.src_uri)
    if pair is not None:
        pair[1].active = True
    return context


def on_post_page(output, page, config):
    pair = _TWIN.get(page.file.src_uri)
    if pair is not None:
        pair[1].active = False
        page.active = True  # MkDocs clears it itself after this event
        # Material highlights a sidebar link only for the page being
        # rendered, so mark the example's entry on its R page here.
        output, count = _ACTIVE_LINK.subn(r"\1 md-nav__link--active\2", output)
        if count != 1:
            log.warning("example_languages: no active sidebar entry on %s.", page.file.src_uri)
    return output
