"""The top of every example notebook page, and its interactive figure.

Three changes, all made to the rendered page and not to the notebook:

- A "What we found" box under the title of each study page (Python and R): the
  main result in a sentence, a picture of it, and a link to the section that
  works it out. The text and the pictures come from ``findings.yml``.
- The cells that install, import and set the figure style fold into one closed
  "Setup code" block. It starts at the notebook's "# Setup:" cell and takes in
  the code cells right after it, up to the first one that does anything else.
- The section "Explore the fitted model", with the interactive figure of the
  study (docs/javascripts/lab/studies.js). ``findings.yml`` names the figure and
  the section that it follows.
"""

import html
import json
import logging
import re
from pathlib import Path

import yaml
from mkdocs.plugins import event_priority
from mkdocs.structure.toc import AnchorLink

ROOT = Path(__file__).resolve().parents[2]
_SOURCE = Path(__file__).with_name("findings.yml")
_FINDINGS = {}
log = logging.getLogger("mkdocs.hooks.notebook_opening")

# How a cell that only prepares the session starts, after the "# Setup:" cell.
_SETUP_START = re.compile(
    r"%matplotlib|import |from \w|versions <-|suppressPackageStartupMessages\(|repo_root <-"
    r"|FIG_DIR <-|theme_set\(|SEED <-|CHAINS <-|(#[^\n]*\n)+plots\.set_style\("
)
#: Id of the section with the interactive figure.
EXPLORER_ID = "explore-the-fitted-model"
_DIV = re.compile(r"<div\b|</div>")


def on_config(config, **kwargs):
    # Re-read the file on every build so `mkdocs serve` picks up edits.
    _FINDINGS.clear()
    _FINDINGS.update(yaml.safe_load(_SOURCE.read_text(encoding="utf-8")))
    if hasattr(config, "watch") and str(_SOURCE) not in config.watch:
        config.watch.append(str(_SOURCE))
    return config


def _notebook(src_uri):
    """The notebook a page was copied from (study notebooks have a folder)."""
    top, name = src_uri.split("/", 1)
    paths = [ROOT / top / name, ROOT / top / Path(name).stem / name]
    path = next((p for p in paths if p.is_file()), None)
    return json.loads(path.read_text(encoding="utf-8")) if path else None


def _is_setup(cell):
    if cell["cell_type"] != "code":
        return False
    if any(mime.startswith("image/") for out in cell["outputs"] for mime in out.get("data", {})):
        return False
    return bool(_SETUP_START.match("".join(cell["source"]).lstrip()))


def _setup_cells(notebook):
    """Ids of the setup cells, in order."""
    cells = notebook["cells"]
    first = next(
        (i for i, c in enumerate(cells)
         if c["cell_type"] == "code" and "".join(c["source"]).startswith("# Setup:")),
        None,
    )
    if first is None:
        return []
    last = first
    while last + 1 < len(cells) and _is_setup(cells[last + 1]):
        last += 1
    return [c.get("id") for c in cells[first : last + 1]]


def _div_end(page_html, start):
    """End of the ``<div>`` that opens at ``start``."""
    depth = 0
    for tag in _DIV.finditer(page_html, start):
        depth += 1 if tag.group() != "</div>" else -1
        if depth == 0:
            return tag.end()
    return None


def _cell_start(page_html, cell_id):
    """Start of the unnamed wrapper around a rendered code cell."""
    at = page_html.find(f'id="cell-id={cell_id}"')
    if at == -1:
        return None
    return page_html.rfind("<div", 0, page_html.rfind("<div", 0, at))


def _fold_setup(page_html, notebook, page):
    ids = _setup_cells(notebook)
    if not ids:
        return page_html
    start, last = _cell_start(page_html, ids[0]), _cell_start(page_html, ids[-1])
    end = None if start is None or last is None else _div_end(page_html, last)
    if end is None:
        log.warning("%s: could not find the setup cells to fold", page.file.src_uri)
        return page_html
    return (
        page_html[:start]
        + '<details class="uw-setup"><summary><span class="uw-setup__label">Setup code</span> '
        '<span class="uw-setup__what">installs, imports and figure style</span></summary>'
        + page_html[start:end]
        + "</details>"
        + page_html[end:]
    )


def _box(entry, stem, page, page_html):
    section = entry["section"]
    if page.file.src_uri.startswith("notebooks_r/"):
        section = entry.get("section_r", section)
    if f'id="{section}"' not in page_html:
        # A warning, so the strict docs build fails when a heading is renamed.
        log.warning("%s: findings.yml links to #%s, which is not on the page",
                    page.file.src_uri, section)
    up = "../" * page.url.count("/")
    text = {k: html.escape(entry[k].strip()) for k in ("finding", "detail", "caption", "alt")}
    return (
        '<section class="uw-finding" aria-label="What we found">'
        '<figure class="uw-finding__figure">'
        f'<img class="uw-only-light" src="{up}assets/findings/{stem}.png" alt="{text["alt"]}">'
        f'<img class="uw-only-dark" src="{up}assets/findings/{stem}-dark.png" alt="{text["alt"]}">'
        f"<figcaption>{text['caption']}</figcaption></figure>"
        '<div class="uw-finding__text"><p class="uw-finding__label">What we found</p>'
        f'<p class="uw-finding__claim">{text["finding"]}</p><p>{text["detail"]}</p>'
        f'<p><a href="#{section}">See how we worked it out</a>'
        + (f' <a href="#{EXPLORER_ID}">Explore the fitted model</a>' if "explorer" in entry else "")
        + "</p></div></section>"
    )


def _add_explorer(page_html, entry, page):
    """Insert the interactive figure after the section that the entry names."""
    figure, section = entry["explorer"]["figure"], entry["explorer"]["after"]
    start = page_html.find(f'id="{section}"')
    end = page_html.find("<h2", start)
    link = next((item for item in page.toc if item.id == section), None) or next(
        (item for top in page.toc for item in top.children if item.id == section), None)
    if start == -1 or end == -1 or link is None:
        log.warning("%s: findings.yml puts a figure after #%s, which is not a section of the page",
                    page.file.src_uri, section)
        return page_html
    # The next section starts with the cell that its heading is in.
    end = page_html.rfind('<div class="jp-Cell ', start, end)
    siblings = next(items for items in (page.toc.items, *(top.children for top in page.toc))
                    if link in items)
    siblings.insert(siblings.index(link) + 1, AnchorLink("Explore the fitted model", EXPLORER_ID, 2))
    source = ("the saved fit from this page" if page.file.src_uri.startswith("notebooks/") else
              "the saved fit from the Python page, so its numbers can differ slightly from those above")
    block = (
        f'<section class="uw-explore"><h2 id="{EXPLORER_ID}">Explore the fitted model'
        f'<a class="headerlink" href="#{EXPLORER_ID}" title="Permanent link">¶</a></h2>'
        f"<p>This figure shows {source}.</p>"
        f'<div class="uw-lab-mount" data-lab="study-{figure}"></div>'
        "<noscript><p>The figure needs JavaScript.</p></noscript></section>"
    )
    return page_html[:end] + block + page_html[end:]


@event_priority(-30)  # after helper_source, which looks cells up by position
def on_page_content(page_html, page, **kwargs):
    uri = page.file.src_uri
    if not uri.endswith(".ipynb"):
        return page_html
    notebook = _notebook(uri)
    if notebook is None:
        return page_html
    page_html = _fold_setup(page_html, notebook, page)
    stem = Path(uri).stem
    title_end = page_html.find("</h1>")
    if stem in _FINDINGS and title_end != -1:
        at = title_end + len("</h1>")
        if "explorer" in _FINDINGS[stem]:
            page_html = _add_explorer(page_html, _FINDINGS[stem], page)
        page_html = page_html[:at] + _box(_FINDINGS[stem], stem, page, page_html) + page_html[at:]
    return page_html
