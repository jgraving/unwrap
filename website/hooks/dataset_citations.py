"""Dataset citations on the docs site, from one file.

``website/hooks/datasets.yml`` lists every dataset analysed in the examples,
with the study to cite, the data deposit, the ``unwrap-data`` folder and its
license. This hook renders that file in two places:

- ``docs/datasets.md``: the ``<!-- dataset-citations -->`` marker becomes one
  section per dataset, with plain-text and BibTeX citations to copy, and the
  ``<!-- dataset-citations-short -->`` marker (used on the home page, next
  to "Cite unwrap", and at the top of the datasets page) becomes one card
  per dataset linking to its citations.
- every example notebook page (Python and R): a button under the notebook's
  title that opens the citations of the notebook's data on the datasets
  page.
"""

import html
import re
from pathlib import Path

import material
import yaml

_SOURCE = Path(__file__).with_name("datasets.yml")
_MARKER = "<!-- dataset-citations -->"
_SHORT_MARKER = "<!-- dataset-citations-short -->"
_DATASETS_PAGE = "datasets.md"
_LINK = re.compile(r"\[([^\]]+)\]\(([^)]+)\)")

_DATA = None
_TITLES = {}  # notebook stem -> title of its entry in the sidebar


def _data():
    global _DATA
    if _DATA is None:
        _DATA = yaml.safe_load(_SOURCE.read_text(encoding="utf-8"))
    return _DATA


def on_config(config, **kwargs):
    # Re-read the file on every build so `mkdocs serve` picks up edits.
    global _DATA
    _DATA = None
    if hasattr(config, "watch") and str(_SOURCE) not in config.watch:
        config.watch.append(str(_SOURCE))
    return config


def on_nav(nav, config, files, **kwargs):
    _TITLES.clear()
    for page in nav.pages:
        uri = page.file.src_uri
        if uri.startswith("notebooks/") and uri.endswith(".ipynb"):
            _TITLES[Path(uri).stem] = page.title
    return nav


def _plain(text):
    """Markdown citation -> plain text for copying."""
    text = _LINK.sub(lambda m: m.group(2), text)
    return text.replace("**", "").replace("*", "").replace("`", "")


def _indent(block, prefix="        "):
    return "\n".join(prefix + line if line else line for line in block.splitlines())


def _unique_bibtex(refs):
    seen, out = set(), []
    for ref in refs:
        key = ref["bibtex"].split("{", 1)[1].split(",", 1)[0]
        if key not in seen:
            seen.add(key)
            out.append(ref["bibtex"])
    return out


def _notebook_links(stems):
    links = []
    for stem in stems:
        title = _TITLES.get(stem, stem.replace("_", " ").capitalize())
        links.append(
            f"{title} ([Python](notebooks/{stem}.ipynb), "
            f"[R](notebooks_r/{stem}.ipynb))"
        )
    return ", ".join(links)


def _section(ds):
    # The site has no attr_list extension, so the stable anchor is an
    # empty element with the dataset's id just before the heading.
    lines = [
        f'<a id="{ds["id"]}"></a>',
        "",
        f"## {ds['name']}",
        "",
        ds["summary"].strip(),
        "",
    ]
    facts = []
    if ds.get("notebooks"):
        facts.append(f"**Used in:** {_notebook_links(ds['notebooks'])}")
    if ds.get("folder"):
        folders = ", ".join(
            f"[`{f.strip()}`](https://github.com/jgraving/unwrap-data/tree/main/{f.strip()})"
            for f in ds["folder"].split(",")
        )
        facts.append(
            f"**In `unwrap-data`:** {folders}, license {ds['licence']}"
        )
    if ds.get("loaders"):
        facts.append(
            "**Python loaders:** "
            + ", ".join(f"`unwrap.datasets.{name}`" for name in ds["loaders"])
        )
    if ds.get("note"):
        facts.append(f"**Provenance:** {ds['note'].strip()}")
    lines += [f"- {fact}" for fact in facts]
    lines += ["", "**Cite:**", ""]
    lines += [f"- *{ref['role']}.* {ref['text'].strip()}" for ref in ds["cite"]]
    plain = "\n\n".join(_plain(ref["text"].strip()) for ref in ds["cite"])
    bibtex = "\n\n".join(_unique_bibtex(ds["cite"]))
    lines += [
        "",
        '=== "Plain text"',
        "",
        "    ```text",
        _indent(plain, "    "),
        "    ```",
        "",
        '=== "BibTeX"',
        "",
        "    ```bibtex",
        _indent(bibtex, "    "),
        "    ```",
        "",
    ]
    return "\n".join(lines)


def _full_markdown():
    return "\n".join(_section(ds) for ds in _data()["datasets"])


_ICONS = Path(material.__file__).parent / "templates" / ".icons" / "material"
# Icons Material Design does not have (a locust, a two-peaked density), drawn on
# the same 24 px grid.
_LOCAL_ICONS = Path(__file__).parent / "icons"


def _icon(name):
    local = _LOCAL_ICONS / f"{name}.svg"
    svg = (local if local.exists() else _ICONS / f"{name}.svg").read_text(encoding="utf-8")
    return svg.replace("<svg ", '<svg aria-hidden="true" ', 1)


def _short_author(text):
    authors = text.strip().split(" (", 1)[0]
    who = authors.split(",")[0] + (" et al." if authors.count(",") > 2 else "")
    year = re.search(r"\((\d{4})\)", text)
    return f"{who} {year.group(1)}" if year else who


def _card(href, icon, name, meta):
    return (
        f'<a class="uw-data-card" href="{href}">'
        f'<span class="uw-data-card__icon">{_icon(icon)}</span>'
        f'<span class="uw-data-card__body"><span class="uw-data-card__name">{html.escape(name)}</span>'
        f'<span class="uw-data-card__meta">{html.escape(meta)}</span></span>'
        f'<span class="uw-data-card__go">{_icon("chevron-right")}</span></a>'
    )


def _short_markdown(page):
    """One card per dataset, each opening its citations on the datasets page."""
    # On the datasets page itself the cards jump to the sections below.
    here = page.file.src_uri == _DATASETS_PAGE
    base = "" if here else "../" * page.url.count("/") + "datasets/"
    cards = []
    for ds in _data()["datasets"]:
        study = next((r for r in ds["cite"] if r["role"] == "Study"), ds["cite"][0])
        cards.append(
            _card(
                f"{base}#{ds['id']}",
                ds.get("icon", "database"),
                ds["name"],
                _short_author(study["text"]),
            )
        )
    cards.append(
        _card(
            f"{base}#unwrap-data",
            "database",
            "The unwrap-data repository",
            "Reformatted copies and model fits",
        )
    )
    return f'<div class="uw-data-cards">{"".join(cards)}</div>'


def on_page_markdown(markdown_text, page, **kwargs):
    if _MARKER in markdown_text:
        markdown_text = markdown_text.replace(_MARKER, _full_markdown())
    if _SHORT_MARKER in markdown_text:
        markdown_text = markdown_text.replace(_SHORT_MARKER, _short_markdown(page))
    return markdown_text


def _box(page):
    """A button under the title that opens the dataset's citations."""
    stem = Path(page.file.src_uri).stem
    hits = [ds for ds in _data()["datasets"] if stem in ds.get("notebooks", [])]
    if not hits:
        return None
    up = "../" * page.url.count("/")
    # One dataset opens its own section; several open the datasets page.
    href = f"{up}datasets/" + (f"#{hits[0]['id']}" if len(hits) == 1 else "")
    names = ", ".join(ds["name"] for ds in hits)
    return (
        '<div class="uw-data-cite">'
        + _card(href, "format-quote-close", "Using these data? Cite them", names)
        + "</div>"
    )


# A tab set whose first tab is "Plain text" holds citations; the class gives
# it the compact switch and the wrapping text in expressive.css.
_CITE_TABS = re.compile(
    r'<div class="tabbed-set( [^"]*)?"(?=[^>]*>(?:<input[^>]*>)*'
    r'<div class="tabbed-labels"><label[^>]*>Plain text</label>)'
)


def on_page_content(html_text, page, **kwargs):
    html_text = _CITE_TABS.sub(
        lambda m: f'<div class="tabbed-set{m.group(1) or ""} uw-cite-tabs"', html_text
    )
    if not page.file.src_uri.endswith(".ipynb"):
        return html_text
    box = _box(page)
    if box is None:
        return html_text
    end = html_text.find("</h1>")
    if end == -1:
        return box + html_text
    end += len("</h1>")
    return html_text[:end] + box + html_text[end:]
