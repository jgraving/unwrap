"""Dataset citations on the docs site, from one file.

``docs_hooks/datasets.yml`` lists every dataset analysed in the examples,
with the study to cite, the data deposit, the ``unwrap-data`` folder and its
licence. This hook renders that file in two places:

- ``docs/datasets.md``: the ``<!-- dataset-citations -->`` marker becomes one
  section per dataset, with plain-text and BibTeX citations to copy, and the
  ``<!-- dataset-citations-short -->`` marker (used on the home page, next
  to "Cite unwrap") becomes a one-line-per-dataset list.
- every example notebook page (Python and R): a "Data citation" box under
  the notebook's title that names the references to cite and links to the
  dataset's section on the datasets page.
"""

import html
import re
from pathlib import Path

import markdown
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
        folders = ", ".join(f"`{f.strip()}`" for f in ds["folder"].split(","))
        facts.append(
            f"**In `unwrap-data`:** {folders} "
            f"([browse](https://github.com/jgraving/unwrap-data)), licence {ds['licence']}"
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


def _first_link(text):
    links = _LINK.findall(text)
    doi = next((link for link in links if "doi.org" in link[1]), None)
    if doi:
        return f"[{doi[0].rstrip('.')}]({doi[1]})"
    return f"[{links[0][0]}]({links[0][1]})" if links else None


def _short_markdown(page):
    prefix = "../" * page.file.src_uri.count("/")
    lines = []
    for ds in _data()["datasets"]:
        study = next((r for r in ds["cite"] if r["role"] == "Study"), ds["cite"][0])
        authors = study["text"].strip().split(" (", 1)[0]
        who = authors.split(",")[0] + (" et al." if authors.count(",") > 2 else "")
        year = re.search(r"\((\d{4})\)", study["text"])
        when = f" ({year.group(1)})" if year else ""
        data = [_first_link(r["text"]) for r in ds["cite"] if r["role"] == "Data"]
        data = [d for d in data if d]
        line = (
            f"- **[{ds['name']}]({prefix}{_DATASETS_PAGE}#{ds['id']})**: "
            f"{who}{when}, {_first_link(study['text'])}"
        )
        if data:
            line += "; data: " + ", ".join(data)
        lines.append(line)
    return "\n".join(lines)


def on_page_markdown(markdown_text, page, **kwargs):
    if _MARKER in markdown_text:
        markdown_text = markdown_text.replace(_MARKER, _full_markdown())
    if _SHORT_MARKER in markdown_text:
        markdown_text = markdown_text.replace(_SHORT_MARKER, _short_markdown(page))
    return markdown_text


def _box(page):
    stem = Path(page.file.src_uri).stem
    hits = [ds for ds in _data()["datasets"] if stem in ds.get("notebooks", [])]
    if not hits:
        return None
    up = "../" * page.url.count("/")
    items = []
    for ds in hits:
        refs = "".join(
            f"<li>{markdown.markdown(ref['text'].strip())[3:-4]}</li>"
            for ref in ds["cite"]
        )
        items.append(
            f'<p><strong>{html.escape(ds["name"])}</strong> · '
            f'<a href="{up}datasets/#{ds["id"]}">BibTeX, licence and provenance</a></p>'
            f"<ul>{refs}</ul>"
        )
    return (
        '<div class="admonition quote unwrap-data-cite">'
        '<p class="admonition-title">Data citation</p>'
        "<p>If you reuse these data, cite the original study and the data "
        "deposit, as well as unwrap.</p>"
        + "".join(items)
        + "</div>"
    )


def on_page_content(html_text, page, **kwargs):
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
