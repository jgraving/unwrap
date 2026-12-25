"""The extra scripts of each example, listed at the end of its page.

``checks.yml`` names, for each example, the scripts that are not part of the
notebook: comparison models, sensitivity checks and supplementary figures. This
hook adds a "More scripts for this example" section to the Python and R pages
of that example, with the question each script asks, what it found, and links
to the script, its results and its saved fits.
"""

import html
import posixpath
from pathlib import Path

import yaml
from mkdocs.plugins import event_priority
from mkdocs.structure.toc import AnchorLink

_SOURCE = Path(__file__).with_name("checks.yml")
_REPO = "https://github.com/jgraving/unwrap"
_ID, _TITLE = "more-scripts", "More scripts for this example"
_CHECKS = {}


def on_config(config, **kwargs):
    # Re-read the file on every build so `mkdocs serve` picks up edits.
    _CHECKS.clear()
    _CHECKS.update(yaml.safe_load(_SOURCE.read_text(encoding="utf-8")))
    if hasattr(config, "watch") and str(_SOURCE) not in config.watch:
        config.watch.append(str(_SOURCE))
    return config


def _link(path):
    """A link to ``path`` (under ``notebooks/``) on GitHub, named by its file."""
    kind = "tree" if path.endswith("/") else "blob"
    full = posixpath.normpath(posixpath.join("notebooks", path))
    name = posixpath.basename(full) + ("/" if path.endswith("/") else "")
    return f'<a href="{_REPO}/{kind}/main/{full}"><code>{html.escape(name)}</code></a>'


def _item(entry):
    links = [f"Script: {_link(entry['script'])}"]
    if entry.get("results"):
        links.append("Results: " + ", ".join(map(_link, entry["results"])))
    if entry.get("fits"):
        links.append(f'<a href="{html.escape(entry["fits"])}">Saved fits</a>')
    return (
        f"<li><p><strong>{html.escape(entry['question'].strip())}</strong><br>"
        f"{html.escape(entry['answer'].strip())}<br>{'. '.join(links)}.</p></li>"
    )


def _section(entries, is_r):
    language = " They are in Python, unless noted." if is_r else ""
    return (
        f'<section class="uw-checks"><h2 id="{_ID}">{_TITLE}'
        f'<a class="headerlink" href="#{_ID}" title="Permanent link">&para;</a></h2>'
        "<p>The notebook shows the main analysis. These scripts hold the comparison models, "
        f"checks and supplementary figures of the same study.{language}</p>"
        f"<ul>{''.join(map(_item, entries))}</ul></section>"
    )


@event_priority(-40)  # after the hooks that rewrite the notebook's own cells
def on_page_content(page_html, page, **kwargs):
    uri = page.file.src_uri
    entries = _CHECKS.get(Path(uri).stem) if uri.endswith(".ipynb") else None
    if not entries:
        return page_html
    # Under the title, beside the notebook's own sections.
    items = page.toc.items
    (items[0].children if len(items) == 1 else items).append(AnchorLink(_TITLE, _ID, 2))
    return page_html + _section(entries, is_r=uri.startswith("notebooks_r/"))
