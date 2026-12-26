"""Pages of the reference, and the links between the two languages.

The Python pages (``docs/reference/python/``) are filled by mkdocstrings from
the docstrings in ``unwrap/``. The R pages are generated here from the help
files in ``man/``. There is one page per file in ``R/``, with the markup of
the Python pages, so both look the same.

Every entry in either language gets a row under its name with a button that
opens its source (``helper_source.py``) and, when the other language has the
same function, a link to it.

The overview pages (``docs/api.md`` and ``docs/api-r.md``) list all functions
by task. ``<!-- functions: circular vonmises -->`` becomes the lists of these
modules or files, with the first sentence of each function's documentation.
"""

from __future__ import annotations

import logging
import re
from html import escape
from pathlib import Path

import helper_source
import reference_index
from mkdocs.plugins import event_priority
from mkdocs.structure.files import File

log = logging.getLogger("mkdocs.hooks.api_reference")
ROOT = Path(__file__).resolve().parents[2]

# Functions that do the same under different names: Python, then R.
SAME = {
    "cache.data_fingerprint": ["unwrap_data_hash"],
    "cache.enabled": ["unwrap_fit_cache_enabled"],
    "cache.load_or_fit": ["unwrap_brms_fit"],
    "cache.load_snapshot": ["unwrap_load_fit_cache"],
    "cache.save_snapshot": ["unwrap_save_fit_cache"],
    "cache.stamp_data_hash": ["unwrap_stamp_fit_cache_data_hash"],
    "datasets.ensure_clone": ["ensure_data"],
    "diagnostics.check_convergence": ["diagnose_fit"],
    "families.MarginalVonMises": ["marginal_von_mises"],
    "intervals.circ_hdi_centered": ["interval_row"],
    "intervals.linear_hdi_mean": ["interval_row"],
    "link.inverse_softplus": ["inv_softplus"],
    "loo.compare_elpd": ["compare_group_loo"],
    "plots.plot_wrapped_band": ["wrapped_band"],
    "predictive.simulate_headings": ["simulate_angles"],
}


def on_pre_build(config):
    reference_index.reload()


@event_priority(150)  # before mkdocs-llmstxt collects the pages
def on_files(files, config):
    for name in reference_index.r().pages:
        files.append(File.generated(config, f"reference/r/{name}.md", content=reference_index.r().page(name)))
    return files


# ---------------------------------------------------------------- the overview pages

_FUNCTIONS = re.compile(r"^<!-- functions: ([\w ]+) -->$", re.M)


def _functions(name: str, language: str) -> str:
    """The list of the functions of one module, or of one file in ``R/``."""
    reference = getattr(reference_index, language)()
    if language == "python":
        entries, intro = reference.pages[name], reference.intros[name]
    else:
        entries, intro = reference.entries(name), reference.intro(name)
    rows = [f"| [`{e.name}`](reference/{language}/{name}.md#{e.anchor}) | {e.summary} |" for e in entries]
    return "\n".join([f"### [{name}](reference/{language}/{name}.md)\n", intro, "",
                      '<div class="uw-api-list" markdown="1">', "",
                      "| Name | Use |", "| --- | --- |", *rows, "", "</div>", ""])


def on_page_markdown(markdown, page, config, files):
    folder, _, name = page.file.src_uri.removesuffix(".md").rpartition("/")
    if folder == "reference/python":  # for search engines and link previews
        page.meta["description"] = reference_index.python().intros[name].replace("`", "")
    elif folder == "reference/r":
        page.meta["description"] = reference_index.r().intro(name).replace("`", "")
    language = {"api.md": "python", "api-r.md": "r"}.get(page.file.src_uri)
    if language is None:
        return markdown
    listed = [name for names in _FUNCTIONS.findall(markdown) for name in names.split()]
    for name in getattr(reference_index, language)().pages:
        if listed.count(name) != 1:
            log.warning("api_reference: %s lists the functions of %s %d times, not once.",
                        page.file.src_uri, name, listed.count(name))
    return _FUNCTIONS.sub(
        lambda m: "\n".join(_functions(name, language) for name in m.group(1).split()), markdown)


# ---------------------------------------------------------------- the row under a name

_PY_HEADING = re.compile(r'(<h[23] id="unwrap\.([\w.]+)" class="doc doc-heading">.*?</h[23]>)', re.S)
# mkdocstrings folds the "Notes" and "See Also" sections into a box.
_NOTES = re.compile(r'<details class="(?:notes?|see-also|references)" open>\s*<summary>(.*?)</summary>(.*?)</details>', re.S)
# ``{"bulk", "tail"}`` as a type arrives as a tuple.
_CHOICES = re.compile(r"<code>\(((?:&#39;[^&]*&#39;(?:, )?)+)\)</code>")
# So does a list of types, as in ``by : array_like, pandas.Series or dict``.
_TYPES = re.compile(r"\(<code>\(([^()<]*, [^()<]* or [^()<]*)\)</code>")
_ITEM = '<li class="doc-section-item field-body">'
# Griffe reads values returned together, as in ``lo, hi : float``, as one type.
_RETURNED = re.compile(re.escape(_ITEM) + r"\s*<code>(\w+(?:, \w+)+) : ([^<]+)</code>")
_ITEM_NAME = re.compile(r"\s*<b><code>(.*?)</code></b>(.*)", re.S)
_R_ROW = re.compile(r'<div class="uw-api-row" data-names="([^"]*)"></div>')


def _row(helpers: list, others: list, language: str) -> str:
    """The Source buttons of an entry, and links to it in the other language."""
    parts = []
    for helper in helpers:
        label = "Source" if len(helpers) == 1 else f"Source of <code>{escape(helper.name)}</code>"
        parts.append(helper_source._button(helper, label))
    for entry in others:
        parts.append(f'<a href="../../../{entry.url}">{language}: <code>{escape(entry.name)}</code></a>')
    return f'<p class="uw-api-row" data-search-exclude>{"".join(parts)}</p>' if parts else ""


def _merge_items(html: str) -> str:
    """Parameters documented together, as in ``lo, hi : float``, in one item
    again. Griffe gives each its own item with the same text."""
    first, *items = html.split(_ITEM)
    out = [first]
    for item in items:
        match, previous = _ITEM_NAME.match(item), _ITEM_NAME.match(out[-1])
        if match and previous and match.group(2).startswith(previous.group(2).rstrip()):
            out[-1] = f"<b><code>{previous.group(1)}, {match.group(1)}</code></b>{match.group(2)}"
        else:
            out.append(item)
    return _ITEM.join(out)


def _counterparts(page: str, name: str, language: str) -> list:
    """The entries of the same function in the other language."""
    if language == "python":
        names = {name, *SAME.get(f"{page}.{name}", ())}
        reference = reference_index.r()
        return [e for p in reference.pages for e in reference.entries(p) if e.name in names]
    same = {python for python, r_names in SAME.items() if name in r_names}
    return [e for p, entries in reference_index.python().pages.items() for e in entries
            if e.name == name or f"{p}.{e.name}" in same]


def _r_object(path: Path, name: str):
    """The source of ``name <- stanvar(...)`` and other objects that are not
    functions, which ``helper_source.RIndex`` leaves out."""
    text = path.read_text(encoding="utf-8")
    start = re.search(rf"^{re.escape(name)}\s*(<-|=)", text, re.M).start()
    end = helper_source._r_match(text, text.index("(", start), "(", ")")
    first, last = text.count("\n", 0, start) + 1, text.count("\n", 0, end) + 1
    return helper_source.Helper(helper_source._key(path, name), name, path, first, last, "r",
                                text[start:end])


@event_priority(-30)
def on_page_content(html, page, config, files):
    uri = page.file.src_uri
    if not uri.startswith("reference/") or uri.count("/") != 2:
        return html
    name_of_page, helpers = Path(uri).stem, []
    if uri.startswith("reference/python/"):
        index = helper_source.PyIndex()

        def row(match):
            module, _, name = match.group(2).rpartition(".")
            found = index.find(f"unwrap.{module}") if module else None
            if found is None:  # a method or a property of a class
                return match.group(1)
            helper = found.helper(name)
            own = [helper] if helper else []
            helpers.extend(own)
            return match.group(1) + _row(own, _counterparts(name_of_page, name, "python"), "R")

        html = _PY_HEADING.sub(row, html)
        html = _NOTES.sub(lambda m: f'<p><span class="doc-section-title">{m.group(1).capitalize()}:</span></p>'
                                    f'<div class="doc-notes">{m.group(2)}</div>', html)
        html = _merge_items(html)
        html = _RETURNED.sub(rf"{_ITEM}<b><code>\1</code></b> (<code>\2</code>)", html)
        html = _TYPES.sub(r"(<code>\1</code>", html)
        html = _CHOICES.sub(lambda m: f"<code>{m.group(1).replace(', ', ' or ')}</code>", html)
    else:
        index = helper_source.RIndex(sorted((ROOT / "R").glob("*.R")))

        def row(match):
            names = match.group(1).split()
            own = [index.helpers.get(n) or _r_object(ROOT / "R" / f"{name_of_page}.R", n) for n in names]
            helpers.extend(own)
            return _row(own, [e for n in names for e in _counterparts(name_of_page, n, "r")], "Python")

        html = _R_ROW.sub(row, html)
    return html + helper_source.publish_helpers(helpers, index.resolve, page, config)
