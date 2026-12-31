"""Our functions on the guide and reference pages open their source, in code
blocks and in the text (website/hooks/docs_source.py)."""
from __future__ import annotations

import ast
import re
import textwrap
import types

import pytest
from test_helper_source import ROOT, _package_imports, hook

import docs_source  # noqa: E402  (test_helper_source puts the hooks on the path)

FENCE = re.compile(r"^( *)```(python|r|matlab)\b[^\n]*\n(.*?)^ *```", re.S | re.M)


def _page(blocks):
    """Code blocks as the site renders them."""
    lexers = {"python": hook.PythonLexer, "r": hook.SLexer, "matlab": hook.MatlabLexer}
    return "".join(
        f'<div class="language-{lang} highlight"><pre><span></span><code>'
        f"{hook.highlight(code, lexers[lang](), hook._FORMATTER)}</code></pre></div>"
        for lang, code in blocks)


def _blocks(path):
    return [(m[2], textwrap.dedent(m[3])) for m in FENCE.finditer(path.read_text("utf-8"))]


def _links(page):
    """The names that open a source, with the key of the source."""
    return {(re.sub(r"<[^>]+>", "", inner), key) for key, inner in
            re.findall(r'data-uw-src="uw-src-([^"]+)"[^>]*>(.*?)</button>', page)}


PAGES = [p for p in sorted((ROOT / "docs").rglob("*.md")) if _blocks(p)]


@pytest.mark.parametrize("path", PAGES, ids=lambda p: p.stem)
def test_calls_in_code_blocks_open_their_source(path):
    sources, imported, missing = docs_source.Sources(), {}, []
    pages = [_page([block]) for block in _blocks(path)]
    earlier_blocks = ""
    for (lang, code), page in zip(_blocks(path), pages):
        linked, _, _ = docs_source.link_blocks(earlier_blocks + page, sources)
        names = {name for name, _ in _links(linked[linked.rindex('<div class="language-'):])}
        earlier_blocks += page
        if lang == "python":
            tree = ast.parse(code)
            imported.update(_package_imports(tree))
            called = {n.func.id for n in ast.walk(tree)
                      if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and imported.get(n.func.id) is False}
        else:
            known = getattr(sources, lang).helpers
            code = re.sub(r"(?m)[#%].*$", "", code)
            called = set(re.findall(r"(?<![\w.$:])([A-Za-z][\w.]*)\(", code)) & set(known)
        missing += sorted(called - names)
    assert not missing


def test_an_earlier_import_counts_only_where_the_name_is_called():
    first = ("python", "from unwrap.link import logit\nlogit(0.8)\n")
    page, _, _ = docs_source.link_blocks(_page([first, ("python", "logit(0.5)\n")]), docs_source.Sources())
    assert page.count("uw-src-ref") == 3
    page, _, _ = docs_source.link_blocks(_page([first, ("python", "f(weight_eta=logit)\n")]), docs_source.Sources())
    assert page.count("uw-src-ref") == 2


def _names(text, blocks=()):
    page, helpers = docs_source.link_names(_page(blocks) + text, docs_source.Sources(), {})
    return page, {key for _, key in _links(page)}


@pytest.mark.parametrize("text, key", [
    ("<p><code>circular_modulo</code></p>", "unwrap-link-numpy--circular_modulo"),
    ("<p><code>unwrap.loo.compare_elpd(fits)</code></p>", "unwrap-loo--compare_elpd"),
    ("<p><code>softplus(x)</code></p>", "unwrap-link-numpy--softplus"),
    ("<p><code>inv_softplus</code></p>", "unwrap-link-numpy--inverse_softplus"),
    ("<h2>Families: <code>unwrap.families</code></h2><p><code>VonMisesMixture</code></p>",
     "unwrap-families--VonMisesMixture"),
    ("<p>In R, call <code>circular_rhat(x)</code></p>", "R-diagnostics--circular_rhat"),
    ("<h2>R</h2><p><code>circular_mean</code></p>", "R-circular--circular_mean"),
    ("<h2>The circular R-hat</h2><p><code>circular_mean</code></p>", "unwrap-circular--circular_mean"),
    ("<p><code>diagnose_fit</code></p>", "R-diagnostics--diagnose_fit"),
])
def test_names_in_the_text_open_their_source(text, key):
    assert _names(text)[1] == {key}


def test_the_language_of_a_page_is_the_language_of_its_code():
    text = "<p><code>circular_mean(a)</code></p>"
    assert _names(text, [("r", "x\n")])[1] == {"R-circular--circular_mean"}
    assert _names(text, [("r", "x\n"), ("python", "x\n")])[1] == {"unwrap-circular--circular_mean"}
    text = "<h3><code>MatlabOnly.m</code></h3><p><code>getDraw(fit, name)</code></p>"
    assert _names(text, [("matlab", "x\n")])[1] == {"Matlab-unwrap-functions-getDraw--getDraw"}


@pytest.mark.parametrize("text", [
    "<p><code>softplus</code> and <code>identity</code> links</p>",  # names of links
    "<h2><code>circular_mean</code></h2>",
    '<p><a href="x"><code>circular_mean</code></a></p>',
    "<p><code>not_ours(x) &lt; 1</code></p>",
])
def test_other_code_in_the_text_stays_as_it_is(text):
    assert _names(text)[0] == text


def test_a_page_loads_each_source_from_its_own_file(tmp_path):
    page = types.SimpleNamespace(url="math/multilevel-circular-glms/", file=types.SimpleNamespace(src_uri="math/multilevel-circular-glms.md"))
    config = {"site_dir": str(tmp_path), "repo_url": "https://github.com/a/b"}
    out = docs_source.on_page_content("<p><code>circular_band</code></p>", page, config)
    assert "def circular_band" not in out
    files = tmp_path / "assets" / "source"
    assert (tmp_path / "math" / "multilevel-circular-glms" / re.search(r'data-uw-files="([^"]+)"', out)[1]).resolve() == files
    assert 'data-uw-blob="https://github.com/a/b/blob/main/"' in out
    assert re.search(r'data-uw-at="unwrap/intervals.py#L\d+-L\d+"', out)
    # The functions that a source calls have files too.
    written = {p.stem for p in files.iterdir()}
    assert "uw-src-unwrap-intervals--circular_band" in written and len(written) > 1
    for path in files.iterdir():
        assert set(re.findall(r'data-uw-src="([^"]+)"', path.read_text("utf-8"))) <= written


def test_the_site_marks_the_language_of_code_blocks():
    assert "pygments_lang_class: true" in (ROOT / "mkdocs.yml").read_text("utf-8")
