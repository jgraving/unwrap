"""The build check that the docs pages load nothing from other sites."""

import importlib.util
from pathlib import Path

import pytest

pytest.importorskip("mkdocs")

HOOK = Path(__file__).resolve().parents[1] / "website/hooks/outside_requests.py"
spec = importlib.util.spec_from_file_location("outside_requests", HOOK)
outside_requests = importlib.util.module_from_spec(spec)
spec.loader.exec_module(outside_requests)


def outside(text, is_page=True):
    return outside_requests.outside_addresses(text, is_page, "circularstats.org")


@pytest.mark.parametrize("html", [
    '<script src="https://cdn.example.com/a.js"></script>',
    '<img alt="x" src="//img.example.com/a.png">',
    '<img srcset="a.png 1x, https://img.example.com/a.png 2x">',
    '<link rel="stylesheet" href="https://fonts.example.com/css">',
    '<link rel="preconnect" href="https://fonts.example.com">',
    '<iframe src="https://video.example.com/1"></iframe>',
    '<script>load("https://cdn.example.com/a.js")</script>',
    '<script data-x="{&quot;url&quot;: &quot;https://cdn.example.com/a.js&quot;}">load()</script>',
    "<style>@import 'https://fonts.example.com/css';</style>",
    '<pre class="mermaid">graph</pre>',
])
def test_finds_what_a_page_loads(html):
    assert outside(html)


@pytest.mark.parametrize("html", [
    '<a href="https://github.com/jgraving/unwrap">GitHub</a>',
    '<link rel="canonical" href="https://example.com/">',
    '<img src="../a.png"><img src="https://circularstats.org/a.png">',
    '<img src="data:image/svg+xml,%3Csvg xmlns=\'http://www.w3.org/2000/svg\'/%3E">',
    '<svg xmlns="http://www.w3.org/2000/svg"></svg>',
    '<script>link.href = "https://colab.research.google.com/github/";</script>',
])
def test_allows_links_and_own_files(html):
    assert outside(html) == []


def test_finds_what_a_stylesheet_loads():
    assert outside("a { background: url(https://img.example.com/a.png) }", is_page=False)
    assert outside("a { background: url(../a.png) }", is_page=False) == []


def test_theme_script_loads_our_resize_observer():
    script, loads = outside_requests.own_theme_script(
        't("https://unpkg.com/resize-observer-polyfill"),t("https://unpkg.com/mermaid@11/a.js")', "/unwrap/")
    assert 't("/unwrap/javascripts/resize-observer.js")' in script
    assert loads == []
    assert (HOOK.parents[2] / "docs/javascripts/resize-observer.js").is_file()
    assert outside_requests.own_theme_script('t("https://cdn.example.com/a.js")', "/")[1]
