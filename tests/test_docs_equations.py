"""The hook that draws the equations of the docs during the build."""

import importlib.util
from pathlib import Path

import pytest

pytest.importorskip("mkdocs")
from mkdocs.exceptions import PluginError  # noqa: E402

HOOK = Path(__file__).resolve().parents[1] / "website/hooks/math_pages.py"
spec = importlib.util.spec_from_file_location("math_pages", HOOK)
math_pages = importlib.util.module_from_spec(spec)
spec.loader.exec_module(math_pages)

needs_mathjax = pytest.mark.skipif(
    not math_pages.MATHJAX.is_dir(), reason="needs MathJax (npm ci --prefix website/math)")


def test_read_equation():
    assert math_pages.read_equation(r"\(a &lt; b\)") == ("a < b", False)
    assert math_pages.read_equation("\\[\nx\n\\]") == ("\nx\n", True)
    with pytest.raises(PluginError):
        math_pages.read_equation("x")


@needs_mathjax
def test_equations_are_drawn_with_mathml():
    drawn = math_pages.draw([(r"\kappa_\mu", False), (r"\boldsymbol{x}", True)], fonts="../f")
    inline, display = drawn["html"]
    assert "<msub><mi>κ</mi><mi>μ</mi></msub>" in inline
    assert 'display="true"' in display and 'display="true"' not in inline
    assert "../f/MathJax_Main-Regular.woff" in drawn["css"]


@needs_mathjax
def test_a_mistake_stops_the_build():
    with pytest.raises(PluginError, match="frac"):
        math_pages.draw([(r"\frac{1", False)], fonts="")
    with pytest.raises(PluginError, match="kapa"):
        math_pages.draw([(r"\kapa", False)], fonts="")
