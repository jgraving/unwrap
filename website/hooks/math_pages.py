"""Draw the equations of the site when it is built.

``pymdownx.arithmatex`` leaves each equation in the page as LaTeX. This hook gives all
of them to MathJax (``website/math/render.js``, run with Node) and puts the result in
the pages: the drawn equation, and the same equation as hidden MathML for screen
readers. So a page does not load MathJax, only one stylesheet and the fonts that its
equations use, which the hook writes to the site.

The LaTeX is replaced in the finished page, after the search index and ``llms.txt``
have read it.

MathJax is installed with ``npm ci --prefix website/math``.
"""

import hashlib
import html
import json
import re
import shutil
import subprocess
from pathlib import Path

from mkdocs.exceptions import PluginError
from mkdocs.utils import get_relative_url

MATH = Path(__file__).resolve().parents[1] / "math"
MATHJAX = MATH / "node_modules/mathjax/es5"
FONTS = "assets/fonts/math"
# The fonts that nearly every equation uses, which a page with equations loads early.
EARLY_FONTS = ("MathJax_Main-Regular", "MathJax_Math-Italic")

# The size of an equation relative to the text, in percent. It makes the height of
# a lowercase letter the same in both. MathJax measured it in the browser for Google
# Sans Flex, the font of the pages.
SCALE = 115.4

_EQUATION = re.compile(r'<(span|div) class="arithmatex">(.*?)</\1>', re.S)

# mkdocs-jupyter adds a script to every page that loads MathJax from a CDN.
_MATHJAX_LOADER = re.compile(r"<script data-mkdocs-jupyter-mathjax=.*?</script>\s*", re.S)

_drawn: dict[tuple[str, bool], str] = {}  # {(LaTeX, on a line of its own): HTML}
_stylesheet = ""


def read_equation(content: str) -> tuple[str, bool]:
    """The LaTeX of an ``arithmatex`` element, and whether it has a line of its own."""
    tex = html.unescape(content).strip()
    if (tex[:2], tex[-2:]) not in ((r"\(", r"\)"), (r"\[", r"\]")):
        raise PluginError(f"math_pages: not an equation in \\(...\\) or \\[...\\]: {tex}")
    return tex[2:-2], tex.startswith(r"\[")


def draw(equations: list[tuple[str, bool]], fonts: str) -> dict:
    """``{"html": [...], "css": ...}`` of the equations. ``fonts`` is the address of
    the fonts, relative to the stylesheet."""
    if not MATHJAX.is_dir():
        raise PluginError("math_pages: MathJax is missing. Install it with: npm ci --prefix website/math")
    request = {"scale": SCALE, "fonts": fonts,
               "equations": [{"tex": tex, "display": display} for tex, display in equations]}
    try:
        done = subprocess.run(["node", str(MATH / "render.js")], input=json.dumps(request),
                              capture_output=True, encoding="utf-8")
    except FileNotFoundError as error:
        raise PluginError("math_pages: the docs build needs Node.js to draw the equations.") from error
    if done.returncode:
        raise PluginError(f"math_pages: {done.stderr.strip()}")
    return json.loads(done.stdout)


def on_env(env, config, files):
    """Draw the equations of all pages at once: starting MathJax takes most of the time."""
    global _stylesheet
    found = (m.group(2) for f in files.documentation_pages() if f.page and f.page.content
             for m in _EQUATION.finditer(f.page.content))
    equations = list(dict.fromkeys(map(read_equation, found)))
    drawn = draw(equations, fonts="../fonts/math")
    _drawn.clear()
    _drawn.update(zip(equations, drawn["html"]))

    site = Path(config["site_dir"])
    css = drawn["css"]
    _stylesheet = f"assets/stylesheets/math.{hashlib.sha1(css.encode()).hexdigest()[:8]}.css"
    (site / _stylesheet).parent.mkdir(parents=True, exist_ok=True)
    (site / _stylesheet).write_text(css, encoding="utf-8")
    shutil.copytree(MATHJAX / "output/chtml/fonts/woff-v2", site / FONTS, dirs_exist_ok=True)
    return env


def _replace(match: re.Match) -> str:
    drawn = _drawn.get(read_equation(match.group(2)))
    if drawn is None:
        raise PluginError(f"math_pages: an equation outside the content of its page: {match.group(2)}")
    return f'<{match.group(1)} class="arithmatex">{drawn}</{match.group(1)}>'


def on_post_page(output, page, config):
    output = _MATHJAX_LOADER.sub("", output)
    output, count = _EQUATION.subn(_replace, output)
    # On every page: navigation.instant would show the first equation without its
    # styles while a new stylesheet loads.
    links = f'<link rel="stylesheet" href="{get_relative_url(_stylesheet, page.url)}">'
    if count:
        links += "".join(
            f'<link rel="preload" href="{get_relative_url(f"{FONTS}/{name}.woff", page.url)}" '
            'as="font" type="font/woff" crossorigin>' for name in EARLY_FONTS)
    return output.replace("</head>", links + "</head>", 1)
