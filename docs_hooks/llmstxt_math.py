"""Keep LaTeX readable in the generated /llms.txt Markdown files.

``pymdownx.arithmatex`` (generic mode) renders math as
``<span class="arithmatex">\\(...\\)</span>`` and
``<div class="arithmatex">\\[...\\]</div>`` for MathJax. The ``llmstxt``
plugin converts each page's HTML to Markdown, which escapes every
backslash and drops the delimiters, so ``$\\kappa$`` would reach an agent
as ``(\\\\kappa)``. This preprocess step, registered as the plugin's
``preprocess`` option in ``mkdocs.yml``, swaps those elements for code
spans and blocks holding ``$...$`` / ``$$...$$``, whose content the
converter leaves verbatim. It only affects the Markdown outputs, not the
HTML site.
"""

from bs4 import BeautifulSoup


def _strip(text: str, opening: str, closing: str) -> str:
    text = text.strip()
    if text.startswith(opening) and text.endswith(closing):
        text = text[len(opening):-len(closing)]
    return text.strip()


def preprocess(soup: BeautifulSoup, output: str) -> None:
    for el in soup.select(".arithmatex"):
        tex = el.get_text()
        if el.name == "div":
            body = _strip(tex, "\\[", "\\]")
            pre = soup.new_tag("pre")
            code = soup.new_tag("code")
            code.string = f"$$\n{body}\n$$"
            pre.append(code)
            el.replace_with(pre)
        else:
            body = _strip(tex, "\\(", "\\)")
            code = soup.new_tag("code")
            code.string = f"${body}$"
            el.replace_with(code)
