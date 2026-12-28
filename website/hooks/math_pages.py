"""Start loading MathJax early on the pages that have equations.

``docs/javascripts/mathjax-instant.js`` loads MathJax when a page has an equation,
and not on the others. The script runs at the end of the page, so this hook adds a
link that starts the download with the page. The address is read from the script.
"""

import re
from pathlib import Path

_SOURCE = re.compile(r'const SOURCE = "([^"]+)"')
_EQUATION = re.compile(r'<(?:span|div) class="arithmatex"')

_link = ""


def on_config(config):
    global _link
    script = Path(config["docs_dir"], "javascripts/mathjax-instant.js").read_text(encoding="utf-8")
    _link = f'<link rel="preload" href="{_SOURCE.search(script).group(1)}" as="script">'
    return config


def on_post_page(output, page, config):
    if _EQUATION.search(output):
        return output.replace("</head>", _link + "</head>", 1)
    return output
