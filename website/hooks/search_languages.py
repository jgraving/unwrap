"""Remove the search languages that the site does not use.

Material for MkDocs copies the word lists of about 30 languages into every site. Its
search loads none of them for an English site. Two of the libraries among them have
stricter licences than the rest of the site (LGPL and MPL), so they are not published
when they are not needed.
"""

import shutil
from pathlib import Path

from mkdocs.exceptions import PluginError


def on_post_build(config, **kwargs):
    languages = config["plugins"]["material/search"].config["lang"] or ["en"]
    if languages != ["en"]:
        raise PluginError("search_languages: the search uses other languages than English. Remove this "
                          "hook and list lunr-languages in docs/licenses.md.")
    shutil.rmtree(Path(config["site_dir"]) / "assets/javascripts/lunr", ignore_errors=True)
