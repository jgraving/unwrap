"""Icons beside the entries in the left sidebar.

Every page under a top-bar section gets a Material Design
icon (shipped with the theme) before its title, so the sidebar can be
scanned by picture as well as by text. Where the section overview tiles use
an icon (``SECTIONS`` in ``site_visuals.py``), the sidebar uses the same one.

The theme draws ``meta.icon`` for a sidebar entry. Pages get it after their
source is read (``on_page_content``, which runs for every page before any
page is rendered, so each page's sidebar sees every icon). Each example
gets a picture of its animal or topic. The top-level Overview and FAQ are
left without one, because the theme would also draw it in the top bar.
"""

from __future__ import annotations

import logging
from pathlib import Path

import material
from jinja2 import ChoiceLoader, DictLoader

log = logging.getLogger("mkdocs.hooks.nav_icons")

ICON_DIR = Path(material.__file__).parent / "templates" / ".icons"
# Icons the theme does not have (a locust, a trajectory, a two-peaked density), shared with the
# dataset cards (``dataset_citations.py``). They are named ``unwrap/<file name>``.
LOCAL_ICONS = Path(__file__).parent / "icons"

# Pages, by source path.
PAGES = {
    # Getting started
    "sections/get-started.md": "material/view-grid-outline",
    "workflow.md": "material/sitemap-outline",
    "choose-a-model.md": "material/compass-outline",
    "getting-started.md": "material/language-python",
    "getting-started-r.md": "material/language-r",
    "classical-tests.md": "material/swap-horizontal",
    "reporting.md": "material/text-box-outline",
    "coding-agents.md": "material/robot-outline",
    # Foundations
    "sections/foundations.md": "material/view-grid-outline",
    "circular-data-basics.md": "material/angle-acute",
    "rediscretization.md": "unwrap/trajectory",
    "bayes-basics.md": "material/chart-bell-curve-cumulative",
    "regression-basics.md": "material/chart-scatter-plot",
    "heading-toward-a-goal.md": "material/target",
    "priors.md": "material/tune-variant",
    "mcmc.md": "material/dice-5-outline",
    "glossary.md": "material/book-open-variant-outline",
    # Mathematical guide
    "sections/math.md": "material/view-grid-outline",
    "math/von-mises.md": "material/chart-bell-curve",
    "math/circular-glms.md": "material/function-variant",
    "math/multilevel-circular-glms.md": "material/account-group-outline",
    "math/marginal-von-mises.md": "material/math-integral",
    "math/mixtures.md": "unwrap/mixture",
    "math/diagnostics.md": "material/stethoscope",
    "links.md": "material/link-variant",
    # Examples (the Python and R notebook pages are matched by folder below)
    "examples.md": "material/view-grid-outline",
    "datasets.md": "material/database-outline",
    # Reference
    "sections/reference.md": "material/view-grid-outline",
    "api.md": "material/language-python",
    "api-r.md": "material/language-r",
    "api-matlab.md": "material/code-braces",
    "development.md": "material/wrench-outline",
}

# Example notebooks, by file name. ``example_languages.py`` makes each
# Python and R pair one sidebar entry, which shows its Python page; both
# versions get the example's icon.
EXAMPLES = {
    "circular_regression": "material/school-outline",
    "classical_tests": "material/swap-horizontal",
    "beetle_light_pollution": "material/ladybug",
    "locust_marching": "unwrap/locust",
    "zebra_group_escape": "material/horse",
    "bat_homing": "material/bat",
    "locust_decision": "material/arrow-decision-outline",
    "correlated_steps": "material/shoe-print",
    "bear_activity": "material/sine-wave",
    "normative_mechanistic": "material/scale-balance",
}


def _local(name: str) -> Path | None:
    prefix, _, stem = name.partition("/")
    return LOCAL_ICONS / f"{stem}.svg" if prefix == "unwrap" else None


def _check(name: str, where: str) -> str | None:
    local = _local(name)
    if (local or ICON_DIR / f"{name}.svg").is_file():
        return name
    log.warning("nav_icons: no icon %s (for %s).", name, where)
    return None


def _page_icon(src: str) -> str | None:
    if src in PAGES:
        return PAGES[src]
    folder, _, name = src.rpartition("/")
    if folder in ("notebooks", "notebooks_r") and name.endswith(".ipynb"):
        return EXAMPLES.get(name.removesuffix(".ipynb"))
    return None


def on_nav(nav, config, files):
    """Warn about a sidebar entry under a top-bar section without an icon. The
    entries of the modules in the reference are plain names."""
    for page in nav.pages:
        if page.file.src_uri.startswith("reference/"):
            continue
        if page.parent is not None and _page_icon(page.file.src_uri) is None:
            log.warning("nav_icons: no icon for the sidebar page %s.", page.file.src_uri)
    return nav


def on_env(env, config, files):
    """Let the theme's ``{% include ".icons/unwrap/<name>.svg" %}`` find the
    local icons."""
    local = {f".icons/unwrap/{p.name}": p.read_text(encoding="utf-8") for p in LOCAL_ICONS.glob("*.svg")}
    env.loader = ChoiceLoader([env.loader, DictLoader(local)])
    return env


def on_page_content(html, page, config, files):
    name = _page_icon(page.file.src_uri)
    if name and "icon" not in page.meta:
        page.meta["icon"] = _check(name, page.file.src_uri)
    return html
