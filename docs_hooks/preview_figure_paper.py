"""Redesign preview only: put the documentation figures on the preview's
page colours.

The foundations figures are drawn on the current site's backgrounds
(``PAPER`` in ``tools/docs_figure_style.py``: white, and Material's slate
``#1e2129``). The preview at /new-docs/ uses tinted surfaces instead
(``--uw-surface`` in ``docs/stylesheets/expressive.css``), so after the
build this hook rewrites that one colour in the built copies of the SVGs.
The sources under ``docs/assets/`` and the /unwrap/ build are untouched.

When the redesign replaces the current site, set ``PAPER`` to these colours,
redraw the figures with ``tools/draw_docs_figures.py`` and delete this hook.
"""

from pathlib import Path

# Keep in step with --uw-surface in docs/stylesheets/expressive.css.
PAPER = {
    "light": ("#ffffff", "#f4fbf9"),
    "dark": ("#1e2129", "#0e1514"),
}
SKIP = ("unwrap-logo", "unwrap-mark", "unwrap-model-map")


def on_post_build(config, **kwargs):
    assets = Path(config["site_dir"]) / "assets"
    for svg in sorted(assets.glob("*.svg")):
        if svg.name.startswith(SKIP):
            continue
        old, new = PAPER["dark" if svg.stem.endswith("-dark") else "light"]
        text = svg.read_text(encoding="utf-8")
        if old in text:
            svg.write_text(text.replace(old, new), encoding="utf-8")
