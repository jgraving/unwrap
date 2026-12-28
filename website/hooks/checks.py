"""The extra scripts of each example, listed at the end of its page.

``checks.yml`` names, for each example, the scripts that are not part of the
notebook: comparison models, sensitivity checks and supplementary figures. This
hook adds a "More scripts for this example" section to the Python and R pages
of that example, with a card for each script: a small drawing of the idea, the
question the script asks, what it found, and buttons for the script, its
results and its saved fits. The drawings are sketches, not results.
"""

import html
import math
import posixpath
from pathlib import Path

import yaml
from drawings import arrow, curve, dot, drawing, icon, line
from mkdocs.plugins import event_priority
from mkdocs.structure.toc import AnchorLink

_SOURCE = Path(__file__).with_name("checks.yml")
_REPO = "https://github.com/jgraving/unwrap"
_ID, _TITLE = "more-scripts", "More scripts for this example"
_CHECKS = {}


def on_config(config, **kwargs):
    # Re-read the file on every build so `mkdocs serve` picks up edits.
    _CHECKS.clear()
    _CHECKS.update(yaml.safe_load(_SOURCE.read_text(encoding="utf-8")))
    if hasattr(config, "watch") and str(_SOURCE) not in config.watch:
        config.watch.append(str(_SOURCE))
    return config


def _small_ring(x, y, radius, degrees):
    """A small ring with one dot for each direction, zero at the top."""
    dots = "".join(
        dot(x + radius * math.sin(math.radians(d)), y - radius * math.cos(math.radians(d)), r=1.3)
        for d in degrees
    )
    return f'<circle class="uw-art__ring" cx="{x}" cy="{y}" r="{radius}"/>{dots}'


def _function(f, cls="a"):
    """The curve of ``f`` from 0 to 1 on the axes of ``_AXES``."""
    return line([(8 + 50 * i / 30, 54 - 44 * f(i / 30)) for i in range(31)], cls)


def _wedge(start, end, radius):
    """A shaded sector of the ring at the center of the drawing."""
    (x1, y1), (x2, y2) = (
        (32 + radius * math.sin(math.radians(d)), 32 - radius * math.cos(math.radians(d)))
        for d in (start, end)
    )
    return (
        f'<path class="uw-art__band" d="M32 32 L{x1:.1f} {y1:.1f} '
        f'A{radius} {radius} 0 0 1 {x2:.1f} {y2:.1f}Z"/>'
    )


def _bell(sd, cls):
    return _function(lambda x: 0.95 * math.exp(-0.5 * ((x - 0.5) / sd) ** 2) * (0.1 / sd) ** 0.5, cls)


def _on_ring(degrees, radius=22, cls="obs"):
    return "".join(
        dot(32 + radius * math.sin(math.radians(d)), 32 - radius * math.cos(math.radians(d)), cls)
        for d in degrees
    )


def _held_out(degrees, radius):
    """An empty circle at the place of an individual on a ring."""
    x, y = 32 + radius * math.sin(math.radians(degrees)), 32 - radius * math.cos(math.radians(degrees))
    return f'<circle class="uw-art__line uw-art__line--b" cx="{x:.1f}" cy="{y:.1f}" r="3"/>'


def _compare():
    # One row per model: a score with its interval, the best one in amber.
    rows = [(12, 48, 6, "b"), (25, 38, 7, "a"), (38, 31, 7, "a"), (51, 20, 8, "a")]
    return "".join(
        line([(x - w, y), (x + w, y)], cls) + dot(x, y, cls, 2.6) for y, x, w, cls in rows
    )


def _neighbors():
    mates = [(20, 22), (46, 24), (42, 48)]
    others = [(9, 48), (58, 9), (59, 58), (8, 8)]
    return (
        "".join(line([(32, 36), mate], "axis") for mate in mates)
        + "".join(arrow(x - 2, y + 3, 35, 8, "a") for x, y in mates)
        + "".join(arrow(x - 2, y + 3, 50, 8, "ref") for x, y in others)
        + arrow(28.5, 41, 35, 12, "b")
    )


def _trace(slow):
    """A chain that wanders slowly, or one that mixes well."""
    points = []
    for i in range(46):
        wander = 8 * math.sin(i / 7) + 1.2 * math.sin(2.6 * i)
        mixed = 6 * math.sin(2.4 * i) * math.cos(1.1 * i + 0.4)
        points.append((8 + 50 * i / 45, 19 + wander if slow else 46 + mixed))
    return line(points, "b" if slow else "a")


_AXES = line([(6, 6), (6, 56), (60, 56)], "axis")
_LAKE = (
    '<path class="uw-art__band" d="M36 10 C48 4 60 12 58 24 C57 34 50 32 47 38 '
    'C43 45 34 40 35 30 C36 22 28 16 36 10Z"/>'
)

# The drawing of each kind of check, by the name used in checks.yml.
DRAWINGS = {
    # A few models scored against each other.
    "compare": drawing(_compare(), ring=False),
    # The individuals on a ring, with an empty circle for the one held out.
    "leave_out": drawing(
        _on_ring([-160, -125, -90, -55, -20, 15, 85, 120, 155], 22),
        _held_out(50, 22),
    ),
    # Softplus against the exponential.
    "link": drawing(
        _AXES,
        _function(lambda x: math.log1p(math.exp(8 * x - 2.5)) / 5.7),
        _function(lambda x: math.exp(4 * x - 4), "b"),
        ring=False,
    ),
    # A narrow, a medium and a wide prior.
    "prior": drawing(_AXES, _bell(0.1, "ref"), _bell(0.17, "a2"), _bell(0.28, "b"), ring=False),
    # A sector around the goal and the steps in and out of it.
    "sector": drawing(
        _wedge(-40, 40, 26), dot(32, 4, "b", 3),
        _on_ring([-70, -33, -18, -6, 8, 21, 36, 58, 110, 200], 15),
    ),
    # One ring for each individual.
    "individuals": drawing(
        _small_ring(17, 17, 10, [-20, 5, 25, 50]),
        _small_ring(47, 17, 10, [-70, -45, -30, 0]),
        _small_ring(17, 47, 10, [10, 60, 95, 160]),
        _small_ring(47, 47, 10, [-10, 0, 12, 30]),
        ring=False,
    ),
    # Different directions to the same lake.
    "area": drawing(
        _LAKE, arrow(12, 54, 22, 40, "ref"), arrow(12, 54, 39, 40, "b"),
        arrow(12, 54, 56, 40, "a"), dot(12, 54, r=2.4), ring=False,
    ),
    # The same curve twice.
    "same": drawing(
        curve([(1, 20, 4.0)]),
        curve([(1, 20, 4.0)], cls="b").replace("<polygon ", '<polygon stroke-dasharray="3 4" ', 1),
    ),
    # An individual and its three nearest neighbors.
    "neighbors": drawing(_neighbors(), ring=False),
    # How far a few headings spread.
    "spread": drawing(
        '<g transform="translate(0 16)">',
        _wedge(-40, 40, 30), *[arrow(32, 32, d, 38, "a") for d in (-40, -14, 16, 40)],
        "</g>",
        ring=False,
    ),
    # A straight line against a bent one.
    "shape": drawing(
        _AXES,
        *[dot(8 + 50 * x, 54 - 44 * y) for x, y in
          [(0.08, 0.2), (0.2, 0.17), (0.33, 0.42), (0.47, 0.4), (0.6, 0.62), (0.75, 0.6), (0.9, 0.86)]],
        _function(lambda x: 0.1 + 0.8 * x),
        _function(lambda x: 0.02 + 1.35 * x - 0.6 * x * x, "ref"),
        ring=False,
    ),
    # The step before, in amber, and the heading that follows it.
    "lag": drawing(
        arrow(6, 54, 62, 19, "ref"), arrow(23, 45, 42, 19, "b"), arrow(36, 31, 28, 24, "a"),
        ring=False,
    ),
    # Positions with a margin of error.
    "noise": drawing(
        *[f'<circle class="uw-art__band" cx="{x}" cy="{y}" r="8"/>' + dot(x, y, r=1.8)
          for x, y in [(12, 50), (24, 36), (39, 29), (52, 14)]],
        ring=False,
    ),
    # Headings that sharpen along a gradient.
    "gradient": drawing(
        curve([(1, 10, 0.8)], height=7, cls="a1"),
        curve([(1, 10, 2.5)], height=10, cls="a2"),
        curve([(1, 10, 8.0)]),
    ),
    # Individuals that agree more from left to right and top to bottom.
    "agreement": drawing(
        _small_ring(32, 15, 10, [0, 75, 140, 200, 290]),
        _small_ring(16, 47, 10, [-60, -25, 5, 40, 75]),
        _small_ring(48, 47, 10, [-20, -5, 8, 22]),
        ring=False,
    ),
    # Curves for single individuals and the one that averages over them.
    "integrate": drawing(
        *[curve([(1, d, 7.0)], height=11, cls="ref") for d in (-50, -15, 20, 55)],
        curve([(1, 2, 1.8)], height=15),
    ),
    # A chain that mixes slowly above one that mixes well.
    "trace": drawing(_trace(slow=True), _trace(slow=False), ring=False),
    # Two directions against the one between them.
    "two": drawing(curve([(1, 0, 4.0)], cls="ref"), curve([(1, -70, 6.0), (1, 70, 6.0)])),
}


def _button(href, icon_name, label, title):
    return (
        f'<a class="uw-btn" href="{html.escape(href)}" title="{html.escape(title)}">'
        f"{icon(icon_name)}<span>{html.escape(label)}</span></a>"
    )


def _file_button(path, icon_name, label):
    """A button for ``path`` (under ``notebooks/``) on GitHub."""
    kind = "tree" if path.endswith("/") else "blob"
    full = posixpath.normpath(posixpath.join("notebooks", path))
    return _button(f"{_REPO}/{kind}/main/{full}", icon_name, label, f"{full} on GitHub")


def _buttons(entry):
    script, results = entry["script"], entry.get("results", [])
    if script.endswith("/"):
        yield _file_button(script, "folder-outline", "Scripts")
    else:
        yield _file_button(script, "language-python", "Script")
    for path in results:
        # Several files are named after themselves: link_fits.csv is "Link fits".
        name = Path(path).stem.replace("_", " ").capitalize().replace("elpd", "ELPD") if len(results) > 1 else "Results"
        yield _file_button(path, "table", name)
    if entry.get("fits"):
        yield _button(entry["fits"], "database-outline", "Saved fits", "Saved model fits on GitHub")


def _card(entry):
    answer = f'<p class="uw-card__text">{html.escape(entry["answer"].strip())}</p>'
    if entry.get("short"):
        answer = (
            f'<p class="uw-card__finding">{html.escape(entry["short"].strip())}</p>'
            f'<details class="uw-checks__more"><summary>More detail</summary>{answer}</details>'
        )
    return (
        f'<article class="uw-card"><div class="uw-card__art">{DRAWINGS[entry["drawing"]]}</div>'
        f'<div class="uw-card__body"><h3 class="uw-card__title">{html.escape(entry["question"].strip())}</h3>'
        f'{answer}<div class="uw-btn-row">{"".join(_buttons(entry))}</div></div></article>'
    )


def _section(entries, is_r):
    language = " They are in Python, unless noted." if is_r else ""
    return (
        f'<section class="uw-checks"><h2 id="{_ID}">{_TITLE}'
        f'<a class="headerlink" href="#{_ID}" title="Permanent link">&para;</a></h2>'
        "<p>The notebook shows the main analysis. These scripts hold the comparison models, "
        f"checks and supplementary figures of the same study.{language}</p>"
        f'<div class="uw-cards">{"".join(map(_card, entries))}</div></section>'
    )


@event_priority(-40)  # after the hooks that rewrite the notebook's own cells
def on_page_content(page_html, page, **kwargs):
    uri = page.file.src_uri
    entries = _CHECKS.get(Path(uri).stem) if uri.endswith(".ipynb") else None
    if not entries:
        return page_html
    # Under the title, beside the notebook's own sections.
    items = page.toc.items
    (items[0].children if len(items) == 1 else items).append(AnchorLink(_TITLE, _ID, 2))
    return page_html + _section(entries, is_r=uri.startswith("notebooks_r/"))
