"""Shared style and output helpers for the documentation figures.

The foundations pages (angle, Bayesian and regression basics, priors and the
von Mises guide) are drawn with Matplotlib. Every figure is set in Arial,
with text converted to outlines so the SVG looks the same on systems that do
not have Arial installed. Each script writes an SVG for the site and a PNG
of the same figure for pull-request previews, and records the fonts used in
``docs/assets/docs-figures.json``.

Install Arial before running (see AGENTS.md). The helpers refuse to render
with any other typeface.
"""

from __future__ import annotations

import hashlib
import json
from contextlib import contextmanager
from io import StringIO
from pathlib import Path
from xml.sax.saxutils import escape

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.font_manager import FontProperties  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / "docs" / "assets"
PROVENANCE = ASSETS / "docs-figures.json"

# One palette for every foundations page. Each role keeps its colour across
# pages: teal for data and the model's heading distribution, rust for the
# likelihood or a comparison condition, violet for posteriors, grey for priors
# and reference lines.
INK = "#1d2b2a"
MUTED = "#55625f"
RULE = "#c3cfcc"
TEAL = "#0b6e67"
RUST = "#a4492a"
VIOLET = "#4e3f84"
PRIOR = "#7a8784"
SHADE_ALPHA = 0.16

FONT_FAMILY = "Arial"
HDI_PROB = 0.90


def arial_files():
    """Return the Arial font files Matplotlib resolves, without any fallback."""
    files = {}
    for weight, style in (("normal", "normal"), ("bold", "normal")):
        path = font_manager.findfont(
            FontProperties(family=FONT_FAMILY, weight=weight, style=style),
            fallback_to_default=False,
        )
        if "arial" not in Path(path).name.lower():
            raise RuntimeError(f"Arial did not resolve; Matplotlib found {path}")
        files[f"{weight}"] = path
    return files


def rc():
    return {
        "font.family": FONT_FAMILY,
        "font.size": 11,
        "svg.fonttype": "path",
        "svg.hashsalt": "unwrap-docs-foundations",
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": MUTED,
        "axes.linewidth": 0.8,
        "axes.titlesize": 12,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.axisbelow": True,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "xtick.labelcolor": INK,
        "ytick.labelcolor": INK,
        "legend.frameon": False,
        "legend.fontsize": 10,
        "lines.linewidth": 2,
        "lines.solid_capstyle": "round",
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "axes.unicode_minus": True,
        "mathtext.fontset": "custom",
        "mathtext.rm": FONT_FAMILY,
        "mathtext.it": f"{FONT_FAMILY}:italic",
        "mathtext.bf": f"{FONT_FAMILY}:bold",
        "mathtext.sf": FONT_FAMILY,
        "mathtext.cal": FONT_FAMILY,
        "mathtext.tt": FONT_FAMILY,
        "mathtext.fallback": None,
    }


@contextmanager
def figure_style(extra=None):
    arial_files()
    params = rc()
    params.update(extra or {})
    with plt.rc_context(params):
        yield


def deg(value, signed=False):
    """Format an angle in degrees with a true minus sign."""
    text = f"{value:+.0f}°" if signed else f"{value:.0f}°"
    return text.replace("-", "−")


def degree_ticks(ax, axis="x", ticks=(-180, -90, 0, 90, 180)):
    labels = [deg(t) for t in ticks]
    if axis == "x":
        ax.set_xticks(ticks, labels)
    else:
        ax.set_yticks(ticks, labels)


def save(fig, name, title, description):
    """Write ``name``.svg (accessible, outlined Arial) and ``name``.png."""
    svg = StringIO()
    fig.savefig(svg, format="svg", metadata={"Title": title, "Date": None})
    content = svg.getvalue().replace(
        "<svg ", '<svg role="img" aria-labelledby="title desc" ', 1,
    ).replace(
        "<title>", f'<desc id="desc">{escape(description)}</desc>\n <title id="title">', 1,
    )
    svg_path = ASSETS / f"{name}.svg"
    svg_path.write_text(
        "\n".join(line.rstrip() for line in content.splitlines()) + "\n", encoding="utf-8",
    )
    fig.savefig(ASSETS / f"{name}.png", dpi=150, metadata={"Software": None})
    plt.close(fig)
    _record(name, title)


def _sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _record(name, title):
    import inspect

    caller = Path(inspect.stack()[2].filename).resolve()
    record = json.loads(PROVENANCE.read_text()) if PROVENANCE.exists() else {"figures": {}}
    fonts = arial_files()
    record["font_family"] = FONT_FAMILY
    record["fonts"] = {
        weight: {"file": Path(path).name, "sha256": _sha256(path)}
        for weight, path in fonts.items()
    }
    record["svg_text"] = "outlined to paths"
    record["figures"][name] = {
        "title": title,
        "script": str(caller.relative_to(ROOT)),
        "files": [f"docs/assets/{name}.svg", f"docs/assets/{name}.png"],
    }
    record["figures"] = dict(sorted(record["figures"].items()))
    PROVENANCE.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n")
