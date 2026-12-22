"""Shared style, palette and polar helpers for the documentation figures.

The foundations pages (angle, Bayesian and regression basics, priors and the
von Mises guide) are drawn with Matplotlib in the same visual language as the
paper's study figures:

* Angular quantities are drawn on the circle whenever possible. Densities
  over a direction are **ring plots**: compass bearings (zero at the top,
  clockwise), with the density's zero at radius 1, not at the centre. Drawing
  outward from a ring avoids the fisheye distortion of a radial axis that
  starts at zero, where equal density differences near the centre cover
  much less area than near the rim.
* Observations sit on an outer rim. Intervals are 90% highest density
  intervals (HDIs), drawn as capped arcs just outside the curve.
* Everything is set in Arial, with text outlined to paths so SVGs render the
  same on systems without Arial. Each figure is written as SVG for the site
  and PNG for pull-request previews, and the fonts are recorded in
  ``docs/assets/docs-figures.json``.
* Every figure has a light and a dark version. The theme comes from the
  ``UNWRAP_DOCS_THEME`` environment variable (``light``, the default, or
  ``dark``); dark files get a ``-dark`` suffix and are drawn on the
  background of the site's dark (slate) scheme. Pages show the right one
  with Material's ``#only-light`` / ``#only-dark`` image fragments.
  ``website/diagrams/draw_docs_figures.py`` runs every script in both themes.

Install Arial before running (see AGENTS.md). The helpers refuse to render
with any other typeface.
"""

from __future__ import annotations

import hashlib
import inspect
import json
import os
from contextlib import contextmanager
from io import StringIO
from pathlib import Path
from xml.sax.saxutils import escape

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.font_manager import FontProperties  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
ASSETS = ROOT / "docs" / "assets"
PROVENANCE = ASSETS / "docs-figures.json"

# Palette, shared with the study figures (grey = light off, amber = light on).
# Each role keeps its colour on every page and in both themes; the dark theme
# lightens the colours that would vanish on a dark background.
THEME = os.environ.get("UNWRAP_DOCS_THEME", "light").lower()
if THEME not in ("light", "dark"):
    raise ValueError(f"UNWRAP_DOCS_THEME must be 'light' or 'dark', not {THEME!r}")
DARK = THEME == "dark"

if DARK:
    PAPER = "#121413"  # the site's dark surface, --uw-surface in docs/stylesheets/expressive.css
    INK = "#dcdfe5"
    MUTED = "#9aa0ab"
    RULE = "#4f5562"  # rims and guide circles
    FAINT = "#2d313b"  # cross hairs
    GREY = "#9e9e9e"  # priors, reference condition, population
    AMBER = "#f4a300"  # likelihood, cue on, new headings
    AMBER_TEXT = "#ffbf47"  # amber for text and thin marks
    BLUE = "#6f9de0"  # posteriors and fitted estimates
    DATA = "#d2d5db"  # observed headings
    FILL_ALPHA = 0.30
else:
    PAPER = "#ffffff"
    INK = "#222222"
    MUTED = "#6b6b6b"
    RULE = "#c8c8c8"  # rims and guide circles
    FAINT = "#ececec"  # cross hairs
    GREY = "#9e9e9e"  # priors, reference condition, population
    AMBER = "#f4a300"  # likelihood, cue on, new headings
    AMBER_TEXT = "#b77a00"  # amber for text and thin marks
    BLUE = "#2f64ad"  # posteriors and fitted estimates
    DATA = "#3a3a3a"  # observed headings
    FILL_ALPHA = 0.22

FONT_FAMILY = "Arial"
HDI_PROB = 0.90
THETA = np.linspace(-np.pi, np.pi, 1441)


# --------------------------------------------------------------------------
# Fonts and rcParams


def arial_files():
    """Return the Arial font files Matplotlib resolves, without any fallback."""
    files = {}
    for weight in ("normal", "bold"):
        path = font_manager.findfont(
            FontProperties(family=FONT_FAMILY, weight=weight), fallback_to_default=False,
        )
        if "arial" not in Path(path).name.lower():
            raise RuntimeError(f"Arial did not resolve; Matplotlib found {path}")
        files[weight] = path
    return files


def rc():
    return {
        "font.family": FONT_FAMILY,
        "font.size": 10,
        "svg.fonttype": "path",
        "svg.hashsalt": "unwrap-docs-foundations",
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": INK,
        "axes.linewidth": 0.6,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.titlepad": 8,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.axisbelow": True,
        "axes.unicode_minus": True,
        "xtick.color": INK,
        "ytick.color": INK,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "legend.frameon": False,
        "legend.fontsize": 9,
        "legend.handlelength": 1.6,
        "lines.linewidth": 2,
        "lines.solid_capstyle": "round",
        "axes.facecolor": PAPER,
        "figure.facecolor": PAPER,
        "savefig.facecolor": PAPER,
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


# --------------------------------------------------------------------------
# Small formatting helpers


def deg(value, signed=False):
    """Format an angle in degrees with a true minus sign."""
    text = f"{value:+.0f}°" if signed else f"{value:.0f}°"
    return text.replace("-", "−")


def wrap_deg(a):
    return (np.asarray(a) + 180) % 360 - 180


def degree_ticks(ax, axis="x", ticks=(-180, -90, 0, 90, 180)):
    labels = [deg(t) for t in ticks]
    (ax.set_xticks if axis == "x" else ax.set_yticks)(ticks, labels)


def hdi_grid(density, prob=HDI_PROB, theta=THETA):
    """Highest density arc of a unimodal circular density sampled on ``theta``.

    Returns (lower, upper) in degrees; ``upper`` may exceed 180 so that the
    arc always runs clockwise from lower to upper.
    """
    d = np.asarray(density)[:-1]  # THETA repeats its first point at the end
    grid = np.rad2deg(theta[:-1])
    step = np.deg2rad(grid[1] - grid[0])
    order = np.argsort(d)[::-1]
    mass = np.cumsum(d[order]) * step
    keep = np.zeros(d.size, bool)
    keep[order[: np.searchsorted(mass, prob) + 1]] = True
    shift = int(np.argmin(keep)) if keep[0] and keep[-1] else 0
    idx = np.flatnonzero(np.roll(keep, -shift))
    lo = grid[(idx[0] + shift) % d.size]
    hi = grid[(idx[-1] + shift) % d.size]
    return lo, lo + (hi - lo) % 360


# --------------------------------------------------------------------------
# Polar ring plots

BASE = 1.0  # radius of the density's zero line


def ring_axes(fig, spec, *, rim=2.0, labels=("0°", "90°", "180°", "−90°"), label_size=9,
              cross=True):
    """Compass polar axes: zero at the top, clockwise, no default grid.

    The density baseline is the ring at radius 1; ``rim`` is the radius of
    the outer circle on which observations sit.
    """
    ax = fig.add_subplot(spec, projection="polar")
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.grid(False)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines["polar"].set_visible(False)
    ax.set_ylim(0, rim * 1.16)
    t = np.linspace(0, 2 * np.pi, 361)
    if cross:
        for a in (0, np.pi / 2, np.pi, 3 * np.pi / 2):
            ax.plot([a, a], [BASE, rim], color=FAINT, lw=0.8, zorder=0)
    ax.plot(t, np.full_like(t, rim), color=RULE, lw=0.9, zorder=1)
    ax.plot(t, np.full_like(t, BASE), color=RULE, lw=0.8, zorder=1)
    if labels:
        for a, text in zip((0, 90, 180, 270), labels):
            ax.text(np.deg2rad(a), rim * 1.14, text, ha="center", va="center",
                    size=label_size, color=MUTED)
    ax._rim = rim
    return ax


def ring_curve(ax, density, color, *, scale=1.0, fill=True, lw=1.8, ls="-", label=None,
               theta=THETA, zorder=3, alpha=FILL_ALPHA):
    """Draw ``density`` outward from the base ring: r = 1 + scale * density."""
    r = BASE + scale * np.asarray(density)
    if fill:
        ax.fill_between(theta, BASE, r, color=color, alpha=alpha, lw=0, zorder=zorder - 1)
    ax.plot(theta, r, color=color, lw=lw, ls=ls, label=label, zorder=zorder)
    return r


def rim_points(ax, angles_deg, color=DATA, *, r=None, s=30, **kw):
    r = ax._rim if r is None else r
    a = np.deg2rad(np.asarray(angles_deg, dtype=float))
    kw.setdefault("edgecolor", PAPER)
    kw.setdefault("linewidths", 0.6)
    ax.scatter(a, np.full(a.size, r), s=s, color=color, zorder=6, clip_on=False, **kw)


def hdi_arc(ax, lo_deg, hi_deg, r, color, *, lw=1.4, cap=0.06):
    """Capped arc from lo to hi (clockwise) at radius r, as in the study figures."""
    span = (hi_deg - lo_deg) % 360 or 360
    t = np.deg2rad(lo_deg + np.linspace(0, span, 200))
    ax.plot(t, np.full_like(t, r), color=color, lw=lw, solid_capstyle="butt", zorder=7)
    for end in (lo_deg, lo_deg + span):
        e = np.deg2rad(end)
        ax.plot([e, e], [r - cap, r + cap], color=color, lw=lw, zorder=7,
                solid_capstyle="butt")


def radial_tick(ax, angle_deg, r0, r1, color, *, lw=1.4, ls="-", zorder=5):
    a = np.deg2rad(angle_deg)
    ax.plot([a, a], [r0, r1], color=color, lw=lw, ls=ls, zorder=zorder,
            solid_capstyle="butt")


def ring_legend(fig, handles, *, ncol=None, y=0.0):
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, y),
               ncol=ncol or len(handles), handlelength=1.6, columnspacing=1.6)


# --------------------------------------------------------------------------
# Output


def file_stem(name):
    """``name`` for the light theme, ``name-dark`` for the dark theme."""
    return f"{name}-dark" if DARK else name


def save(fig, name, title, description, *, phone=False):
    """Write ``name``.svg (accessible, outlined Arial) and ``name``.png.

    In the dark theme the files are ``name-dark``.svg and ``name-dark``.png.
    ``phone`` writes the narrow version of a figure that is one wide panel, as
    ``name-phone``.svg or ``name-dark-phone``.svg (see ``phone_layouts.py``).
    """
    stem = file_stem(name) + ("-phone" if phone else "")
    svg = StringIO()
    fig.savefig(svg, format="svg", metadata={"Title": title, "Date": None})
    content = svg.getvalue().replace(
        "<svg ", '<svg role="img" aria-labelledby="title desc" ', 1,
    ).replace(
        "<title>", f'<desc id="desc">{escape(description)}</desc>\n <title id="title">', 1,
    )
    (ASSETS / f"{stem}.svg").write_text(
        "\n".join(line.rstrip() for line in content.splitlines()) + "\n", encoding="utf-8",
    )
    fig.savefig(ASSETS / f"{stem}.png", dpi=150, metadata={"Software": None})
    plt.close(fig)
    _record(name, title)


def _sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _record(name, title):
    caller = Path(inspect.stack()[2].filename).resolve()
    record = json.loads(PROVENANCE.read_text()) if PROVENANCE.exists() else {"figures": {}}
    record["font_family"] = FONT_FAMILY
    record["fonts"] = {
        weight: {"file": Path(path).name, "sha256": _sha256(path)}
        for weight, path in arial_files().items()
    }
    record["svg_text"] = "outlined to paths"
    record["figures"][name] = {
        "title": title,
        "script": str(caller.relative_to(ROOT)),
        "files": [
            f"docs/assets/{stem}.{ext}"
            for stem in (name, f"{name}-dark", f"{name}-phone", f"{name}-dark-phone")
            for ext in ("svg", "png")
            if (ASSETS / f"{stem}.{ext}").exists()
        ],
    }
    record["figures"] = {  # drop figures whose files were removed
        k: v for k, v in sorted(record["figures"].items()) if (ASSETS / f"{k}.svg").exists()
    }
    PROVENANCE.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n")
