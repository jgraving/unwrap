"""Paper figures of the locust marching study, one CLI::

    python notebooks/locust_marching/figures.py [composite] [--download] ...
    python notebooks/locust_marching/figures.py supplements --output-dir DIR ...

``composite`` (the default) rebuilds the publication figure without
sampling (see FIGURE.md in this folder for provenance, the corrected
predictor coordinates and source-image extraction); ``supplements`` draws
the seven supplementary figures (see the section of that name below). Both
read pinned inputs and never refit.

The composite needs only NumPy, SciPy, matplotlib, xarray and unwrap (no
Bambi): the supplements import the notebook's ``plots`` and ``posthoc``
inside :func:`main_supplements`, so the figure's CI job can import this
module without the notebook dependencies.
"""
from __future__ import annotations

import argparse
from copy import deepcopy
import hashlib
import importlib.metadata
import io
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import time
import xml.etree.ElementTree as ET

# Supplements: cap joblib's "all cores" (n_jobs=-1 in the posthoc helpers) to
# keep peak memory bounded (results do not depend on the worker count:
# per-task seeds), and return freed Arrow buffers to the OS while reading the
# raw parts.
os.environ.setdefault("LOKY_MAX_CPU_COUNT", "4")
os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("ARROW_DEFAULT_MEMORY_POOL", "system")


import matplotlib as mpl

# Headless rendering for the command line; in a notebook kernel (which
# imports this module for the paper panels) keep the inline backend.
if "ipykernel" not in sys.modules:
    mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.offsetbox import AnnotationBbox, HPacker, TextArea
from matplotlib.patches import ConnectionPatch, FancyArrowPatch, PathPatch
from matplotlib.path import Path as MplPath
from matplotlib.textpath import TextPath, TextToPath
from matplotlib.transforms import Affine2D
import numpy as np
import xarray as xr

from unwrap import pinned
from unwrap.pinned import sha256
from unwrap.bessel import log_i0
from unwrap.circular import circular_mean, vonmises_logpdf
from unwrap.link.numpy import circular_modulo, softplus
from unwrap.plots import resolve_fonts


# ---------------------------------------------------------------------------
# Posterior summaries (formerly locust_density_reference.py)
#
# Posterior summaries behind the locust density/order publication figure.
#
# The reference curves (panels e-h), the coefficient table and the
# predictive-density rings are computed here from the stored posterior of
# ``locust_density_hier`` (the notebook's ``t_density * t_order`` model). Both
# ``locust_marching.ipynb`` and the composite below call these
# functions, so the figure and the notebook report the same numbers.
#
# Only NumPy, SciPy and unwrap are needed (no Bambi), so the figure script and
# its CI job can import this module without the notebook dependencies.
# ---------------------------------------------------------------------------

ORDER_LEVELS = np.array([0, .2, .4, .6, .8, 1.])
DENSITY_LEVELS = np.array([1, 4, 8, 16, 32, 64.])
TERMS = ("Intercept", "t_density", "t_order", "t_density:t_order")


def hdi(samples, probability):
    """Shortest contiguous interval, matching the notebook's ArviZ convention."""
    values = np.sort(np.asarray(samples), axis=0)
    count = int(np.floor(probability * len(values)))
    widths = values[count:] - values[:len(values) - count]
    indices = np.argmin(widths, axis=0)
    return np.take_along_axis(values, indices[None], axis=0)[0], np.take_along_axis(values, (indices + count)[None], axis=0)[0]


def reference_parameters(post, order, density):
    """Stored Bambi intercepts have already been uncentred after sampling.

    Use the original scaled predictors and their product. In particular, do
    not subtract training means again or multiply centred marginal columns.
    The concentration random intercept is zero for these reference curves.
    """
    order, density = np.broadcast_arrays(np.asarray(order, float), np.asarray(density, float))
    if (not np.isfinite(order).all() or not np.isfinite(density).all()
            or np.any((order < 0) | (order > 1) | (density < 1) | (density > 64))):
        raise ValueError("Prediction requested outside the fitted stimulus range")
    o, d = 2 * order.ravel() - 1, np.log2(density.ravel()) / 3 - 1
    design = np.stack([np.ones_like(o), d, o, d * o])
    eta = []
    for prefix in ("", "kappa_"):
        coefs = np.stack([post[prefix + term].transpose("chain", "draw").values.ravel() for term in TERMS])
        if not np.isfinite(coefs).all():
            raise ValueError("Non-finite posterior coefficients")
        eta.append(coefs.T @ design)
    return circular_modulo(eta[0]), softplus(eta[1])


def reference_summary(post, order, density):
    mu, kappa = reference_parameters(post, order, density)
    logp = vonmises_logpdf(0.0, mu, kappa)  # stable log density at zero
    low, high = hdi(logp, .90)
    return {"mean": np.exp(logp.mean(axis=0)), "low": np.exp(low), "high": np.exp(high)}


#: Panel h rings: von Mises posterior predictive PDFs at three conditions
#: along the top curve of each panel, (order, density).
RINGS = {"over_order": ((0., 64.), (.5, 64.), (1., 64.)),
         "over_density": ((1., 1.), (1., 8.), (1., 64.))}
RING_THETA = np.linspace(-np.pi, np.pi, 361)


def ring_pdf(post, order, density):
    """exp(mean log f(theta)) over draws with the concentration offset at
    zero: the same geometric summary as panel h, so f(0) on the ring is the
    plotted curve value."""
    mu, kappa = reference_parameters(post, order, density)
    mu, kappa = mu.ravel()[:, None], kappa.ravel()[:, None]
    logp = vonmises_logpdf(RING_THETA[None], mu, kappa)
    low, high = hdi(logp, .90)
    return {"order": order, "density": density, "mean": np.exp(logp.mean(axis=0)),
            "low": np.exp(low), "high": np.exp(high)}


def statistics(post):
    order_grid = np.linspace(0, 1, 101)
    density_grid = np.geomspace(1, 64, 101)
    coefficients = []
    for term in TERMS:
        row = []
        for prefix in ("", "kappa_"):
            values = post[prefix + term].values.ravel()
            if term == "Intercept" and prefix == "":
                mean = float(circular_mean(values))
                lo, hi = hdi(circular_modulo(values - mean), .90)
                lo, hi = lo + mean, hi + mean
            else:
                mean = float(values.mean())
                lo, hi = hdi(values, .90)
            row.append([mean, float(lo), float(hi)])
        coefficients.append(row)
    return {"order_grid": order_grid, "density_grid": density_grid,
            "over_order": [reference_summary(post, order_grid, d) for d in DENSITY_LEVELS],
            "over_density": [reference_summary(post, o, density_grid) for o in ORDER_LEVELS],
            "coefficients": np.asarray(coefficients),
            "rings": {k: [ring_pdf(post, o, d) for o, d in v] for k, v in RINGS.items()}}


# ---------------------------------------------------------------------------
# Composite figure (formerly locust_density_figure.py)
# ---------------------------------------------------------------------------

ROOT = Path(__file__).resolve().parents[2]
NB = ROOT / "notebooks"
if str(NB) not in sys.path:
    sys.path.insert(0, str(NB))
ASSETS = NB / "assets/locust_density_order"
DATA_REVISION = "32388a4fa045701b67115cdfa6e4fb2dfca3da42"
INPUT_HASHES = {
    "fit_cache/locust_density_hier.nc": "2929e5a26be90fcd2ff25d9d4d78ec4a28b27ab8213d60a291609daf58efeab6",
    "fit_cache/locust_density_hier.meta.json": "e262db02063dca72bad1132b03d79178e055dc0d0d4ca2954d69be91beacc94e",
}
#: The final own-direction fit (panels h and i).
OWN_DIRECTION_FIT = "fit_cache/locust_density_own_direction_t_densityxt_order.nc"
INK, MUTED = "#262626", "#686868"
MU_COLOR, KAPPA_COLOR = "#8c564b", "#2ca02c"
SVG = "http://www.w3.org/2000/svg"
CAPTION = (
    "Order and density of a virtual swarm shape locust directional responses. "
    "(a) Real locust. (b) Original front, lateral, and rear renderings of the "
    "virtual locust. (c) Panoramic VR arena and spherical treadmill, with the "
    "projection screen raised. (d) Real (left) and virtual (right) swarms; the "
    "arrow indicates the virtual march direction. (e) Seeded illustrations of "
    "density (top) and motion order (bottom); these are stimulus schematics, "
    "not recorded trajectories. Panels f-j come from a model in which each of "
    "the 444 individuals has its own mean direction. Red marks density and "
    "purple order throughout. "
    "(f) Model selection by PSIS leave-one-individual-out: ELPD difference of "
    "each model from the best one, with bars of ±1 standard error. "
    "Purple circles are models with order and gray squares models without it. "
    "(g) Difference in held-out ELPD for each individual, ranked: the Order "
    "model against the Intercept-only model (top), and the Density × Order "
    "model against the Order model (bottom). Individuals in color are predicted "
    "better by the first model, those in gray by the second. "
    "(h) Between individuals: posterior predictive density, at the march "
    "direction, of the individuals' mean directions, against order (top, one "
    "curve per density) and density (bottom, one curve per order). "
    "(i) Within individuals: the same for the headings of an individual whose "
    "own mean direction is the population's, with its concentration offset at "
    "zero. (j) Population: the same for one heading of a new individual, with "
    "its direction and concentration offset integrated out, which combines "
    "(h) and (i). Curves are posterior means with 90% highest-density intervals; "
    "dashed lines mark the uniform density 1/(2π). Rings show the whole "
    "predictive density at three points of the darkest curve, with the march "
    "direction to the right. "
    "One locust (number 261) has a tail effective sample size below 400 for "
    "its concentration offset (299) and its direction (364) in the Density × "
    "Order fit; everything else passes. "
    "Photos and stimulus renderings are extracted from the manuscript figure; "
    "photo credit: Centre for the Advanced Study of Collective Behaviour "
    "(manuscript states used with permission)."
)


def prepare_inputs(root, *, download=False):
    """Check (and with ``download`` fetch) the pinned unwrap-data inputs.
    """
    return pinned.fetch(root, INPUT_HASHES, DATA_REVISION, download=download)


#: Density is red and order purple in every panel (the hues of the stimulus
#: levels in e). Models that include order are purple, the others grey.
DENSITY_COLOR, ORDER_COLOR = "#a50f15", "#54278f"
WITHOUT_COLOR = "#7f7f7f"
ORDER_INCLUDED_COLOR, ORDER_EXCLUDED_COLOR = ORDER_COLOR, WITHOUT_COLOR


# Native superscript metrics measured in the original manuscript PDF:
# 7 1/3-point exponent on 11-point type, raised 2.626465 points.
SUPERSCRIPT_SCALE = 2/3
SUPERSCRIPT_RISE = 2.626465/11


def compact_unit_path(label, unit, exponent, *, fontsize=9, family="Arial", prop=None):
    """Ordinary sans-serif parentheses with the manuscript's compact exponent."""
    prop = prop.copy() if prop is not None else font_manager.FontProperties(family=family)
    writer = TextToPath()

    def part(text, size):
        font = prop.copy()
        font.set_size(size)
        path = TextPath((0, 0), text, size=size, prop=font, usetex=False)
        advance = writer.get_text_width_height_descent(text, font, ismath=False)[0]
        return path, advance

    prefix, width = part((label + " " if label else "") + "(" + unit, fontsize)
    power, power_width = part(str(exponent), fontsize * SUPERSCRIPT_SCALE)
    closing, closing_width = part(")", fontsize)
    path = MplPath.make_compound_path(
        prefix,
        power.transformed(Affine2D().translate(width, fontsize * SUPERSCRIPT_RISE)),
        closing.transformed(Affine2D().translate(width + power_width, 0)),
    )
    return path, width + power_width + closing_width


def add_compact_unit_label(fig, x, y, label, unit, exponent, *,
                           fontsize=9, family="Arial", rotation=0, prop=None, gid=None):
    """Place a vector label in page points, centred along its baseline."""
    path, advance = compact_unit_path(label, unit, exponent, fontsize=fontsize,
                                     family=family, prop=prop)
    transform = (Affine2D().translate(-advance/2, 0).rotate_deg(rotation)
                 .translate(x, y)
                 .scale(1/(fig.get_figwidth()*72), 1/(fig.get_figheight()*72))
                 + fig.transFigure)
    patch = PathPatch(path, transform=transform, facecolor=INK, edgecolor="none",
                      gid=gid or f"{label.lower().replace(' ', '-')}-label")
    fig.patches.append(patch)
    return patch


def source_files():
    """The code and asset files whose hashes go into the figure provenance."""
    sources = [Path(__file__), Path(__file__).with_name("figure_assets.py"),
               ROOT / "unwrap/link/numpy.py", ROOT / "unwrap/circular.py",
               ROOT / "unwrap/bessel.py", *sorted(ASSETS.iterdir())]
    return [path for path in sources if path.is_file()]


def restore_pdf_source_images(path, creation_date=None):
    """Keep the checked-in high-resolution JPEG streams in the exported PDF.

    CairoSVG preserves the pixel dimensions but decodes/re-encodes the source
    images into Flate DeviceRGB. The stored JPEGs are the high-resolution
    rasters from the author's Keynote export (see images.json); copy those
    image objects back without changing any placement, crop, scale bar or
    drawing command.

    ``creation_date`` (a PDF date string such as ``"D:20261210165701Z"``)
    replaces the export time that cairo writes, so a refresh of unchanged
    artwork gives a byte-identical PDF.
    """
    import fitz
    manifest = json.loads((ASSETS / "images.json").read_text())
    document = fitz.open(path)
    geometry = document[0].get_image_info()
    targets = {(item[2], item[3]): item[0]
               for item in document[0].get_images(full=True)
               if item[2] > 24}
    temporary_page = len(document)
    scratch = fitz.open()
    scratch.new_page(width=PAGE_WIDTH, height=PAGE_HEIGHT)
    for name, item in manifest["images"].items():
        scratch[0].insert_image(fitz.Rect(0, 0, item["width"], item["height"]),
                                filename=str(ASSETS / name))
    document.insert_pdf(scratch)
    scratch.close()
    sources = {(item[2], item[3]): item[0]
               for item in document[temporary_page].get_images(full=True)
               if item[2] > 24}
    if targets.keys() != sources.keys() or len(targets) != 7:
        raise ValueError("Source photo inventory changed; review image replacements")
    for dimensions, target in targets.items():
        document.xref_copy(sources[dimensions], target)
        document.xref_set_key(target, "Interpolate", "true")
    document.delete_page(temporary_page)
    if [item["bbox"] for item in geometry] != [item["bbox"] for item in document[0].get_image_info()]:
        raise ValueError("Photo placement changed during PDF export")
    if creation_date is not None:
        info = document.xref_get_key(-1, "Info")[1].split()[0]
        document.xref_set_key(int(info), "CreationDate", f"({creation_date})")
    data = document.tobytes(garbage=4, deflate=True)
    document.close()
    Path(path).write_bytes(data)


def style_axis(ax):
    for side, spine in ax.spines.items():
        spine.set_visible(side in ("left", "bottom"))
        spine.set_linewidth(.65)
        spine.set_color(INK)
    ax.tick_params(length=3, width=.65, pad=3, colors=INK, labelsize=9)
    ax.grid(False)


def individual_sd_rows(selection, individual_sd=None):
    """Panel g rows in panel f's order: one per model of ``selection``."""
    if individual_sd is None:
        individual_sd = json.loads((ASSETS / "individual_sd.json").read_text())
    rows = {row["name"]: row for row in individual_sd["models"]}
    names = [model["name"] for model in selection["models"]]
    if sorted(names) != sorted(rows):
        raise ValueError("Panel g and panel f list different models")
    for name in names:
        row = rows[name]
        if not (0 < row["low"] <= row["mean"] <= row["high"]):
            raise ValueError(f"Invalid between-individual SD summary: {name}")
    return [rows[name] for name in names]


def round_ticks(lo, hi, steps=(10, 20, 25, 50, 100, 200, 250, 500), max_ticks=3):
    """Round tick positions inside ``[lo, hi]``: the smallest step whose
    multiples there number two to ``max_ticks``, or every other one of an
    odd count that overshoots (keeps both end labels, evenly spread)."""
    for step in steps:
        ticks = np.arange(np.ceil(lo / step), np.floor(hi / step) + 1) * step
        if 2 <= len(ticks) <= max_ticks:
            return ticks.tolist()
        if len(ticks) % 2 and (len(ticks) + 1) // 2 <= max_ticks:
            return ticks[::2].tolist()
    return [lo, hi]


#: The page of the paper figure, in points.
PAGE_WIDTH, PAGE_HEIGHT = 750, 742
#: The page of the original manuscript artwork (panels a-e).
SOURCE_WIDTH, SOURCE_HEIGHT = 750, 525
PHOTO_TOP, PHOTO_HEIGHT = 8.0, 111.0
STIMULUS_LEFT, STIMULUS_STEP, STIMULUS_SIZE = 77.0, 45.0, 39.25
DENSITY_TOP, ORDER_TOP = 191.0, 257.0


def artwork_placements():
    """Where each piece of the original artwork goes: ``(panel, source box,
    x, y, scale)``, with boxes ``(x0, y0, x1, y1)`` on the original page and
    ``x, y`` the piece's top left corner on this page. Every piece is moved
    and scaled as a whole, so the scale bar stays true to its photograph."""
    pieces = []
    x = 19.0
    for panel, box in (("a", (19.4, 5.2, 215.3, 178.5)), ("b", (228.6, 5.0, 353.0, 178.2)),
                       ("c", (366.1, 4.7, 732.9, 177.9))):
        scale = PHOTO_HEIGHT / (box[3] - box[1])
        pieces.append((panel, box, x, PHOTO_TOP, scale))
        x += (box[2] - box[0]) * scale + 8
    for panel, top, x in (("d-real", 220.4, 501.0), ("d-virtual", 358.6, 623.0)):
        box = (51.0, top, 171.4, top + 120.1)
        pieces.append((panel, box, x, PHOTO_TOP, PHOTO_HEIGHT / 120.1))
    # The original stacks the levels from high (top) to low; here they run
    # from low to high, left to right.
    for panel, left, top in (("e-density", 224.3877, DENSITY_TOP), ("e-order", 274.6666, ORDER_TOP)):
        for level in range(6):
            y0 = 228.6369 + 47.1 * (5 - level)
            box = (left - .6, y0 - .6, left + STIMULUS_SIZE + .6, y0 + STIMULUS_SIZE + .6)
            pieces.append((f"{panel}-{level}", box, STIMULUS_LEFT + level * STIMULUS_STEP - .6,
                           top - .6, 1.0))
    return pieces


def axes_at(fig, x, y, w, h):
    """An axes at ``(x, y, w, h)`` page points, from the page's top left."""
    width, height = PAGE_WIDTH, PAGE_HEIGHT
    return fig.add_axes([x/width, (height-y-h)/height, w/width, h/height])


def page_style(family="Arial"):
    """The page's rcParams (type, mathtext, SVG output)."""
    return {"font.family": family, "font.size": 9,
            "text.color": INK, "axes.labelcolor": INK,
            "mathtext.fontset": "custom", "mathtext.rm": family,
            "mathtext.it": family + ":italic", "mathtext.bf": family + ":bold",
            "mathtext.cal": family, "svg.fonttype": "path",
            "svg.hashsalt": "unwrap-locust-density-polish-v1"}


def new_page():
    """A blank page of the paper figure."""
    fig = plt.figure(figsize=(PAGE_WIDTH/72, PAGE_HEIGHT/72))
    fig.patch.set_visible(False)
    return fig


def page_text(fig, x, y, text, **kwargs):
    """Text at ``(x, y)`` page points from the page's top left."""
    return fig.text(x / PAGE_WIDTH, 1 - y / PAGE_HEIGHT, text, **kwargs)


def panel_letter(fig, x, y, letter, **kwargs):
    """A panel letter whose top left corner is at ``(x, y)`` page points."""
    page_text(fig, x, y, f"{letter}.", va="top", fontsize=16, weight="bold", **kwargs)


def march_arrow(fig, x0, x1, y):
    """An arrow in the marching direction (rightwards), in page points."""
    fig.add_artist(FancyArrowPatch((x0 / PAGE_WIDTH, 1 - y / PAGE_HEIGHT),
                                   (x1 / PAGE_WIDTH, 1 - y / PAGE_HEIGHT),
                                   transform=fig.transFigure, arrowstyle="-|>", color=INK,
                                   lw=1.2, mutation_scale=9, shrinkA=0, shrinkB=0))


def draw_artwork_labels(fig, *, family="Arial"):
    """The lettering of panels a-e around the placed original artwork."""
    pieces = {panel: (x, y, (box[2] - box[0]) * scale)
              for panel, box, x, y, scale in artwork_placements()}
    for panel, label in (("a", "Real locust"), ("b", "Virtual locust"), ("c", "Virtual reality arena"),
                         ("d-real", "Real swarm"), ("d-virtual", "Virtual swarm")):
        x, y, width = pieces[panel]
        page_text(fig, x + width / 2, PHOTO_TOP + PHOTO_HEIGHT + 5, label, ha="center", va="top")
        if panel in "abc":
            panel_letter(fig, x + 7, y + 5, panel, color="white" if panel == "c" else INK)
    panel_letter(fig, 480, PHOTO_TOP + 1, "d")
    page_text(fig, 611, 146, "Marching direction", ha="right", va="center")
    march_arrow(fig, 618, 662, 146)

    panel_letter(fig, 19, 159, "e")
    page_text(fig, STIMULUS_LEFT + 2.5 * STIMULUS_STEP + STIMULUS_SIZE / 2, 162, "Virtual swarm stimuli",
              ha="center", va="top", fontsize=11, weight="bold")
    add_compact_unit_label(fig, 45, PAGE_HEIGHT - (DENSITY_TOP + STIMULUS_SIZE / 2 + 3),
                           "Density", "m", -2, family=family)
    page_text(fig, 45, ORDER_TOP + STIMULUS_SIZE / 2 - 4, "Order", ha="center", va="center")
    march_arrow(fig, 32, 59, ORDER_TOP + STIMULUS_SIZE / 2 + 8)
    for level, (density, order) in enumerate(zip(DENSITY_LEVELS, ORDER_LEVELS, strict=True)):
        x = STIMULUS_LEFT + level * STIMULUS_STEP + STIMULUS_SIZE / 2
        page_text(fig, x, DENSITY_TOP + STIMULUS_SIZE + 4, f"{density:g}", ha="center", va="top")
        page_text(fig, x, ORDER_TOP + STIMULUS_SIZE + 4, f"{order:.1f}", ha="center", va="top")


def draw_selection_titles(fig, *, second="Individual-level prediction", key_x=483.0):
    """The letters and titles of panels f and g, and the key of f's symbols
    centred at ``key_x``."""
    panel_letter(fig, 352, 159, "f")
    panel_letter(fig, 558, 159, "g")
    for text, x in (("Model selection", 482.0), (second, 658.0)):
        page_text(fig, x, 162, text, ha="center", va="top", fontsize=11, weight="bold")
    key = [Line2D([], [], color=color, marker=marker, ms=5.7, lw=1.1, label=label)
           for color, marker, label in ((ORDER_INCLUDED_COLOR, "o", "Order included"),
                                        (ORDER_EXCLUDED_COLOR, "s", "Order excluded"))]
    fig.legend(handles=key, frameon=False, ncols=2, loc="center", fontsize=9,
               bbox_to_anchor=(key_x / PAGE_WIDTH, 1 - 335 / PAGE_HEIGHT),
               handlelength=1.8, handletextpad=.5, columnspacing=1.6, borderaxespad=0)


def draw_summary_title(fig):
    """The letter and title of panel h."""
    panel_letter(fig, 19, 347, "h")
    page_text(fig, 262, 350, "Population-level summary", ha="center", va="top",
              fontsize=11, weight="bold")


def draw_model_name(ax, y, name):
    """A model's name left of row ``y``, each predictor in its own colour."""
    words = [TextArea(word, textprops={"size": 9, "color": {
        "Density": DENSITY_COLOR, "Order": ORDER_COLOR}.get(word, INK)}) for word in name.split()]
    ax.add_artist(AnnotationBbox(
        HPacker(children=words, pad=0, sep=2.5, align="baseline"), (0, y),
        xycoords=ax.get_yaxis_transform(), xybox=(-6, 0), boxcoords="offset points",
        box_alignment=(1, .5), frameon=False, pad=0, annotation_clip=False))


def draw_selection_panel(fig, selection):
    """Panel f on the page: each candidate model's leave-one-individual-out
    ELPD difference from the best model with its standard error. Purple
    circles are models with order, grey squares models without it."""
    ax = axes_at(fig, 422.0, 182.0, 122.0, 112.0)
    style_axis(ax)
    rows = selection["models"]
    for y, row in enumerate(rows[::-1]):
        color = ORDER_INCLUDED_COLOR if row["has_order"] else ORDER_EXCLUDED_COLOR
        ax.errorbar(row["delta"], y, xerr=row["se"], color=color,
                    fmt="o" if row["has_order"] else "s", ms=5.7,
                    capsize=3, elinewidth=1.1, capthick=1)
    ax.axvline(0, lw=.8, color=MUTED, ls=(0, (4, 3)))
    ax.set_yticks(range(5), [""] * 5)
    for y, row in enumerate(rows[::-1]):
        draw_model_name(ax, y, row["name"])
    ax.set_ylim(-.5, 4.5)
    # Fit the ELPD axis to the plotted whiskers (5% of their span past
    # each end, never short of 0) so a refit cannot clip a model's bar.
    lo = min(r["delta"] - r["se"] for r in rows)
    hi = max(max(r["delta"] + r["se"] for r in rows), 0.0)
    pad = .05 * (hi - lo)
    ax.set_xlim(lo - pad, hi + pad)
    ax.set_xticks(round_ticks(lo - pad, hi + pad))
    ax.set_xlabel("ELPD difference", labelpad=6)


def draw_variation_panel(fig, spread):
    """The between-individual SD of the concentration intercepts under each
    model (posterior mean and 90% HDI), beside panel f with its rows, symbols
    and colours. ``spread`` is :func:`individual_sd_rows`. It is shown in the
    notebook and is not part of the paper figure. Each individual saw one
    treatment: a model without order has to treat the effect of order as
    variation between individuals."""
    ax = axes_at(fig, 566.0, 182.0, 170.0, 112.0)
    style_axis(ax)
    ax.spines["left"].set_visible(False)
    for y, row in enumerate(spread[::-1]):
        color = ORDER_INCLUDED_COLOR if row["has_order"] else ORDER_EXCLUDED_COLOR
        ax.errorbar(row["mean"], y, xerr=[[row["mean"] - row["low"]], [row["high"] - row["mean"]]],
                    color=color, fmt="o" if row["has_order"] else "s", ms=5.7,
                    capsize=3, elinewidth=1.1, capthick=1)
    ax.set_ylim(-.5, 4.5); ax.set_yticks([])
    lo, hi = min(r["low"] for r in spread), max(r["high"] for r in spread)
    pad = .08 * (hi - lo)
    ax.set_xlim(lo - pad, hi + pad)
    ticks = round_ticks(lo - pad, hi + pad, steps=(.05, .1, .2, .25, .5, 1, 2))
    ax.set_xticks(ticks, [f"{round(t, 2):g}" for t in ticks])
    ax.set_xlabel("Between-individual SD", labelpad=6)


def draw_summary_panels(fig, stats, *, family="Arial"):
    """Panel h on the page: the population predictive density in the
    marching direction against order (one curve per density) and against
    density (one curve per order), posterior means with 90% HDI bands, with
    the predictive heading density drawn as a ring above each axis.
    ``stats`` is :func:`statistics`."""
    width, height = PAGE_WIDTH, PAGE_HEIGHT
    H_WIDTH, H_TOP, H_HEIGHT = 142.0, 418.0, 106.0
    for key, grid, x, levels, cmap, xlabel in (
        ("over_order", "order_grid", 62.0, DENSITY_LEVELS, plt.cm.Reds, "Order"),
        ("over_density", "density_grid", 304.0, ORDER_LEVELS, plt.cm.Purples, "Density"),
    ):
        # Axes start lower to leave a row for the ring PDFs above them.
        ax = axes_at(fig, x, H_TOP, H_WIDTH, H_HEIGHT)
        style_axis(ax)
        handles = []
        for i in range(len(levels)-1, -1, -1):
            curve = stats[key][i]
            color = cmap(.45 + .10*i)
            ax.fill_between(stats[grid], curve["low"], curve["high"], color=color, alpha=.16, lw=0)
            line, = ax.plot(stats[grid], curve["mean"], color=color, lw=1.5)
            handles.append(line)
        ax.axhline(1/(2*np.pi), color=MUTED, lw=.8, ls=(0, (4, 3)))
        ax.text(.99, 1/(2*np.pi) - .02, "Uniform", transform=ax.get_yaxis_transform(),
                ha="right", va="top", color=MUTED, fontsize=8)
        ax.set_ylim(0, 1); ax.set_yticks(np.linspace(0, 1, 6))
        ax.set_xlabel(xlabel, labelpad=6)
        if key == "over_order":
            ax.set_xlim(0, 1); ax.set_xticks(np.linspace(0, 1, 6))
            ax.set_xticklabels(["0", "0.2", "0.4", "0.6", "0.8", "1.0"])
            add_compact_unit_label(fig, 32, height - (H_TOP + H_HEIGHT/2),
                                   "Predictive density", "rad", -1,
                                   fontsize=9, family=family, rotation=90)
        else:
            ax.set_xscale("log", base=2); ax.set_xlim(1, 64)
            ax.set_xticks([1, 2, 4, 8, 16, 32, 64], ["1", "2", "4", "8", "16", "32", "64"])
        # Ring PDFs (0° = marching direction, pointing right): density
        # drawn outward from a unit ring, joined by a thin line to the
        # curve point it summarises.
        top_i = len(levels) - 1
        ring_color = cmap(.45 + .10*top_i)
        for r_i, ring in enumerate(stats["rings"][key]):
            xval = ring["order"] if key == "over_order" else ring["density"]
            f0 = float(np.interp(0.0, RING_THETA, ring["mean"]))
            # place ring centre in page points above the axes
            xa = ax.transData.transform((xval, f0))
            xfig = fig.transFigure.inverted().transform(xa)
            size = 46.0
            cx_pt = np.clip(xfig[0]*width, x + size/2, x + H_WIDTH - size/2)
            rax = fig.add_axes([(cx_pt - size/2)/width, (height - 368.0 - size)/height,
                                size/width, size/height])
            rax.set_aspect("equal"); rax.axis("off")
            r_m = 1 + ring["mean"]
            rax.fill(r_m*np.cos(RING_THETA), r_m*np.sin(RING_THETA),
                     color=ring_color, alpha=.35, lw=0)
            rax.plot(r_m*np.cos(RING_THETA), r_m*np.sin(RING_THETA), color=ring_color, lw=.9)
            rax.fill(np.cos(RING_THETA), np.sin(RING_THETA), color="white", lw=0)
            rax.plot(np.cos(RING_THETA), np.sin(RING_THETA), color=MUTED, lw=.5)
            rax.plot([0, 1.95], [0, 0], color=INK, lw=.5, solid_capstyle="butt")  # 0°
            rax.set_xlim(-2.0, 2.0); rax.set_ylim(-2.0, 2.0)
            ax.add_artist(ConnectionPatch(
                xyA=(0, -1.15), coordsA=rax.transData, xyB=(xval, f0), coordsB=ax.transData,
                color="#9e9e9e", lw=.6, zorder=4, clip_on=False))
        labels = [f"{v:g}" if key == "over_order" else f"{v:.1f}" for v in levels[::-1]]
        ax.legend(handles=handles, labels=labels,
                  title="Density" if key=="over_order" else "Order",
                  loc="upper left", bbox_to_anchor=(1 + 14/H_WIDTH, 1.02), ncol=1,
                  alignment="left", frameon=False, fontsize=9, title_fontsize=9,
                  handlelength=1.4, handletextpad=.5, labelspacing=.45,
                  borderpad=0, borderaxespad=0)


#: Panels h-j: the two concentrations of the own-direction model and both, as
#: (letter, title, parameter prefix, left edge of the axes).
LEVELS = (("h", "Between individuals", "kmu", 62.0), ("i", "Within individuals", "kappa", 263.0),
          ("j", "Population", "both", 464.0))
LEVEL_WIDTH, LEVEL_HEIGHT, LEVEL_ROW = 158.0, 86.0, 190.0
LEVEL_TOP = 422.0


def level_concentration(post, prefix, centres, order, density):
    """Draws (rows) of one concentration of the own-direction model at each
    stimulus: ``kmu``, how closely the individuals' mean directions agree, or
    ``kappa``, how closely one individual keeps to its own direction (with
    its concentration offset at zero). The model's predictors are centred on
    ``centres``, the step-weighted means it was fitted with."""
    order, density = np.broadcast_arrays(np.asarray(order, float), np.asarray(density, float))
    if (not np.isfinite(order).all() or not np.isfinite(density).all()
            or np.any((order < 0) | (order > 1) | (density < 1) | (density > 64))):
        raise ValueError("Prediction requested outside the fitted stimulus range")
    o, d = 2 * order.ravel() - 1, np.log2(density.ravel()) / 3 - 1
    design = np.stack([d, o, d * o]) - np.array([[centres[t]] for t in TERMS[1:]])
    draws = {t: post[f"{prefix}_{t}"].transpose("chain", "draw").values.ravel()
             for t in ("intercept", *TERMS[1:])}
    slopes = np.stack([draws[t] for t in TERMS[1:]])
    return softplus(draws["intercept"][:, None] + slopes.T @ design)


def population_density(post, centres, order, density, theta, mu, nodes=15):
    """Density at ``theta`` of one heading of a new individual, whose own
    direction and concentration offset are integrated out. The direction has
    a closed form; the offset uses Gauss-Hermite quadrature."""
    kmu = level_concentration(post, "kmu", centres, order, density)
    kappa = level_concentration(post, "kappa", centres, order, density)
    eta = kappa + np.log(-np.expm1(-kappa))  # inverse softplus
    sigma = post["sigma"].transpose("chain", "draw").values.ravel()[:, None]
    z, w = np.polynomial.hermite_e.hermegauss(nodes)
    total = 0.0
    for zi, wi in zip(z, w / w.sum()):
        k = softplus(eta + sigma * zi)
        both = np.sqrt(kmu**2 + k**2 + 2 * kmu * k * np.cos(theta - mu))
        total = total + wi * np.exp(log_i0(both) - log_i0(kmu) - log_i0(k)) / (2 * np.pi)
    return total


def level_density(post, prefix, centres, order, density, theta=0.0):
    """Posterior predictive density at ``theta`` (mean over draws and 90%
    HDI) of the individuals' mean directions (``kmu``), of the headings of an
    individual whose own direction is the population's (``kappa``), or of a
    heading of a new individual (``both``, :func:`population_density`)."""
    mu = post["mu_intercept"].transpose("chain", "draw").values.ravel()[:, None]
    if prefix == "both":
        pdf = population_density(post, centres, order, density, theta, mu)
        low, high = hdi(pdf, .90)
        return {"mean": pdf.mean(axis=0), "low": low, "high": high}
    pdf = np.exp(vonmises_logpdf(theta, mu, level_concentration(post, prefix, centres, order, density)))
    low, high = hdi(pdf, .90)
    return {"mean": pdf.mean(axis=0), "low": low, "high": high}


def level_statistics(post, centres):
    """The curves and rings of panels h and i, by parameter prefix."""
    order_grid, density_grid = np.linspace(0, 1, 101), np.geomspace(1, 64, 101)
    out = {"order_grid": order_grid, "density_grid": density_grid}
    for _, _, prefix, _ in LEVELS:
        out[prefix] = {
            "over_order": [level_density(post, prefix, centres, order_grid, d) for d in DENSITY_LEVELS],
            "over_density": [level_density(post, prefix, centres, o, density_grid) for o in ORDER_LEVELS],
            "rings": {key: [{"order": o, "density": d,
                             **level_density(post, prefix, centres, o, d, RING_THETA[None])}
                            for o, d in conditions] for key, conditions in RINGS.items()}}
    return out


def draw_ring(fig, ax, center, top, size, ring, point, color):
    """A predictive density drawn outward from a unit circle (0 degrees, the
    marching direction, to the right), joined to its ``point`` on ``ax``."""
    rax = axes_at(fig, center - size / 2, top, size, size)
    rax.set_aspect("equal"); rax.axis("off")
    rax.set_xlim(-2.2, 2.2); rax.set_ylim(-2.2, 2.2)
    cos, sin, r = np.cos(RING_THETA), np.sin(RING_THETA), 1 + ring["mean"]
    rax.fill(r * cos, r * sin, color=color, alpha=.35, lw=0)
    rax.plot(r * cos, r * sin, color=color, lw=.9)
    rax.fill(cos, sin, color="white", lw=0)
    rax.plot(cos, sin, color=MUTED, lw=.5)
    rax.plot([0, 2.1], [0, 0], color=INK, lw=.5, solid_capstyle="butt")
    ax.add_artist(ConnectionPatch(xyA=(0, -1.15), coordsA=rax.transData, xyB=point,
                                  coordsB=ax.transData, color="#9e9e9e", lw=.6, zorder=4,
                                  clip_on=False))


def draw_level_panels(fig, stats, *, family="Arial"):
    """Panels h and i on the page: the predictive density in the marching
    direction of the individuals' mean directions (h) and of the headings
    within an individual (i), against order (top, one curve per density) and
    density (bottom, one curve per order). ``stats`` is
    :func:`level_statistics`."""
    rows = (("over_order", "order_grid", DENSITY_LEVELS, plt.cm.Reds, "Order", "Density"),
            ("over_density", "density_grid", ORDER_LEVELS, plt.cm.Purples, "Density", "Order"))
    for letter, title, prefix, x in LEVELS:
        panel_letter(fig, x - (43 if letter == "h" else 26), 347, letter)
        page_text(fig, x + LEVEL_WIDTH / 2, 350, title, ha="center", va="top",
                  fontsize=11, weight="bold")
        for row, (key, grid, levels, cmap, xlabel, legend) in enumerate(rows):
            top = LEVEL_TOP + row * LEVEL_ROW
            ax = axes_at(fig, x, top, LEVEL_WIDTH, LEVEL_HEIGHT)
            style_axis(ax)
            handles = []
            for i in range(len(levels) - 1, -1, -1):
                curve, color = stats[prefix][key][i], cmap(.45 + .10 * i)
                ax.fill_between(stats[grid], curve["low"], curve["high"], color=color, alpha=.16, lw=0)
                handles += ax.plot(stats[grid], curve["mean"], color=color, lw=1.5)
            ax.axhline(1 / (2 * np.pi), color=MUTED, lw=.8, ls=(0, (4, 3)))
            ax.text(.99, 1 / (2 * np.pi) - .03, "Uniform", transform=ax.get_yaxis_transform(),
                    ha="right", va="top", color=MUTED, fontsize=8)
            highest = max(curve["high"].max() for _, _, p, _ in LEVELS for k in ("over_order", "over_density")
                          for curve in stats[p][k])
            ax.set_ylim(0, max(1.2, 1.04 * highest)); ax.set_yticks([0, .4, .8, 1.2])
            ax.set_xlabel(xlabel, labelpad=4)
            if key == "over_order":
                ax.set_xlim(0, 1); ax.set_xticks(ORDER_LEVELS, ["0", "0.2", "0.4", "0.6", "0.8", "1.0"])
            else:
                ax.set_xscale("log", base=2); ax.set_xlim(1, 64)
                ax.set_xticks([1, 2, 4, 8, 16, 32, 64], ["1", "2", "4", "8", "16", "32", "64"])
            if letter == "h":
                add_compact_unit_label(fig, 38, PAGE_HEIGHT - (top + LEVEL_HEIGHT / 2),
                                       "Predictive density", "rad", -1, fontsize=9,
                                       family=family, rotation=90,
                                       gid=f"predictive-density-label-{row + 1}")
            for ring in stats[prefix]["rings"][key]:
                at = ring["order"] if key == "over_order" else ring["density"]
                fraction = at if key == "over_order" else np.log2(at) / 6
                center = np.clip(x + LEVEL_WIDTH * fraction, x + 25, x + LEVEL_WIDTH - 25)
                f0 = ring["mean"][len(RING_THETA) // 2]
                draw_ring(fig, ax, center, top - 54, 50, ring, (at, f0), cmap(.95))
            if letter == LEVELS[-1][0]:
                labels = [f"{v:g}" if key == "over_order" else f"{v:.1f}" for v in levels[::-1]]
                ax.legend(handles, labels, title=legend, loc="upper left",
                          bbox_to_anchor=(1 + 12 / LEVEL_WIDTH, 1.04), alignment="left",
                          frameon=False, fontsize=9, title_fontsize=9, handlelength=1.4,
                          handletextpad=.5, labelspacing=.25, borderpad=0, borderaxespad=0)


#: Panel g: (better model, simpler model, what it adds, colour) per row.
RANKED = (("Order", "Intercept-only", "order", ORDER_COLOR),
          ("Density × Order", "Order", "density", DENSITY_COLOR))


def ranked_differences(scores, first, second):
    """Each held-out individual's ELPD under model ``first`` minus that under
    ``second``, largest first. ``scores`` maps a model to its scores."""
    difference = np.asarray(scores[first], float) - np.asarray(scores[second], float)
    if not np.isfinite(difference).all():
        raise ValueError("Invalid individual scores")
    return np.sort(difference)[::-1]


def draw_ranked_scores(fig, scores):
    """Panel g on the page: every held-out individual, ranked by how much
    better the first model of each :data:`RANKED` pair predicts it. Coloured
    individuals are predicted better by the first model, grey ones by the
    second. Both plots share their axes."""
    values = [ranked_differences(scores, first, second) for first, second, _, _ in RANKED]
    low, high = min(v[-1] for v in values), max(v[0] for v in values)
    height, gap = 60.0, 10.0
    for row, ((_, _, added, color), v) in enumerate(zip(RANKED, values)):
        n, better = len(v), int((v > 0).sum())
        ax = axes_at(fig, 600.0, 182.0 + row * (height + gap), 136.0, height)
        style_axis(ax)
        for part, start, c in ((v[:better], 0, color), (v[better:], better, WITHOUT_COLOR)):
            if len(part):
                ax.stairs(part, np.arange(start, start + len(part) + 1), baseline=0,
                          fill=True, color=c, lw=0)
        ax.axhline(0, lw=.8, color=MUTED, ls=(0, (4, 3)))
        ax.set_xlim(0, n); ax.set_ylim(1.08 * low, 1.18 * high)
        ax.set_yticks([t for t in range(-10, 11, 2) if 1.08 * low <= t <= 1.18 * high])
        ax.set_xticks(range(0, n + 1, 100))
        ax.text(.98, .86, f"{better} better with {added}", transform=ax.transAxes,
                ha="right", va="center", color=color)
        ax.text(.04, .16, f"{n - better} better without", transform=ax.transAxes,
                va="center", color=WITHOUT_COLOR)
        if row == 0:
            ax.tick_params(labelbottom=False)
    ax.set_xlabel("Individuals (ranked)", labelpad=3)
    page_text(fig, 571, 182.0 + height + gap / 2, "ELPD difference", rotation=90,
              ha="center", va="center")


def load_comparison(path=None):
    """The table behind panels f and g (``figure_own_direction.py``):
    ``models``, best first, with the ELPD difference from the best model and
    its standard error, and the between-individual SD of the concentration;
    ``scores``, each individual's held-out ELPD by model; and ``centres``, the
    predictor means that the models subtract."""
    return json.loads((path or ASSETS / "own_direction.json").read_text(encoding="utf-8"))


def draw_figure(stats, comparison, *, family="Arial", original=True):
    """Draw the paper figure: the original artwork of panels a-e, placed by
    :func:`artwork_placements`, with its lettering and panels f-j redrawn.
    ``stats`` is :func:`level_statistics` and ``comparison``
    :func:`load_comparison`. ``original=False`` leaves out the artwork.
    """
    with mpl.rc_context(page_style(family)):
        fig = new_page()
        draw_artwork_labels(fig, family=family)
        draw_selection_titles(fig)
        draw_selection_panel(fig, comparison)
        draw_ranked_scores(fig, comparison["scores"])
        draw_level_panels(fig, stats, family=family)
        buffer = io.StringIO()
        # the former script name, kept so the outputs stay byte-identical
        fig.savefig(buffer, format="svg", metadata={"Date": None, "Creator": "unwrap locust_density_figure.py"})
        plt.close(fig)
    if not original:
        return buffer.getvalue()
    return embed_original_panels(buffer.getvalue())


def _path_bounds(node):
    """Page bounds ``(x0, y0, x1, y1)`` of a clip rectangle or path whose
    transform (if any) is an axis-aligned ``matrix``."""
    xs, ys = [], []
    for command, numbers in re.findall(r"([MLHVCZ])([^MLHVCZ]*)", node.get("d", "")):
        values = [float(v) for v in re.findall(r"-?\d*\.?\d+", numbers)]
        if command != "V":
            xs += values if command == "H" else values[::2]
        if command != "H":
            ys += values if command == "V" else values[1::2]
    match = re.fullmatch(r"matrix\(([^)]+)\)", node.get("transform", "matrix(1,0,0,1,0,0)"))
    a, _, _, d, e, f = (float(v) for v in match[1].split(","))
    xs, ys = [a*x + e for x in xs], [d*y + f for y in ys]
    return min(xs), min(ys), max(xs), max(ys)


def _visible_bounds(group, clips):
    """Intersection of a group's clip with those of its only children."""
    bounds = (0.0, 0.0, float(SOURCE_WIDTH), float(SOURCE_HEIGHT))
    while group is not None:
        if group.get("clip-path"):
            shape = clips[group.get("clip-path")[5:-1]][0]
            box = _path_bounds(shape)
            bounds = (max(bounds[0], box[0]), max(bounds[1], box[1]),
                      min(bounds[2], box[2]), min(bounds[3], box[3]))
        group = group[0] if len(group) == 1 and group[0].tag == f"{{{SVG}}}g" else None
    return bounds


def arrange_original_panels(root):
    """Place the original artwork of panels a-e on this page.

    ``root`` is the checksum-verified reproduction asset, changed in place.
    Each piece of :func:`artwork_placements` becomes a clipped, translated
    and scaled group of the original drawing commands. The original lettering
    is left out (:func:`draw_artwork_labels` sets it), except the scale bar's
    label, and the frames are lightened."""
    group_tag, path_tag, use_tag = (f"{{{SVG}}}{name}" for name in ("g", "path", "use"))
    clips = {clip.get("id"): clip for clip in root.iter(f"{{{SVG}}}clipPath")}
    visible = next(node for node in root if node.get("clip-path") == "url(#original-visible-panels)")
    layers = []
    for layer in visible[0]:
        bounds = _visible_bounds(layer, clips)
        if len(layer) and bounds != (0.0, 0.0, SOURCE_WIDTH, SOURCE_HEIGHT):
            layers.append((bounds, layer))
    root.remove(visible)
    defs = root.find(f"{{{SVG}}}defs")
    frames = 0
    for panel, box, x, y, scale in artwork_placements():
        clip = ET.SubElement(defs, f"{{{SVG}}}clipPath", id=f"original-piece-{panel}")
        ET.SubElement(clip, f"{{{SVG}}}rect", x=f"{box[0]:g}", y=f"{box[1]:g}",
                      width=f"{box[2]-box[0]:g}", height=f"{box[3]-box[1]:g}")
        placed = ET.SubElement(root, group_tag, id=f"artwork-{panel}", transform=(
            f"matrix({scale:.6g},0,0,{scale:.6g},{x - scale*box[0]:.6g},{y - scale*box[1]:.6g})"))
        piece = ET.SubElement(placed, group_tag, {"clip-path": f"url(#original-piece-{panel})"})
        for bounds, layer in layers:
            overlap = (min(bounds[2], box[2]) - max(bounds[0], box[0]),
                       min(bounds[3], box[3]) - max(bounds[1], box[1]))
            if min(overlap) <= .7:
                continue
            layer = deepcopy(layer)
            for glyph in [node for node in layer if node.tag == use_tag]:
                if not glyph.get("transform").startswith("matrix(8,"):  # the scale bar's "10 cm"
                    layer.remove(glyph)
            for node in layer.iter(path_tag):
                if node.get("stroke") != "#000000":
                    continue
                tile = node.get("stroke-width") == ".8" and re.fullmatch(
                    r"M[\d.]+ [\d.]+[VH][\d.]+", node.get("d"))
                photo = node.get("stroke-width") == "1.5" and node.get("d", "").startswith("M0 0V119.125")
                if tile or photo:
                    node.set("stroke-width", ".4" if tile else ".75")
                    node.set("stroke", "#858585")
                    frames += 1
            if len(layer):
                piece.append(layer)
    images = sum(1 for _ in root.iter(f"{{{SVG}}}image"))
    if images != 9 or not frames:
        raise ValueError("Original SVG structure changed; review the artwork placement")


def place_original_panels(root):
    """:func:`arrange_original_panels`, and size the artwork to this page."""
    arrange_original_panels(root)
    root.set("x", "0"); root.set("y", "0")
    root.set("height", str(PAGE_HEIGHT)); root.set("viewBox", f"0 0 {PAGE_WIDTH} {PAGE_HEIGHT}")


def embed_original_panels(svg):
    """Compose the placed a–e artwork underneath the lettering and panels f–h."""
    ET.register_namespace("", SVG)
    root = ET.fromstring(svg)
    manifest = json.loads((ASSETS / "images.json").read_text())
    info = manifest["original_panels"]
    path = ASSETS / info["file"]
    if sha256(path) != info["sha256"]:
        raise ValueError("Original panel artwork checksum mismatch")
    original = ET.parse(path).getroot()
    place_original_panels(original)
    title = ET.Element(f"{{{SVG}}}title", id="figure-title"); title.text = "Locust density and order"
    desc = ET.Element(f"{{{SVG}}}desc", id="figure-description"); desc.text = CAPTION
    background = ET.Element(f"{{{SVG}}}rect", x="0", y="0", width=str(PAGE_WIDTH),
                            height=str(PAGE_HEIGHT), fill="white")
    for index, item in enumerate((title, desc, background, original)):
        root.insert(index, item)
    root.set("role", "img"); root.set("aria-labelledby", "figure-title figure-description")
    return "\n".join(line.rstrip() for line in ET.tostring(root, encoding="unicode").splitlines()) + "\n"



# ---------------------------------------------------------------------------
# The paper panels in the notebook
# ---------------------------------------------------------------------------
#: Regions of the page (boxes x0, y0, x1, y1 in points from the top left)
#: that the notebook shows on their own; several boxes are stacked.
NOTEBOOK_REGIONS = {
    "a-c": ((0.0, 0.0, 478.0, 140.0),),
    "d-e": ((478.0, 0.0, 750.0, 156.0), (0.0, 156.0, 348.0, 312.0)),
    "f-g": ((348.0, 156.0, 750.0, 344.0),),
    "h": ((0.0, 344.0, 506.0, 560.0),),
}
SNAPSHOT_PNG = ROOT / "assets" / "locust-density-publication" / "locust_density_publication.png"


def selection_from_table(table):
    """Panel f's model rows from ``posthoc.loio_comparison``'s table (best
    model first)."""
    return {"models": [{"name": row.pretty_name, "delta": float(row.delta_elpd),
                        "se": float(row.se_delta_elpd), "has_order": bool(row.has_order)}
                       for row in table.itertuples()]}


def individual_sd_from_fits(fits, probability=.90):
    """Panel g's rows from the candidate fits (``fit.fit_candidates``): the
    posterior mean and 90% HDI of the SD of the individual concentration
    intercepts (as ``notebooks/locust_marching/figure_individual_sd.py`` computes it
    from the pinned snapshots)."""
    rows = []
    for name, (_, idata) in fits.items():
        draws = idata.posterior["kappa_1|animal_id_sigma"].values.ravel()
        low, high = hdi(draws, probability)
        rows.append({"name": name, "has_order": "Order" in name, "mean": float(draws.mean()),
                     "low": float(low), "high": float(high)})
    return {"models": rows}


def show_region(fig, region):
    """Display only ``region`` (see :data:`NOTEBOOK_REGIONS`) of a page,
    as SVG."""
    from IPython.display import SVG as DisplaySVG
    from matplotlib.transforms import Bbox

    (x0, y0, x1, y1), = NOTEBOOK_REGIONS[region]
    box = Bbox([[x0 / 72, (PAGE_HEIGHT - y1) / 72], [x1 / 72, (PAGE_HEIGHT - y0) / 72]])
    buffer = io.StringIO()
    fig.savefig(buffer, format="svg", bbox_inches=box, metadata={"Date": None})
    plt.close(fig)
    return DisplaySVG(buffer.getvalue())


def panels_f_g(table=None, fits=None, *, family="Arial"):
    """Panels f and g from the notebook's leave-one-individual-out ``table``
    (``posthoc.loio_comparison``) and candidate ``fits``. Without them, the
    checked-in assets."""
    selection = (json.loads((ASSETS / "psis_loio_selection.json").read_text())
                 if table is None else selection_from_table(table))
    individual_sd = None if fits is None else individual_sd_from_fits(fits)
    with mpl.rc_context(page_style(family)):
        fig = new_page()
        draw_selection_titles(fig, second="Individual variation", key_x=582.0)
        draw_selection_panel(fig, selection)
        draw_variation_panel(fig, individual_sd_rows(selection, individual_sd))
        return show_region(fig, "f-g")


def panel_h(idata, *, family="Arial"):
    """Panel h from the final fit ``idata``."""
    with mpl.rc_context(page_style(family)):
        fig = new_page()
        draw_summary_title(fig)
        draw_summary_panels(fig, statistics(idata.posterior), family=family)
        return show_region(fig, "h")


def comparison_from_fits(table, results, df):
    """:func:`load_comparison`'s table from the notebook's own-direction
    comparison (``posthoc.own_direction_comparison``) and step table."""
    product = df["t_density"] * df["t_order"]
    return {"centres": {"t_density": float(df["t_density"].mean()),
                        "t_order": float(df["t_order"].mean()),
                        "t_density:t_order": float(product.mean())},
            "models": [{"name": row.model, "has_order": "Order" in row.model,
                        "elpd": float(row.elpd), "delta": float(row.delta), "se": float(row.se_delta),
                        "pareto_k_max": float(row.pareto_k_max), "n_k_over_0_7": int(row.n_k_over_0_7),
                        "sigma": {"mean": float(row.sigma), "low": float(row.sigma_low),
                                  "high": float(row.sigma_high)}}
                       for row in table.itertuples()],
            "scores": {name: [round(float(v), 6) for v in r["elpd_i"]] for name, r in results.items()}}


def paper_figure(idata, comparison=None, *, family="Arial"):
    """The complete paper figure: panels h and i from the own-direction
    density x order fit ``idata``, and f and g from ``comparison``
    (:func:`comparison_from_fits`; default: the checked-in table)."""
    from IPython.display import SVG as DisplaySVG

    comparison = comparison or load_comparison()
    stats = level_statistics(idata.posterior, comparison["centres"])
    return DisplaySVG(draw_figure(stats, comparison, family=family))


def notebook_artwork(region="a-c", width=900):
    """The photographs and schematics of panels a-e (``region`` "a-c" or
    "d-e"), from the committed snapshot of the paper figure. Returns an
    ``IPython.display.Image`` (JPEG, ``width`` pixels wide)."""
    import PIL.Image
    from IPython.display import Image

    path = SNAPSHOT_PNG
    if not path.exists():
        # Outside a checkout (Colab): the committed snapshot from GitHub.
        import tempfile
        import urllib.request

        path = Path(tempfile.gettempdir()) / SNAPSHOT_PNG.name
        if not path.exists():
            url = ("https://raw.githubusercontent.com/jgraving/unwrap/main/"
                   + SNAPSHOT_PNG.relative_to(ROOT).as_posix())
            with urllib.request.urlopen(url) as response:  # noqa: S310
                path.write_bytes(response.read())
    page = PIL.Image.open(path).convert("RGB")
    scale = page.width / PAGE_WIDTH
    parts = [page.crop(tuple(round(v * scale) for v in box)) for box in NOTEBOOK_REGIONS[region]]
    crop = PIL.Image.new("RGB", (max(part.width for part in parts),
                                 sum(part.height for part in parts)), "white")
    top = 0
    for part in parts:
        crop.paste(part, ((crop.width - part.width) // 2, top))
        top += part.height
    crop = crop.resize((width, round(crop.height * width / crop.width)), PIL.Image.LANCZOS)
    out = io.BytesIO()
    crop.save(out, format="JPEG", quality=88)
    return Image(data=out.getvalue(), width=round(width * 0.8))


def write_outputs(output, stats, comparison, metadata, *, family="Arial"):
    import cairosvg
    output = Path(output); output.mkdir(parents=True, exist_ok=True)
    stem = output / "locust_density_publication"
    svg = draw_figure(stats, comparison, family=family)
    stem.with_suffix(".svg").write_text(svg)
    cairosvg.svg2pdf(bytestring=svg.encode(), write_to=str(stem.with_suffix(".pdf")))
    restore_pdf_source_images(stem.with_suffix(".pdf"))
    from stable_pdf import stabilize_pdf
    stabilize_pdf(stem.with_suffix(".pdf"))
    import fitz
    with fitz.open(stem.with_suffix(".pdf")) as document:
        document[0].get_pixmap(matrix=fitz.Matrix(4, 4)).save(stem.with_suffix(".png"))
    stem.with_suffix(".html").write_text(f'''<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Locust density and order</title>
<style>body{{margin:0;background:#f5f5f4;color:#262626;font:15px/1.65 Arial,sans-serif}}
main{{max-width:1180px;margin:40px auto;padding:0 24px}}figure{{margin:0}}.figure{{background:white;padding:20px;border:1px solid #e6e6e6}}svg{{display:block;width:100%;height:auto}}figcaption{{max-width:96ch;margin:24px auto}}a{{color:#665017}}</style>
<main><nav><a href="locust_density_publication.svg">SVG</a> · <a href="locust_density_publication.pdf">PDF</a></nav>
<figure><div class="figure">{svg}</div><figcaption>{CAPTION}</figcaption></figure></main></html>''')
    ends = [0, -1]
    metadata["summaries"] = {
        "models": comparison["models"],
        "better_predicted_individuals": {
            f"{first} vs. {second}": int((ranked_differences(comparison["scores"], first, second) > 0).sum())
            for first, second, _, _ in RANKED},
        "density_at_zero_order_endpoints": {title: [
            {"density": float(d), **{k: curve[k][ends].tolist() for k in ("mean", "low", "high")}}
            for d, curve in zip(DENSITY_LEVELS, stats[prefix]["over_order"])]
            for _, title, prefix, _ in LEVELS}}
    metadata["outputs_sha256"] = {s: sha256(stem.with_suffix(s)) for s in (".svg", ".pdf", ".png", ".html")}
    stem.with_suffix(".json").write_text(json.dumps(metadata, indent=2) + "\n")
    return stem


def main_composite(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--data-root", type=Path, default=ROOT / ".cache/locust-figure" / pinned.FITS_REVISION)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "figures/locust-density")
    parser.add_argument("--font-dir", type=Path)
    parser.add_argument("--font-family", default="Arial")
    args = parser.parse_args(argv)
    fonts = resolve_fonts(args.font_dir, args.font_family)
    root = prepare_inputs(args.data_root, download=args.download)
    path = root / OWN_DIRECTION_FIT
    with xr.open_dataset(path, group="posterior", engine="h5netcdf") as ds:
        post = ds.load()
    with xr.open_dataset(path, group="sample_stats", engine="h5netcdf") as ds:
        divergences = int(ds.diverging.sum())
    if divergences:
        raise ValueError(f"Cached fit has {divergences} divergences; review before plotting")
    comparison = load_comparison()
    metadata = {"data_repository": "jgraving/unwrap-data", "data_revision": DATA_REVISION,
        "inputs_sha256": INPUT_HASHES, "code_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "source_sha256": {p.relative_to(ROOT).as_posix(): sha256(p) for p in source_files()},
        "python": platform.python_version(), "font_family": args.font_family, "fonts": fonts,
        "packages": {p: importlib.metadata.version(p) for p in ("numpy", "scipy", "matplotlib", "xarray", "h5netcdf", "h5py", "cairosvg")},
        "posterior_chains": post.sizes["chain"], "posterior_draws_per_chain": post.sizes["draw"],
        "divergences": divergences,
        "prediction_basis": "Own-direction model: predictors centred on their step-weighted means; concentration offset zero",
        "prediction_summary": "Posterior mean and 90% HDI of the von Mises density at the marching direction", "layout": f"{PAGE_WIDTH} × {PAGE_HEIGHT}-point page; original artwork moved and scaled piece by piece",
        "illustration_basis": "Original PDF artwork for panels a–e, including calibrated scale bar",
        "presentation": {"panel_letter_points": 16, "title_points": 11, "title_weight": "bold",
                         "statistical_label_points": 9, "prediction_line_points": 1.5,
                         "prediction_band_alpha": .16, "legend_columns": 1, "legend_frames": False},
        "caption": CAPTION}
    stem = write_outputs(args.output_dir, level_statistics(post, comparison["centres"]), comparison,
                         metadata, family=args.font_family)
    print(f"Wrote SVG, PDF, PNG, HTML and provenance JSON: {stem}")

# ---------------------------------------------------------------------------
# Supplementary figures (formerly locust_density_supplement_figures.py)
# ---------------------------------------------------------------------------

SUPPLEMENTS_DOC = """Rebuild the locust density/order supplementary figures without sampling.

Draws the seven supplementary figures of the paper that
``locust_marching.ipynb`` makes, by calling the same
``plots`` functions with the notebook's arguments:

* ``order_density_pairwise_trajectories_only.pdf`` (synthetic, no data)
* ``trajectories_order_by_density_grid.pdf``, ``mean_vectors_order_by_density_grid.pdf``
  (re-discretized tracking data)
* ``order_density_polar_pdfs_grid.pdf``, ``order_density_alignment_ppc_bootstrap.pdf``,
  ``order_density_cell_ppc_dots.pdf``, ``order_density_individual_cell_ppc.pdf``
  (the final fit ``locust_density_hier``, the notebook's ``idata_hierarchical``)

Inputs come from a ``jgraving/unwrap-data`` checkout at :data:`DATA_REVISION`
(``--data-root``, the checkout itself, i.e. the directory that holds
``fit_cache/`` and ``density_order/``). Every file read is checked against
:data:`INPUT_HASHES`; a missing, extra or changed file stops the run. The
fit is loaded from its stored netCDF (``fit_cache.load_snapshot``); nothing
is sampled or refit. Posterior-predictive simulations and bootstraps use the
notebook's fixed seeds.

The re-discretized step table (about 20 s from the 870 MB of raw parts)
is cached under ``<repo>/.cache/locust_density_supplement_figures/``, keyed
by the input hashes and the preprocessing code; ``--no-step-cache`` skips it.

Several plot functions update the global ``matplotlib.rcParams`` and later
figures in the notebook inherit those settings. Before each figure this
script resets the style and replays the updates of every earlier notebook
figure cell (:data:`NOTEBOOK_RC_SEQUENCE`), so each figure is drawn in the
state the notebook draws it in, whichever subset ``--only`` selects.

Example::

    MPLBACKEND=Agg python notebooks/locust_marching/figures.py supplements \\
        --data-root /path/to/unwrap-data --font-dir /path/to/arial \\
        --output-dir build/locust-density-supplement
"""

#: The supplements' output stem and step-cache folder keep the name of the
#: former script (locust_density_supplement_figures.py), which
#: tools/reproduce_paper.py and the paper read.
SUPP_STEM = "locust_density_supplement_figures"
STEP_CACHE = ROOT / ".cache" / SUPP_STEM

DATA_REPO = "jgraving/unwrap-data"
SUPP_DATA_REVISION = "e1fb83f9ea854da8a16e40d826c28ee4bd782f61"
FIT_NAME = "locust_density_hier"
NOTEBOOK_SEED = 123

#: SHA-256 of every input file, relative to the unwrap-data checkout.
SUPP_INPUT_HASHES = {
    "fit_cache/locust_density_hier.nc": "2929e5a26be90fcd2ff25d9d4d78ec4a28b27ab8213d60a291609daf58efeab6",
    "fit_cache/locust_density_hier.meta.json": "e262db02063dca72bad1132b03d79178e055dc0d0d4ca2954d69be91beacc94e",
    "density_order/XY_part_00000.parquet": "031e9df6520fb39a412a08be89f7733456b53a00565e36289711b00422f9ebd2",
    "density_order/XY_part_00001.parquet": "8a4a75420bb2244709e370139fcbed3793e5484ff638a46755654418671ffb5a",
    "density_order/XY_part_00002.parquet": "d655310a182cffd24b8504ad94756aebf4d8fca6cb2f97730b0aab09540e69f0",
    "density_order/XY_part_00003.parquet": "79a72764452fa0efe0b39eff78fd21d3a44074ba6f628e55fdb38f2d9b459c29",
    "density_order/XY_part_00004.parquet": "c70b98a7f99351047837721034a07619d11895dca4775627eaa731a45b0f55ae",
    "density_order/XY_part_00005.parquet": "8edbbe29c155028846c8582833c860b8332e5aef2b22f5d4901b56460093c58c",
    "density_order/XY_part_00006.parquet": "1f39cd4302594d355e4da4336502aeee84b940c6bd2d94996447cc8bc5dbdc61",
    "density_order/XY_part_00007.parquet": "f4b5c9f29b63507e687b4b21372693a2feab8caa99b00af53dc99e969b4e438d",
    "density_order/XY_part_00008.parquet": "03d248727d6eb0c4a6c8b6ec66962f5fe2ff5f806cc66eda905ab99239a1bbaf",
    "density_order/XY_part_00009.parquet": "f205e99658d485703fd978f1b128d1f57a7aa35772d7f312ff487b981175cd43",
    "density_order/XY_part_00014.parquet": "96a9108f245ff4b363dddfb2e5eef61eb83d47b743a30af5cc96a9b776b37044",
    "density_order/XY_part_00015.parquet": "78c8f7a76416833cb7736c1f69cc5b2dba159a4e15b1234f2b6164bd81fdeea5",
    "density_order/XY_part_00016.parquet": "0012d0a4ecad661bdd9e827ea5b433c29c496daa60159c11007613a70cb626ec",
    "density_order/XY_part_00017.parquet": "9448cfc5dd2e9e1f45397a12bce1022417de53daba51be00e0e2ff3f001df523",
    "density_order/XY_part_00018.parquet": "a5d7ded39277e28673b02a3aa767738fd9b8bc1ab614febeb66c6547c1c28655",
    "density_order/XY_part_00019.parquet": "5e57bd5beb30aeec0ff0441d90fb3c6f421b07254c22b1f88784e64786fd00e5",
    "density_order/XY_part_00020.parquet": "31037d5a86e456b180d46eec0c47206a396c56a1c245321ec695418898ac9634",
    "density_order/XY_part_00021.parquet": "e7f4474eaf3017ba8835d8abc70fafcb7e388e2866b4c2daaf920caa9d708cba",
    "density_order/XY_part_00022.parquet": "37cb0e9546eb824e39f172149dbb5ed0928d4821271ae6d81521ecc2f73d199a",
    "density_order/XY_part_00023.parquet": "921294ee97125107a4c8c822cf18988d66dfd5c530bba2d848e8360391a0aca6",
    "density_order/XY_part_00024.parquet": "a7eebbeaff32b4bd53b793bb995c96e3039a1001ae0000a5f7799323b509304d",
    "density_order/XY_part_00025.parquet": "288fbf45a532579e93c3a219a09fefc521f60298c17a0ef7db24b07665332b10",
    "density_order/XY_part_00026.parquet": "f8ad98c1b34325901cb4d43888c808d6a6e35115548aec512061b92bf47e9330",
    "density_order/XY_part_00027.parquet": "ec5ced937cb21ec3aebf3221de3f86881473358b31880a8a7e0cd991b5d06f8d",
    "density_order/XY_part_00028.parquet": "b804613784f88a92085317caf7c7a3eadba0b114b6521e7547d8def4c8df9e34",
    "density_order/XY_part_00029.parquet": "fa234ebc3c9aab8608c0ac1ae23b7aad61bc4459f1aea12710cc3d4b39d33422",
    "density_order/XY_part_00030.parquet": "72b639623634be7f370683d83263c1b154ac8d7c87fa6c5344b070421313c6bf",
    "density_order/XY_part_00031.parquet": "c7035a2b26bc9522c5d0adabbdcb76497f9951e4548776a4159e9d58dcdbdc7f",
    "density_order/XY_part_00032.parquet": "c30b4d6851065df560f9072532c6bd02e72008fd55a94c5ef25cff63fe099abb",
    "density_order/XY_part_00033.parquet": "73b141d19205113c1048a8f65d4376bcd834a982ca5c66aa9d80290d30208340",
    "density_order/XY_part_00034.parquet": "7193a599d509bf02d6b0ad5c70d74a0993c14931474807a50dfb85444817df4a",
    "density_order/XY_part_00035.parquet": "8b1772ce1f3d5bed43d3ebfb016e22a18fc68ff63fb7b0473f24b4e81d7e8a95",
    "density_order/XY_part_00036.parquet": "cfd27e0d7ce8b071187bc4f790ef87d0195bfe75bf8d074f40fe5c1838d10451",
    "density_order/XY_part_00037.parquet": "1784d01fbff66969d2da0f08c079573225bb0c43a96f6c6f4c91e2a96c3a5984",
    "density_order/XY_part_00038.parquet": "f32c0849a4b88b19bf0bd93e5830e87c9da9b31451161491558eb2702a52202c",
    "density_order/XY_part_00039.parquet": "dd10c5ac82e307e41d55731349ccb7eed7eaf439169031d2f344bcccb66ad7cd",
    "density_order/XY_part_00040.parquet": "50eca407aaaa545bcaab48b489d0ab33f4a938f1b9ab34be4d90e97c3b4ade9d",
    "density_order/XY_part_00041.parquet": "fa9703732a6be29c079f8f70ab59f046d11c4eef526c13be16a3e4ba29653496",
    "density_order/XY_part_00042.parquet": "c05ce4fa7e7c915eb9523344ce5266d80616268b2b39121bba307f4f18e4c3d0",
    "density_order/XY_part_00043.parquet": "55adfc3dde23552640f0fb92d6f8008e83d5d3435b14dfe10121db51dd33b524",
    "density_order/XY_part_00044.parquet": "ab6ab666d8575318201b310cfc6ac71527651caab78fa012ec341b2bfdfb74b2",
    "density_order/XY_part_00045.parquet": "58b815927f9a236eebecbc781cf4dd54b4f96b354d1c118536e94bdf5090e2a4",
    "density_order/XY_part_00046.parquet": "d00e0e24083adea732396ff6384028dbfcf6867750869e9b469acecf5ff40896",
    "density_order/XY_part_00047.parquet": "d57d1e1bb8a8cb6dbc39d7ce2d6ff8e6925ee8c3d3f492544028255ac9fef961",
    "density_order/XY_part_00048.parquet": "87533183236cd346ac146fc3293c34505caa1be1c3c20ded9162870b547fe702",
    "density_order/XY_part_00049.parquet": "1785cda634661d7481b37b1fc0a2d189838d2ceb842ecd2699c63473b7d9f3b7",
    "density_order/XY_part_00050.parquet": "f7fd556d80c42ff4724cf331b4f8b69e89775a7e00a442afd56f87775dd3b336",
    "density_order/XY_part_00051.parquet": "d7570dbb951e19376ae1ae1570be89a14c9709ff7bd4425a75a69cfa77b269de",
    "density_order/XY_part_00052.parquet": "8e03f043dc77cb287fc62f603023d77481e4605ed53fa1afcdad888fe7d0d8b0",
    "density_order/XY_part_00053.parquet": "fc79a365dd0cb2bd1974a665e06016269b583fbc3125f3d0db6e6dc13463f3e8",
    "density_order/XY_part_00054.parquet": "3c0248b6586648df2a31220f85d9246fcc59f0c4cfdc6bcd7a7c6291dd872535",
    "density_order/XY_part_00055.parquet": "56c334dbaa7f40fcff7b71acd240bd5526405ba10e773d0484adf4312c9098c8",
    "density_order/XY_part_00056.parquet": "3a4b88485499ce4a6a60d1ced6cc2943daa23142d230719af1bb5af24c9e98c3",
    "density_order/XY_part_00057.parquet": "fc4748cab9e38922c8ddcc9c4cf5d71746c0a2e1ed7e433d458196c0de10e404",
    "density_order/XY_part_00058.parquet": "65d6db7b9785675e34323ef97a0dc07dee74cc9c4763fe5582cc87fc38411b05",
    "density_order/XY_part_00059.parquet": "e2939ad40296a4812b309c822e4dd5e982b2b9fd0988ce6322f0394f042e1fa6",
    "density_order/XY_part_00060.parquet": "45d4e2b55c18704c755f2cbb65c6b23e3b9993043802d9b20d7476e80c161df5",
    "density_order/XY_part_00061.parquet": "850d7232f42616f2a1a1fa294a02653eb7f9212144139c6773b504393239506f",
    "density_order/XY_part_00062.parquet": "96d9fe4e79253a158a3e545963b2a864a786572e6a3a7ffed69f109559284bad",
    "density_order/XY_part_00063.parquet": "140e4a5c23df7f90ece645f00a050f605ed4381c127b3ad9deb479da20d20a77",
    "density_order/XY_part_00064.parquet": "89cf90228c2ee8521033c5f79594e083113c4bf0a6e6a8168703172e70b51e45",
    "density_order/XY_part_00065.parquet": "c77ba5ad23537549df1be2206f4bf2d47d3ee2bdd605f2be5f4750367e8179da",
    "density_order/XY_part_00066.parquet": "7013e3621aef10df157d3b2364ea18969a0df4463a53828c518c8112a18e607c",
    "density_order/XY_part_00067.parquet": "c3bbaa43cb2d7dbd5a895038b0cb3674c14ac4f75a32db499c5b0130912800a2",
    "density_order/XY_part_00068.parquet": "a59621a372c46bdeff44212bc3ffbb000ad92aea7a697dc849bba6d1f5a34076",
    "density_order/XY_part_00069.parquet": "526dc09207f73f8620bca77428e5f4121b201f6caf87381ed42a0b9b7ac742e2",
    "density_order/XY_part_00070.parquet": "ee90b9a00401f15642c530fcb2a5ed5eeed6850cff0103abf70e7ef70f81db28",
    "density_order/XY_part_00071.parquet": "e9c9f340bcdbdc56f8bab2185a4460827d1b3a85df076d5dd8c3bd5f15c9d587",
    "density_order/XY_part_00072.parquet": "d2418b802cbf0df0f22a5c76cad9e6aac7a6f4e20e3b01f7a6d32ce1a95ffcd6",
    "density_order/XY_part_00073.parquet": "2602a77f22e498112b701a05829219b35eaec583cadf677852c4d4d3cd86ec1c",
    "density_order/XY_part_00074.parquet": "b29dffdcf3a6cbb8b8989dd2a5908ca6032192da815a76ba0cd3decd1f8b3829",
    "density_order/XY_part_00075.parquet": "df04524eab2b7b263075ed0e5a24f4bc9120fde6f61f406be21eff365a30f6aa",
    "density_order/XY_part_00076.parquet": "e51dd6db1db35acc80990cfd752cb8e912ba673bea1b9b8aa60975525e70854f",
    "density_order/XY_part_00077.parquet": "46a14dba9b0eaa201ac9dd7f6a19ba0bc84028bd5a81f113ebc35c8f6a6b7c95",
    "density_order/XY_part_00078.parquet": "fa4404f5a1c4dc5247a2ad30a2166d8b80b9a74a8137f60d1b97ddc0e53018a4",
    "density_order/XY_part_00079.parquet": "8e09a743b1d9809980195f573dcb2e230d4eba4b0d268ff43ae2667f903c92b6",
    "density_order/XY_part_00080.parquet": "d051bd18fa9cb98b064684b95f906fdcb40b302a9e6880b04e7837f1c9891834",
    "density_order/XY_part_00081.parquet": "aaf335547216c2e65bc031d2d53d0ba08216be6527db665e06b533ab943da149",
    "density_order/XY_part_00082.parquet": "812085f582e2e3515461089fe76fe842ab107eafc58ed6e58978532aa82be0f5",
    "density_order/XY_part_00083.parquet": "2f094c91eb83ac159b85ad8d77e3d25b616259889463282176126431d3a697e0",
    "density_order/XY_part_00084.parquet": "ed751b4955c827f17a837b94df8937d72b17ac322591fef8f6e9112a0006c0da",
    "density_order/XY_part_00085.parquet": "d783a5c2abbb0aecf2eb6caa23f101879a26cb509b43dba894ea0fa03acd48f3",
    "density_order/XY_part_00086.parquet": "2b281abcf1cff2b39fbc5e7d33ccde8e80683ba2acefae477676a6531d53f49a",
    "density_order/XY_part_00087.parquet": "609dce23713c79c4015f759f44e4b4845aa8032d1fc162fb78c44ce7df91806a",
    "density_order/XY_part_00088.parquet": "2ee6819b17475bff17f28976cf9649e6849945de24800321a6f644a47d169124",
    "density_order/XY_part_00089.parquet": "d2b4fbda3bcbaba734c8dffa6c64e57459b74838c086f159f36381344ed5fc6d",
    "density_order/XY_part_00090.parquet": "6fb9bbae8a30fc6ba4e8463f3b453f5ddb9a0969fc42dc6ac79b53fca2feaa24",
    "density_order/XY_part_00091.parquet": "138840c18a0ec10857408a9d34105b1f57a6ef97bee9f1254240e20390c7b647",
    "density_order/XY_part_00092.parquet": "6e66ce0f25416e2a88a36de4cbde45e534e4f22c57d3c47749df2be5f31cd2a3",
    "density_order/XY_part_00093.parquet": "d2a49565bfb8d00c243d32f6e53d51fffe17900b1c7933a2c9d0dad853a9412e",
    "density_order/XY_part_00094.parquet": "542ca1e0d856f4a3015a86f3c2f10074583b0eb5e588982647d185cb7ad0a147",
    "density_order/XY_part_00095.parquet": "ab6a4c8a4a3e63601290972df063db457a24d9a74b08493813e3021dfd5ca833",
    "density_order/XY_part_00096.parquet": "865ea0b2806c1f3af885565d375bebf0a4772fae7d1f03e2812aa31f05db2f3d",
    "density_order/XY_part_00097.parquet": "8c13c0af5bdad19bd2e47916e07a121dda8d88ef6c21fe48d053f7c3f7b43fed",
    "density_order/XY_part_00098.parquet": "a9e57fff6c00983ec37c1206f5f59a42f8b159df77246d60cb7422d51e4ac44e",
    "density_order/XY_part_00099.parquet": "5749f1ebe30bb79d245b4ea5f00ba776f6762dacbc4802c12a160f7b55479da3",
    "density_order/XY_part_00100.parquet": "1449aa86a5df4f326bbd813ef1b26081f262f10abe270c5fcb8c70dce380d530",
    "density_order/XY_part_00101.parquet": "baed098df001762e1a5a34bd85cce4ece58c291dc23ccc5a521c3112449c9814",
    "density_order/XY_part_00102.parquet": "f4e600ab2a9e5be1db6cd62bf3700a2bdd67dabdae592a8b38e0c7452c5a54eb",
    "density_order/XY_part_00103.parquet": "3844b106c7ac175016fe3f1465f87a4808c9c7f5c0049cf2afb3e5fab4e39d62",
    "density_order/XY_part_00104.parquet": "bd1c03f6914dc87104583055958a404c3d1693aa1d1d308f3f6e2134083cc008",
    "density_order/XY_part_00105.parquet": "51efe3143b99116b17652dc3e9d09fe83e84cc6965dfafa346349f090214837a",
    "density_order/XY_part_00106.parquet": "61b1c980e9af16b3b3a69db696a01c825dfcd010665f59b57b4c8a9626bd73de",
    "density_order/XY_part_00107.parquet": "a2cf392f0caf70ac8679e21be31c717bbc3fc6cf49c6fd3dfdc1893efaa18831",
    "density_order/XY_part_00108.parquet": "be832aaa49ea352570c7ae2c99d2d40ae338a6cf38bd5b59ac0b53da9b9cc054",
    "density_order/XY_part_00109.parquet": "7c346807d6cd27562e64041d30e7df6b1af3f415f1b45112f25e20ee64ffa5ac",
    "density_order/XY_part_00110.parquet": "842f7fb5b5a3d4a8aa7ae6f0d661dd1333e3e79009af303875068b081f7fd457",
}
FIT_FILES = tuple(k for k in SUPP_INPUT_HASHES if k.startswith("fit_cache/"))
STEP_FILES = tuple(k for k in SUPP_INPUT_HASHES if k.startswith("density_order/"))

#: Notebook code files whose content determines the figures.
CODE_FILES = (
    "notebooks/locust_marching/figures.py",
    "notebooks/locust_marching/plots.py",
    "notebooks/locust_marching/posthoc.py",
    "notebooks/locust_marching/data.py",
    "unwrap/fit_cache.py",
    "unwrap/preprocess.py",
    "unwrap/plots.py",
)

# ---------------------------------------------------------------------------
# rcParams replay. Each dict is copied from the ``mpl.rcParams.update`` call
# at the start of the named function in plots.py.
# ---------------------------------------------------------------------------
RC_SYNTHETIC = {  # plot_order_density_trajectories / ..._pairwise_trajectories
    "font.size": 7, "axes.linewidth": 0.8,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8, "font.family": "Arial",
}
RC_ALIGNMENT = {  # plot_alignment / plot_elpd0
    "font.family": "Arial",
    "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7,
    "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.linewidth": 0.8, "lines.linewidth": 1.0,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
}
RC_SMALL = {  # plot_polar_pdfs / plot_coefficients
    "font.size": 5, "axes.labelsize": 5, "axes.titlesize": 5,
    "legend.fontsize": 5, "xtick.labelsize": 5, "ytick.labelsize": 5,
    "font.family": "Arial", "svg.fonttype": "none",
    "axes.linewidth": 0.8, "lines.linewidth": 0.5,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
}
RC_SELECTION = {  # plot_selection_and_coefficients (FONT_SIZE 7, LINE_LW 1.0)
    "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7,
    "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.linewidth": 0.8, "lines.linewidth": 1.0,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "savefig.dpi": 300, "figure.dpi": 100,
    "pdf.fonttype": 42, "ps.fonttype": 42,
}
RC_PPC_BOOTSTRAP = {  # plot_alignment_ppc_bootstrap (no lines.linewidth)
    "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7,
    "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.linewidth": 0.8,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "savefig.dpi": 300, "figure.dpi": 100,
    "pdf.fonttype": 42, "ps.fonttype": 42,
}
RC_46_49 = {  # _rc_params_46_49 (plot_cell_ppc_dots / plot_individual_ppc)
    "font.size": 8, "ytick.major.width": 1, "xtick.major.width": 1,
    "axes.linewidth": 1, "font.family": "Arial",
}

#: Not in the notebook: set mathtext (e.g. the "m$^{-2}$" density unit) in
#: Arial too. With matplotlib's default ``mathtext.fontset`` ("dejavusans")
#: those glyphs are embedded as DejaVu Sans, which the paper copies contain
#: and which the repository's Arial-only rule forbids.
RC_ARIAL_MATHTEXT = {
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial", "mathtext.sf": "Arial",
    "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
    "mathtext.fallback": None,
}

#: The notebook's figure cells in order, as (cell label, rcParams update it
#: leaves behind). Cells that do not touch rcParams carry ``None``.
NOTEBOOK_RC_SEQUENCE = (
    ("trajectories_order_by_density_grid", None),       # cell 12
    ("mean_vectors_order_by_density_grid", None),       # cell 13
    ("order_density_trajectories", RC_SYNTHETIC),       # cell 14 (not drawn here)
    ("order_density_pairwise_trajectories_only", RC_SYNTHETIC),  # cell 15
    ("order_density_alignment_screening", None),        # cell 20 (not drawn)
    ("order_density_model_selection", None),            # cell 28 (not drawn)
    ("order_density_alignment", RC_ALIGNMENT),          # cell 36 (not drawn)
    ("order_density_elpd0", RC_ALIGNMENT),              # cell 37 (not drawn)
    ("order_density_polar_pdfs_grid", RC_SMALL),        # cell 38
    ("order_density_coefficients", RC_SMALL),           # cell 39 (not drawn)
    ("order_density_model_selection_and_coefficients", RC_SELECTION),  # cell 40 (not drawn)
    ("order_density_alignment_ppc_bootstrap", RC_PPC_BOOTSTRAP),  # cell 41
    ("order_density_cell_ppc_dots", RC_46_49),          # cell 42
    ("order_density_individual_cell_ppc", RC_46_49),    # cell 43
)

#: Figures drawn here: file stem -> (plot function name, inputs it takes).
FIGURES = {
    "order_density_pairwise_trajectories_only": ("plot_order_density_pairwise_trajectories", ()),
    "trajectories_order_by_density_grid": ("plot_trajectory_grid", ("merged_df",)),
    "mean_vectors_order_by_density_grid": ("plot_mean_vector_grid", ("merged_df",)),
    "order_density_polar_pdfs_grid": ("plot_polar_pdfs", ("idata", "df")),
    "order_density_alignment_ppc_bootstrap": ("plot_alignment_ppc_bootstrap", ("idata", "df")),
    "order_density_cell_ppc_dots": ("plot_cell_ppc_dots", ("idata", "df")),
    "order_density_individual_cell_ppc": ("plot_individual_ppc", ("idata", "df")),
}
#: The seeds the plot/posthoc functions use with the notebook's arguments.
SEEDS = {
    "order_density_pairwise_trajectories_only": {"cell_rng": "123 + 1000*row + 10*col"},
    "order_density_polar_pdfs_grid": {"polar_pdf_stats": 123},
    "order_density_alignment_ppc_bootstrap": {"data_cell_bootstrap": 123},
    "order_density_cell_ppc_dots": {"data_cell_bootstrap": 123, "model_cell_ppc": 2025},
    "order_density_individual_cell_ppc": {"individual_ppc.boot_seed": 123,
                                          "individual_ppc.ppc_seed": 2025},
    "notebook_global": {"np.random.seed": NOTEBOOK_SEED},
}
# The former script name, kept so the PDFs stay byte-identical.
PDF_CREATOR = "unwrap notebooks/locust_density_supplement_figures.py"


def supp_sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def verify_inputs(data_root, needed):
    """Check every needed input against :data:`SUPP_INPUT_HASHES`; also refuse
    unpinned parquet parts, which ``load_locust_marching`` would read."""
    data_root = Path(data_root)
    problems = []
    for rel in needed:
        path = data_root / rel
        if not path.is_file():
            problems.append(f"missing: {path}")
            continue
        got = supp_sha256(path)
        if got != SUPP_INPUT_HASHES[rel]:
            problems.append(f"sha256 mismatch: {path}: {got} != {SUPP_INPUT_HASHES[rel]}")
    if any(r in STEP_FILES for r in needed):
        present = {f"density_order/{p.name}" for p in (data_root / "density_order").glob("*.parquet")}
        extra = sorted(present - set(STEP_FILES))
        if extra:
            problems.append(f"unpinned parquet parts present: {extra}")
    if problems:
        raise SystemExit("input check failed (unwrap-data " + SUPP_DATA_REVISION + "):\n  "
                         + "\n  ".join(problems))


def supp_resolve_fonts(directory=None, family="Arial"):
    if directory is not None:
        for path in font_manager.findSystemFonts(fontpaths=[str(directory)]):
            font_manager.fontManager.addfont(path)
    fonts = {}
    for weight in ("normal", "bold"):
        try:
            path = font_manager.findfont(font_manager.FontProperties(family=family, weight=weight),
                                         fallback_to_default=False)
        except ValueError as exc:
            raise SystemExit(f"{family} unavailable; supply the font files with --font-dir") from exc
        if font_manager.FontProperties(fname=path).get_name() != family:
            raise SystemExit(f"{family} resolved to {path}, which is not {family}")
        fonts[weight] = {"file": Path(path).name, "sha256": supp_sha256(path)}
    return fonts


def code_revision():
    def git(*args):
        try:
            return subprocess.run(["git", "-C", str(ROOT), *args], check=True,
                                  capture_output=True, text=True).stdout.strip()
        except (OSError, subprocess.CalledProcessError):
            return None
    dirty = git("status", "--porcelain", "--", *CODE_FILES)
    return {
        "repository": "jgraving/unwrap",
        "commit": git("rev-parse", "HEAD"),
        "code_files_modified_vs_commit": None if dirty is None else bool(dirty),
        "code_files_sha256": {rel: supp_sha256(ROOT / rel) for rel in CODE_FILES},
    }


def step_cache_key():
    h = hashlib.sha256()
    for rel in STEP_FILES:
        h.update(f"{rel}={SUPP_INPUT_HASHES[rel]}\n".encode())
    for rel in ("notebooks/locust_marching/figures.py",
                "notebooks/locust_marching/data.py", "unwrap/preprocess.py"):
        h.update(f"{rel}={supp_sha256(ROOT / rel)}\n".encode())
    for pkg in ("numpy", "pandas", "pyarrow", "scipy"):
        h.update(f"{pkg}={importlib.metadata.version(pkg)}\n".encode())
    return h.hexdigest()[:16]


def read_raw_tracks(data_root):
    """The columns of ``unwrap.datasets.load_locust_marching(data_root)`` that
    ``rediscretize_locust_marching`` reads (X, Y, fname, order, density), in
    the same row order (sorted parts, concatenated), with the repeated
    columns stored as categoricals. The full table peaks near 6 GB; this one
    near 4 GB. The re-discretized step table built from it is identical
    (``pandas.testing.assert_frame_equal(..., check_exact=True)``) to the one
    built from ``load_locust_marching`` (checked on unwrap-data e1fb83f9)."""
    import ctypes
    import pandas as pd
    from pandas.api.types import union_categoricals
    import pyarrow.parquet as pq

    cols = {"X": [], "Y": [], "fname": [], "order": [], "density": []}
    for rel in STEP_FILES:  # sorted, like load_locust_marching's glob
        part = pq.read_table(Path(data_root) / rel, columns=list(cols)).to_pandas()
        for c in ("X", "Y"):
            cols[c].append(part[c].to_numpy())
        for c in ("fname", "order", "density"):
            cols[c].append(pd.Categorical(part[c]))
        del part
    try:
        ctypes.CDLL("libc.so.6").malloc_trim(0)
    except OSError:
        pass
    data = {}
    for c in list(cols):
        parts = cols.pop(c)
        data[c] = np.concatenate(parts) if c in ("X", "Y") else union_categoricals(parts)
        del parts
    return pd.DataFrame(data, copy=False)


def load_steps(data_root, use_cache=True):
    """The notebook's ``merged_df`` (``rediscretize_locust_marching`` of the
    raw tracks, see :func:`read_raw_tracks`). Returns (merged_df, cache
    record)."""
    import pandas as pd
    from locust_marching.data import rediscretize_locust_marching

    cache_file = STEP_CACHE / f"merged_df_{step_cache_key()}.pkl"
    if use_cache and cache_file.is_file():
        merged_df = pd.read_pickle(cache_file)
        return merged_df, {"path": str(cache_file.relative_to(ROOT)), "hit": True}
    dfXY = read_raw_tracks(data_root)
    merged_df = rediscretize_locust_marching(dfXY, n_jobs=4)
    del dfXY
    record = {"path": None, "hit": False}
    if use_cache:
        STEP_CACHE.mkdir(parents=True, exist_ok=True)
        tmp = cache_file.with_suffix(".tmp")
        merged_df.to_pickle(tmp)
        tmp.replace(cache_file)
        record["path"] = str(cache_file.relative_to(ROOT))
    return merged_df, record


def load_fit(data_root):
    from unwrap import fit_cache
    os.environ[fit_cache.ENV_DIR] = str(Path(data_root) / "fit_cache")
    from locust_marching import fit
    return fit_cache.load_snapshot(FIT_NAME, expect=fit.final_meta())


def reset_rc(plots, stem):
    """Notebook style state just before the cell that draws ``stem``."""
    mpl.rcdefaults()
    mpl.rcParams["backend"] = "Agg"
    plots.set_style()
    mpl.rcParams.update(RC_ARIAL_MATHTEXT)
    for label, update in NOTEBOOK_RC_SEQUENCE:
        if label == stem:
            return
        if update:
            mpl.rcParams.update(update)
    raise KeyError(stem)


def main_supplements(argv=None):
    parser = argparse.ArgumentParser(description=SUPPLEMENTS_DOC.split("\n\n")[0])
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--data-root", type=Path, default=None,
                        help="unwrap-data checkout at revision " + SUPP_DATA_REVISION
                             + " (holds fit_cache/ and density_order/); required "
                               "unless only the synthetic figure is drawn")
    parser.add_argument("--font-dir", type=Path)
    parser.add_argument("--only", default=None,
                        help="comma-separated figure stems or file names to draw (default: all)")
    parser.add_argument("--no-step-cache", action="store_true",
                        help="re-discretize the raw tracks instead of using the derived cache")
    args = parser.parse_args(argv)

    if args.only:
        wanted = [s.strip().removesuffix(".pdf") for s in args.only.split(",") if s.strip()]
        unknown = [s for s in wanted if s not in FIGURES]
        if unknown:
            parser.error(f"unknown figure(s) {unknown}; choose from {list(FIGURES)}")
    else:
        wanted = list(FIGURES)
    order = [label for label, _ in NOTEBOOK_RC_SEQUENCE if label in wanted]
    needs = {inp for stem in order for inp in FIGURES[stem][1]}
    needed_files = []
    if "merged_df" in needs or "df" in needs:
        needed_files += STEP_FILES
    if "idata" in needs:
        needed_files += FIT_FILES
    if needed_files:
        if args.data_root is None:
            parser.error("--data-root is required for " + ", ".join(
                s for s in order if FIGURES[s][1]))
        verify_inputs(args.data_root, needed_files)

    fonts = supp_resolve_fonts(args.font_dir)

    from locust_marching import fit, plots, posthoc

    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)

    def save(fig, save_flag, save_path, transparent=False):
        """``plots._save`` with deterministic PDF metadata,
        writing into ``--output-dir`` (same arguments as
        ``unwrap.plots.save_figure``: 300 dpi, tight bbox, 0.01 in pad)."""
        if not save_flag:
            return
        p = out / (Path(save_path).stem + ".pdf")
        fig.savefig(p, dpi=300, bbox_inches="tight", pad_inches=0.01,
                    transparent=transparent,
                    metadata={"CreationDate": None, "Creator": PDF_CREATOR})
        print(f"Saved figure to: {p}")

    plots._save = save

    inputs = {"merged_df": None, "df": None, "idata": None}
    timings, cache_record = {}, None
    t0 = time.perf_counter()
    if "merged_df" in needs or "df" in needs:
        inputs["merged_df"], cache_record = load_steps(args.data_root, not args.no_step_cache)
        if "df" in needs:
            inputs["df"] = posthoc.fit_table(inputs["merged_df"])
        timings["load_steps"] = time.perf_counter() - t0
    if "idata" in needs:
        t1 = time.perf_counter()
        inputs["idata"] = load_fit(args.data_root)
        timings["load_fit"] = time.perf_counter() - t1

    outputs = {}
    for stem in order:
        func_name, takes = FIGURES[stem]
        reset_rc(plots, stem)
        np.random.seed(NOTEBOOK_SEED)
        t1 = time.perf_counter()
        getattr(plots, func_name)(*(inputs[k] for k in takes),
                                  save_path=f"figures/locust/{stem}.pdf")
        plt.close("all")
        timings[stem] = time.perf_counter() - t1
        path = out / f"{stem}.pdf"
        if not path.is_file():
            raise SystemExit(f"{func_name} did not write {path}")
        outputs[path.name] = supp_sha256(path)
        print(f"{stem}: {timings[stem]:.1f} s")

    provenance = {
        "script": "notebooks/locust_marching/figures.py supplements",
        "notebook": "notebooks/locust_marching/locust_marching.ipynb",
        "data": {
            "repository": DATA_REPO,
            "revision": SUPP_DATA_REVISION,
            "files_sha256": {rel: SUPP_INPUT_HASHES[rel] for rel in needed_files},
            "fit": FIT_NAME if "idata" in needs else None,
            "fit_metadata": fit.final_meta() if "idata" in needs else None,
        },
        "derived_cache": None if cache_record is None else {
            "kind": "re-discretized step table (merged_df)",
            "key": step_cache_key(),
            "rows": int(len(inputs["merged_df"])),
            "animals": int(inputs["merged_df"]["animal_id"].nunique()),
        },
        "figures": {stem: {"function": f"locust_marching.plots.{FIGURES[stem][0]}",
                           "inputs": list(FIGURES[stem][1]),
                           "fit": FIT_NAME if "idata" in FIGURES[stem][1] else None,
                           "seeds": SEEDS.get(stem, {})} for stem in order},
        "seeds": SEEDS,
        "outputs_sha256": outputs,
        "code": code_revision(),
        "fonts": {"family": "Arial", "files": fonts},
        "environment": {
            "python": platform.python_version(),
            **{pkg: importlib.metadata.version(pkg) for pkg in
               ("numpy", "pandas", "scipy", "matplotlib", "arviz", "xarray", "pyarrow",
                "joblib")},
        },
        "rc_overrides_not_in_notebook": RC_ARIAL_MATHTEXT,
        "pdf_metadata": {"CreationDate": None, "Creator": PDF_CREATOR},
    }
    (out / f"{SUPP_STEM}.json").write_text(json.dumps(provenance, indent=2, sort_keys=True) + "\n")
    print("timings (s):", json.dumps({k: round(v, 1) for k, v in timings.items()}))
    return 0


SUBCOMMANDS = ("composite", "supplements")


def main(argv=None):
    """``figures.py [composite|supplements] ...``; without a subcommand the
    composite is drawn (the former ``locust_density_figure.py``)."""
    argv = list(sys.argv[1:] if argv is None else argv)
    command = argv.pop(0) if argv and argv[0] in SUBCOMMANDS else "composite"
    return (main_supplements if command == "supplements" else main_composite)(argv)


if __name__ == "__main__":
    raise SystemExit(main())
