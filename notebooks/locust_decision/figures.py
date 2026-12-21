"""Paper figures of the locust decision study, one CLI::

    python notebooks/locust_decision/figures.py [composite] [--output-dir DIR] ...
    python notebooks/locust_decision/figures.py supplements --output-dir DIR ...

``composite`` (the default) draws ``locust_circ_stats_figure`` and
``supplements`` the three supplementary figures (see the section of that
name below). Both read the pinned fits and never refit.

Programmatic reconstruction of the locust circular-statistics composite
figure, extended with a third row and with the panel letters following the
figure's own flow of information: setup (a), model selection (b) and
predictive check (c), then the hypothesis test at three levels (d, e, f).
The reference page drew its four panels as a, b, c (bottom left, empty
here), d; the panels it drew as c and d are d and e here, with their
measured geometry kept - the two columns' axes rectangles draw narrower,
at the measured centres (see the layout block).

Panels:
  a. Virtual-swarm schematic, rebuilt from the reference artwork geometry
     (``notebooks/assets/locust_circ_stats/``: the virtual-swarm sprite PNG
     plus the image placements, vector paths and text spans extracted from
     the reference PDF, replayed through matplotlib).
  b. LOO ELPD comparison - the house ``plot_loo_elpd`` panel, drawn onto the
     composite page by the house function itself (see ``_house_panel``).
  c. Predictive check as a pair of polar plots, one per model: each model's
     replicated posterior-predictive direction density against the observed
     bootstrap KDE (drawn solid; dashed is the uniform reference on this
     page), on d's polar axes and radius convention, KDE estimate only. The
     house twin is ``plot_predictive_models_polar``.
  d. Hypothesis testing, predictive density - the bimodal fit's
     posterior-predictive direction density (``posthoc
     .population_validation_stats``, solid line over a tinted band, drawn
     over the uniform reference) with the two
     hypothesis densities of panel e marked at their directions against the
     uniform reference (the dashed circle), plus the optic-flow and
     vectorial-encoding arrows.
  e. Hypothesis testing, population level - the house ``plot_hypothesis_density``
     panel, drawn onto the composite page.
  f. The same hypothesis test as e, per animal: each animal's mean
     predictive density at the two hypotheses (the geometric mean of its
     per-draw predictive density) as a swarm, one dot per animal. The house
     twin is ``plot_hypothesis_density_swarm``.

Data and fits: trajectories from ``unwrap-data`` through
``unwrap.datasets.load_locust_decision`` + ``rediscretize_parallel``; the
bimodal and unimodal fits load from the pinned fit cache in the same
repository (``fit_cache/locust_direction_{bimodal,unimodal}.nc``). The
models are rebuilt only to attach the per-observation log-likelihood the
LOO/ELPD post-hoc reads (PyMC 6 replacement for ``idata_kwargs=
{"log_likelihood": True}``), mirroring notebook cells 10 and 14.

The page is 900 x 844 pt, drawn in PDF points through a full-page stage axes;
positions/colors/sizes reproduce the reference layout for the panels the
reference page has (a, b and the two hypothesis panels, here d and e), which
fill its 900 x 600 pt - panel b and the right column's axes are drawn narrower
than measured, centred on the measured centres - and the predictive-check pair
(c) and the individual hypothesis panel (f) fill a third row that starts 44 pt
under the reference page's second row, and the page height shrinks with the
row. Panel a is replayed at 0.85 of the reference size, to fit its
"Experimental design" title above the artwork. The composite
being matched is the manuscript's figure, so it is called the reference figure
- and its PDF the reference PDF - throughout. Saves to
``figures/locust/locust_circ_stats_figure.pdf``.

``--snapshot-dir`` (default ``assets/locust-circ-stats``) additionally writes
the review snapshots - PDF, PNG, SVG, a self-contained HTML review page and a
provenance JSON - the same set the beetle publication figure ships, so the
rendered figure can be reviewed straight from the pull request.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import math
import os
import pathlib
import platform
import shutil
import re
import subprocess
import sys

import matplotlib as mpl

# Headless rendering for the command line; in a notebook kernel (which
# imports this module for the paper panels) keep the inline backend.
if "ipykernel" not in sys.modules:
    mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.figure import Figure
from matplotlib.patches import PathPatch, Polygon
from matplotlib.path import Path
from matplotlib.transforms import Affine2D

import numpy as np
import pandas as pd
import pymc as pm
import arviz as az
import PIL.Image
import PIL.ImageChops

HERE = pathlib.Path(__file__).resolve().parent   # notebooks/locust_decision
NB = HERE.parent                                 # notebooks/
REPO = NB.parent
sys.path.insert(0, str(NB))

import unwrap  # noqa: E402
from unwrap import fit_cache, pinned  # noqa: E402

from locust_decision import fit, models  # noqa: E402
from locust_decision import plots, posthoc  # noqa: E402

ASSETS = NB / "assets" / "locust_circ_stats"
PAGE_W, PAGE_H = 900.0, 844.0  # PDF points, origin top-left (the reference's
# 900 x 600 plus a third row raised into the whitespace under its second row,
# then trimmed to keep the bottom margin in step with the top as the row's
# content rose; see ROW_3_TOP below)
#: The reference PDF's own height. Panel a's photo placements are recorded in
#: that page's bottom-left space, so they are flipped against it rather than
#: against this (taller) page.
REF_PAGE_H = 600.0

#: Text family for the whole page; ``--font-family`` overrides it (for
#: example "Liberation Sans", which shares Arial's metrics, where Arial is
#: not installed).
FONT_FAMILY = "Arial"

#: review snapshots, in the same shape as ``assets/beetles-publication``
SNAPSHOT_DIR = REPO / "assets" / "locust-circ-stats"
STEM = "locust_circ_stats_figure"
CAPTION = (
    "Locust circular statistics. (a) Lateral virtual swarms presented to a marching "
    "locust. (b) Leave-one-out expected log predictive density of the bimodal "
    "and unimodal course models (+/- one standard error). Influential steps in "
    "the unimodal fit (48 with Pareto k above 0.7) limit the precision of this "
    "comparison. (c) Predictive check, "
    "one polar plot per model: each model's replicated posterior-predictive "
    "direction density (von Mises KDE, median and pointwise 90% HDI band) against the "
    "observed bootstrap KDE (solid line). (d) The hypothesis test on the "
    "predictive-density scale: the bimodal model's posterior-predictive "
    "direction density (solid line over a tinted band) and the optic-flow (forward) and "
    "vectorial-encoding (sideways) hypothesis densities marked at their "
    "directions against the uniform reference, as the dashed circle. (e) The "
    "same test in numbers: population posterior-predictive density at the "
    "hypothesized directions against the uniform reference. (f) The test of e "
    "taken down to the individual: each animal's mean predictive density at "
    "the hypothesized directions - the geometric mean of its per-draw "
    "predictive density - one dot per animal, against the "
    "uniform reference (open markers: the pooled values)."
)

# ---------------------------------------------------------------------------
# layout and type (measured from the reference PDF, in pt)
# ---------------------------------------------------------------------------
#: The reference page measures b's forest axes (146.2, 401.8, 284.8, 98.0) and
#: the right column's axes (577.2, 401.8, 296.0, 97.9).  Both are drawn
#: narrower - two forest rows and two dots read lost across 285-296 pt, and
#: the wide axes pull the titles and row labels apart from the marks - at the
#: same centres: e and f are 260 pt wide, and b now takes the same 260.  f
#: takes e's width (it is the same test on the same rows), and 260 is the
#: narrowest it can be without the swarm's dense vectorial-encoding stack
#: gaining a row (the packing is done in points, so a narrower axes means
#: fewer dots per row); b needs 260 to spread its ELPD tick labels, which
#: crowd at the previous 226 (a 17 pt label is 46 pt wide).  b keeps the
#: reference page's measured axes centre (285): centring it on the page's
#: title axis (LEFT_TITLE_X, 262.5, below) would drag its widest row label,
#: "(Vec. encoding)", to 6 pt off the page edge - tighter than the
#: reference page itself (about 20) - so its title aligns with the column's
#: titles while its axes sit where the reference put them.
PANEL_B = (155.0, 401.8, 260.0, 98.0)   # axes rectangle (x, y_top, w, h)
PANEL_D = (595.2, 401.8, 260.0, 97.9)
#: centre x of the right-hand column's plots (panels d's polar, e's axes and
#: f's swarm all share it, and so do their titles).  e and f derive it from
#: their axes rectangles (narrower than the reference's, but centred on the
#: measured centre); d's polar is moved from the reference page's centre
#: (615.1, 206.3) to sit under them.
PLOT_COLUMN_CX = PANEL_D[0] + 0.5 * PANEL_D[2]          # 725.2
POLAR_CENTER = (PLOT_COLUMN_CX, 206.3)                  # polar center
POLAR_R_OUT = 118.7                                     # outer grid circle radius (r = 1.0)

#: The reference page centred panel a's artwork on its left-hand text
#: annotation, which reads left of the panels below it.  Here it centres on
#: its own title's predecessor: the artwork's measured ink centroid - photo
#: edges, vector paths and labels, from the rendered page - sits at 272.5
#: when drawn at DX = 40, i.e. 23.5 pt right of 249, so it draws shifted
#: 16.5 pt right.  (The page's titles centre on LEFT_TITLE_X, below; the
#: artwork stays where it reads best, it does not chase the titles.)  The
#: artwork's bounding box, not the ink, spans x = 41.4-376.6, centre 209.
PANEL_A_DX = 16.5
#: Panel a also draws 0.85 of its reference size, scaled about the centre of
#: the measured content (x = 209, before the shift) and its bottom edge
#: (y = 348, where the lower "Virtual swarm" label sits): the panel now
#: carries a title of its own ("Experimental design", at the same offset above
#: the row as every other title), and the scale is what makes room for it
#: without lifting the artwork off the row it shares with panel d.  Photo
#: sampling, stroke widths and the artwork's own text scale with it; the
#: scaled content spans x = 83.0-368.0 and y = 67.9-348.
PANEL_A_SCALE = 0.85
PANEL_A_CX = 209.0
PANEL_A_BOTTOM = 348.0

#: The reference page is 900 x 600 pt and carries the reference figure's four
#: panels. This figure tells a longer story, so the page grows by a third row
#: and the letters follow the flow of information rather than the reference
#: page's order:
#:
#:   left column   a setup, b model selection, c predictive check (a pair of
#:                 polar plots, one per model)
#:   right column  d, e, f: the same hypothesis test at three levels -
#:                 predictive density at the hypotheses (polar), the two
#:                 hypotheses compared at population level, then at individual
#:                 level
#:
#: So the panels the reference page drew as c and d are letters d and e here.
#: Their internal geometry - radii, ticks, weights - is kept exactly as
#: measured (the axes rectangles are narrower, see above); the two things that
#: move are where the content sits inside its column (panel a shifts right by
#: PANEL_A_DX, panel d's polar right to PLOT_COLUMN_CX, so each lines up with
#: the panels below it).  Only c (a pair of polars, where the reference page
#: had nothing) and f (panel e's inset, taller, because the swarm needs the
#: height for its stacks) are new.
#:
#: The third row starts 197.3 pt under the reference page's second row, not
#: its old 241.3: the reference page has nothing below y = 545 (b and e's
#: axis labels), so the extra 100 pt the taller page gave the row read as a
#: hole on this page.  Lifting the row 44 pt closes the gap between the two
#: rows' content from 68 pt to 24 pt, and PAGE_H shrinks with it, keeping the
#: bottom margin in step with the top ones.
ROW_3_TOP = 556.0
ROW_3_H = PAGE_H - ROW_3_TOP
#: where the reference page's second row starts (the y of its b. and d.
#: letters); panel e sits 43.1 pt below it, and panel f the same below row three
ROW_2_TOP = 358.743
PANEL_F_INSET_Y = PANEL_D[1] - ROW_2_TOP

#: The swarm's dots. ``SWARM_DOT_PT`` is the drawn diameter in points and
#: ``SWARM_PACK_GAP`` the packing clearance as a multiple of it: at gap 1.0 the
#: dots only just touch, and the densely-populated vectorial-encoding row - all
#: 52 animals crowded between 0.15 and 0.5 - merges into a solid block of
#: squares.
#: PANEL_F's height is set from the packing itself at draw time (see build):
#: the house function works in points, so any other height draws a packing it
#: did not compute.
SWARM_DOT_PT = 4.5
SWARM_PACK_GAP = 1.25
#: PANEL_F's y is only the seed for the house call's 1 pt starter box; build
#: re-places the axes once the packing sets its height, centring the axes box
#: on the polar pair's centres (PANEL_F_CENTER_Y, below the pair's constants)
#: so f sits level with the plots it is paired with in c.
PANEL_F = (PANEL_D[0], ROW_3_TOP + PANEL_F_INSET_Y, PANEL_D[2], 1.0)

#: The predictive-check pair: one polar per model, each showing that model's
#: replicated posterior-predictive heading density against the observed KDE, so
#: the reading is "does each model reproduce the data's shape", one model at a
#: time.  They are much smaller than panel d's polar (68 pt against 118.7)
#: because the two have to share the page's left half with their horizontal
#: tick labels: the left "±180°" label (43 pt wide at this type size) has to
#: start at the same 30-odd pt margin as the panel letters, the right "0°"
#: label has to stop short of panel f's row labels (x ~ 472), and the left
#: polar's "0°" has to clear the right polar's "±180°" in the middle.
POLAR_PAIR_R_OUT = 68.0
POLAR_PAIR_CENTRES = ((152.0, ROW_3_TOP + 159.0), (373.0, ROW_3_TOP + 159.0))
#: the row's content centre: panel f's axes box centres on it, so the swarm
#: sits at the same height as the two polars
PANEL_F_CENTER_Y = POLAR_PAIR_CENTRES[0][1]
#: the "Data" key under the pair, centred on the pair's centre (262.5) as a
#: block; the key's y leaves ~6 pt under the polars' lowest ink (the "-90 deg"
#: tick labels, 797.2) so it reads as the polars' key rather than a caption
#: of its own floating in the row
POLAR_PAIR_DATA_KEY = (262.5, ROW_3_TOP + 253.5)

#: Titles and panel letters.  The reference page's letters and titles come out
#: of ``panel_a.json`` in Helvetica Neue at the reference's weight; they are
#: filtered at draw time and redrawn here, because the flow - and the titles
#: themselves - are ours: the hypothesis panels are named by what they do
#: (predictive density at the hypothesized directions, then the test at
#: population and individual level), and panel a gets a title of its own,
#: "Experimental design", centred over the scaled artwork.  Style as the
#: reference: 32 pt bold letters and 17 pt titles at 13.74 and 21.465 pt from
#: the row top - but bold, matching the bat composite's panel titles.  Every
#: title keeps that 21.465 offset from its row top, which is what puts it on
#: its letter's baseline (the letter's own 13.74 cap sits ~3 pt lower, as on
#: the reference page); the left column's titles centre on the shared
#: LEFT_TITLE_X - the c pair's centre, so the three left-column titles
#: stack in one line.  The plots under them keep their own centres (the
#: artwork's ink, b's measured axes centre): only the titles align.
LEFT_TITLE_X = 0.5 * (POLAR_PAIR_CENTRES[0][0] + POLAR_PAIR_CENTRES[1][0])  # 262.5
PANEL_TITLES = (
    ("Experimental design", LEFT_TITLE_X, 21.465),
    ("Model selection", LEFT_TITLE_X, ROW_2_TOP + 21.465),
    ("Predictive check", LEFT_TITLE_X, ROW_3_TOP + 21.465),
    # d's title is the one long name of the six; kept at the page's type size
    # it would run past the right page edge, so it goes on two lines and
    # starts at the top of its panel letter (12.639) instead of the title
    # offset - the two lines sit as a block opposite the polar's 90 degree
    # tick label below them.
    ("Predictive density at\nhypothesized directions", PLOT_COLUMN_CX, 12.639),
    ("Population-level hypothesis testing", PLOT_COLUMN_CX, ROW_2_TOP + 21.465),
    ("Individual-level hypothesis testing", PLOT_COLUMN_CX, ROW_3_TOP + 21.465),
)
PANEL_LETTERS = (
    ("a.", 31.823, 13.743),
    ("b.", 30.948, ROW_2_TOP + 13.74),
    ("c.", 31.823, ROW_3_TOP + 13.74),
    ("d.", 459.922, 12.639),
    ("e.", 459.047, ROW_2_TOP + 13.74),
    ("f.", 459.047, ROW_3_TOP + 13.74),
)
#: the reference page's own letters and titles, filtered out of the panel-a
#: spans so only the labels inside its artwork ("Virtual swarm", "Optic flow",
#: ...) are replayed as drawn
SPAN_DROP_TEXTS = {"a.", "b.", "c.", "d.", "Model selection",
                   "Population-level predictive check", "Hypothesis testing"}
TITLE_SZ, LETTER_SZ = 17.0, 32.0
EDGE_RADIUS = 0.5                       # density zero, on the reference circle

#: The value axis the swarm is packed against: the mean predictive density
#: itself (each animal's ELPD exponentiated), on the same plain linear scale
#: as panel e.  The packing clearance is SWARM_DOT_PT * SWARM_PACK_GAP
#: (above), so the dots stay legible however the panel is laid out; the axis
#: limits only fix the scale the packing is measured on, so they are passed
#: to the house function rather than set afterwards.  The limit left of 0
#: clears the leftmost animal's dot (0.0025) off the axis edge; the labels
#: run 0.1 to 0.5, the pitch they get at 260 pt wide. The right limit clears
#: the rightmost animal's dot (0.548 on the pinned fits) by the same margin.
PANEL_F_XLIM = (-0.015, 0.565)
PANEL_F_XTICKS = [0.1, 0.2, 0.3, 0.4, 0.5]

#: The reference page carries heavier type and lines than a standalone house
#: panel: tick caps measure 12.2 pt tall (Arial cap height 0.716 em -> ~17 pt),
#: spines/ticks/error bars 2.09 pt, ticks 6.3 pt long. Scaling the house
#: rcParams (8 pt / 1.0 pt) by those measured numbers is what makes the
#: house panels sit on the same visual scale as panel a.
TYPE_SZ = 17.0
LEGEND_SZ = 15.0
KEY_SZ = 13.0   # the predictive-check pair's centre labels and "Data" key
LINE_W = 2.09
TICK_LEN = 6.3
MARK_SCALE = 2.09   # marker/cap/elinewidth factor in the reference figure's dots

#: axis ticks as printed in the reference figure. The pads reproduce that
#: figure's margins from the plotted statistics: panel b's whisker extents
#: sit 10 ELPD inside the axis (reference left/right edges -3549.6/-3355.7
#: against whiskers at -3540.8/-3365.2), panel d's 0.0115 density units
#: inside (0.0462/0.3152 against 0.0576/0.3034).
#: b's ELPD axis is fitted to the plotted LOO values, not pinned: the
#: whiskers set the range (PANEL_B_PAD past each end) and the labels sit on
#: round values, at most PANEL_B_MAX_TICKS of them, spread across the axis
#: (``_round_ticks``) - a 17 pt label is 46 pt wide, so more than three
#: crowd the 260 pt axes.  A refit that moves the ELPDs therefore cannot
#: strand the marks off the labelled range.
PANEL_B_PAD = 10.0
PANEL_B_MAX_TICKS = 3
PANEL_B_TICK_STEPS = (10.0, 20.0, 25.0, 50.0, 100.0, 200.0, 250.0, 500.0, 1000.0)
PANEL_D_XTICKS = [0.1, 0.2, 0.3]
PANEL_D_PAD = 0.0115
#: the gap from panel e's dashed uniform line to its rotated "Uniform" label,
#: in density units: the house default (0.01) is sized for the house axis and
#: prints ~4 pt clear of the line, which reads as touching at this page's
#: width; 0.017 puts it ~10 pt off
PANEL_E_UNIFORM_OFF = 0.017

#: dash rhythm of panel d's dashed "Uniform" reference line, measured off the
#: reference PDF (7.74 pt on, 3.35 pt off at a 2.09 pt stroke)
UNIFORM_DASH = (7.74302, 3.3483332)


# ---------------------------------------------------------------------------
# data + cached fits
# ---------------------------------------------------------------------------
def load_data():
    """The notebook's modelling table (:func:`fit.load_steps`)."""
    return fit.load_steps()


def build_models(df):
    """The notebook's two model graphs (:mod:`models`), rebuilt
    so the cached draws can be scored for log-likelihood."""
    return models.build_models(df)


def load_fits(model_bimodal, model_unimodal):
    """Load the pinned bimodal/unimodal fit snapshots from unwrap-data
    and attach the per-observation log-likelihood."""
    data_root = pathlib.Path(os.environ.get("UNWRAP_DATA_ROOT",
                                            str(pathlib.Path.home() / ".cache" / "unwrap-data")))
    os.environ["UNWRAP_PY_FIT_CACHE"] = "1"
    os.environ["UNWRAP_PY_FIT_CACHE_DIR"] = str(data_root / "unwrap-data" / "fit_cache")

    out = []
    for name, model in (("locust_direction_bimodal", model_bimodal),
                        ("locust_direction_unimodal", model_unimodal)):
        snap = fit_cache.load_snapshot(name)
        idata = az.from_netcdf(snap) if not isinstance(snap, az.InferenceData) else snap
        with model:
            idata = pm.compute_log_likelihood(idata, progressbar=False)
        out.append(idata)
    return out


# ---------------------------------------------------------------------------
# panel a: replay the reference artwork geometry
# ---------------------------------------------------------------------------
def _path_from_items(items):
    """Turn extracted PDF path items into a matplotlib Path.

    PDF path construction is continuous: every segment starts where the
    previous one ended and only a discontinuity (or a ``re``/``qu`` box)
    opens a new subpath. Emitting a fresh ``MOVETO`` per segment would
    break closed outlines (the black locust, the arrow heads) into
    non-fillable slivers.
    """
    verts, codes = [], []
    cur = None

    def move_to(x, y):
        if cur is None or abs(x - cur[0]) > 0.01 or abs(y - cur[1]) > 0.01:
            verts.append((x, y))
            codes.append(Path.MOVETO)

    for item in items:
        kind = item[0]
        if kind == "l":
            (x0, y0), (x1, y1) = item[1], item[2]
            move_to(x0, y0)
            verts.append((x1, y1))
            codes.append(Path.LINETO)
            cur = (x1, y1)
        elif kind == "c":
            (x0, y0), (x1, y1), (x2, y2), (x3, y3) = item[1:5]
            move_to(x0, y0)
            verts += [(x1, y1), (x2, y2), (x3, y3)]
            codes += [Path.CURVE4, Path.CURVE4, Path.CURVE4]
            cur = (x3, y3)
        elif kind == "re":
            x0, y0, x1, y1 = item[1]
            verts += [(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)]
            codes += [Path.MOVETO, Path.LINETO, Path.LINETO, Path.LINETO,
                      Path.CLOSEPOLY]
            cur = None
        elif kind == "qu":
            ul, ur, ll, lr = item[1:5]
            verts += [tuple(ul), tuple(ur), tuple(lr), tuple(ll), tuple(ul)]
            codes += [Path.MOVETO, Path.LINETO, Path.LINETO, Path.LINETO,
                      Path.CLOSEPOLY]
            cur = None
    return Path(verts, codes) if verts else None


#: resolution of the baked photo layer, as a multiple of the sprite's own
#: pixel grid (2 -> ~450 dpi at print size). The windows are stitched in
#: memory so panel a is one image with no clip rectangles.
PHOTO_OVERSAMPLE = 2.0


#: the photo background is this bright in every channel; the reference panel
#: clips each locust to its silhouette, so these pixels are made transparent
#: here (the arrows and rules behind the photos show through them).
PHOTO_BG_FLOOR = 250


def _photo_alpha(sprite, floor=PHOTO_BG_FLOOR):
    """Alpha for the sprite: 0 over the photographic background.

    The reference figure clips every placement to the locust's outline, so
    the grey flight arrows read through the gaps around the insect. Tracing
    that outline from the sprite itself is what the white background makes
    easy: the background is one bright connected region reaching the sprite
    border, so the region touching the border becomes transparent and
    anything enclosed (the pale markings on the body) stays opaque.
    """
    from scipy import ndimage

    a = np.asarray(sprite.convert("L"))
    near_white = a >= floor
    labels, _ = ndimage.label(near_white)
    border = set(labels[0, :]) | set(labels[-1, :]) | set(labels[:, 0]) | set(labels[:, -1])
    border.discard(0)
    background = np.isin(labels, list(border))
    return np.where(background, 0, 255).astype("uint8")


def _photo_layer(spec, oversample=PHOTO_OVERSAMPLE):
    """Stitch the locust photos into one RGBA layer.

    The reference panel places twelve clipped windows of a single
    virtual-swarm sprite, each window further clipped to the locust inside
    it. Compositing them here (sub-pixel positioned, transparent outside the
    insect) gives one image to draw, which reproduces the print exactly:
    matplotlib's own per-image clipping leaves a 1 px seam along every
    window edge when the PDF is rendered.

    Returns ``(layer, rect)`` with rect the layer's page rectangle
    ``(left, top, right, bottom)`` in points, top-left origin.
    """
    sprite = PIL.Image.open(ASSETS / spec["sprite"]).convert("RGB")
    alpha = PIL.Image.fromarray(_photo_alpha(sprite), mode="L")
    w_px, h_px = sprite.size

    # page-space bounds of all the windows (top-left origin).  The placements
    # are the only part of panel_a.json still in the PDF's bottom-left space,
    # so they convert against the page the artwork was read from, not against
    # this page (which is taller, panels e and f being ours).
    left = min(pl["clip"][0] for pl in spec["placements"])
    right = max(pl["clip"][0] + pl["clip"][2] for pl in spec["placements"])
    top = min(REF_PAGE_H - (pl["clip"][1] + pl["clip"][3]) for pl in spec["placements"])
    bottom = max(REF_PAGE_H - pl["clip"][1] for pl in spec["placements"])
    scale = (w_px / spec["placements"][0]["cm"][0]) * oversample   # px per pt
    size = (math.ceil((right - left) * scale), math.ceil((bottom - top) * scale))

    layer = PIL.Image.new("RGBA", size, (0, 0, 0, 0))
    for pl in spec["placements"]:
        a, _, _, d, tx, ty = pl["cm"]           # PDF user space, origin bottom-left
        cx, cy, cw, ch = pl["clip"]             # clip rectangle, same space
        # canvas pixel -> sprite pixel (the affine maps output onto input)
        sx = w_px / (a * scale)
        bx = (left - tx) * w_px / a
        sy = h_px / (d * scale)
        by = h_px * (1.0 - (REF_PAGE_H - ty - top) / d)
        coeffs = (sx, 0, bx, 0, sy, by)
        src = sprite.transform(size, PIL.Image.AFFINE, coeffs, resample=PIL.Image.BICUBIC)
        window = PIL.Image.new("L", size, 0)
        window.paste(255, (round((cx - left) * scale),
                           round((REF_PAGE_H - cy - ch - top) * scale),
                           round((cx + cw - left) * scale),
                           round((REF_PAGE_H - cy - top) * scale)))
        silhouette = alpha.transform(size, PIL.Image.AFFINE, coeffs,
                                     resample=PIL.Image.NEAREST)
        layer.alpha_composite(PIL.Image.merge(
            "RGBA", (*src.split(), PIL.ImageChops.darker(window, silhouette))))
    return layer, (left, top, right, bottom)


def draw_panel_a(ax, spec):
    """Replay the reference panel-a artwork: photo layer, vector paths, text.

    Everything shifts right by ``PANEL_A_DX`` (see the layout block): the
    reference page's artwork was centred on the text annotation at its left
    edge, and DX is what puts the artwork's measured ink centre under this
    page's title for it, "Experimental design".
    Everything also draws at ``PANEL_A_SCALE`` of the reference size, scaled
    about the measured content centre and bottom edge, which keeps the
    artwork where its title fits above it."""
    s = PANEL_A_SCALE
    off_x = PANEL_A_CX * (1.0 - s) + PANEL_A_DX
    off_y = PANEL_A_BOTTOM * (1.0 - s)
    _x = lambda v: v * s + off_x        # noqa: E731 - one-liners in a replay
    _y = lambda v: v * s + off_y

    layer, (left, top, right, bottom) = _photo_layer(spec)
    ax.imshow(np.asarray(layer),
              extent=(_x(left), _x(right), _y(top), _y(bottom)),
              origin="lower", zorder=50, interpolation="lanczos")

    for i, d in enumerate(spec["paths"]):
        p = _path_from_items(d["items"])
        if p is None:
            continue
        p = p.transformed(Affine2D().scale(s, s).translate(off_x, off_y))
        kw = dict(zorder=10 + i)
        face = "none"
        if d["fill"] is not None:
            face = tuple(d["fill"])
            if d.get("fill_opacity") is not None:
                face += (d["fill_opacity"],)
        edge = "none"
        lw = None
        if d["stroke"] is not None:
            edge = tuple(d["stroke"])
            if d.get("stroke_opacity") is not None:
                edge += (d["stroke_opacity"],)
            lw = (d.get("width") or 1.0) * s
        patch = PathPatch(p, facecolor=face, edgecolor=edge, linewidth=lw, **kw)
        cap, join = d.get("lineCap"), d.get("lineJoin")
        cap = cap[0] if isinstance(cap, list) else cap
        join = join[0] if isinstance(join, list) else join
        if cap is not None:
            patch.set_capstyle(["butt", "round", "projecting"][int(cap)])
        if join is not None:
            patch.set_joinstyle(["miter", "round", "bevel"][int(join)])
        if d.get("dashes"):
            seq = [float(v) * s for v in re.findall(r"[-\d.]+", d["dashes"])]
            if any(seq):
                patch.set_linestyle((0, seq))
        ax.add_patch(patch)

    for s_ in spec["spans"]:
        color = f"#{s_['color']:06x}"
        if s_["text"] in SPAN_DROP_TEXTS:    # letters and titles are redrawn
            continue                          # by draw_panel_titles, in our flow
        text = s_["text"].replace("\u2028", "\n")
        ax.text(_x(s_["bbox"][0]), _y(s_["bbox"][1]), text,
                fontsize=s_["size"] * s, color=color, va="top", ha="left",
                family=FONT_FAMILY,
                fontweight="bold" if "Bold" in s_["font"] else "normal",
                zorder=100)


def draw_panel_titles(stage, panels="abcdef"):
    """Panel letters and titles for the six-panel page (only those of
    ``panels``, for a page that shows one panel).

    The reference page draws its own letters and titles, and its geometry is
    replayed for panels a, b and the two hypothesis panels; the texts are
    filtered out of that replay and redrawn here, because the flow of the
    figure - and every one of the titles - is ours.  Sizes and offsets are
    the reference page's - 32 pt bold letters, 17 pt titles at 13.74 / 21.465
    pt from the row top (d's two-line title starts at the letter instead,
    see PANEL_TITLES) - but the titles are bold, as the bat composite's are.
    """
    for (text, x, y), (letter, *_) in zip(PANEL_TITLES, PANEL_LETTERS):
        if letter[0] in panels:
            stage.text(x, y, text, fontsize=TITLE_SZ, family=FONT_FAMILY, ha="center",
                       va="top", fontweight="bold", zorder=100)
    for text, x, y in PANEL_LETTERS:
        if text[0] in panels:
            stage.text(x, y, text, fontsize=LETTER_SZ, family=FONT_FAMILY,
                       fontweight="bold", ha="left", va="top", zorder=100)


# ---------------------------------------------------------------------------
# panels c and e: the polar panels, in the publication style
# ---------------------------------------------------------------------------
# strokes measured from the reference PDF (pt): model line 2.9, data line 2.9
# dashed 10.74/4.64, bands at alpha 0.25, grid circles 0.69 grey at 1.55, the
# r = 0.5 reference circle black at 0.97 and the optic-flow / vectorial-
# encoding arrows 4.0 long reaching r = 0.30.
GRID_GREY = "0.69"
GRID_LW = 1.55
MODEL_LW = 2.9
DATA_LW = 2.9
DATA_DASHES = (10.736325 / DATA_LW, 4.6427357 / DATA_LW)   # matplotlib scales by lw
BAND_ALPHA = 0.25
DATA_BAND_ALPHA = 0.12   # panels c and d: the observed band lies under its line
#: panel d's model density is a saturated member of the panel, not a ghost:
#: band at the same alpha as panel c's, and the line is solid (MODEL_LINE_ALPHA
#: 1.0 - alpha only where alpha belongs, the band).  Both draw over the dashed
#: uniform circle, which carries panel e's line weight (house 1.0 pt at
#: MARK_SCALE).
MODEL_BAND_ALPHA = 0.25
MODEL_LINE_LW = 1.6
MODEL_LINE_ALPHA = 1.0
UNIFORM_LW = MARK_SCALE
#: panel d's hypothesis markers, which draw panel e's two estimates.  Panel e
#: draws them 12.5 pt across, but there one density unit is 118.7 pt against
#: panel e's 1096: at 12.5 pt the optic-flow marker's edge would come within
#: 3.5 pt of the dashed uniform circle (centre 9.8 pt away), so it would read as
#: sitting on the reference.  10 pt keeps a 4.8 pt gap there and 4.0 pt from
#: the r = 0.5 circle.
HYP_MARK_PT = 10.0
EDGE_CIRCLE_LW = 0.97
ARROW_LW = 4.0
#: The page's arrow style, measured off the reference PDF: a 4.0 pt shaft
#: closed by a triangular head whose base and length are both 16.8 pt (panel
#: a's swarm arrows are the same shape at 3.0 pt shaft / 13.2 pt head).
#: Panel d's tips sit 47.96 pt (forward) and 50.22 / 49.97 pt (the two
#: sideways heads) out from the polar centre.  These arrows are drawn as
#: explicit paths so panel d uses panel a's arrow rather than matplotlib's
#: "-|>" head, which is blunter and shorter at the same nominal size.
ARROW_HEAD = 16.8
ARROW_TIP_R = {0.0: 47.96, np.pi / 2: 50.22, -np.pi / 2: 49.97}

#: Polar tick labels, as offsets from the polar centre measured at the
#: reference radius POLAR_R_OUT (their reference page positions are
#: (617.00, 73.56), (739.28, 204.72), (615.02, 335.00) and (492.56, 204.72)
#: about (615.1, 206.3); the nearest label edges clear the r = 1.0 grid
#: circle by 3.8-8.2 pt).  A panel with a different radius scales the offsets
#: with it.  matplotlib places polar tick labels on the grid circle, which
#: would set "±180°" on top of the 180° grid line; the house polar gets the
#: clearance by padding its label strings with spaces, too blunt a tool at
#: this type size.
POLAR_TICK_LABELS = (
    (1.90, -132.74, "center", "90°"),
    (124.18, -1.58, "left", "0°"),
    (-0.08, 128.70, "center", "−90°"),
    (-122.54, -1.58, "right", "±180°"),
)


def _page_polar_axes(fig, centre, r_out, ylim_max, tick_labels=None):
    """A polar axes on the page's grid, calibrated so that the r = 1.0 grid
    circle is a circle of ``r_out`` points about ``centre``.

    A square box is placed on the target and its size then corrected against
    the axes transform: the polar projection fits its radius to the box and
    the y limit together, so the first placement is only an estimate. The
    reference's black r = 0.5 circle (density zero), grid and tick labels come
    with it; the labels are figure text, so they clear the grid the way they do
    on the reference page.  ``tick_labels`` is a (dx, dy, ha, text) sequence in
    points from the centre; it defaults to ``POLAR_TICK_LABELS`` (measured at
    the reference radius) scaled with the radius, which suits a polar of a
    similar size - a smaller panel sharing its column should pass labels
    hugging its own circle instead."""
    ax = fig.add_axes([0, 0, 1, 1], projection="polar")
    ax.set_ylim(0, ylim_max)
    ax.set_xlim(-np.pi, np.pi)
    size = 2.0 * r_out * max(ylim_max, 1.0)
    _place(ax, (centre[0] - size / 2, centre[1] - size / 2, size, size))
    centre_pt = np.asarray(ax.transData.transform((0.0, 0.0)), dtype=float)
    rim = np.asarray(ax.transData.transform((0.0, 1.0)), dtype=float)
    r_pt = np.hypot(*(rim - centre_pt)) / fig.dpi * 72.0
    size *= r_out / r_pt
    _place(ax, (centre[0] - size / 2, centre[1] - size / 2, size, size))

    ax.grid(color=GRID_GREY, linewidth=GRID_LW)
    ax.add_artist(PathPatch(Path.circle((0, 0), EDGE_RADIUS),
                            transform=ax.transData._b, fill=False,
                            edgecolor="black", linewidth=EDGE_CIRCLE_LW))
    ax.spines["polar"].set_visible(False)
    ax.set_yticks([EDGE_RADIUS, EDGE_RADIUS + 0.5])
    ax.set_yticklabels(["", ""])
    ax.set_xticks([-np.pi / 2, 0, np.pi / 2, np.pi])
    ax.set_xticklabels(["", "", "", ""])
    ax.tick_params(axis="x", pad=-4)

    if tick_labels is None:
        scale = r_out / POLAR_R_OUT
        tick_labels = [(dx * scale, dy * scale, ha, text)
                       for dx, dy, ha, text in POLAR_TICK_LABELS]
    for dx, dy, ha, label in tick_labels:
        fig.text((centre[0] + dx) / PAGE_W,
                 (PAGE_H - (centre[1] + dy)) / PAGE_H, label,
                 ha=ha, va="center", fontsize=TYPE_SZ, zorder=8)
    return ax


def draw_hypothesis_polar(fig, trace_bimodal, df):
    """Panel d: the hypothesis test on the polar axes - the bimodal fit's
    posterior-predictive direction density (``posthoc
    .population_validation_stats``, a solid line over a tinted band, drawn
    over the uniform reference) with the two hypothesis densities of panel e
    marked at the directions they describe -
    optic flow (forward) as a blue circle at 0 degrees, vectorial encoding
    (sideways) as orange squares at both +/-90 degrees - against the uniform
    reference, which here is the dashed circle at 1/(2*pi). The markers,
    colours and shapes are panel e's, so d reads as e's polar twin; the
    intervals stay in panel e, where the scale can show them."""
    stats = posthoc.population_validation_stats(trace_bimodal, df)
    hyp = posthoc.hypothesis_density_stats(trace_bimodal)
    angles = stats["angles"]
    density_median, density_lower, density_upper = (
        stats["density_median"], stats["density_lower"], stats["density_upper"])

    ylim_max = EDGE_RADIUS + np.max(density_upper) * 1.2
    ax = _page_polar_axes(fig, POLAR_CENTER, POLAR_R_OUT, ylim_max)

    # the model's predictive density over the uniform reference: solid line,
    # tinted band, both drawn above the dashed circle (the band is where the
    # alpha lives). The panel carries no observed-data band:
    # panel c checks each model's predictive density against the data, and
    # this panel's job is where the two hypotheses sit.
    ax.fill_between(angles, EDGE_RADIUS + density_lower,
                    EDGE_RADIUS + density_upper, color=plots.BIMODAL,
                    alpha=MODEL_BAND_ALPHA, edgecolor="none", zorder=5)
    ax.plot(angles, EDGE_RADIUS + density_median, color=plots.BIMODAL,
            linewidth=MODEL_LINE_LW, alpha=MODEL_LINE_ALPHA, zorder=6)

    # the uniform reference: panel e's dashed line, as the polar twin
    ax.add_artist(PathPatch(
        Path.circle((0, 0), EDGE_RADIUS + float(hyp["p_uniform"])),
        transform=ax.transData._b, fill=False, edgecolor="black",
        linewidth=UNIFORM_LW, linestyle=(0, UNIFORM_DASH), zorder=4))

    # the hypothesis densities of panel e at their directions; the
    # perpendicular hypothesis is symmetric, so it marks both sideways axes.
    # Point estimates only: one density unit is 118.7 pt here against panel
    # e's 1096, so the +/-0.03 HDIs would be 3.6 pt long - shorter than the
    # marker - and panel e is where the intervals are read.
    centers = np.asarray(hyp["centers"], dtype=float)
    for thetas, i, color, marker in (((0.0,), 0, plots.UNIMODAL, "o"),
                                     ((-np.pi / 2, np.pi / 2), 1, plots.BIMODAL, "s")):
        ax.plot(thetas, np.full(len(thetas), EDGE_RADIUS + centers[i]), marker=marker,
                linestyle="", color=color, markersize=HYP_MARK_PT,
                markeredgecolor=color, markeredgewidth=MARK_SCALE, zorder=7)

    # optic-flow (forward, +x) and vectorial-encoding (sideways, ±y) arrows,
    # drawn in the page's own arrow style (see ARROW_HEAD) so panel d reads
    # like panel a.  They go on a page-point overlay rather than on the polar
    # axes: the measured triangle heads come out exact in page coordinates,
    # and nothing needs to survive a polar transform.
    overlay = fig.add_axes([0, 0, 1, 1], zorder=7)
    overlay.set_xlim(0, PAGE_W)
    overlay.set_ylim(PAGE_H, 0)  # top-left origin, like the panel-a stage
    overlay.set_axis_off()
    overlay.patch.set_visible(False)
    cx, cy = POLAR_CENTER
    for theta, tip_r in ARROW_TIP_R.items():
        color = plots.UNIMODAL if theta == 0.0 else plots.BIMODAL
        ux, uy = math.cos(theta), -math.sin(theta)   # page y grows downward
        nx, ny = -uy, ux                             # along the head's base
        base_r = tip_r - ARROW_HEAD
        overlay.plot([cx, cx + ux * base_r], [cy, cy + uy * base_r], color=color,
                     linewidth=ARROW_LW, solid_capstyle="butt", zorder=6)
        head = [(cx + ux * tip_r, cy + uy * tip_r)]
        for side in (1.0, -1.0):
            head.append((cx + ux * base_r + side * nx * ARROW_HEAD / 2,
                         cy + uy * base_r + side * ny * ARROW_HEAD / 2))
        overlay.add_patch(Polygon(head, closed=True, facecolor=color,
                                  edgecolor="none", zorder=6))

    # no legend: the marker colours and shapes are panel e's row labels
    # ("Optic flow" / "Vec. encoding"), directly below, and the dashed circle
    # is the same reference panel e labels.
    plotted = {
        "model_density_max": float(np.max(density_median)),
        "model_density_max_angle_deg": float(
            np.degrees(angles[int(np.argmax(density_median))])),
        "hypothesis_densities": [
            {"hypothesis": label, "at_deg": at, "density": float(center),
             "hdi_low": float(center - err[0]), "hdi_high": float(center + err[1])}
            for label, at, center, err in (
                ("optic flow (forward)", 0.0, np.asarray(hyp["centers"])[0],
                 np.asarray(hyp["xerr"])[0]),
                ("vectorial encoding (perpendicular)", 90.0,
                 np.asarray(hyp["centers"])[1], np.asarray(hyp["xerr"])[1]))
        ],
        "uniform_density_reference": float(hyp["p_uniform"]),
        "note": "observed-data band omitted; panel c draws it for each model",
    }
    return ax, plotted


def _pair_tick_labels(r_out):
    """The predictive-check pair's polar tick labels, a fixed distance outside
    their own r = 1.0 grid circle.  The reference page's offsets
    (``POLAR_TICK_LABELS``) are measured at its radius; scaled down by the
    pair's smaller radius they would run the left "±180°" label off the page
    and slide the right "0°" label under panel f's row labels.  The clearances
    here are the reference page's own: its labels sit 3.8-5.5 pt beyond the
    circle horizontally and 9.5-14 pt beyond it vertically."""
    return ((0.0, -(r_out + 14.0), "center", "90°"),
            (r_out + 5.5, 0.0, "left", "0°"),
            (0.0, r_out + 9.5, "center", "−90°"),
            (-(r_out + 3.8), 0.0, "right", "±180°"))


def draw_predictive_pair(fig, stage, trace_bimodal, trace_unimodal, df):
    """Panel c: the predictive check as a pair of polar plots, one per model.

    Each polar carries one model's replicated posterior-predictive direction
    density (von Mises KDE median + pointwise 90% HDI band across the shared
    replicates, ``posthoc.both_models_ppc_stats``) against the observed
    bootstrap KDE, on panel d's radius convention - density zero on the
    r = 0.5 circle.  Splitting the models is the point: on a single axis the
    two bands lie so close together that the only reading is which is nearer
    the data, and the shape each model reproduces is lost.

    The observed KDE is drawn as a *solid* line, where the reference page and
    the house panels draw data dashed.  On this page dashed is the uniform
    reference - panel d's circle, panels e and f's vertical lines - and a
    dashed data line reads as a second uniform sitting next to the one it is
    being compared to.

    Drawn here rather than by the house ``plot_predictive_models_polar`` for
    the same reason as panel d: the page's grid weights, band alphas and
    tick-label positions are measured, and the house polar puts its labels on
    the grid circle."""
    stats = posthoc.both_models_ppc_stats(trace_bimodal, trace_unimodal, df)
    obs = posthoc.bootstrap_von_mises_kde_stats(df)
    angles = stats["population_angles"]

    ylim_max = EDGE_RADIUS + 1.2 * max(np.max(stats["Bimodal"]["kde_upper"]),
                                       np.max(stats["Unimodal"]["kde_upper"]),
                                       np.max(obs["kde_upper_bounds"]))

    def _peak(median, grid):
        return {"max": float(np.max(median)),
                "max_angle_deg": float(np.degrees(grid[int(np.argmax(median))]))}

    plotted = {}
    for (name, colour), centre in zip((("Bimodal", plots.BIMODAL),
                                       ("Unimodal", plots.UNIMODAL)),
                                      POLAR_PAIR_CENTRES):
        model = stats[name]
        ax = _page_polar_axes(fig, centre, POLAR_PAIR_R_OUT, ylim_max,
                              tick_labels=_pair_tick_labels(POLAR_PAIR_R_OUT))
        ax.set_zorder(5)
        # the data first, then the model over it: the model's reproduction of
        # the data's shape is the subject of each polar, the data is the
        # standard it is judged against
        ax.fill_between(obs["kde_angles"], EDGE_RADIUS + obs["kde_lower_bounds"],
                        EDGE_RADIUS + obs["kde_upper_bounds"], color="black",
                        alpha=DATA_BAND_ALPHA, edgecolor="none", zorder=1)
        ax.plot(obs["kde_angles"], EDGE_RADIUS + obs["kde_median"],
                color="black", linewidth=DATA_LW, zorder=2)
        ax.fill_between(angles, EDGE_RADIUS + model["kde_lower"],
                        EDGE_RADIUS + model["kde_upper"], color=colour,
                        alpha=BAND_ALPHA, edgecolor="none", zorder=3)
        ax.plot(angles, EDGE_RADIUS + model["kde_median"], color=colour,
                linewidth=MODEL_LW, zorder=4)
        # r = 0 sits below the axis limit (density zero is r = 0.5), so the
        # label is explicitly unclipped
        ax.text(0.0, 0.0, name, color=colour, fontsize=KEY_SZ, ha="center",
                va="center", zorder=7, clip_on=False,
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
        plotted[name.lower()] = _peak(model["kde_median"], angles)

    # One key for the pair: what the solid black line is.  The key repeats
    # the data's drawn look - the grey bootstrap band behind the line, at the
    # band's median thickness on the pair's radius scale - and the line and
    # word are centred *as a block* on the pair's centre (the trailing
    # "Data" pulled the old key right of the middle, where it read as a
    # stray mark under the right-hand polar).
    key_x, key_y = POLAR_PAIR_DATA_KEY
    line_len, gap = 31.0, 5.5
    band_h = float(np.median(obs["kde_upper_bounds"] - obs["kde_lower_bounds"]))
    band_h *= POLAR_PAIR_R_OUT / EDGE_RADIUS        # density units -> points
    probe = stage.text(key_x, key_y, "Data", fontsize=KEY_SZ, family=FONT_FAMILY,
                       ha="left", va="center")
    try:
        renderer = fig.canvas.get_renderer()
    except AttributeError:      # a bare Figure() only grows its Agg renderer at draw
        from matplotlib.backends.backend_agg import RendererAgg
        renderer = RendererAgg(10, 10, fig.dpi)
    text_w = probe.get_window_extent(renderer=renderer).width * 72.0 / fig.dpi
    probe.remove()
    x0 = key_x - 0.5 * (line_len + gap + text_w)
    stage.fill_between([x0, x0 + line_len], key_y - 0.5 * band_h,
                       key_y + 0.5 * band_h, color="black",
                       alpha=DATA_BAND_ALPHA, edgecolor="none", zorder=5.6,
                       clip_on=False)
    stage.plot([x0, x0 + line_len], [key_y, key_y], color="black",
               linewidth=DATA_LW, solid_capstyle="butt", zorder=6,
               clip_on=False)
    stage.text(x0 + line_len + gap, key_y, "Data", fontsize=KEY_SZ,
               family=FONT_FAMILY, ha="left", va="center", zorder=6)

    plotted["data"] = _peak(obs["kde_median"], obs["kde_angles"])
    plotted["estimate"] = "von Mises KDE, histogram estimate omitted"
    plotted["data_line"] = "solid (dashed is the uniform reference on this page)"
    return plotted


# ---------------------------------------------------------------------------
# composite
# ---------------------------------------------------------------------------
def _place(ax, rect):
    """Position an axes with a PDF-point rectangle (x, y_top, w, h)."""
    x, y, w, h = rect
    ax.set_position([x / PAGE_W, (PAGE_H - y - h) / PAGE_H, w / PAGE_W, h / PAGE_H])


def _round_ticks(lo, hi, steps=PANEL_B_TICK_STEPS, max_ticks=PANEL_B_MAX_TICKS):
    """Round tick positions inside ``[lo, hi]``: the smallest step in
    ``steps`` whose multiples there number two to ``max_ticks``, or - when an
    odd count overshoots - every other one of them, which keeps both end
    labels and spreads them evenly (e.g. -4100/-3900/-3700)."""
    for step in steps:
        ticks = np.arange(np.ceil(lo / step), np.floor(hi / step) + 1) * step
        if 2 <= len(ticks) <= max_ticks:
            return ticks.tolist()
        if len(ticks) % 2 and (len(ticks) + 1) // 2 <= max_ticks:
            return ticks[::2].tolist()
    return [lo, hi]


class _house_panel:
    """Run a house plotting function so it draws onto ``fig`` at ``rect``.

    The house panels make a figure of their own (``plt.subplots(figsize=…,
    dpi=…)``), then ``plt.tight_layout()``, and set their type and stroke
    sizes for a standalone 3-inch panel. Inside this context those calls are
    redirected so the same drawing code lands on the composite page:

    - ``plt.subplots`` adds one axes to the composite at ``rect`` (PDF
      points, top-left origin) and ``plt.tight_layout`` is a no-op, so the
      page fixes the layout;
    - the module type size ``plots.FONT_SZ`` (used for the
      in-axes "Uniform" label) becomes the page's 17 pt;
    - dot / error-bar / reference-line strokes are scaled by ``mark_scale``
      to the reference weights.

    ``save=False`` in the call keeps the house function from writing its own
    file.
    """

    def __init__(self, fig, rect, mark_scale=MARK_SCALE, dash=None):
        self.fig, self.rect, self.mark_scale, self.dash = fig, rect, mark_scale, dash
        self.ax = None

    def __enter__(self):
        fig, rect, scale = self.fig, self.rect, self.mark_scale

        def subplots(*args, **kwargs):
            nrows = args[0] if args else 1
            ncols = args[1] if len(args) > 1 else 1
            if nrows * ncols != 1:
                raise NotImplementedError(
                    f"_house_panel places one axes; {nrows}x{ncols} requested")
            projection = (kwargs.get("subplot_kw") or {}).get("projection")
            ax = fig.add_axes([0, 0, 1, 1], projection=projection)
            _place(ax, rect)
            ax.errorbar = _scaled(ax.errorbar, scale,
                                  ("markersize", "capsize", "elinewidth",
                                   "markeredgewidth"))
            ax.axvline = _styled_vline(ax.axvline, scale, self.dash)
            self.ax = ax
            return fig, ax

        self._saved = plt.subplots, plt.tight_layout, plots.FONT_SZ
        plt.subplots = subplots
        plt.tight_layout = lambda *a, **k: None
        plots.FONT_SZ = TYPE_SZ
        return self

    def __exit__(self, *exc):
        plt.subplots, plt.tight_layout, plots.FONT_SZ = self._saved


def _scaled(method, factor, keys):
    """Wrap a drawing call so the named style kwargs are scaled up."""
    def wrapper(*args, **kwargs):
        for key in keys:
            if kwargs.get(key) is not None:
                kwargs[key] = kwargs[key] * factor
        return method(*args, **kwargs)
    return wrapper


def _styled_vline(method, factor, dash):
    """Wrap ``axvline``: scale the line width, and use the reference dash
    rhythm (``dash`` is a period in points) for any dashed reference line."""
    def wrapper(*args, **kwargs):
        if kwargs.get("lw") is not None:
            kwargs["lw"] *= factor
        dashed = kwargs.pop("ls", None) or kwargs.pop("linestyle", None)
        if dashed and dash is not None:
            kwargs["linestyle"] = (0, dash)
        return method(*args, **kwargs)
    return wrapper


def unit_density_xlabel(fig, ax):
    """Swap the axis's "Predictive density" label for the density/order
    figure's compact "Predictive density (rad⁻¹)" label, at the same place.

    The compact label is a vector path (``locust_marching.figures``), so it
    is centred on the old label and set on the old label's baseline."""
    from locust_marching.figures import add_compact_unit_label

    label = ax.xaxis.label
    from matplotlib.backends.backend_agg import RendererAgg
    renderer = RendererAgg(fig.bbox.width, fig.bbox.height, fig.dpi)
    fig.draw(renderer)        # axis labels only take their place at draw time
    box = label.get_window_extent(renderer)       # points: the page is 72 dpi
    _, _, descent = renderer.get_text_width_height_descent(
        label.get_text(), label.get_fontproperties(), ismath=False)
    prop = label.get_fontproperties()
    size = prop.get_size_in_points()
    label.set_text("")
    patch = add_compact_unit_label(fig, 0.5 * (box.x0 + box.x1), box.y0 + descent,
                                   "Predictive density", "rad", -1, fontsize=size,
                                   family=FONT_FAMILY, prop=prop)
    patch.set_facecolor(label.get_color())
    return patch


def _page_style():
    """The page's type and stroke sizes: the house style moved to the
    reference figure's scale. Changes the global rcParams, so callers that
    should leave the notebook's style alone wrap it in ``mpl.rc_context``."""
    plots.set_style()
    # the page is far larger than a standalone house panel, so the house
    # 8 pt / 1.0 pt style moves to the reference figure's scale measured above
    mpl.rcParams.update({
        "font.size": TYPE_SZ,
        "axes.labelsize": TYPE_SZ,
        "xtick.labelsize": TYPE_SZ,
        "ytick.labelsize": TYPE_SZ,
        "legend.fontsize": LEGEND_SZ,
        "axes.linewidth": LINE_W,
        "xtick.major.width": LINE_W,
        "ytick.major.width": LINE_W,
        "xtick.major.size": TICK_LEN,
        "ytick.major.size": TICK_LEN,
        "lines.linewidth": LINE_W,
        "font.family": "sans-serif",
        "font.sans-serif": [FONT_FAMILY],
    })


def new_page():
    """A blank page of the composite: ``(fig, stage)``, where ``stage`` is a
    full-page axes in PDF points with a top-left origin."""
    fig = Figure(figsize=(PAGE_W / 72.0, PAGE_H / 72.0), dpi=72)
    stage = fig.add_axes([0, 0, 1, 1], zorder=0)
    stage.set_xlim(0, PAGE_W)
    stage.set_ylim(PAGE_H, 0)  # top-left origin
    stage.set_axis_off()
    return fig, stage


def draw_loo_panel(fig, trace_bimodal, trace_unimodal):
    """Panel b: PSIS-LOO ELPD of the two models with standard errors, drawn
    by the house ``plots.plot_loo_elpd`` onto the page. Returns the axes and
    the (model, ELPD, SE) rows."""
    with _house_panel(fig, PANEL_B) as panel_b:
        models = {"Bimodal": trace_bimodal, "Unimodal": trace_unimodal}
        plots.plot_loo_elpd(models, save=False)
    rows = posthoc.loo_elpd_rows(models)
    lo = min(r[1] - r[2] for r in rows)
    hi = max(r[1] + r[2] for r in rows)
    panel_b.ax.set_xlim(lo - PANEL_B_PAD, hi + PANEL_B_PAD)
    panel_b.ax.set_xticks(_round_ticks(lo - PANEL_B_PAD, hi + PANEL_B_PAD))
    return panel_b.ax, rows


def draw_density_panel(fig, trace_bimodal):
    """Panel e: the posterior predictive density of the population mixture at
    the two hypothesised directions with 90% HDIs, against the uniform
    density, drawn by the house ``plots.plot_hypothesis_density``. Returns
    the axes and ``posthoc.hypothesis_density_stats``."""
    with _house_panel(fig, PANEL_D, dash=UNIFORM_DASH) as panel_d:
        plots.plot_hypothesis_density(trace_bimodal, save=False,
                                      uniform_text_off=PANEL_E_UNIFORM_OFF)
    stats = posthoc.hypothesis_density_stats(trace_bimodal)
    lo_d = float(np.min(stats["centers"] - stats["xerr"][:, 0]))
    hi_d = float(np.max(stats["centers"] + stats["xerr"][:, 1]))
    panel_d.ax.set_xlim(lo_d - PANEL_D_PAD, hi_d + PANEL_D_PAD)
    panel_d.ax.set_xticks(PANEL_D_XTICKS)
    return panel_d.ax, stats


def draw_swarm_panel(fig, trace_bimodal):
    """Panel f: the hypothesis test of panel e, one dot per animal, drawn by
    the house ``plots.plot_hypothesis_density_swarm``. Returns the axes.

    Each dot is the geometric mean of an animal's predictive density (its
    ELPD exponentiated) - a density, like panel e, not an ELPD sum like
    panel b, and on e's own linear density scale. Most animals sit right of
    the uniform reference (0.159), which cuts through the left edge of the
    vectorial-encoding stack. The uniform reference is drawn but not
    labelled here - panel e labels the same reference directly above. The
    axes starts 1 pt tall: the house swarm sets its y limits in points from
    its own packing, and an axes in points only draws 1 unit per point when
    the box height equals the limit span, so the panel height is read back
    from the limits and the axes re-placed, centred on PANEL_F_CENTER_Y to
    sit level with panel c's polars. (The height cannot be predicted from
    the dot size alone: the greedy packer's stack reach is not monotonic in
    the packing distance.)"""
    with _house_panel(fig, PANEL_F, dash=UNIFORM_DASH) as panel_f:
        plots.plot_hypothesis_density_swarm(
            trace_bimodal, save=False, dot_pt=SWARM_DOT_PT,
            pack_gap=SWARM_PACK_GAP, xlim=PANEL_F_XLIM, xticks=PANEL_F_XTICKS,
            uniform_label=False)
    f_x, _, f_w, _ = PANEL_F
    f_h = abs(panel_f.ax.get_ylim()[0]) * 2
    _place(panel_f.ax, (f_x, PANEL_F_CENTER_Y - 0.5 * f_h, f_w, f_h))
    return panel_f.ax


def build_figure(df=None, trace_bimodal=None, trace_unimodal=None, *,
                 schematic_only=False):
    """Compose the page. Returns ``(fig, plotted)`` where ``plotted`` records
    the statistics the figure draws, for the provenance snapshot.

    The modelling table and the two fits (with their pointwise
    log-likelihood) are loaded from the pinned snapshots unless they are
    passed, as the notebook does. ``schematic_only`` draws panel a alone,
    which needs neither."""
    _page_style()

    if not schematic_only and (df is None or trace_bimodal is None or trace_unimodal is None):
        df = load_data()
        model_bimodal, model_unimodal = build_models(df)
        trace_bimodal, trace_unimodal = load_fits(model_bimodal, model_unimodal)

    fig, stage = new_page()

    # panel a from the reference artwork geometry
    spec = json.loads((ASSETS / "panel_a.json").read_text())
    draw_panel_a(stage, spec)
    draw_panel_titles(stage)
    if schematic_only:
        return fig, {}

    # panels b and e: the house functions, drawn straight onto the page
    ax_b, rows = draw_loo_panel(fig, trace_bimodal, trace_unimodal)
    ax_e, stats = draw_density_panel(fig, trace_bimodal)

    # panel d: the hypothesis test on the predictive-density scale, polar,
    # with the two hypothesis densities marked at their angles
    ax_d, polar_plotted = draw_hypothesis_polar(fig, trace_bimodal, df)
    ax_d.set_zorder(5)

    # panel c: the predictive check, one polar per model against the data;
    # sets its own axes zorder
    predictive_plotted = draw_predictive_pair(fig, stage, trace_bimodal,
                                              trace_unimodal, df)
    stage.set_zorder(0)

    # panel f: panel e's test, one dot per animal
    ax_f = draw_swarm_panel(fig, trace_bimodal)

    hip = posthoc.hypothesis_elpd_individual_stats(trace_bimodal)
    n_ind = int(hip["n_ind"])
    p_prefers_ve = np.asarray(hip["p_gt_all"])[:n_ind]
    individual_hypothesis = {
        "n_individuals": n_ind,
        "reference": "mean predictive density per animal at each "
                     "hypothesised direction - the geometric mean of the "
                     "per-draw predictive density, i.e. exp(ELPD) - on a "
                     "linear axis; dots are animals, open markers the "
                     "pooled values",
        "uniform_density_reference": float(np.exp(hip["logp_uniform"])),
        "by_hypothesis": [
            {"hypothesis": label,
             "pooled_mean_density": float(np.exp(pooled)),
             "pooled_se_elpd": float(se),
             "min": float(np.exp(np.min(vals))),
             "median": float(np.exp(np.median(vals))),
             "max": float(np.exp(np.max(vals)))}
            for label, vals, pooled, se in (
                ("optic flow (forward)", np.asarray(hip["elpd_f_all"])[:n_ind],
                 hip["elpd_f_all"][n_ind], hip["se_f_all"][n_ind]),
                ("vectorial encoding (perpendicular)",
                 np.asarray(hip["elpd_p_all"])[:n_ind], hip["elpd_p_all"][n_ind],
                 hip["se_p_all"][n_ind]))
        ],
        "p_VE_gt_OF_median": float(np.median(p_prefers_ve)),
        "frac_individuals_P_VE_gt_OF_above_half":
            float(np.mean(p_prefers_ve > 0.5)),
    }

    plotted = {
        "loo_elpd": [
            {"model": name, "elpd": value, "se": se} for name, value, se in rows
        ],
        "hypothesis_density": [
            {"hypothesis": label, "density": float(center),
             "hdi_low": float(center - err[0]), "hdi_high": float(center + err[1])}
            for label, center, err in zip(("forward", "perpendicular"),
                                          np.asarray(stats["centers"]),
                                          np.asarray(stats["xerr"]))
        ],
        "uniform_density_reference": float(stats["p_uniform"]),
        "hypothesis_polar": polar_plotted,
        "predictive_pair": predictive_plotted,
        "hypothesis_density_individual": individual_hypothesis,
        "observations": int(len(df)),
        "individuals": int(pd.Series(df["animal_id"]).nunique()),
    }
    # panels e and f share the density/order figure's density units
    for ax in (ax_e, ax_f):
        unit_density_xlabel(fig, ax)
    return fig, plotted



# ---------------------------------------------------------------------------
# the paper panels in the notebook: each panel is drawn from the fits by the
# same function as the composite, on a page of its own, and shown alone
# ---------------------------------------------------------------------------
#: Page regions (x0, y0, x1, y1 in points from the top left) of the panels
#: the notebook shows on their own.
NOTEBOOK_REGIONS = {
    "a": (0.0, 0.0, 458.0, 345.0),
    "d": (455.0, 0.0, PAGE_W, 345.0),
    "b": (0.0, 345.0, 458.0, 560.0),
    "e": (455.0, 345.0, PAGE_W, 560.0),
    "c": (0.0, 560.0, 478.0, PAGE_H),  # past f's edge: the right polar's 0° label
    "f": (455.0, 560.0, PAGE_W, PAGE_H),
}
NOTEBOOK_DPI = 110


def show_page(fig, region=None, dpi=NOTEBOOK_DPI):
    """Display ``fig`` (a page from :func:`new_page`), or only the page
    ``region`` that a panel occupies (see :data:`NOTEBOOK_REGIONS`), as a
    PNG at ``dpi``."""
    import io
    from IPython.display import Image
    from matplotlib.transforms import Bbox

    box = None
    if region is not None:
        x0, y0, x1, y1 = NOTEBOOK_REGIONS[region]
        box = Bbox([[x0 / 72.0, (PAGE_H - y1) / 72.0], [x1 / 72.0, (PAGE_H - y0) / 72.0]])
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=dpi, facecolor="white", bbox_inches=box)
    width = PIL.Image.open(io.BytesIO(buffer.getvalue())).width
    return Image(data=buffer.getvalue(), width=round(width * 72 / dpi * 1.25))


def schematic():
    """Panel a, the experimental design (artwork, no data)."""
    with mpl.rc_context():
        fig, _ = build_figure(schematic_only=True)
        return show_page(fig, "a")


def panel_b(trace_bimodal, trace_unimodal):
    """Panel b from the fits: PSIS-LOO ELPD of the two models."""
    with mpl.rc_context():
        _page_style()
        fig, stage = new_page()
        draw_panel_titles(stage, "b")
        draw_loo_panel(fig, trace_bimodal, trace_unimodal)
        return show_page(fig, "b")


def panel_c(trace_bimodal, trace_unimodal, df):
    """Panel c from the fits: each model's replicated heading density
    against the data, one polar plot per model."""
    with mpl.rc_context():
        _page_style()
        fig, stage = new_page()
        draw_panel_titles(stage, "c")
        draw_predictive_pair(fig, stage, trace_bimodal, trace_unimodal, df)
        return show_page(fig, "c")


def panel_d(trace_bimodal, df):
    """Panel d from the bimodal fit: its predictive heading density, with
    the two hypotheses marked where they score."""
    with mpl.rc_context():
        _page_style()
        fig, stage = new_page()
        draw_panel_titles(stage, "d")
        draw_hypothesis_polar(fig, trace_bimodal, df)
        return show_page(fig, "d")


def panel_e(trace_bimodal):
    """Panel e from the bimodal fit: the predictive density at the two
    hypothesised directions against the uniform density."""
    with mpl.rc_context():
        _page_style()
        fig, stage = new_page()
        draw_panel_titles(stage, "e")
        ax, _ = draw_density_panel(fig, trace_bimodal)
        unit_density_xlabel(fig, ax)
        return show_page(fig, "e")


def panel_f(trace_bimodal):
    """Panel f from the bimodal fit: panel e's test for each animal."""
    with mpl.rc_context():
        _page_style()
        fig, stage = new_page()
        draw_panel_titles(stage, "f")
        ax = draw_swarm_panel(fig, trace_bimodal)
        unit_density_xlabel(fig, ax)
        return show_page(fig, "f")


def paper_figure(df, trace_bimodal, trace_unimodal):
    """The complete publication figure from the notebook's table and fits."""
    with mpl.rc_context():
        fig, _ = build_figure(df, trace_bimodal, trace_unimodal)
        return show_page(fig)

# ---------------------------------------------------------------------------
# output: generated figures + committed review snapshots
# ---------------------------------------------------------------------------
def _sha256(path):
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def _git_revision(*where):
    for root in where:
        try:
            return subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=str(root), text=True,
                stderr=subprocess.DEVNULL).strip() or None
        except (OSError, subprocess.CalledProcessError):
            continue
    return None


def _checked_archive_revision(data_root):
    """The unwrap-data revision an archive tree was checked against by
    ``tools/reproduce_paper.py --data-archive`` (its ``checked-archive.json``),
    or None."""
    try:
        return json.loads((pathlib.Path(data_root) / "checked-archive.json")
                          .read_text())["revision"]
    except (OSError, ValueError, KeyError, TypeError):
        return None


def _fit_spec(name):
    """The sampling settings recorded alongside the cached snapshot."""
    meta = fit_cache.cache_dir() / f"{name}.meta.json"
    if not meta.exists():
        return {"snapshot": None}
    info = json.loads(meta.read_text())
    return {"snapshot": str(fit_cache.cache_dir() / f"{name}.nc"),
            "sha256": info.get("sha256"), **info.get("extra", {})}


#: panel b's ELPDs as printed on the reference page (pre-rediscretization data)
REFERENCE_PAGE_ELPD = {"Unimodal": (-3502.0, 38.8), "Bimodal": (-3403.8, 39.2)}


def _panel_b_elpd_note(loo_elpd):
    """Provenance line comparing panel b's plotted ELPDs with the reference
    page's, read from the plotted values so a refit cannot leave it stale."""
    got = {row["model"]: (row["elpd"], row["se"]) for row in loo_elpd}
    parts = [f"{name.lower()} {got[name][0]:.2f} +/- {got[name][1]:.2f} "
             f"(reference page {ref[0]:.1f} +/- {ref[1]:.1f})"
             for name, ref in REFERENCE_PAGE_ELPD.items()]
    return ("Panel b's cached fits give ELPD " + "; ".join(parts) + ". The "
            "reference page predates the trajectory rediscretization fix "
            "(unwrap PR #171), which raised the directional data from 2,435 to "
            "2,669 headings, so its ELPDs are not on the same data and differ "
            "accordingly.")


def provenance(plotted):
    data_root = pathlib.Path(os.environ.get("UNWRAP_DATA_ROOT",
                                            str(pathlib.Path.home() / ".cache" / "unwrap-data")))
    packages = ("numpy", "scipy", "pandas", "matplotlib", "arviz", "pymc",
                "pytensor", "xarray", "pillow")
    return {
        "figure": "locust circular-statistics composite (the reference page's "
                  "panels with the letters following this figure's information "
                  "flow: a setup, b model selection, c predictive check, d-f "
                  "hypothesis testing)",
        "page_points": [PAGE_W, PAGE_H],
        "code_revision": pinned.code_revision(REPO),
        "data_repository": "jgraving/unwrap-data",
        "data_revision": (_git_revision(data_root / "unwrap-data")
                          or _checked_archive_revision(data_root)),
        "font_family": FONT_FAMILY,
        "fonts": {weight: pathlib.Path(_resolve_font(weight)).name
                  for weight in ("normal", "bold")},
        "python": platform.python_version(),
        "packages": {name: importlib.metadata.version(name) for name in packages},
        "panel_a_source": {
            "kind": "extracted from the reference figure PDF",
            "assets": ["notebooks/assets/locust_circ_stats/panel_a.json",
                       "notebooks/assets/locust_circ_stats/virtual_swarm.png"],
            "note": "image placements, vector paths and text spans read from the "
                    "reference PDF and replayed; the sprite is the virtual-swarm "
                    "photograph inside it",
        },
        "fits": {name: _fit_spec(name) for name in
                 ("locust_direction_bimodal", "locust_direction_unimodal")},
        "plotted_values": plotted,
        "corrections": [
            "panel a records 34 path primitives: the first extraction pass kept "
            "paths above y = 300 pt only and missed the two grey flight arrows of "
            "the bottom swarm's second row (y = 301-321 pt).",
            "the panel letters and titles are not replayed from panel_a.json: "
            "the reference page's four letters and three titles are filtered out "
            "of the span replay and redrawn - the flow, and every title, is ours "
            "(panel a's \"Experimental design\" has no counterpart on the "
            "reference page).  Sizes and offsets are the reference's - 32 pt "
            "bold letters and 17 pt titles at 13.74 and 21.465 pt from the row "
            "top - but the titles are bold, matching the bat composite's panel "
            "titles.  d's title is the one long name of the six; kept at 17 pt "
            "it would run off the right page edge, so it goes on two lines and "
            "starts at the top of its panel letter (y = 12.639) rather than the "
            "title offset.",
            "panel d's arrows are drawn as a shaft plus a 16.8 pt triangular head "
            "in page points, i.e. panel a's arrow style; matplotlib's \"-|>\" head "
            "is blunter and shorter at the same nominal size.",
            "panel d's polar tick labels are placed at their reference page "
            "positions: matplotlib puts polar tick labels on the grid circle, which "
            "lands \"±180°\" on top of the 180° grid line.",
            "panel b fits its ELPD axis to the plotted values: the range runs "
            "10 ELPD past each whisker and the labels sit on the smallest round "
            "step that keeps at most three on the axis - more crowd an axes "
            "this narrow, as a 17 pt label is 46 pt wide - and the axes is "
            "260 pt wide, the width e and f use.",
            "panel a draws at 0.85 of the reference size, scaled about the centre "
            "of its measured content (x = 209, bottom y = 348): the panel now "
            "carries a title - \"Experimental design\", centred over it like every "
            "other panel's - and the scale is what makes room for it.  Photo "
            "sampling, stroke widths, dash rhythms and the artwork's own labels "
            "scale with it; the shifted, scaled content spans x = 83.0-368.0, "
            "y = 67.9-348.",
            "panel b's forest axes draw 226 pt wide and the right column's (e's "
            "dots, f's swarm) 260, against the reference page's measured 284.8 "
            "and 296, both at the measured axes centres (285, 725.2): two forest "
            "rows and two dots read lost across the measured widths, and the wide "
            "axes pulled the titles and row labels apart from the marks.  f "
            "shares e's width - it is the same test on the same rows - and 260 is "
            "as narrow as the swarm can go without its dense vectorial-encoding "
            "stack gaining a row (the packing is done in points).",
            "the third row starts at y = 556, 44 pt into the whitespace under the "
            "reference page's second row, and the page is 844 pt tall rather than "
            "900: the reference page has nothing below y = 545, so the gap the "
            "first builds left between the rows' content read as a hole.  The row "
            "pitch from the reference page's second row is 197.3 pt.  The page "
            "came down a further 20 pt when f's swarm went to the linear scale "
            "(the stacks flatten) and c's key closed on the polars: the bottom "
            "margin stays in step with the top ones.",
            "panel f's axes height is read from the house swarm's own y limits "
            "after it draws (4 * the stack reach + 4 * the packing clearance = "
            "202.5 pt at dot 4.5 pt and gap 1.25) and the axes re-placed to it: "
            "the swarm sets its limits in points, so the axes height has to "
            "equal that number or the packing the function computes is not the "
            "packing that gets drawn - and the height is not predictable from "
            "the dot size alone, because the greedy packer's stack reach is not "
            "monotonic in the packing distance.  Dots are packed 1.25 times "
            "their own diameter apart: packed at their own size they only touch, "
            "and the vectorial-encoding row, where all 52 animals fall between "
            "0.15 and 0.5 on the density axis, then reads as one solid block.",
        ],
        "known_differences": [
            "The page is 900 x 844 pt against the reference's 900 x 600: panels "
            "c and f are new in a third row starting 197.3 pt under the reference "
            "page's second row, and the letters follow this figure's flow of "
            "information (setup, model selection, predictive check, then "
            "hypothesis testing at three levels), so the reference page's c and "
            "d are d and e here.  Their internal geometry (radii, ticks, weights, "
            "dash rhythms) is kept exactly as measured, as is b's; what differs "
            "is where content sits inside a column - panel a's artwork shifts "
            "right and scales to 0.85, panel d's polar shifts right to centre on "
            "the panels below it, and the d, e and f titles centre over the same "
            "x - and in the two axes widths above (b 226 against 284.8, the "
            "right column 260 against 296).",
            "Text is set in Arial; the reference page uses Helvetica Neue, whose "
            "glyph widths differ by 1-4% at the same size and position.",
            _panel_b_elpd_note(plotted["loo_elpd"]),
        ],
        "verification": {
            "panel_d_against_the_previous_build": {
                "method": "the only drawing that neither moved nor was restyled "
                          "this change is panel d's polar - its centre, radius "
                          "and marks are untouched, while the left column's "
                          "three titles move by design (brought onto one axis, "
                          "the c pair's centre); the text spans and drawing "
                          "primitives of d's region (x 540-900, y 55-350 "
                          "pt, below its title) compared between the previously "
                          "committed PDF and this one",
                "text_spans": "4 of 4 identical to 0.007 pt",
                "drawing_primitives": "13 of 13 identical to 0.000 pt (the "
                                      "full-page axes rectangle is excluded - it "
                                      "is not panel d's drawing and it changes "
                                      "with the page height)",
            },
            "mean_abs_pixel_difference_against_reference_pdf": {
                "panel_a": 7.2, "panel_b": 15.1, "panel_d": 16.8, "panel_e": 18.0,
                "regions": "300 dpi, (pt, top-left origin): panel a: x 83.0-368.0, "
                           "y 67.6-348; panel b: 28-448, 360-545; panel d: 595-900, "
                           "5-350; panel e: 455-880, 360-545.  d's crop compares "
                           "the polar at its shifted position (the reference crop "
                           "is taken 110.1 pt to the left); a's compares the "
                           "reference artwork crop resized to the page's 0.85 "
                           "panel scale, so neither number measures the centring "
                           "or scaling move - a's does include the resampling of "
                           "the photo detail those two crops need.",
                "note": "the previous build measured 7.4/14.1/16.8/16.4.  The "
                        "page height changed (844 pt) so every crop's raster "
                        "phase moved, and since then b and e have moved again "
                        "for legibility (their titles onto their letters' "
                        "baselines, b's ticks spread to 100-unit pitch, f's "
                        "axes centred on the c pair, and the left column's "
                        "titles brought onto one axis), which separates "
                        "7.2/15.1/16.8/18.0 from that: b's and e's crops "
                        "include those titles and ticks, and where this page "
                        "places them deliberately (aligned to its own letter "
                        "grid), they differ further from the reference's.  "
                        "Going further back, a's 22.8 in the build before the "
                        "matplotlib pin fell to 7 because the drawing itself "
                        "improved: the build environment had drifted to "
                        "matplotlib 3.10, whose photo resampling drew a dark "
                        "halo on every sprite edge; back on the provenance "
                        "version (3.11.2) the layer rasterises as it did when "
                        "the reference page was built.  The four remain above "
                        "the 5.6/12.7/15.1/12.3 of the build before the layout "
                        "changes, for reasons of layout, not drawing: a's "
                        "because resizing the reference crop resamples the "
                        "photo detail on one side of the comparison; b's and "
                        "e's because the re-widthed axes move every tick, label "
                        "and mark relative to the reference page (which draws "
                        "its axes at the measured widths); and d's because its "
                        "title runs to two lines.  Panels c and f are new and "
                        "have no reference panel.",
                "method": "300 dpi, with the best shift within +/-4 px taken up.",
            },
        },
    }


def write_html(stem):
    return f"""<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Locust circular-statistics figure</title>
<style>body{{margin:0;background:#f5f5f4;color:#262626;font:15px/1.65 Arial,sans-serif}}
main{{max-width:1100px;margin:40px auto;padding:0 24px}}figure{{margin:0}}
.figure{{background:white;padding:20px;border:1px solid #e6e6e6}}img{{display:block;width:100%;height:auto}}
figcaption{{max-width:94ch;margin:24px auto}}a{{color:#665017}}nav{{margin-bottom:18px}}</style>
<main><nav><a href="{stem}.svg">SVG</a> · <a href="{stem}.pdf">PDF</a> · <a href="{stem}.json">provenance</a></nav>
<figure><div class="figure"><img src="{stem}.png" alt="Locust circular-statistics figure"></div>
<figcaption>{CAPTION}</figcaption></figure></main>
"""


def write_outputs(fig, plotted, output_dir, snapshot_dir=None):
    """Save PDF/PNG/SVG to ``output_dir``; when ``snapshot_dir`` is given, also
    write the committed review set (formats + provenance JSON) there."""
    outputs = {}
    targets = [pathlib.Path(output_dir)]
    if snapshot_dir is not None:
        targets.append(pathlib.Path(snapshot_dir))
    for target in targets:
        target.mkdir(parents=True, exist_ok=True)
        stem = target / STEM
        # the Creator names the script this figure came from before the study
        # moved into locust_decision/; kept so the outputs stay byte-identical
        fig.savefig(stem.with_suffix(".pdf"),
                    metadata={"Creator": "unwrap locust_circ_stats_figure.py",
                              "CreationDate": None})
        fig.savefig(stem.with_suffix(".png"), dpi=300)
        with mpl.rc_context({"svg.fonttype": "path",
                             "svg.hashsalt": "unwrap-locust-circ-stats-v1"}):
            fig.savefig(stem.with_suffix(".svg"), format="svg",
                        metadata={"Date": None,
                                  "Creator": "unwrap locust_circ_stats_figure.py"})
        outputs[target] = {suffix: _sha256(stem.with_suffix(suffix))
                           for suffix in (".pdf", ".png", ".svg")}
    if snapshot_dir is not None:
        target = pathlib.Path(snapshot_dir)
        info = provenance(plotted)
        info["outputs_sha256"] = outputs[target]
        (target / f"{STEM}.json").write_text(json.dumps(info, indent=2) + "\n")
        (target / f"{STEM}.html").write_text(write_html(STEM), encoding="utf-8")
    return outputs


def _resolve_font(weight):
    """Path of the ``FONT_FAMILY`` face for ``weight``; error if it is missing.

    Matplotlib otherwise falls back silently to another sans-serif, which is
    how earlier snapshots ended up in Liberation Sans / DejaVu instead of
    Arial (see AGENTS.md).
    """
    try:
        return font_manager.findfont(
            font_manager.FontProperties(family=FONT_FAMILY, weight=weight),
            fallback_to_default=False)
    except ValueError as exc:
        raise SystemExit(
            f"{FONT_FAMILY} ({weight}) is not installed; install it (see "
            f"AGENTS.md) instead of rendering with a fallback font") from exc


def main_composite(argv=None):
    """``figures.py composite``: the locust circular-statistics composite."""
    global FONT_FAMILY
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-dir", type=pathlib.Path, default=plots.FIG_DIR,
                        help="where to write the generated figure (default: figures/locust)")
    parser.add_argument("--snapshot-dir", default=str(SNAPSHOT_DIR),
                        help="review snapshot directory, or '' to skip it "
                             "(default: assets/locust-circ-stats)")
    parser.add_argument("--font-family", default=FONT_FAMILY,
                        help="text family (default: Arial)")
    args = parser.parse_args(argv)
    FONT_FAMILY = args.font_family
    for weight in ("normal", "bold"):
        _resolve_font(weight)

    fig, plotted = build_figure()
    # '' has to stay falsy to mean "skip", which type=pathlib.Path undoes
    # (Path('') is Path('.'), and truthy)
    snapshot = pathlib.Path(args.snapshot_dir) if args.snapshot_dir else None
    outputs = write_outputs(fig, plotted, args.output_dir, snapshot)
    for target, hashes in outputs.items():
        print(f"saved {target / (STEM + '.pdf')} "
              f"(png {hashes['.png'][:8]}, pdf {hashes['.pdf'][:8]})")
    return fig


# ===========================================================================
# supplementary figures (``figures.py supplements``)
# ===========================================================================
# Supplementary locust direction-mixture figures from the pinned fits.
#
# Redraws three figures of the paper's supplement from the
# ``locust_decision`` notebook, calling the notebook's own
# plotting functions (``plots``) with the notebook's
# arguments:
#
# * ``locust_directional_individual_ppc.pdf``          (cell 24, ``plot_individual_ppc_grid``)
# * ``locust_elpd_by_individual_ab.pdf``                (cell 18, ``plot_elpd_by_individual``)
# * ``locust_directional_hypothesis_individual_ab.pdf`` (cell 34, ``plot_hypothesis_individual``)
#
# Nothing is sampled or refit. The bimodal and unimodal posteriors are read
# from the ``fit_cache/`` of an ``unwrap-data`` checkout at the pinned revision
# (``$UNWRAP_DATA_ROOT/unwrap-data``), and the trajectories from its
# ``directional/``. Every input file is checked against the SHA-256 below
# before it is read; a missing file or a mismatch stops the run.
#
# The ELPD figure needs the per-observation log-likelihood, which the stored
# fits do not carry. As in the notebook (cells 11 and 15) and in
# the composite above, it is computed with
# ``pm.compute_log_likelihood`` on the rebuilt *PyMC* model graphs (no Bambi
# model is involved, so the centring/offset pitfall in AGENTS.md does not
# apply: the stored posterior holds exactly the model's free variables).
# This is a deterministic evaluation of the stored draws, not sampling.
#
# Output (``--output-dir``): the PDFs under the paper's file names and
# ``locust_direction_supplement_figures.json`` (inputs and their hashes, code
# revision, package versions, fonts, output hashes). Runs are byte-for-byte
# reproducible: fixed seeds (``posthoc``) and no PDF creation date.
#
# Usage::
#
#     UNWRAP_DATA_ROOT=<dir holding the unwrap-data checkout> MPLBACKEND=Agg \\
#         python notebooks/locust_decision/figures.py supplements \\
#         --output-dir OUT --font-dir FONTS [--only NAME[,NAME...]]

SUPP_STEM = "locust_direction_supplement_figures"

#: unwrap-data revision the fits and trajectories come from (the driver's
#: LOCUST_DECISION_PIN in tools/reproduce_paper.py).
DATA_REVISION = fit.PIN_REVISION

#: Every file this script reads from the unwrap-data checkout.
INPUT_SHA256 = {
    "fit_cache/locust_direction_bimodal.nc": "602c2d12dca71836177f21bfa4c61ff226a6db6531b0405b20af0de10ca0452c",
    "fit_cache/locust_direction_bimodal.meta.json": "1f6fd5d269169bbfba9d1318e190679866940f10a4b52cbb2547affbdc865719",
    "fit_cache/locust_direction_unimodal.nc": "62c681aa3ac250a5a282afd224004d31b1d2ca8930edc5deb4ade48f29d33b4d",
    "fit_cache/locust_direction_unimodal.meta.json": "1f2e8ea90f2206541424b1fa0734f121881772297f28255a0c1ba254a3a788b7",
    "directional/XY_raw_50cm__20230826_1021.parquet": "22c937bd7fefe5261fd4f91935ec982c2cde6e6a4dfcd6fe526683255a93ba0b",
    "directional/XY_raw_50cm__20230826_1051.parquet": "a87da7354b721691ab99a173f3bceb93167ca713531f5e5189837a8d1a541d15",
    "directional/XY_raw_50cm__20230826_1121.parquet": "20ac8fc5c816c90b50299efec08c142da039b6bac5f972c07a9964fb37cde6e1",
    "directional/XY_raw_50cm__20230826_1152.parquet": "1fa5b7f2a89f2e88c6e3c6c0b7a79666dc0c8159660da062799a388e38d0272d",
    "directional/XY_raw_50cm__20230826_1225.parquet": "8f28d7920e0900a1d1b308c76054799167016032d1d707d3fba8e3441449221b",
    "directional/XY_raw_50cm__20230826_1254.parquet": "a7ee98869a1e152fbf8a3487d8fc1d8db77084a831a6ae676f6d77969f0a0946",
    "directional/XY_raw_50cm__20230826_1324.parquet": "b053421a90c872a69dcb6fa4eeebe499bfe74ef948635efb4296b352c43bbfe8",
    "directional/XY_raw_50cm__20230826_1358.parquet": "5180f86ccf9f79fcb40cea44227482d39f041f05ecee6d60d24bc19d81758b4d",
    "directional/XY_raw_50cm__20230826_1431.parquet": "5a09b8b9f8d0eb8e41b806b4740f08d729ff9cc3b51f2eb0323b6659a70fab17",
    "directional/XY_raw_50cm__20230826_1501.parquet": "7dad1fd8dd62f11dc9ed34d7e6f399816f59d02376993acd96e16ba04925d5f3",
    "directional/XY_raw_50cm__20230826_1531.parquet": "b9cc3db7a73020ff9d5646c053930fb9350f6f36bdc487be216cfb4183f4ba1b",
    "directional/XY_raw_50cm__20230826_1604.parquet": "59df91f181d61eb565f555d2026bd526f1ef126c6ca352c19bbadedd5c439e25",
    "directional/XY_raw_50cm__20230826_1635.parquet": "248f9c840269b3f440d67af270d4dd947c051016713a38177c28542f2b87df42",
    "directional/XY_raw_50cm__20230826_1709.parquet": "55d1de0df58dcb4a185143e6ecd2e2265559a7a78f116934d1452d6fd661ebaf",
    "directional/XY_raw_50cm__20240119_1200.parquet": "ee2f928eda3632753462c9041d0258c3aebfeb96b53eaa102763579f7d28a593",
    "directional/XY_raw_50cm__20240119_1243.parquet": "e8211dd6fb55050c5ea4d9b69cfc8f3a85fa98390cf2991b09feba39df9f4cd2",
    "directional/XY_raw_50cm__20240119_1316.parquet": "46ae04c3ed3edd731c6cbb957ca40881892a2fef029be4ff170cb05facd6c03b",
    "directional/XY_raw_50cm__20240119_1346.parquet": "4e0490f880a9cf437141f7ac5fe5b78d4fbf6136bc652b3dc3263e02fd9dfafc",
    "directional/XY_raw_50cm__20240119_1415.parquet": "5862f16e3e569a7935fbd41254218a6af8abdc60eee0756814f401be0d45aaaa",
    "directional/XY_raw_50cm__20240119_1449.parquet": "36c66662b303f9a7320e02f0606f9313106b44e100b72983c2c8191e3a4880a1",
    "directional/XY_raw_50cm__20240119_1521.parquet": "329096ae50e84ba0bac100cbd61de68bb7e5abb655f5b403ee19c24f6b75055f",
    "directional/XY_raw_50cm__20240119_1632.parquet": "881a0342bb77f3d71da5adbb0ceadefb096153e6e7d0ad3dbc677f68d532eb41",
    "directional/XY_raw_50cm__20240122_1311.parquet": "367cf45a7e95c503710807a00d9e37f5b06aa8b50f7cee7607a87c4455796762",
    "directional/XY_raw_50cm__20240122_1342.parquet": "8e2364ea2b9895de90c91a3b22e7170c3844a3ba9669fbe65bbcf77106a1442a",
    "directional/XY_raw_50cm__20240122_1411.parquet": "6c936dab593f26a9882e9f790e2e241f0fb2d133b98a22f4f4c80b54efe309f6",
    "directional/XY_raw_50cm__20240122_1444.parquet": "c6a8e93b06fa6cd3e151070053891064fe3a800ded99e6c2fc341100fe43b923",
    "directional/XY_raw_50cm__20240122_1515.parquet": "d59d89abb59d22c026889f05319434d77954dbdd3bddf6911cb09738dd203c84",
    "directional/XY_raw_50cm__20240122_1556.parquet": "e7e87d5141bd2d57bba580274919965c1ffffa2351fa4f28b49c79db39917c21",
    "directional/XY_raw_50cm__20240122_1626.parquet": "1414e93c2646572dc8e88d8aa4e74bb5c48a97b51f385a19650b0643a608385c",
    "directional/XY_raw_50cm__20240122_1701.parquet": "7c6b914142293ef53839e73f91c5f4862a95cd0c1c42c80ce9be2355ec7496b9",
    "directional/XY_raw_50cm__20240122_1742.parquet": "de733677566c1e9225baeda07242b649cdb6f8b866193698b5a785a3ea51d4b4",
    "directional/XY_raw_50cm__20240122_1815.parquet": "cca13da935480f32fd8665b868ffa63c0d1b89c4168e06e92c5e1a432464e11b",
    "directional/XY_raw_8cm__20240126_1923.parquet": "ba0706ba10598301ad9b29fe66a116cc1a51b1cdbbd0574095e20c61d0999d40",
    "directional/XY_raw_8cm__20240126_1947.parquet": "be6aebf3fc9232a54d3cc8838d5a0a36c61b75b0379f87aaa86573bf398b8528",
    "directional/XY_raw_8cm__20240126_2024.parquet": "40c8f1e492667bfa871c128430d410876bd93d193a8370ea7756d9a30f2e1f31",
    "directional/XY_raw_8cm__20240126_2054.parquet": "bd6519d08c5fc2ce8bf0a0db51a0a6c37c29acf6c58626ed623f43fbc48f8189",
    "directional/XY_raw_8cm__20240127_1354.parquet": "a45d63690292a23ed63352cc7726d518186507f5389bd77910d651e372e24877",
    "directional/XY_raw_8cm__20240127_1416.parquet": "04e876ca9abfe14ec177aad7e4092d9dbd71f9bc75c8504ceda1e3f3d0d5b133",
    "directional/XY_raw_8cm__20240127_1502.parquet": "8e68b02dbfc0dd595971516673ae78a434a0e4a32577d619d7c5efbcdfa02322",
    "directional/XY_raw_8cm__20240127_1525.parquet": "3665ea7f48ab987c5e9150f4c71baa06ccc4cc58f920c14da063fa80e3826909",
    "directional/XY_raw_8cm__20240127_1600.parquet": "3da2ad9558f911e870860767cc5f8d948c6704982884e21b6f319906a773e96c",
    "directional/XY_raw_8cm__20240127_1623.parquet": "a6858f8f1536ffc323d4551869e303b6c1b3976a215f6fcf56d5893ea4c5ca45",
    "directional/XY_raw_8cm__20240127_1648.parquet": "7300ed849369b91b573eda8b82179cc06f75eee72a109c3decdc4c7179d30434",
    "directional/XY_raw_8cm__20240127_1712.parquet": "063acd2a92720885cf2666fa6d172165779d3a65fa443e99579a0a0ac16c51d8",
    "directional/XY_raw_8cm__20240127_1733.parquet": "a520685af6b75d7379b30aa17208461e99773f4264cb854827a9964f5874eaf7",
    "directional/XY_raw_8cm__20240127_1735.parquet": "ba7c1733704d5b29867b7f22bfb7a234532f44b6390b0f4755c8b953b1289af5",
    "directional/XY_raw_8cm__20240127_1741.parquet": "b2a97b9d9167f8a2ec2d313486782ce012d90273990609b6898be97940b0178b",
    "directional/XY_raw_8cm__20240328_0941.parquet": "e2d06efec2fb08e792dfc7bf5794fe53573b921967cef123149eb080476e58fe",
    "directional/XY_raw_8cm__20240328_1002.parquet": "2d93ded8bc6a4ac19f69249974281d26551eba41fe1ac66d384b204bcfa0ee67",
    "directional/XY_raw_8cm__20240328_1032.parquet": "ab76309d21f55b83ea36c3de08050dde16dfec647d1eb4f86696334a321b3f95",
    "directional/XY_raw_8cm__20240328_1104.parquet": "407301f070d126de7afc9a46a11259a99fcd4aba26069765240f02e2c72fc36f",
    "directional/XY_raw_8cm__20240328_1137.parquet": "1e7085a23a959d7a7e58f6bc53b774598aa1ff04e2e6a3dbebdc80b4ace415a6",
    "directional/XY_raw_8cm__20240328_1213.parquet": "1f8d24367b755eb34103054a1d619c9d7832db2c8ea7f75965c3347f8af712a3",
    "directional/XY_raw_8cm__20240328_1242.parquet": "0bd5c48424a9d7cf71f9f721df150b3b883c2b6116d6750c6c64ff493203cad9",
}

#: Paper file name -> (notebook cell, plotting function, fits it needs).
FIGURES = {
    "locust_directional_individual_ppc.pdf":
        (24, "plot_individual_ppc_grid", ("bimodal",)),
    "locust_elpd_by_individual_ab.pdf":
        (18, "plot_elpd_by_individual", ("bimodal", "unimodal")),
    "locust_directional_hypothesis_individual_ab.pdf":
        (34, "plot_hypothesis_individual", ("bimodal",)),
}

#: Worker processes for the per-individual bootstrap KDE (each individual
#: has its own seed, so the result does not depend on this; it only bounds
#: memory on a shared machine).
KDE_WORKERS = 4

#: PDF Creator; kept from the script these figures came from before the
#: study moved into this package, so the PDFs stay byte-identical
CREATOR = "unwrap notebooks/locust_direction_supplement_figures.py"


class InputError(RuntimeError):
    """A pinned input is missing or does not match its hash."""


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def data_checkout() -> pathlib.Path:
    root = os.environ.get("UNWRAP_DATA_ROOT")
    if not root:
        raise InputError("UNWRAP_DATA_ROOT is not set (the directory holding the "
                         f"unwrap-data checkout at {DATA_REVISION})")
    checkout = pathlib.Path(root).resolve() / "unwrap-data"
    if not checkout.is_dir():
        raise InputError(f"no unwrap-data checkout at {checkout}")
    return checkout


def verify_inputs(checkout: pathlib.Path) -> None:
    """Hash every pinned input; also refuse unpinned files in directional/
    (``load_locust_decision`` reads every parquet file there)."""
    problems = []
    for rel, expected in INPUT_SHA256.items():
        path = checkout / rel
        if not path.is_file():
            problems.append(f"missing {path}")
        elif sha256(path) != expected:
            problems.append(f"checksum mismatch {path}")
    pinned = {rel for rel in INPUT_SHA256 if rel.startswith("directional/")}
    present = {f"directional/{p.name}" for p in (checkout / "directional").glob("*.parquet")}
    problems += [f"unpinned input {checkout / rel}" for rel in sorted(present - pinned)]
    if problems:
        raise InputError("pinned inputs failed:\n  " + "\n  ".join(problems))


def setup_fonts(font_dir):
    if font_dir:
        files = sorted(pathlib.Path(font_dir).glob("*.[tT][tT][fF]"))
        if not files:
            raise SystemExit(f"no .ttf files in --font-dir {font_dir}")
        for f in files:
            font_manager.fontManager.addfont(str(f))
    resolved = {}
    for weight, style in (("normal", "normal"), ("bold", "normal"), ("normal", "italic")):
        try:
            path = font_manager.findfont(
                font_manager.FontProperties(family=FONT_FAMILY, weight=weight, style=style),
                fallback_to_default=False)
        except ValueError as exc:
            raise SystemExit(f"{FONT_FAMILY} {weight}/{style} is not installed "
                             "(see AGENTS.md); not rendering with a fallback") from exc
        resolved[f"{weight}/{style}"] = pathlib.Path(path).name
    return resolved


def apply_style(plots):
    """The notebook's style (``plots.set_style()``), plus mathtext set in
    Arial: the ELPD figure's x label holds ``$-$``, which the default
    mathtext fontset would draw in DejaVu Sans."""
    plots.set_style()
    mpl.rcParams.update({
        "mathtext.fontset": "custom",
        "mathtext.rm": FONT_FAMILY,
        "mathtext.sf": FONT_FAMILY,
        "mathtext.it": f"{FONT_FAMILY}:italic",
        "mathtext.bf": f"{FONT_FAMILY}:bold",
        "mathtext.cal": FONT_FAMILY,
        "mathtext.tt": FONT_FAMILY,
        "mathtext.fallback": None,
    })


def supp_load_data(checkout):
    import pandas as pd
    from unwrap.datasets import load_locust_decision
    from unwrap.preprocess import rediscretize_parallel

    raw = load_locust_decision(data_root=checkout)
    df = rediscretize_parallel(raw)
    # notebook cell 3: dense animal ids (two recordings yield no steps)
    df["animal_id"] = pd.factorize(df["animal_id"], sort=True)[0]
    return df


def supp_load_fits(checkout, df, need):
    """Read the stored posteriors (hash-checked above) and, for the ELPD
    figure, attach the pointwise log-likelihood (notebook cells 11/15)."""
    import arviz as az
    import pymc as pm

    fits = {}
    for name in need:
        idata = az.from_netcdf(checkout / "fit_cache" / f"locust_direction_{name}.nc")
        fits[name] = idata.load() if hasattr(idata, "load") else idata
    if "unimodal" in need:  # only the ELPD figure needs the log-likelihood
        models = dict(zip(("bimodal", "unimodal"), build_models(df)))
        for name in need:
            with models[name]:
                fits[name] = pm.compute_log_likelihood(fits[name], progressbar=False)
    return fits


def check_pdf_fonts(path):
    """Font names in ``path`` from pdffonts; fail on any non-Arial face."""
    exe = shutil.which("pdffonts")
    if exe is None:
        return None
    out = subprocess.run([exe, str(path)], check=True, capture_output=True,
                         text=True).stdout.splitlines()[2:]
    names = sorted({line.split()[0].split("+")[-1] for line in out if line.strip()})
    bad = [n for n in names if not n.startswith("Arial")]
    if bad:
        raise RuntimeError(f"{path}: non-Arial fonts {bad}")
    return names


def git_revision():
    try:
        rev = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO,
                                      text=True, stderr=subprocess.DEVNULL).strip()
        dirty = subprocess.check_output(
            ["git", "status", "--porcelain", "--untracked-files=no", "--", "notebooks", "unwrap"],
            cwd=REPO, text=True, stderr=subprocess.DEVNULL).strip()
        return rev, bool(dirty)
    except (OSError, subprocess.CalledProcessError):
        return pinned.code_revision(REPO), None


def render(name, fits, df, plots, out_dir):
    cell, func, _ = FIGURES[name]
    plt.close("all")
    fn = getattr(plots, func)
    if func == "plot_individual_ppc_grid":
        fn(fits["bimodal"], df, save=False)
    elif func == "plot_elpd_by_individual":
        fn({"Bimodal": fits["bimodal"], "Unimodal": fits["unimodal"]}, df, save=False)
    elif func == "plot_hypothesis_individual":
        fn(fits["bimodal"], save=False)
    fig = plt.gcf()
    path = out_dir / name
    # same arguments as unwrap.plots.save_figure (the notebook's saver),
    # without the creation date so reruns are byte-identical
    fig.savefig(path, dpi=300, bbox_inches="tight", pad_inches=0.01,
                transparent=False,
                metadata={"Creator": CREATOR, "CreationDate": None})
    plt.close(fig)
    return path


def main_supplements(argv=None):
    """``figures.py supplements``: the three supplementary figures."""
    parser = argparse.ArgumentParser(description="Supplementary locust direction-mixture figures from the pinned fits.")
    parser.add_argument("--output-dir", type=pathlib.Path, required=True)
    parser.add_argument("--font-dir", default=None,
                        help="directory of Arial .ttf files to register")
    parser.add_argument("--only", default=None,
                        help="comma-separated subset of: " + ", ".join(FIGURES))
    args = parser.parse_args(argv)

    names = list(FIGURES)
    if args.only:
        names = [n.strip() for n in args.only.split(",") if n.strip()]
        names = [n if n.endswith(".pdf") else n + ".pdf" for n in names]
        unknown = [n for n in names if n not in FIGURES]
        if unknown:
            parser.error(f"unknown figure(s) {unknown}; choose from {list(FIGURES)}")

    fonts = setup_fonts(args.font_dir)
    checkout = data_checkout()
    verify_inputs(checkout)

    posthoc.N_JOBS = min(posthoc.N_JOBS, KDE_WORKERS)
    apply_style(plots)

    df = supp_load_data(checkout)
    need = sorted({fit for n in names for fit in FIGURES[n][2]})
    fits = supp_load_fits(checkout, df, need)

    out_dir = args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    outputs = {}
    for name in names:
        path = render(name, fits, df, plots, out_dir)
        outputs[name] = {"sha256": sha256(path),
                         "notebook_cell": FIGURES[name][0],
                         "function": f"locust_decision.plots.{FIGURES[name][1]}",
                         "fits": [f"locust_direction_{f}" for f in FIGURES[name][2]],
                         "pdf_fonts": check_pdf_fonts(path)}
        print(f"saved {path}", flush=True)

    revision, dirty = git_revision()
    packages = ("numpy", "scipy", "pandas", "matplotlib", "arviz", "pymc",
                "pytensor", "xarray", "joblib")
    info = {
        "script": "notebooks/locust_decision/figures.py supplements",
        "notebook": "notebooks/locust_decision/locust_decision.ipynb",
        "code_revision": revision,
        "code_dirty": dirty,
        "data_repository": "jgraving/unwrap-data",
        "data_revision": DATA_REVISION,
        "inputs_sha256": INPUT_SHA256,
        "n_observations": int(len(df)),
        "n_individuals": int(df["animal_id"].nunique()),
        "log_likelihood": ("pm.compute_log_likelihood on the rebuilt PyMC graphs "
                           "(notebook cells 10/14, locust_decision.models.build_models) "
                           "for the ELPD figure; no sampling or refitting"),
        "seeds": {"individual_kde_base_seed": posthoc.BASE_SEED,
                  "individual_kde_bootstraps": posthoc.N_BOOT_KDE},
        "style_changes_vs_notebook": [
            "mathtext set to Arial (custom fontset) so '$-$' in the ELPD "
            "figure's x label is not drawn in DejaVu Sans",
            "PDF written without CreationDate and with Creator set to this script",
        ],
        "font_family": FONT_FAMILY,
        "fonts": fonts,
        "python": platform.python_version(),
        "packages": {p: importlib.metadata.version(p) for p in packages},
        "outputs": outputs,
    }
    (out_dir / f"{SUPP_STEM}.json").write_text(json.dumps(info, indent=2, sort_keys=True) + "\n")
    print(f"saved {out_dir / (SUPP_STEM + '.json')}", flush=True)


SUBCOMMANDS = ("composite", "supplements")


def main(argv=None):
    """``figures.py [composite|supplements] ...``; without a subcommand the
    composite is drawn (the former ``locust_circ_stats_figure.py``)."""
    argv = list(sys.argv[1:] if argv is None else argv)
    command = argv.pop(0) if argv and argv[0] in SUBCOMMANDS else "composite"
    return (main_supplements if command == "supplements" else main_composite)(argv)


if __name__ == "__main__":
    main()
