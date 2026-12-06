"""Programmatic reconstruction of the locust circular-statistics composite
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
     posterior-predictive direction density (``locust_posthoc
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
``unwrap.datasets.load_directional`` + ``rediscretize_parallel``; the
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
import re
import subprocess
import sys

import matplotlib as mpl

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
import pytensor.tensor as pt
import arviz as az
import PIL.Image
import PIL.ImageChops

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(HERE))

import unwrap  # noqa: E402
from unwrap.datasets import ensure_clone, load_directional  # noqa: E402
from unwrap.link.pymc import circular_modulo  # noqa: E402
from unwrap.preprocess import rediscretize_parallel  # noqa: E402

import fit_cache  # noqa: E402
import locust_posthoc as posthoc  # noqa: E402
import locust_direction_plots as plots  # noqa: E402

ASSETS = HERE / "assets" / "locust_circ_stats"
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
#: run 0.1 to 0.5, the pitch they get at 260 pt wide.
PANEL_F_XLIM = (-0.015, 0.545)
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
    checkout = ensure_clone(data_root=os.environ.get("UNWRAP_DATA_ROOT")).root
    raw = load_directional(data_root=checkout)
    df = rediscretize_parallel(raw)
    df["animal_id"] = pd.factorize(df["animal_id"], sort=True)[0]
    return df


def build_models(df):
    """Rebuild the two model graphs (mirrors notebook cells 10 and 14) so
    the cached draws can be scored for log-likelihood."""
    directions = df["direction"].values
    individuals = df["animal_id"].values.astype(np.int32)
    n_ind = df["animal_id"].nunique()

    def inverse_softplus(x):
        return pt.log(pt.exp(x) - 1)

    def sort(x, sort_idx):
        return pt.take(x, sort_idx, axis=-1)

    with pm.Model() as model_bimodal:
        mu_pop_unsorted = pm.VonMises("mu_pop_unsorted", mu=0, kappa=1e-6, shape=(2,))
        sort_idx = pt.argsort(circular_modulo(mu_pop_unsorted))
        mu_pop = pm.Deterministic("mu_pop", sort(mu_pop_unsorted, sort_idx))
        mu_kappa_unsorted = pm.LogNormal("mu_kappa_unsorted", mu=np.log(30.0), sigma=0.1, shape=(2,))
        mu_kappa = pm.Deterministic("mu_kappa", sort(mu_kappa_unsorted, sort_idx))
        mu_unsorted = (pm.VonMises("mu_unsorted", mu=0, kappa=mu_kappa_unsorted,
                                   shape=(n_ind, 2)) + mu_pop_unsorted)
        # identity link for mu: the von Mises likelihood is periodic, so the sum
        # needs no wrapping; "mu" is stored wrapped to [-pi, pi) for reporting only
        eta_mu = sort(mu_unsorted, sort_idx)
        mu = pm.Deterministic("mu", circular_modulo(eta_mu))
        kappa_log_pop_unsorted = pm.Normal("kappa_log_pop_unsorted", mu=inverse_softplus(2.0),
                                           sigma=0.5, shape=(2,))
        kappa_pop = pm.Deterministic("kappa_pop", sort(pt.softplus(kappa_log_pop_unsorted), sort_idx))
        kappa_sigma_unsorted = pm.HalfNormal("kappa_sigma_unsorted", sigma=1.5, shape=(2,))
        kappa_sigma = pm.Deterministic("kappa_sigma", sort(kappa_sigma_unsorted, sort_idx))
        kappa_log_unsorted = (pm.Normal("kappa_log_unsorted", mu=0, sigma=1.0, shape=(n_ind, 2))
                              * kappa_sigma_unsorted + kappa_log_pop_unsorted)
        kappa = pm.Deterministic("kappa", sort(pt.softplus(kappa_log_unsorted), sort_idx))
        weights_logit_pop = pm.Normal("weights_logit_pop", mu=0, sigma=0.5)
        weights_pop_unsorted = pm.math.sigmoid(pt.stack([weights_logit_pop, -weights_logit_pop]))
        weights_pop = pm.Deterministic("weights_pop", sort(weights_pop_unsorted, sort_idx))
        logit_sigma = pm.HalfNormal("logit_sigma", sigma=3.0)
        weights_logit = (pm.Normal("weights_logit_unsorted", mu=0, sigma=1.0, shape=(n_ind,))
                         * logit_sigma + weights_logit_pop)
        weights_unsorted = pm.math.sigmoid(pt.stack([weights_logit, -weights_logit], axis=-1))
        weights = pm.Deterministic("weights", sort(weights_unsorted, sort_idx))
        components = pm.VonMises.dist(mu=eta_mu[individuals], kappa=kappa[individuals])
        pm.Mixture("directions_obs", w=weights[individuals], comp_dists=components,
                   observed=directions)

    with pm.Model() as model_unimodal:
        mu_pop = pm.VonMises("mu_pop", mu=0.0, kappa=1e-6)
        mu_kappa = pm.LogNormal("mu_kappa", mu=np.log(30.0), sigma=0.1)
        mu_raw = pm.VonMises("mu_raw", mu=0.0, kappa=mu_kappa, shape=n_ind)
        eta_mu = mu_raw + mu_pop  # identity link; "mu" is wrapped for reporting
        mu = pm.Deterministic("mu", circular_modulo(eta_mu))
        kappa_log_pop = pm.Normal("kappa_log_pop", mu=inverse_softplus(2.0), sigma=0.5)
        kappa_sigma = pm.HalfNormal("kappa_sigma", sigma=1.5)
        kappa_log = (pm.Normal("kappa_log", mu=0.0, sigma=1.0, shape=n_ind)
                     * kappa_sigma + kappa_log_pop)
        kappa = pm.Deterministic("kappa", pt.softplus(kappa_log))
        pm.VonMises("directions_obs", mu=eta_mu[individuals], kappa=kappa[individuals],
                    observed=directions)

    return model_bimodal, model_unimodal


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


def draw_panel_titles(stage):
    """Panel letters and titles for the six-panel page.

    The reference page draws its own letters and titles, and its geometry is
    replayed for panels a, b and the two hypothesis panels; the texts are
    filtered out of that replay and redrawn here, because the flow of the
    figure - and every one of the titles - is ours.  Sizes and offsets are
    the reference page's - 32 pt bold letters, 17 pt titles at 13.74 / 21.465
    pt from the row top (d's two-line title starts at the letter instead,
    see PANEL_TITLES) - but the titles are bold, as the bat composite's are.
    """
    for text, x, y in PANEL_TITLES:
        stage.text(x, y, text, fontsize=TITLE_SZ, family=FONT_FAMILY, ha="center",
                   va="top", fontweight="bold", zorder=100)
    for text, x, y in PANEL_LETTERS:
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
    posterior-predictive direction density (``locust_posthoc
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
    # alpha lives). The observed-data band this panel used to carry is gone:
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
    replicates, ``locust_posthoc.both_models_ppc_stats``) against the observed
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
    - the module type size ``locust_direction_plots.FONT_SZ`` (used for the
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

    The compact label is a vector path (``locust_density_figure``), so it
    is centred on the old label and set on the old label's baseline."""
    from locust_density_figure import add_compact_unit_label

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


def build_figure():
    """Compose the page. Returns ``(fig, plotted)`` where ``plotted`` records
    the statistics the figure draws, for the provenance snapshot."""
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

    df = load_data()
    model_bimodal, model_unimodal = build_models(df)
    trace_bimodal, trace_unimodal = load_fits(model_bimodal, model_unimodal)

    fig = Figure(figsize=(PAGE_W / 72.0, PAGE_H / 72.0), dpi=72)
    stage = fig.add_axes([0, 0, 1, 1], zorder=0)
    stage.set_xlim(0, PAGE_W)
    stage.set_ylim(PAGE_H, 0)  # top-left origin
    stage.set_axis_off()

    # panel a from the reference artwork geometry
    spec = json.loads((ASSETS / "panel_a.json").read_text())
    draw_panel_a(stage, spec)
    draw_panel_titles(stage)

    # panels b and d: the house functions, drawn straight onto the page
    with _house_panel(fig, PANEL_B) as panel_b:
        models = {"Bimodal": trace_bimodal, "Unimodal": trace_unimodal}
        plots.plot_loo_elpd(models, save=False)
    rows = posthoc.loo_elpd_rows(models)
    lo = min(r[1] - r[2] for r in rows)
    hi = max(r[1] + r[2] for r in rows)
    panel_b.ax.set_xlim(lo - PANEL_B_PAD, hi + PANEL_B_PAD)
    panel_b.ax.set_xticks(_round_ticks(lo - PANEL_B_PAD, hi + PANEL_B_PAD))

    with _house_panel(fig, PANEL_D, dash=UNIFORM_DASH) as panel_d:
        plots.plot_hypothesis_density(trace_bimodal, save=False,
                                      uniform_text_off=PANEL_E_UNIFORM_OFF)
    stats = posthoc.hypothesis_density_stats(trace_bimodal)
    lo_d = float(np.min(stats["centers"] - stats["xerr"][:, 0]))
    hi_d = float(np.max(stats["centers"] + stats["xerr"][:, 1]))
    panel_d.ax.set_xlim(lo_d - PANEL_D_PAD, hi_d + PANEL_D_PAD)
    panel_d.ax.set_xticks(PANEL_D_XTICKS)

    # panel d (the reference page's c): the hypothesis test on the
    # predictive-density scale, polar, with the two hypothesis densities
    # marked at their angles
    ax_d, polar_plotted = draw_hypothesis_polar(fig, trace_bimodal, df)
    ax_d.set_zorder(5)

    # panel c: the predictive check, one polar per model against the data;
    # sets its own axes zorder
    predictive_plotted = draw_predictive_pair(fig, stage, trace_bimodal,
                                              trace_unimodal, df)
    stage.set_zorder(0)

    # panel f: the hypothesis test of panel e, one dot per animal, on the
    # geometric mean of each animal's predictive density (its ELPD
    # exponentiated) - a density, like panel e, not an ELPD sum like panel b,
    # and on e's own linear density scale.  Most animals sit right of the
    # uniform reference (0.159), which cuts through the left edge of the
    # vectorial-encoding stack.
    # The uniform reference is drawn but not labelled here - panel e labels
    # the same reference directly above.  The axes starts 1 pt
    # tall: the house swarm sets its y limits in points from its own packing,
    # and a polar/axes in points only draws 1 unit per point when the box
    # height equals the limit span, so the panel height is read back from the
    # limits and the axes re-placed, centred on PANEL_F_CENTER_Y to sit level
    # with panel c's polars.  (The height cannot be predicted from
    # the dot size alone: the greedy packer's stack reach is not monotonic in
    # the packing distance.)
    with _house_panel(fig, PANEL_F, dash=UNIFORM_DASH) as panel_f:
        plots.plot_hypothesis_density_swarm(
            trace_bimodal, save=False, dot_pt=SWARM_DOT_PT,
            pack_gap=SWARM_PACK_GAP, xlim=PANEL_F_XLIM, xticks=PANEL_F_XTICKS,
            uniform_label=False)
    f_x, _, f_w, _ = PANEL_F
    f_h = abs(panel_f.ax.get_ylim()[0]) * 2
    _place(panel_f.ax, (f_x, PANEL_F_CENTER_Y - 0.5 * f_h, f_w, f_h))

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
    for ax in (panel_d.ax, panel_f.ax):
        unit_density_xlabel(fig, ax)
    return fig, plotted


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
        "code_revision": _git_revision(REPO),
        "data_repository": "jgraving/unwrap-data",
        "data_revision": _git_revision(data_root / "unwrap-data"),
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


def main(argv=None):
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


if __name__ == "__main__":
    main()
