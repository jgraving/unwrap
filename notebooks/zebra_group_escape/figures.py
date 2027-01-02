"""Paper figures of the zebra group-escape study, one CLI::

    python notebooks/zebra_group_escape/figures.py [composite] --data-root DIR --group-fit-dir DIR ...
    python notebooks/zebra_group_escape/figures.py supplements --output-dir DIR ...

``composite`` (the default) rebuilds the paper's zebra figure from
stored data only: the aerial mosaic, the posture trajectories, the per-frame
bearings and two drone frames from ``jgraving/unwrap-data``, and the fits of
the notebook from ``jgraving/unwrap-fits``, all pinned with SHA-256
checksums. Nothing is sampled, refit, or downloaded outside those revisions.

* a  the map of the 5 m steps on the mosaic (``plots.draw_step_map``) with
     two circular callouts of real drone frames and the postures on them;
* b  one step's predictors from the pose data (outlined poses, 3 nearest);
* c-l  the step-level group models (see :data:`GROUP_CAPTION`), from
     summaries of the fits computed by ``consensus_results`` (cached on disk, see
     ``summary_cache``; JAX is used when it is installed, on a GPU if there
     is one).

Every fit must pass the notebook's convergence gate (zero divergences,
bulk ESS >= 400 and R-hat <= 1.01 on every estimate) before anything is
drawn. Exports: SVG (fonts outlined), PDF (the JPEG sources restored to
their image objects), a PNG preview rendered from the PDF, self-contained
HTML with the caption, and a provenance JSON recording fonts, package
versions, input hashes and the numerical summaries.

``supplements`` draws the supplementary figures from the fit of the full model (see the section of that name below).

Run from the repository root; see ``FIGURE.md`` in this folder for
provenance.
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import importlib.metadata
import io
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET

import matplotlib as mpl

# Headless rendering for the command line; in a notebook kernel (which
# imports this module for the standalone panels) keep the inline backend.
if "ipykernel" not in sys.modules:
    mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import ArrowStyle, Circle, FancyArrowPatch, Polygon, Rectangle
import numpy as np
from unwrap import pinned
from unwrap.plots.export import check_pdf_fonts, redirect_save, restore_jpeg_images
from unwrap.pinned import check_files, sha256
from unwrap.plots import Page
from unwrap.plots import register_pinned_fonts, resolve_fonts

HERE = Path(__file__).resolve().parent
NB = HERE.parent
ROOT = NB.parent
if str(NB) not in sys.path:
    sys.path.insert(0, str(NB))  # the study package
from zebra_group_escape import consensus  # noqa: E402

ASSETS = NB / "zebra_group_escape" / "assets"

#: jgraving/unwrap-data revision carrying the map data, the zebra
#: positions and the zebra fit cache (jgraving/unwrap-data#41). The zebra
#: fit blobs are byte-identical to those of revision
#: 31eb4bdb4a0fe9a0c0bd20df7f101dbd884a8dcc (the beetle/locust figures'
#: data pin).
DATA_REVISION = "df425cc5feca1e05644c63e20e116f69f7268398"
#: The panel a callout frames and postures (``zebra_panel_a/``: two single
#: drone video frames, cropped, their map extents, and the keypoints drawn
#: on them). The postures were extended to frame 13,159 (the end of b's
#: step) in bbf3949; the other files are unchanged from
#: :data:`DATA_REVISION`.
PANEL_A_REVISION = "bbf3949f60a7066f4411c1cdd87748b2280f737d"
#: ``zebra_bearings/scare_frames.csv`` and ``spp_ids.csv`` (read by
#: ``data.load_scare_frames``) are fetched from :data:`PANEL_A_REVISION`.
LATER_REVISION_FILES = ("zebra_bearings/scare_frames.csv",
                        "zebra_bearings/spp_ids.csv")

INPUT_HASHES = {
    'zebra_panel_a/088-5_f13100.jpg': '1c03f2760342f3cb9568d3a805094869e301346de444a4fb3cd0c14ad0af0c0e',
    'zebra_panel_a/088-5_f76470.jpg': '0dbeb2096f30d21a0113e4941a60a86f827914aaddabf046e232cdef9895343e',
    'zebra_panel_a/extents.json': '75ddc4f625675eeeff2e011b24e7f9c96915ba5667787a2cf33380fc641bac41',
    'zebra_panel_a/postures_observation088.parquet': '7384ccb5ecc8b9b96498df917916867c07c9f9a182fd9c4f6b59f063daec5c64',
    'zebra_bearings/mosaic/manifest.json': 'b705d1ea3df720ca212f510da9d00333b13c125c0831a5e74c9295d7e94e0bb3',
    'zebra_bearings/mosaic/tile_000.png': 'bebd6a8ce262377a130c90dc4f853e0109275ee6e07fea4ffdadc3ce3ef09bb8',
    'zebra_bearings/mosaic/tile_001.png': 'd49774d1977608374b97ee123573705155c8963e4a1dc338937d1046ba55705e',
    'zebra_bearings/mosaic/tile_002.png': '1798bae732618d9b8d3ef856ad3148cae88581d674914ae9b6a4dd1a33cfc0a2',
    'zebra_bearings/mosaic/tile_003.png': 'eb4729f4dbc851fd592a2e42e24f2112b307d0f23cde738794a21097dc3a3327',
    'zebra_bearings/mosaic/tile_004.png': '8d30110bad0939dc1938052477f632bcd78ccd94a23a7f79640f37f3e39a0c45',
    'zebra_bearings/mosaic/tile_005.png': 'ae3f1fc72c0e0019c5dc424f583386b86f7d9e48d97eae71b58ce8e9959100dc',
    'zebra_bearings/mosaic/tile_006.png': 'c471cc957edc439ba17a3288007e7bf10bcb4f91c92f6d6915b5e4fb03ccb507',
    'zebra_bearings/mosaic/tile_007.png': '9099290a363c3c379fb95a5a39b75302bf19a5a0b9bdb65a3f7c95c56f79ceeb',
    'zebra_bearings/postures/observation088-0.parquet': '009149fe37f1b6afeaa5c9749d391069d89363b877361f991526edfa9c7ea957',
    'zebra_bearings/postures/observation088-1.parquet': '7b032e2901e431659f8f0b42dcb0fd690ecb3fa483dbb90c0090eb3434401314',
    'zebra_bearings/postures/observation088-10.parquet': 'cccbfd4b5bc5ff226bbf3958a25761d9b18a934ed9d453d348043ba27ea45167',
    'zebra_bearings/postures/observation088-11.parquet': 'eb604cc1491615632a89c30e9e85fcfb6d004eb7b6a5a2bf37c79794e94bc1b3',
    'zebra_bearings/postures/observation088-12.parquet': '51c8dfdbbdb4b16a37bf044646ef9801e947efbbd162375fdc552a538d7ba639',
    'zebra_bearings/postures/observation088-13.parquet': '141305b3a6542710c75307ada2096b149ca4ce3cce9ec548310aedabcc5c6fc9',
    'zebra_bearings/postures/observation088-14.parquet': '8a0fc61d6bb3507326655e6772b333c3fe1628857525964a25dc677e72a7b369',
    'zebra_bearings/postures/observation088-15.parquet': '26d5cf065467abb6cad5704eb1e06b1dee865ea926c1df263035e3b1985d1128',
    'zebra_bearings/postures/observation088-16.parquet': '0024620d50a7960caa35d931f6274c34f0aa7d0cc45114cb92c32c35bc5fd6c0',
    'zebra_bearings/postures/observation088-17.parquet': 'be6ff111288648352f268d58f1cc6147b140852de767183b2fdaa834a50e9b06',
    'zebra_bearings/postures/observation088-2.parquet': '295ea4397fd83cd124d82c2650355689e1f381e19c5470317450570cbebcd538',
    'zebra_bearings/postures/observation088-3.parquet': 'd71692102f92ca5a1d8df80362e9cec76c729fe58594cdcc62dc5d9f4840f177',
    'zebra_bearings/postures/observation088-4.parquet': 'b930bad44b180bb182aa8702afad095ae5b6a640756c51d0d1d2879919e2194a',
    'zebra_bearings/postures/observation088-5.parquet': '7c3e667c14577a4c77058d272fb53c0009e624f0455f072590f7f71d732275b2',
    'zebra_bearings/postures/observation088-6.parquet': '36062e9bf66f22fb8f393090b35b1ba6c2250bf06e3b09588c858f56020e900e',
    'zebra_bearings/postures/observation088-7.parquet': 'd34970dc380e95be1092e1d4b9c257ec663a19c259a9719a31703c60020ee9a9',
    'zebra_bearings/postures/observation088-8.parquet': 'c19eff1aa35f61825ce3a44c3c0ae3e38b4ce3b047f7537666d285320efe9b99',
    'zebra_bearings/postures/observation088-9.parquet': '863790c54009016827e74b1a7d90a9d478f51879b8a7eb3e06eb2763ba73d0ab',
    'zebra_bearings/raw/observation088-0.parquet': '852ccd30371ae568e5f25d9688b946c912ed35e62d0f1b3058c3b16d223e017e',
    'zebra_bearings/raw/observation088-1.parquet': '7dbcafada56e5a115f7faaed3fc7bac4df4571fb6f4ee0475b46168858f7b7cf',
    'zebra_bearings/raw/observation088-10.parquet': 'a38fa10ae36f52087cc633e5d448fd925e4958a7c5610e8cfdcb93758d15952b',
    'zebra_bearings/raw/observation088-11.parquet': '5d4a20700eb3bff4a79ca54133cd2d2fd26532e16b64b074d6dfd06997a8d9a4',
    'zebra_bearings/raw/observation088-12.parquet': '8fdbff49f1abf9ee6219795d2ef30303a8cb718a40a7d1c317ca7558c8e49899',
    'zebra_bearings/raw/observation088-13.parquet': 'f0e3cb808f6c7921cd95dcbfd4fd655896a06dfe56783e081c6e2ace3a3f53eb',
    'zebra_bearings/raw/observation088-14.parquet': '6405d60e6037c2c66460586df41be54a563e30c3a5ceb240f2894fa1ac74a55c',
    'zebra_bearings/raw/observation088-15.parquet': '25bbadfd189c77e8dc0b1b8ef8b468a115eb3f9e86171858651a8b6f52860ca4',
    'zebra_bearings/raw/observation088-16.parquet': '5e54e45feace1d3b090605136a8c1782b0a520a1b4cf44e140db78daf2059538',
    'zebra_bearings/raw/observation088-17.parquet': '8543418cd2ca19e11aa1080b0f123f2620623c02190741230dde35cc8fc798b2',
    'zebra_bearings/raw/observation088-2.parquet': 'c4206d9b977aeb761d9c99dbf193cd6691ff46ec23f56ffb4b11a83060a19271',
    'zebra_bearings/raw/observation088-3.parquet': 'f1c22717c6168f11d925d2bb7a012b79ad02bdb3bf70fa78ef5f8e6bf42ba631',
    'zebra_bearings/raw/observation088-4.parquet': '989d098018db81079c3f4680416ea63a77cd0e471ca6ef072db64793dfba7af8',
    'zebra_bearings/raw/observation088-5.parquet': 'cf7c327ac064f8c331fa7002ada51ecdcebfaafb83a75fe5b1f43e0bb09cebe6',
    'zebra_bearings/raw/observation088-6.parquet': '58b07d05619eee249371d255aba6016057dd78afd66d85302c5587b92ba78f7b',
    'zebra_bearings/raw/observation088-7.parquet': 'f22b91eb524142b6b2d54c8d84b2b713f4edb19ce46db282957429444198eefa',
    'zebra_bearings/raw/observation088-8.parquet': '6a0175fd6e7151830c888eeb38cbf9414df728be4368dcb6c09f36771136fbd2',
    'zebra_bearings/raw/observation088-9.parquet': '9458cac455479de27905d650b7da76e0383c6dcce11e518d30358e890006c006',
    'zebra_bearings/scare_frames.csv': 'b6e21ba718753f3d51ad4e37200777d2f5688ba76f606a192b1122554383aa4a',
    'zebra_bearings/spp_ids.csv': '71fbd52282dba11827b54b5d89e283d5c74a9b5820c703658a7762abf80469df',
}

# ---------------------------------------------------------------------------
# Map window (map section of zebra_group_escape.ipynb)
# ---------------------------------------------------------------------------
MAP_FLIGHT = "observation088"
FOCAL_INDIVIDUAL = f"{MAP_FLIGHT}-5"
FPS = 30.0
FRAME_MAX = 90698                 # last usable tracking frame
PANEL_XLIM = (267525.0, 267680.0)    # UTM 37N meters
PANEL_YLIM = (37300.0, 37770.0)
MOSAIC_YLIM = (37290.0, 37770.0)     # mosaic read window (10 m clip below)
MOSAIC_MAX_SIDE_PX = 2600       # downsampled mosaic side (house value)
#: The published composite embeds the mosaic as a 640 x 1940 px raster.
# Limit the input raster before clipping it to the displayed map window.
MOSAIC_EMBED_SIDE = 1940         # long side of the embedded mosaic, px

# ---------------------------------------------------------------------------
# Layout, in page points, origin top-left (the published composite's,
# measured from the reference PDF and widened; see FIGURE.md).
# ---------------------------------------------------------------------------
MAP_RECT = (15.9, 12.3, 365.8, 1073.0)
MAP_FRAME_RECT = (13.7, 10.1, 367.9, 1075.2)
POLAR_RMAX = 2.5
POLAR_RTICKS = (1.0, 2.0)     # grid circles at KDE density 0 and 1

# Page coordinates (pt, y down). The full photographs extend beyond
# their circular masks. Rotations and arrow endpoints are from the artwork.
INSET_PRE = dict(center=(115.04, 331.45), r=65.25, side=208.7775, rotation=-90,
                 arrow=((81.36, 316.29), (129.57, 342.03)), anchor_frame=17623,
                 asset="drone_inset_pre.jpg")
INSET_POST = dict(center=(115.04, 743.02), r=67.16, side=214.9035, rotation=-45,
                  arrow=((149.63, 713.68), (108.58, 750.25)), anchor_frame=80780,
                  asset="drone_inset_post.jpg")
#: The callouts show real drone frames of the focal zebra
#: (``FOCAL_INDIVIDUAL``) with every tracked zebra's posture drawn on top. The
#: two crops are north-up, 16 m square, georeferenced in the posture
#: coordinates (``zebra_panel_a/extents.json`` in unwrap-data); frame 13100
#: is a fast walk 33 min before the approach, frame 76470 the group walking,
#: packed (6 within 3.5 m), 2.1 min after it. (The published callout frame
#: 17623 has the zebra under a tree.)
G_INSET_FRAMES = {"before": 13100, "after": 76470}
G_INSET_DIR = "zebra_panel_a"
#: Diameter of the ground shown in each circle, in focal-zebra trunk lengths
#: (the midpoint of its shoulders to the midpoint of its hips, kp4/kp5 to
#: kp6/kp7), so the focal zebra's body is drawn the same length in both
#: callouts; centred on the focal zebra (the middle of its keypoints'
#: bounding box, snout to tail tip). The trunk is 1.020 m in frame 13100 and
#: 1.041 m in frame 76470, so the views are 5.44 m and 5.55 m across (5.33,
#: the average of the earlier fixed 5 m and 6 m views in trunk lengths).
G_INSET_VIEW_BODIES = 5.33
#: Callout circles: larger than the published figure's so the
#: postures read (page pt; the post circle is nudged up off the track).
G_INSETS = {"before": dict(center=(115.04, 331.45), r=92.0),
            "after": dict(center=(115.04, 735.0), r=92.0)}
#: Earlier and later poses drawn behind and ahead of each callout zebra, as
#: in b: two poses each way, every 24 frames (30 fps; 0.8 s apart, 1.6 s
#: either side) around 13100 (a fast walk) and 76470 (the group walking,
#: packed, after the approach), so each trail is five poses about as far
#: apart as b's five through the step. The nearer pose is fainter than the
#: current one and the farther fainter still. Later poses past the end of a
#: track are left out. Before the approach the neighbours barely move, so
#: only the focal trail is drawn.
G_GHOST_STEP = {"before": 24, "after": 24}
G_GHOST_N = 2
G_GHOST_NEIGHBORS = {"before": False, "after": True}
#: Callout poses, drawn as b's outlines (:func:`pose_outline`): the current
#: poses filled white with a dark edge, the focal zebra's edge in orange
#: or purple; earlier and later poses fainter, the focal zebra's filled with a
#: pale tint of it, the neighbours' edge only (line widths in
#: pt).
G_INSET_POSE = dict(fill="white", fill_alpha=0.7, edge="0.15", lw=1.1,
                    focal_lw=1.6, ghost_lw=1.0, ghost_alpha=(0.7, 0.4),
                    ghost_edge="white", ghost_fill_alpha=0.45)
#: A neighbour's earlier (or later) poses are drawn only if its centroid
#: (kp0) moves at least this far (m) from its current position over that
#: trail, so standing animals stay uncluttered. The focal trail is always
#: drawn.
G_GHOST_MIN_MOVE = 1.0

#: Map legend: on the open ground left of the track, between the callouts.
G_MAP_LEGEND_ANCHOR = (0.30, 0.51)
# The reference scales the original map's point-based arrow styling by
# 1.519. The heading arrows' nominal length is still 12 UTM meters.
MAP_ARROW_SCALE = 1.5188
#: Map styling (lighter than the published artwork).
G_MAP = dict(focal_lw=3.0, edge_lw=0.8,
             neighbor_alpha=0.75, neighbor_lw=0.8,
             ring_lw=3.2, cone_lw=2.0, halo_lw=0.0,
             saturation=0.55, brightness=0.72)

# scale bar and north arrow, measured
SCALE_RECTS = ((296.5, 1014.2, 22.5, 8.7), (319.0, 1014.2, 22.6, 8.7))
SCALE_RECT_COLORS = ("white", "black")
SCALE_LABEL = (319.05, 1044.0)
NORTH_X = 319.05
NORTH_Y = 911.4                 # "N" text centre
NORTH_TIP_Y = 930.48
NORTH_BASE_Y = 988.19
NORTH_HEAD_LEN = 21.27
NORTH_HEAD_WIDTH = 18.23
NORTH_TAIL_WIDTH = 3.80

# typography (the sizes of the former "companion" style)
FS = dict(letter=22.0, title=15.0, degree=13.0,
          tick=14.0, axis=14.0, bottom_legend=14.0, scale=13.0,
          north=15.0, map_legend=13.0)

# marker sizes (points), measured
MS_GROUP_PRE = 9.9          # c/d pre square side, pt
MS_GROUP_POST = 8.8         # c/d post circle: s = pi/4 d^2, d = 9.9 pt
MS_EMP_PRE = 7.6            # e pre square side, pt
MS_EMP_POST = 6.6           # e post circle, d = 7.4 pt

PREVIEW_SCALE = 2               # PNG preview: 2 pixels per page point

SCARE_FRAME_NOTE = (
    "The raw per-frame pre_scare flag flips at frame 53902 for all 18 "
    "observation088 tracks, while scare_frames.csv lists observation088 at "
    "frame 72703. The map splits pre- and post-approach steps at the "
    "scare_frames.csv frame (72703), the frame the models use."
)


# ---------------------------------------------------------------------------
# Panels c-l: the step-level group models
# ---------------------------------------------------------------------------
#: The fits of panels f to j, by file name: those of ``consensus.FIT_FILES``, pinned in
#: jgraving/unwrap-fits (``consensus.PIN_REVISION``, ``consensus.PIN_SHA256``). They are read from
#: ``--group-fit-dir`` and checked against these hashes. Nothing is refitted.
GROUP_FIT_HASHES = {Path(name).name: value for name, value in consensus.PIN_SHA256.items()}
GROUP_FIT_REVISION = consensus.PIN_REVISION
#: The flight of the time series in panel e (the mapped flight).
TIME_SERIES_FLIGHT = "observation088"
GROUP_GRID_CX = 624.1                     # centre of the right-hand grid
#: a: the species photograph, an inset in the map's top-right corner
#: (unscaled map page coordinates; scaled with the map), showing the
#: crop G_PHOTO_CROP of the photograph (x0, y0, x1, y1 as image fractions;
#: same aspect as the inset).
G_PHOTO_INSET = (238.0, 14.0, 357.0, 98.0)
G_PHOTO_CROP = (0.15, 0.0, 0.95, 0.85)
#: b: how one step's predictors come from the pose data. The pre-approach
#: callout frame of a, the focal zebra's 5 m step through it, and six
#: tiles on the focal zebra and its 3 nearest neighbors: one for each predictor and the heading.
G_STEP_FRAME = 13100
G_STEP_POSE_RECT = (350.0, 44.0, 464.0, 158.0)   # pose data (page pt)
G_STEP_POSE_HALF_M = 3.6                         # half the pose view (m)
G_STEP_TILE = 66.0                               # feature tile side (pt)
G_STEP_TILE_X = (490.0, 566.0, 642.0)            # tile columns' left edges
G_STEP_TILE_Y = (24.0, 110.0)                    # tile rows' top edges
#: b's cartoon ground: excess-green threshold for vegetation, and colours.
G_STEP_GREEN = 30
G_STEP_GROUND, G_STEP_VEGETATION = "#f3eee4", "#dce9d0"
#: Poses drawn through the step in b's pose view (first to last frame).
G_STEP_GHOSTS = 5
#: b: the focal zebra's 3 nearest (not orange, which marks pre-approach).
G_STEP_NEIGHBOR_COLOR = "#3a3a3a"
G_STEP_TILE_HALF_M = 3.3                         # half a tile's view (m)
#: Per-tile shifts (m, east and north) of the view centre: the zebras sit
#: in the upper part, leaving a strip along the bottom for the value.
G_STEP_VIEW_SHIFT = {"speed": (0.0, -0.9), "distance": (0.0, -0.9),
                     "alignment": (0.0, -0.9), "direction": (0.0, -0.9), "heading": (0.3, -1.0)}
#: Half the view of the tile with two steps (m), which is centered where they meet.
G_STEP_PREVIOUS_HALF_M = 5.6
G_DAG_RECT = (640.0, 16.5, 880.0, 170.5)    # d: causal diagram (top in line with c)
G_TS_SPEED = (474.0, 220.0, 880.0, 258.0)   # e: speed time series axes
G_TS_DIST = (474.0, 268.0, 880.0, 306.0)    # e: neighbor distance axes
G_TS_ALIGN = (474.0, 316.0, 880.0, 354.0)   # e: neighbor alignment axes
#: d: neighbor distance, neighbor alignment and the neighbor direction of
#: the relative heading come from each individual's 3 nearest neighbors, the
#: neighbors the models' group predictors use (``data.NEIGHBOR_K``). Per
#: frame here rather than per step, so the alignment of 3 sits near 1 much of
#: the time (3 random headings already give about 0.5).
TIME_SERIES_NEIGHBOR_K = 3
G_TS_HEADING = (474.0, 364.0, 880.0, 404.0)  # e: relative heading axes
#: e: one polar before and one after the approach, each spanning the range
#: of group alignment as drawn in g (2nd to 98th percentile): the
#: two ends and the midpoint (light to dark).
#: e: a 2 x 2 of polars, columns pre/post, rows neighbor alignment / speed.
G_POLARS_E = ((470.0, 545.0), (580.0, 545.0))
G_POLARS_E_SPEED = ((470.0, 630.0), (580.0, 630.0))
#: e: the leave-one-individual-out model comparison.
G_LOO_RECT = (500.0, 500.0, 630.0, 650.0)   # same bottom as f, nearly its height
#: Polars between the step-density strip and the curves of h-j, in two
#: staggered rows: row centres and largest half-width (pt).
#: The polars of the higher curve (at the top of the range that both curves
#: cover, :func:`higher_curve`) takes the upper row. The rows sit inside
#: the curve axes, in the empty space above the curves (the y scale leaves
#: room for them). The curve axes are as short as they can be with every
#: polar clear of the curves and bands below it (:func:`compact_curve_bottom`).
G_MINI_ROWS = (826.0, 867.0)   # centres (pt) of the upper and lower rows of polars
G_MINI_CLEAR = 1.0             # gap (pt) between a polar and the band under it
#: Height (pt) of the highest band above 0.
G_CURVE_DATA_H = 190.0
G_MINI_EDGE = 38.0
#: Slowest speed drawn (m/s): below it a zebra is standing.
G_MIN_SPEED = 0.03
G_POLAR_D = G_POLARS_E[0]
G_POLAR_EDGE_PT = 36.0
G_POLAR_RING = 0.5            # f: zero-density ring radius (peak at +1)
G_ALIGN_RANGE_Q = (0.02, 0.98)
G_FOREST = (748.0, 496.0, 880.0, 650.0)      # g: log-kappa effects
#: g, h, i: predictive density against speed, neighbor distance and neighbor
#: alignment (curve axes), a row across the whole page under a-f, with a
#: step-density strip under each. (The bottom, 1100, is replaced when drawn:
#: :func:`compact_curve_bottom`.)
G_CURVES = ((76.0, 806.0, 374.0, 1100.0), (409.0, 806.0, 707.0, 1100.0),
            (742.0, 806.0, 1040.0, 1100.0))
G_CURVE_LETTERS_Y = 786.0
#: The step-density strips' top and bottom below the curve axes' bottom (pt).
G_GI_STRIP = (8.0, 54.0)
#: The figure supplement on pairs of predictors (:func:`plot_joint_maps`):
#: one row per pair, the pre- and post-approach maps side by side, each with
#: its steps' densities below (x) and to the right (y). In points on the
#: supplement's own page.
G_JOINT_PAIRS = (("speed", "distance"), ("speed", "alignment"),
                 ("distance", "alignment"))
G_JOINT_PAGE = (548.0, 728.0)
G_JOINT_X0 = (64.0, 316.0)           # left edges of the pre and post maps
G_JOINT_Y0 = (34.0, 250.0, 466.0)    # top of each pair's maps
G_JOINT_SIZE = (190.0, 130.0)        # map width and height
G_JOINT_STRIP = 26.0                 # marginal strips (below and beside)
G_JOINT_CBAR = (194.0, 690.0, 354.0, 698.0)   # colour bars: pre, then post below
#: Row titles, left-aligned beside the row's first letter.
G_HEADINGS = [("Model comparison", 416.0, 482.0),
              ("Approach effect contribution", 674.5, 482.0)]
G_LETTERS = [("a", 31.8, 38.0, "white"), ("b", 346.0, 22.0, "black"),
             ("c", 640.0, 22.0, "black"), ("d", 390.6, 202.0, "black"),
             ("e", 390.6, 482.0, "black"), ("f", 649.1, 482.0, "black")]

#: The figure is wider than the published page: d-f are stretched
#: horizontally, their left edge (x = 390 pt as laid out) moved to G_X1 so
#: their letters line up with b's.
G_PAGE_W = 1060.0
G_X0 = 390.0
G_X1 = 346.0
G_SCALE = (G_PAGE_W - 20.0 - G_X1) / (880.0 - G_X0)
#: Then b-f are enlarged together, about the top of the page, to fill the
#: width beside the map (a), which ends level with e and f: their left edge
#: moves from G_X1 to G_BLOCK_X. Type keeps its size.
G_BLOCK_X = 318.0
G_BLOCK_Y = 12.0
#: b, the before/after model (:mod:`before_after`), is a row above the other
#: panels beside the map, which move down by its height (pt).
G_BA_HEIGHT = 190.0
#: b: centres (x) and box side of the four flights' rings, and the axes of the
#: concentrations between and within individuals.
G_BA_RING_X = (372.0, 480.0, 588.0, 696.0)
G_BA_RING = (42.0, 130.0)      # top and side
G_BA_R = ((816.0, 62.0, 916.0, 152.0), (942.0, 62.0, 1042.0, 152.0))
G_BLOCK_SCALE = (G_PAGE_W - 20.0 - G_BLOCK_X) / (G_PAGE_W - 20.0 - G_X1)


def stretch_x(x):
    """Page x after d-f are stretched to the wider page."""
    return G_X1 + (x - G_X0) * G_SCALE


def stretch_rect(rect):
    """``rect`` with both x edges moved by :func:`stretch_x`."""
    x0, y0, x1, y1 = rect
    return (stretch_x(x0), y0, stretch_x(x1), y1)


def enlarge_x(x):
    """Page x after the panels beside the map are enlarged by ``G_BLOCK_SCALE``."""
    return G_BLOCK_X + (x - G_X1) * G_BLOCK_SCALE


def enlarge_y(y):
    """Page y after the same enlargement, moved down by the height of panel b."""
    return G_BLOCK_Y + G_BA_HEIGHT + (y - G_BLOCK_Y) * G_BLOCK_SCALE


def enlarge_rect(rect):
    """``rect`` with its edges moved by :func:`enlarge_x` and :func:`enlarge_y`."""
    x0, y0, x1, y1 = rect
    return (enlarge_x(x0), enlarge_y(y0), enlarge_x(x1), enlarge_y(y1))


G_DAG_RECT = enlarge_rect((732.0, G_DAG_RECT[1], G_PAGE_W - 20.0, G_DAG_RECT[3]))
G_TS_SPEED, G_TS_DIST, G_TS_ALIGN, G_TS_HEADING, G_LOO_RECT, G_FOREST = (
    enlarge_rect(stretch_rect(r)) for r in (G_TS_SPEED, G_TS_DIST, G_TS_ALIGN,
                                            G_TS_HEADING, G_LOO_RECT, G_FOREST))
G_STEP_POSE_RECT = enlarge_rect(G_STEP_POSE_RECT)
G_STEP_TILE *= G_BLOCK_SCALE
G_STEP_TILE_X = tuple(map(enlarge_x, G_STEP_TILE_X))
G_STEP_TILE_Y = tuple(map(enlarge_y, G_STEP_TILE_Y))
# Headings keep their 25.5 pt offset from their row letters.
G_HEADINGS = [(t, enlarge_x(stretch_x(x - 25.5)) + 25.5, enlarge_y(y)) for t, x, y in G_HEADINGS]
G_HEADINGS.append(("Headings pre- and post-approach", G_BLOCK_X + 25.5, 22.0))
G_LETTERS = [(c, x if c == "a" else
              enlarge_x(x if c == "b" else 718.0 if c == "c" else stretch_x(x)),
              y if c == "a" else enlarge_y(y), col)
             for c, x, y, col in G_LETTERS]
# Panel b is the before/after model, so the others move up one letter.
G_LETTERS = [(c if c == "a" else chr(ord(c) + 1), x, y, col) for c, x, y, col in G_LETTERS]
G_LETTERS += [("b", G_BLOCK_X, 22.0, "black")]
# g-i (now h-j) follow the bottom of the row above.
G_CURVE_SHIFT = G_FOREST[3] + 38.0 - 754.3
G_CURVES = tuple((x0, y0 + G_CURVE_SHIFT, x1, y1 + G_CURVE_SHIFT)
                 for x0, y0, x1, y1 in G_CURVES)
G_MINI_ROWS = tuple(y + G_CURVE_SHIFT for y in G_MINI_ROWS)
G_CURVE_LETTERS_Y += G_CURVE_SHIFT
G_LETTERS += [(c, max(rect[0] - 58.0 if c == "h" else rect[0] - 24.0, 18.0),
               G_CURVE_LETTERS_Y, "black") for c, rect in zip("hij", G_CURVES)]
#: Page y where the map (a) ends: level with the bottom of e's and f's x labels.
G_MAP_BOTTOM = G_FOREST[3] + 38.0
#: Angle labels of the relative-heading polars (0 = the other zebras' mean
#: direction at the top, clockwise), as (text, dx, dy) on the compass grid.
G_ANGLE_LABELS = [("0\u00b0", 0.0, -96.0), ("+90\u00b0", 96.0, 0.0),
                  ("\u00b1180\u00b0", 0.0, 96.0), ("\u221290\u00b0", -96.0, 0.0)]
GROUP_CAPTION = (
    "Escape responses of Grevy's zebra (*Equus grevyi*) filmed from "
    'overhead drones at the Mpala Conservancy, Kenya. The models pool four '
    'drone flights (observations 066, 074, 083 and 088; 59 individuals: 18,'
    ' 12, 11 and 18 respectively); panels a and e show one approach '
    '(observation088, 18 tracked individuals), and panels b and f-j all four '
    'flights. (a) The 5 m steps that the models use, on the aerial orthomosaic of '
    'the grazing site: the steps of the focal individual in color (orange before '
    'the approach, purple after) and those of its neighbors (the rest of the group) '
    'in white. The circular insets show the drone video frame at the moment '
    'indicated by each callout (upper: a fast walk 33 min before the approach; '
    'lower: walking in a dense group 2.1 min after it, with six individuals '
    'within 3.5 m), 5.4 m (upper) and 5.6 m (lower) across (5.33 times the focal '
    'individual\'s trunk length, shoulders to hips, so it is drawn the same '
    'length in both) and centered on the '
    "focal individual, north up, with every tracked individual's posture drawn "
    'on it as an outline from its keypoints as in c (snout, head, neck, '
    'shoulders, hips, tail base and tail tip), the focal individual in color. '
    'Fainter outlines behind and ahead of the focal individual (tinted in its '
    'color) and, after the approach, its neighbors show their poses 0.8 and 1.6 s earlier '
    'and later. The photograph '
    "(top right) shows a Grevy's zebra (photo: Blair R. Costelloe, used with permission). "
    '(b) Mean directions before (orange) and after (purple) the approach, '
    'in compass directions (north at the top, clockwise, as in a). '
    "Outside the ring, the population distribution of the individuals' mean directions, a von Mises "
    'with concentration kappa_mu around the population mean direction (averaged over the posterior of '
    'kappa_mu, centered on the posterior mean direction; the height is the square root of the density); '
    "inside, each individual's mean direction (posterior mean). "
    'Right, the predictive density at the mean direction in each flight (rad^-1; posterior '
    "mean, 90% HDI; dashed, the uniform density): of the individuals' mean directions around the "
    'population mean (between, from kappa_mu; log axis), and of the headings of a typical individual '
    'around its own mean (within, from the population kappa; linear axis). '
    'In the other panels headings are measured from the neighbors at the same moment. '
    "(c) How one step's predictors come from the pose data: every tracked "
    "individual at the moment of the upper callout of a, drawn as an outline "
    "from its keypoints, the focal individual's 5 m step through it (blue "
    'arrow, start at the white dot, with its smoothed track) and its 3 nearest '
    'neighbors (dark gray, by mean log distance over the step). The tiles, zoomed '
    'on these four, show the step and its values: speed (the focal '
    "individual's step, blue, and each neighbor's net displacement over the "
    "same frames, dark gray, with the neighbors' geometric-mean speed), the neighbor "
    'distance (geometric mean over the step), the neighbor alignment (each '
    "neighbor's mean body orientation over the step, and the resultant length "
    'R of the three), the neighbor direction (the circular mean of those orientations), the previous '
    "heading (light blue: the focal individual's step just before) and the heading (blue, with the "
    'neighbor direction and the previous heading from the same point), the directions in degrees '
    'clockwise from north, all on '
    'a simplified map of vegetation (green) and bare ground from the frame. '
    "(d) The causal diagram. The approach can change a step's heading directly, or through the "
    'mediators (shaded box): speed, the neighbor distance, the directions the neighbors face, '
    "and the individual's previous heading. The arrows to and from the box stand for every mediator, and the mediators can also affect each other. The direct "
    'effect includes a change in the group mean direction, which the model estimates for each flight '
    "before and after the approach. The focal individual's speed and its neighbors' speed rise "
    'together, and the data cannot separate them, so they enter g as one mediator. '
    'Terms used throughout: the neighbor direction and neighbor alignment are the circular mean '
    "and resultant length of the neighbors' body orientations; the relative heading is an "
    "individual's heading minus the neighbor direction. (e) One approach, measured as the models measure a "
    'step: every second, each individual gets a 5 m step centered on that '
    'moment (the frame window is widened equally both ways until its ends '
    'are 5 m apart; none while it stands or across a tracking gap), and the '
    "step's speed (5 m over its duration), neighbor distance "
    '(geometric-mean distance to its 3 nearest neighbors over the step), '
    "neighbor alignment (resultant length of those neighbors' "
    'orientations) and heading are computed with the step-table code. Speed, '
    'distance and alignment are averaged per individual (thin lines; thick, '
    'the median) in 5 s bins: '
    'geometric means of speed (m/s) and distance (m), and the mean '
    'neighbor alignment. In blue, the '
    "mean cosine of the steps' headings relative to their "
    "neighbors' direction (1 when steps follow the neighbors, 0 when "
    'unrelated to them, negative when they point away) over centered 30 s '
    'windows, per individual (thin) and pooled (thick). Time is in minutes '
    'from the approach (dashed line). '
    '(f-j) Each track was resampled into 5 m steps; the response is the heading of each step that '
    'directly follows another ({steps} steps), and the predictors are taken over the frames of the step '
    'from its 3 nearest neighbors (by mean distance over those frames; all of them when fewer were '
    'tracked). In the von Mises models, the log density of a heading is a sum of terms: the cosine of its '
    'angle to the neighbor direction, multiplied by the concentration kappa_neighbor; the cosine of its angle '
    "to the individual's previous heading, multiplied by kappa_previous; and the cosine of its angle to "
    'the group mean direction, multiplied by kappa_group. The model estimates the group mean direction for '
    'each flight before and after the approach. (f) Model '
    'comparison by PSIS leave-one-individual-out cross-validation: the difference in expected log '
    'predictive density (ELPD) from the best model, +/- 1 SE of the paired difference across '
    'individuals. The bottom row is the model of b, which only compares the steps before and after the approach: each individual has its own '
    'mean direction around the group mean direction. Each row above it adds one feature to the model below, first those of the '
    'individual itself and then those of its neighbors: the previous heading (which replaces the mean direction of each individual), '
    "the individual's speed (a predictor of kappa_previous, kappa_group and, from the next row on, kappa_neighbor), "
    "the neighbor direction, the neighbor alignment, the neighbors' speed and the neighbor "
    'distance (predictors of kappa_neighbor). The alignment enters as the angular spread of the neighbors\' '
    'orientations, with its sign reversed. In every model, the concentrations can change with the approach and '
    'differ between individuals. Features are added in a fixed order, from the movement of the individual itself to that of its '
    'neighbors. Each gain is therefore conditional on the features below it and does not rank the features by importance. '
    '(g) What drives the approach response: the predictive density at the '
    'neighbor direction at the population level before '
    'and after the approach (points, 90% HDI), and the parts of the change '
    '(bars, posterior mean; lines, 90% HDI; blue raises the density, red lowers '
    'it; each label has the color of its bar): the direct effect of the approach, the mediators together '
    '(the indirect effect), the contribution of each mediator (lighter bars), and the total effect, above the '
    "line. The direct effect includes a change in the estimated group mean direction. Speed combines the focal individual's speed and its neighbors' (correlation {speed_corr} over all "
    'steps). {decomposition} The split follows causal Shapley values (Heskes et al. 2020) under the ordering '
    'approach, then the mediators as one block, then heading: the parts add up to the total, and a mediator '
    'that is not moved keeps its value from before the approach. The contributions of the mediators are an '
    'attribution, not path-specific effects, because the mediators have no known order. '
    'kappa_neighbor changed from {kappa_neighbor} and kappa_previous from {kappa_previous} (typical '
    'individual, geometric mean over the steps before and after the approach). '
    'Limitations: the focal individual and its neighbors influence each other, and the '
    'environment is not measured. '
    '(h-j) Predictive density at the '
    'neighbor direction (rad^-1) for a typical individual '
    'against speed (h; the individual\'s and its neighbors\' speed set '
    'together), neighbor distance (i) and neighbor alignment (j), log axes for '
    'h and i; each curve over the range of the predictor before or after the approach (2nd to '
    '98th percentile; speeds from 0.03 m/s); each curve averages the predicted '
    'density over the other predictors, the previous heading and the group mean direction at their values '
    'observed before or after the approach; posterior mean and 90% HDI band; dashed line, '
    'uniform density 1/(2π). Below each panel, the distribution of the steps over the '
    'predictor before and after the approach (Gaussian kernel density of logit alignment, '
    'mapped back to the 0-1 scale, median alignment {medians}; of log speed and log '
    'distance, per unit log value), over the range of the curve. '
    'Above the curves, predicted relative headings (0° at the top, clockwise, '
    'density drawn outward from a gray ring) at both ends and the midpoint '
    '(geometric for h and i) of each curve, each tied to its point on '
    'the curve, those of the higher curve in the upper row. '
    'Panels g-j come from the full model (4 chains x '
    '2,000 draws, zero divergent transitions). The supplement has the concentrations and the curves of '
    'each individual, the density over pairs of predictors, and the posterior predictive check.'
)


def group_caption(g):
    """:data:`GROUP_CAPTION` with the numbers that come from the fits filled
    in from the group context ``g``: panel g's total, direct and indirect
    effects, and ``kappa_neighbor`` and ``kappa_previous`` (posterior mean and 90% HDI), the median neighbor
    alignment before and after the approach, the number of steps and the Pearson correlation of
    the speeds of the focal individual and its neighbors (``FocalSpeed``, ``NeighborSpeed``) over all steps."""
    c = g["decomposition"]["contrib"].set_index("factor")
    df = g["df"]
    med = [float(np.median(df.loc[df["Approach"] == approach, "NeighborAlignment_R"]))
           for approach in (0, 1)]
    speed_corr = float(np.corrcoef(df["FocalSpeed"], df["NeighborSpeed"])[0, 1])

    def fmt(k):
        m, lo, hi = c.loc[k, ["mean", "lo", "hi"]]
        return f"{m:+.2f} [{lo:.2f}, {hi:.2f}]".replace("-", "\u2212")

    text = (f"Total effect {fmt('Total')}, direct {fmt('Direct')}, indirect "
            f"(all mediators together) {fmt('Indirect')} (rad^-1, posterior "
            "mean [90% HDI]).")
    kappas = g["concentrations"].set_index(["concentration", "quantity"])

    def change(name):
        return " to ".join("{:.1f} [{:.1f}, {:.1f}]".format(*kappas.loc[(name, f"kappa {when}"), ["mean", "lo", "hi"]])
                           for when in ("before", "after"))

    return (GROUP_CAPTION.replace("{decomposition}", text)
            .replace("{medians}", f"{med[0]:.2f} before, {med[1]:.2f} after")
            .replace("{speed_corr}", f"{speed_corr:.2f}")
            .replace("{steps}", f"{len(df):,}")
            .replace("{kappa_neighbor}", change("kappa_neighbor"))
            .replace("{kappa_previous}", change("kappa_previous")))


def prepare_inputs(root, *, download=False):
    """Check the pinned unwrap-data inputs against :data:`INPUT_HASHES`.

    Missing files are fetched from ``jgraving/unwrap-data`` at
    :data:`DATA_REVISION` (the panel-a frames and the two CSVs at
    :data:`PANEL_A_REVISION`) when ``download`` is set; existing files are
    verified in place and never overwritten.
    """
    revisions = {relative: PANEL_A_REVISION for relative in INPUT_HASHES
                 if relative.startswith(f"{G_INSET_DIR}/") or relative in LATER_REVISION_FILES}
    return pinned.fetch(root, INPUT_HASHES, DATA_REVISION, download=download,
                        revisions=revisions)


def prepare_step_inputs(root, *, download=False):
    """Check every file the step table reads against :data:`DATA_INPUTS`.

    The composite scores the step table of all four flights against the
    group fits, so the 066, 074 and 083 tracks are pinned as well as the
    088 tracks of the map (:data:`INPUT_HASHES`, which alone decides the
    map's tracks). Missing files are fetched at :data:`SUPP_DATA_REVISION`
    when ``download`` is set. Raises before any summary is computed when a
    file is missing or changed, or when the species list names a track file
    that is not pinned. Returns the checked hashes.
    """
    root = pinned.fetch(root, DATA_INPUTS, SUPP_DATA_REVISION, download=download)
    unpinned = sorted(set(data_files_read(root)) - set(DATA_INPUTS))
    if unpinned:
        raise ValueError(f"zebra step table reads unpinned files: {unpinned}")
    return dict(sorted(DATA_INPUTS.items()))


def check_assets():
    """Verify the committed raster assets against their manifest."""
    manifest = json.loads((ASSETS / "images.json").read_text())
    for name, item in manifest["images"].items():
        path = ASSETS / name
        if not path.is_file():
            raise FileNotFoundError(f"Missing asset {path}")
        if sha256(path) != item["sha256"]:
            raise ValueError(f"Asset checksum mismatch: {path}")
    if sha256(ASSETS / "reference.pdf") != manifest["source_sha256"]:
        raise ValueError("Reference PDF checksum mismatch")
    return manifest


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
def load_group_context(root, group_fit_dir=None, cache_dir=None, before_after_fit=None):
    """Load and check the fits of the step headings and build the model panels' data.

    Every fit is checked against :data:`GROUP_FIT_HASHES`, and must have no divergences and pass
    the notebook's gate (bulk ESS >= 400 and R-hat <= 1.01 on every estimate). The step table is
    rebuilt from the pinned positions and bearings. Model selection is PSIS
    leave-one-individual-out (``consensus.group_loo_comparison``), and the other summaries come from
    ``consensus_results``.

    With ``cache_dir`` the summaries are read from disk when the fits, the
    step table and the code that computes them are unchanged
    (``summary_cache``), so a change of layout redraws without
    recomputing them. The fit hashes are always checked.
    """
    import arviz as az

    from zebra_group_escape import data as preprocess
    from zebra_group_escape import consensus_results
    from zebra_group_escape.summary_cache import SummaryCache, table_hash

    fit_dir = Path(group_fit_dir) if group_fit_dir else consensus.fetch_fits() / "fit_cache"
    fit_hashes = check_files(fit_dir, GROUP_FIT_HASHES, "zebra fits")
    df_all = preprocess.build_step_table(data_root=Path(root))
    df = preprocess.with_previous_heading(df_all)
    cache = SummaryCache(cache_dir, {"fits": fit_hashes, "steps": table_hash(df)})
    fits = {name: consensus.read_fit(name, fit_dir) for name in consensus.MODELS}
    gates = cache(consensus.gate_table, fits)
    failed = gates[(gates["divergences"] > 0) | (gates["flagged parameters"] > 0)]
    if len(failed):
        raise ValueError(f"fits that fail the notebook gate:\n{failed.to_string()}")
    loo = cache(consensus.group_loo_comparison, fits, df)
    best = fits[consensus.FULL]
    curves, rel = {}, {}
    for name in ("speed", "distance", "alignment"):
        curves[name] = cache(consensus_results.density_curves, best, df, predictor=name, min_speed=G_MIN_SPEED)
        rel[name] = cache(consensus_results.relative_densities, best, df, predictor=name, min_speed=G_MIN_SPEED,
                          range_q=G_ALIGN_RANGE_Q)
    speeds, group_ts = preprocess.flight_time_series(TIME_SERIES_FLIGHT,
                                                     data_root=Path(root),
                                                     neighbor_k=TIME_SERIES_NEIGHBOR_K)
    decomposition = cache(consensus_results.approach_decomposition, best, df)
    concentrations = cache(consensus_results.concentration_effect, best, df)
    if cache_dir is not None:
        print(f"Summaries: {len(cache.hits)} read from {cache_dir}, "
              f"{len(cache.misses)} computed")
    extra = {}
    if before_after_fit is not None:
        from zebra_group_escape import before_after

        flight_individuals = before_after.individual_table(df_all)
        idata = before_after.with_code_names(az.from_netcdf(before_after_fit))
        checks = before_after.sampling_checks(idata)
        if not checks["passed"]:
            raise ValueError(f"The before/after fit fails its checks: {checks}")
        extra["before_after"] = before_after.quantities(idata, flight_individuals)
        extra["before_after_summary"] = {
            "fit_sha256": hashlib.sha256(Path(before_after_fit).read_bytes()).hexdigest(),
            "checks": checks, "flights": before_after.summarize(idata, flight_individuals)}
    return {**extra, "df_all": df_all, "df": df, "loo": loo, "curves": curves, "rel": rel,
            "decomposition": decomposition, "concentrations": concentrations, "gates": gates,
            "speeds": speeds, "group_ts": group_ts,
            "fit_dir": str(fit_dir), "fit_sha256": fit_hashes}


def build_context(data_root, *, mosaic_max_side_px=MOSAIC_MAX_SIDE_PX,
                  group_fit_dir=None, cache_dir=None, before_after_fit=None):
    """Load every input and assemble the drawing context.

    Returns a dict with the mosaic array + extent, the inset anchor
    positions, the callout frames, and the group models' summaries (:func:`load_group_context`).
    """
    from unwrap.datasets import (load_zebra_group_escape_mosaic,
                                 load_zebra_group_escape_postures)
    from zebra_group_escape import data as preprocess

    root = Path(data_root)
    img, extent = load_zebra_group_escape_mosaic(
        data_root=root, xlim=PANEL_XLIM, ylim=MOSAIC_YLIM,
        max_side_px=mosaic_max_side_px)
    img = downsample_side(img, MOSAIC_EMBED_SIDE)
    inputs = sorted(Path(name) for name in INPUT_HASHES)
    posture_tracks = [int(path.stem.removeprefix(f"{MAP_FLIGHT}-")) for path in inputs
                      if path.parent == Path("zebra_bearings/postures")]
    df_pos = load_zebra_group_escape_postures(data_root=root, observation=MAP_FLIGHT,
                                              tracks=posture_tracks)
    # Drop tracking glitches, as the models do (data.mask_glitches).
    df_pos = df_pos[np.isfinite(df_pos["kp0_x"]) & np.isfinite(df_pos["kp0_y"])]
    df_pos, _ = preprocess.mask_glitches(df_pos)
    pos = df_pos.loc[df_pos["track_number"] == FOCAL_INDIVIDUAL] \
                .sort_values("frame")
    anchors = {}
    for key in ("before", "after"):
        f0 = int(G_INSET_FRAMES[key])
        if f0 not in set(pos["frame"]):
            raise ValueError(f"Anchor frame {f0} missing from the focal track")
        row = pos.loc[pos["frame"] == f0]
        x, y = float(row["kp0_x"].iloc[0]), float(row["kp0_y"].iloc[0])
        anchors[key] = {"frame": f0, "pos": [x, y]}

    return {
        "img": img, "extent": tuple(float(v) for v in extent),
        "anchors": anchors,
        "photo": ASSETS / "zebra_photo.jpg",
        "group": load_group_context(root, group_fit_dir, cache_dir, before_after_fit),
        "frame_insets": load_frame_insets(root),
        "step_panel": load_step_panel(root),
    }


def load_frame_insets(root):
    """The real callout frames and the postures on them.

    Reads the two north-up crops and their extents from
    ``<root>/zebra_panel_a`` and, for each callout frame, every tracked
    zebra's ten posture keypoints in the same coordinates
    (``zebra_panel_a/postures_observation088.parquet``: the frames within
    ``G_GHOST_N * G_GHOST_STEP`` of each callout frame).
    """
    import pandas as pd
    from PIL import Image

    root = Path(root)
    folder = root / G_INSET_DIR
    extents = json.loads((folder / "extents.json").read_text())
    postures = pd.read_parquet(folder / f"postures_{MAP_FLIGHT}.parquet")
    out = {}
    for key, frame in G_INSET_FRAMES.items():
        file, entry = next((f, e) for f, e in extents.items()
                           if int(e["frame"]) == frame)
        jpeg = (folder / file).read_bytes()
        with Image.open(io.BytesIO(jpeg)) as im:
            size = im.size
        def at(f):
            return {str(row.track_number): np.array(
                        [[getattr(row, f"kp{k}_x"), getattr(row, f"kp{k}_y")]
                         for k in range(10)], float)
                    for row in postures.loc[postures["frame"] == f].itertuples()}
        kps = at(frame)
        ghosts = [at(frame - i * G_GHOST_STEP[key])
                  for i in range(1, G_GHOST_N + 1)]
        future = [at(frame + i * G_GHOST_STEP[key])
                  for i in range(1, G_GHOST_N + 1)]
        out[key] = {"key": key, "frame": frame, "size": size,
                    "extent": [float(v) for v in entry["extent"]],
                    "keypoints": kps, "ghosts": ghosts, "future": future,
                    "file": file,
                    "jpeg": jpeg}
    return out


def load_step_panel(root):
    """The focal zebra's step through the pre-approach callout frame, for b.

    Rebuilds flight 088's smoothed centres and per-frame bearings as
    ``data.build_step_table`` does, takes the focal zebra's 5 m step
    that spans :data:`G_STEP_FRAME`, and ranks the other zebras by mean log
    distance over the step (``data.neighbor_features``). The values drawn
    are the step table's; the recomputed neighbor direction, alignment and
    distance must match them.
    """
    import pandas as pd
    from matplotlib.colors import to_rgb
    from PIL import Image, ImageFilter

    from unwrap.datasets import (load_zebra_group_escape_postures,
                                 load_zebra_group_escape_raw)
    from zebra_group_escape import data

    root = Path(root)
    tracks = data.grevys_individuals(MAP_FLIGHT, root)
    idx = [int(t.rsplit("-", 1)[1]) for t in tracks]
    pos = load_zebra_group_escape_postures(root, observation=MAP_FLIGHT, tracks=idx)
    pos = pos[["frame", "track_number", "kp0_x", "kp0_y"]]
    pos = pos[np.isfinite(pos["kp0_x"]) & np.isfinite(pos["kp0_y"])]
    last = min(int(pos["frame"].max()), int(data.FRAME_MAX))
    pos, glitches = data.mask_glitches(pos[pos["frame"] <= last])
    pos = data.smooth_positions(pos, data.SMOOTH_FRAMES)
    xy = data.frame_grid(pos, ["kp0_x", "kp0_y"], tracks, last + 1)
    raw = load_zebra_group_escape_raw(root, sort=False, tracks=tracks)
    bad = pd.MultiIndex.from_frame(glitches[["track_number", "frame"]])
    raw = raw[~pd.MultiIndex.from_arrays(
        [raw["track_number"].astype(str), raw["frame"]]).isin(bad)]
    raw = raw.assign(b=np.deg2rad(raw["compass_bearing"].to_numpy(float)))
    bearings = data.frame_grid(raw, ["b"], tracks, last + 1)[..., 0]

    steps = data.build_step_table(flights=(MAP_FLIGHT,), data_root=root)
    step = steps[(steps["Individual"] == FOCAL_INDIVIDUAL) & (steps["FrameStart"] <= G_STEP_FRAME)
                 & (steps["FrameEnd"] >= G_STEP_FRAME)].iloc[0]
    a, b = int(step["FrameStart"]), int(step["FrameEnd"])
    t = tracks.index(FOCAL_INDIVIDUAL)
    previous = steps[(steps["Individual"] == FOCAL_INDIVIDUAL)
                     & (steps["Step"] == step["Step"] - 1)].iloc[0]
    if int(previous["FrameEnd"]) != a:
        raise ValueError("step panel: no step directly before the one drawn")
    others = np.array([j for j in range(len(tracks)) if j != t])
    d = np.sqrt(((xy[others, a:b + 1] - xy[t, a:b + 1][None]) ** 2).sum(-1))
    ok = np.isfinite(d)
    logd = np.where(ok, np.log(np.maximum(d, data.DISTANCE_CLIP_M)), 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean_logd = np.where(ok.sum(1) > 0, logd.sum(1) / ok.sum(1), np.inf)
    rank = np.argsort(mean_logd, kind="stable")[:data.NEIGHBOR_K]
    nb = others[rank]
    orient = np.array([np.arctan2(np.nansum(np.sin(bearings[j, a:b + 1])),
                                  np.nansum(np.cos(bearings[j, a:b + 1]))) for j in nb])
    mx, my = np.sin(orient).mean(), np.cos(orient).mean()
    group_dir, align = float(np.arctan2(mx, my)), float(np.hypot(mx, my))
    dist = float(np.exp((logd[rank].sum(0) / data.NEIGHBOR_K).mean()))
    for name, value, ref in (("neighbor direction", group_dir, step["NeighborDirection"]),
                             ("alignment", align, step["NeighborAlignment_R"]),
                             ("distance", dist, step["NeighborDistance_m"])):
        if not np.isclose(value, float(ref), atol=1e-9):
            raise ValueError(f"step panel {name} {value} != step table {ref}")

    folder = root / G_INSET_DIR
    extents = json.loads((folder / "extents.json").read_text())
    file, entry = next((f, e) for f, e in extents.items()
                       if int(e["frame"]) == G_STEP_FRAME)
    jpeg = (folder / file).read_bytes()
    postures = pd.read_parquet(folder / f"postures_{MAP_FLIGHT}.parquet")
    now = {str(r.track_number): np.array([[getattr(r, f"kp{k}_x"), getattr(r, f"kp{k}_y")]
                                          for k in range(10)], float)
           for r in postures.loc[postures["frame"] == G_STEP_FRAME].itertuples()}
    # Poses of the focal zebra and its 3 nearest through the step, from its
    # first frame to its last (or the last stored pose, if sooner).
    stored = postures["frame"].to_numpy()
    last_pose = int(stored[(stored >= a) & (stored <= b)].max())
    pose_frames = np.unique(np.round(np.linspace(a, last_pose, G_STEP_GHOSTS)).astype(int))
    keep = {FOCAL_INDIVIDUAL, *[tracks[j] for j in nb]}
    ghosts = {}
    for r in postures.loc[postures["frame"].isin(pose_frames)].itertuples():
        if str(r.track_number) in keep:
            ghosts.setdefault(str(r.track_number), []).append(np.array(
                [[getattr(r, f"kp{k}_x"), getattr(r, f"kp{k}_y")] for k in range(10)], float))
    # Neighbor speed: the shifted geometric mean of the net displacements of
    # the 3 nearest over the step's frames (data.shifted_geometric_speed,
    # data.neighbor_features).
    move = {tracks[j]: xy[j, b] - xy[j, a] for j in nb
            if np.isfinite(xy[j, [a, b]]).all()}
    nspeed = data.shifted_geometric_speed([np.hypot(*v) for v in move.values()],
                                          max(b - a, 1) / data.FPS)
    if not np.isclose(nspeed, float(step["NeighborSpeed_mps"]), atol=1e-9):
        raise ValueError(f"step panel neighbor speed {nspeed} != step table "
                         f"{step['NeighborSpeed_mps']}")
    # A flat, cartoon ground map of the frame for the tiles: vegetation
    # (excess green 2G - R - B above G_STEP_GREEN) and bare ground, each one
    # pale colour, with small patches merged (mode filter).
    with Image.open(io.BytesIO(jpeg)) as im:
        small = np.asarray(im.convert("RGB").resize((im.width // 4, im.height // 4),
                                                    Image.BILINEAR)).astype(np.int16)
    green = 2 * small[..., 1] - small[..., 0] - small[..., 2] > G_STEP_GREEN
    classes = Image.fromarray(green.astype(np.uint8) * 255).filter(ImageFilter.ModeFilter(7))
    palette = np.array([to_rgb(G_STEP_GROUND), to_rgb(G_STEP_VEGETATION)]) * 255
    ground = Image.fromarray(palette[(np.asarray(classes) > 127).astype(int)].astype(np.uint8))
    buf = io.BytesIO()
    ground.save(buf, "JPEG", quality=95, subsampling=0)
    nb_names = [tracks[j] for j in nb]
    return {
        "frame": G_STEP_FRAME, "extent": [float(v) for v in entry["extent"]],
        "ground": buf.getvalue(), "keypoints": now,
        "step_poses": ghosts, "pose_frames": pose_frames.tolist(),
        "focal": FOCAL_INDIVIDUAL, "neighbors": nb_names,
        "path": xy[t, a:b + 1].copy(),
        "previous_path": xy[t, int(previous["FrameStart"]):a + 1].copy(),
        "previous_heading": float(previous["Heading"]),
        "orientation": dict(zip(nb_names, orient.tolist())),
        "group_dir": group_dir, "speed": float(step["FocalSpeed_mps"]),
        "neighbor_speed": float(step["NeighborSpeed_mps"]),
        "distance": float(step["NeighborDistance_m"]), "alignment": float(step["NeighborAlignment_R"]),
        "rel_heading": float(step["RelativeHeading"]), "heading": float(step["Heading"]),
        "frames": (a, b), "displacement": move,
    }


# ---------------------------------------------------------------------------
# Drawing helpers
# ---------------------------------------------------------------------------
def downsample_side(img, max_side):
    """Resize ``img`` so its longest side is at most ``max_side`` px.

    The export only needs to match the published composite's mosaic
    raster; everything else is vector. No-op when already small.
    """
    if int(max(img.shape[:2])) <= int(max_side):
        return img
    from PIL import Image

    height, width = img.shape[:2]
    scale = max_side / float(max(height, width))
    resized = Image.fromarray(img).resize(
        (max(1, int(round(width * scale))), max(1, int(round(height * scale)))),
        Image.LANCZOS)
    return np.asarray(resized)


def corner_axes(page, rect, **kwargs):
    """Axes on ``page`` between the corners ``rect`` = (x0, y0, x1, y1)."""
    x0, y0, x1, y1 = rect
    return page.axes(x0, y0, x1 - x0, y1 - y0, **kwargs)


def tangent_endpoints(apex, center, radius):
    """The two tangent points from ``apex`` to the circle (same units).

    In the right triangle apex-tangent-center (right angle at the tangent
    point) the angle at ``center`` between the direction to ``apex`` and
    the radius to the tangent point is acos(r/d), so the tangent points
    are ``center + r * R(+/-acos(r/d)) * unit(apex - center)``.
    """
    p = np.asarray(apex, float)
    c = np.asarray(center, float)
    d = float(np.linalg.norm(c - p))
    if d <= radius:
        raise ValueError("Anchor inside the inset circle; cone undefined")
    cos_t = radius / d
    sin_t = float(np.sqrt(1.0 - cos_t * cos_t))
    unit = (p - c) / d
    ends = []
    for sign in (1.0, -1.0):
        rot = np.array([[cos_t, -sign * sin_t],
                        [sign * sin_t, cos_t]])
        ends.append(c + radius * (rot @ unit))
    return ends


def draw_callout(map_ax, overlay, page, key, spec, anchor, color, *,
                 cone_lw, ring_lw, halo_lw=0.0, body_arrow=True):
    """One circular callout: tangent cone on the map, inset image, ring,
    and (``body_arrow``) body-heading arrow on the overlay plane."""
    cx, cy = spec["center"]
    r = spec["r"]

    # tangent cone, in the map's UTM coordinates (under the inset disc)
    apex = np.asarray(anchor["pos"], float)
    to_data = map_ax.transData.inverted()

    def page_to_data(px, py):
        return to_data.transform(page.fig.transFigure.transform(page.point(px, py)))

    center_data = np.asarray(page_to_data(cx, cy), float)
    radius_data = float(page_to_data(cx + r, cy)[0] - center_data[0])
    for end in tangent_endpoints(apex, center_data, radius_data):
        if halo_lw:
            map_ax.plot([apex[0], end[0]], [apex[1], end[1]], color="white",
                        lw=cone_lw + halo_lw, solid_capstyle="butt", zorder=5.9)
        map_ax.plot([apex[0], end[0]], [apex[1], end[1]], color=color,
                    lw=cone_lw, solid_capstyle="butt", zorder=6)

    # The JPEG will be drawn beneath this ring, in page coordinates; a white
    # halo outside the ring separates the inset from the map.
    if halo_lw:
        overlay.add_patch(Circle((cx, cy), r + (ring_lw + halo_lw) / 2.0,
                                 facecolor="none", edgecolor="white",
                                 lw=halo_lw, zorder=2))
    overlay.add_patch(Circle((cx, cy), r, facecolor="none", edgecolor=color,
                             lw=ring_lw, zorder=2, gid=f"inset-{key}"))
    if not body_arrow:
        return
    overlay.add_patch(FancyArrowPatch(
        *spec["arrow"], arrowstyle=ArrowStyle.Simple(
            head_length=18.0, head_width=20.0, tail_width=5.0),
        mutation_scale=1.0, shrinkA=0, shrinkB=0,
        facecolor=color, edgecolor="none", zorder=3))


def trunk_length(kp):
    """Shoulder midpoint to hip midpoint (m) of one pose's keypoints."""
    return float(np.hypot(*((kp[4] + kp[5]) / 2.0 - (kp[6] + kp[7]) / 2.0)))


def frame_view(inset):
    """Lower-left map corner and side of a callout's view square
    (:data:`G_INSET_VIEW_BODIES` focal trunk lengths), centred on the focal
    zebra's body."""
    kp = inset["keypoints"][FOCAL_INDIVIDUAL]
    body = kp[1:]
    centre = (np.nanmin(body, axis=0) + np.nanmax(body, axis=0)) / 2.0
    side = G_INSET_VIEW_BODIES * trunk_length(kp)
    return centre[0] - side / 2.0, centre[1] - side / 2.0, side


def frame_image_geometry(spec, inset):
    """Page-space ``<image>`` geometry of a callout frame (y down)."""
    cx, cy = spec["center"]
    r = spec["r"]
    vx, vy, side = frame_view(inset)
    scale = 2.0 * r / side
    x0, x1, y0, y1 = inset["extent"]
    return {"x": f"{cx - r + (x0 - vx) * scale:.4f}",
            "y": f"{cy - r + (vy + side - y1) * scale:.4f}",
            "width": f"{(x1 - x0) * scale:.4f}",
            "height": f"{(y1 - y0) * scale:.4f}"}


def step_tiles():
    """Page rects, half-widths (m) and titles of c's pose view and six tiles: the predictors of
    the full model, and the heading."""
    (y0, y1), side, half = G_STEP_TILE_Y, G_STEP_TILE, G_STEP_TILE_HALF_M
    tiles = [(("speed", half, "Speed"), ("distance", half, "Distance"), ("alignment", half, "Alignment")),
             (("direction", half, "Neighbor direction"),
              ("previous", G_STEP_PREVIOUS_HALF_M, "Previous heading"), ("heading", half, "Heading"))]
    return [("pose", G_STEP_POSE_RECT, G_STEP_POSE_HALF_M, "Pose \u2192 step"),
            *((key, (x, y, x + side, y + side), half, title)
              for y, row in zip((y0, y1), tiles) for x, (key, half, title) in zip(G_STEP_TILE_X, row))]


def step_tile_limits(sp, key, half):
    """Data limits of a b tile: the pose view centred on the focal zebra and
    its 3 nearest, each feature tile on the same point."""
    kp = sp["keypoints"]
    centre = np.mean([kp[t][0] for t in [sp["focal"], *sp["neighbors"]]], axis=0)
    centre = centre + np.array(G_STEP_VIEW_SHIFT.get(key, (0.0, 0.0)))
    if key == "previous":
        centre = sp["path"][0]
    return (centre[0] - half, centre[0] + half), (centre[1] - half, centre[1] + half)


def pose_outline(ax, k, edge, *, z=3, alpha=1.0, fill="white", fill_alpha=None,
                 lw=1.0, tail_lw=0.8, clip=None):
    """A zebra as a polygon through its keypoints ``k`` (10 x 2, map m):
    snout, the sides of the head and neck (offset from the midline),
    shoulders, hips and tail base, filled ``fill`` with an ``edge`` outline,
    plus the tail. Used by b and by the callouts of a."""
    from matplotlib.colors import to_rgba

    if not np.isfinite(k[1:10]).all():
        return
    u = k[3] - k[8]
    u = u / np.hypot(*u)
    n = np.array([-u[1], u[0]])               # left of the body axis
    centre = 0.5 * (k[3] + k[8])
    # each side's shoulder and hip, whichever keypoint lies to that side
    sh = sorted((k[4], k[5]), key=lambda p: -(p - centre) @ n)
    hp = sorted((k[6], k[7]), key=lambda p: -(p - centre) @ n)

    def side(p, sign):
        # at least the half-width of a Grevy's zebra's trunk (0.2 m)
        d = (p - centre) @ n
        return p + (sign * max(sign * d, 0.2) - d) * n

    left = [k[2] + 0.09 * n, k[3] + 0.14 * n, side(sh[0], 1), side(hp[0], 1)]
    right = [side(hp[1], -1), side(sh[1], -1), k[3] - 0.14 * n, k[2] - 0.09 * n]
    ring = np.array([k[1], *left, k[8], *right])
    if fill_alpha is None or fill == "none":
        patch = Polygon(ring, closed=True, fc=fill, ec=edge, lw=lw, alpha=alpha,
                        joinstyle="round", zorder=z)
    else:   # a see-through fill under an opaque edge
        patch = Polygon(ring, closed=True, fc=to_rgba(fill, fill_alpha * alpha),
                        ec=to_rgba(edge, alpha), lw=lw, joinstyle="round", zorder=z)
    ax.add_patch(patch)
    tail, = ax.plot(*k[[8, 9]].T, color=edge, lw=tail_lw, alpha=alpha,
                    solid_capstyle="round", zorder=z)
    if clip is not None:
        patch.set_clip_path(clip)
        tail.set_clip_path(clip)


def draw_step_panel(page, overlay, sp, sizes):
    """c: the pose data of one frame and the predictors of the focal
    zebra's step through it, with each zebra drawn as an outline from its
    keypoints (no photograph: a's callouts already show the frame). Blue is
    the focal zebra and its
    step, dark grey its 3 nearest neighbors (:data:`G_STEP_NEIGHBOR_COLOR`)."""
    from matplotlib.colors import to_rgb

    from zebra_group_escape import plots

    # Neighbors in dark grey: orange and purple mean pre- and post-approach.
    blue, orange = plots.ESTIMATE_COLOR, G_STEP_NEIGHBOR_COLOR
    kp, focal, nbs = sp["keypoints"], sp["focal"], sp["neighbors"]
    path = sp["path"]
    step_vec = path[-1] - path[0]
    light = tuple(1 - plots.MEDIATOR_ALPHA * (1 - c) for c in to_rgb(blue))   # the previous step
    lw = 2.0                                   # mark width (pt)

    def compass(th):
        return np.array([np.sin(th), np.cos(th)])

    def mid(track):                            # body midpoint (shoulders, hips)
        return kp[track][4:8].mean(axis=0)

    def arrow(ax, p, q, color, *, ls="-", scale=15.0, width=lw, z=7):
        ax.add_patch(FancyArrowPatch(tuple(p), tuple(q), arrowstyle="-|>",
                                     mutation_scale=scale, color=color, lw=width,
                                     ls=ls, shrinkA=0, shrinkB=0, zorder=z,
                                     joinstyle="miter", capstyle="butt"))

    def value(ax, text, color="0.15", right=False):
        # in the empty strip along the tile's bottom edge, clear of the zebras
        ax.text(0.95 if right else 0.05, 0.04, text, transform=ax.transAxes,
                color=color, fontsize=sizes["tick"] * 0.75, weight="bold",
                ha="right" if right else "left", va="bottom", zorder=10)

    def outline(ax, k, edge, z=3, alpha=1.0, fill="white"):
        pose_outline(ax, k, edge, z=z, alpha=alpha, fill=fill)

    def outlines(ax, highlight=True):
        # The feature tiles show only the focal zebra and its 3 nearest.
        for track, k in kp.items():
            if highlight:
                outline(ax, k, blue if track == focal else orange if track in nbs else "0.6")
            elif track == focal or track in nbs:
                outline(ax, k, "0.6")

    axes = {}
    for key, rect, half, title in step_tiles():
        ax = corner_axes(page, rect, zorder=9)
        ax.set_gid(f"step-{key}")
        (x0, x1), (y0, y1) = step_tile_limits(sp, key, half)
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, y1)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.patch.set_visible(False)
        for spine in ax.spines.values():
            spine.set_linewidth(0.8)
            spine.set_zorder(11)
        ax.set_title(title, fontsize=sizes["tick"] * (0.85 if key == "pose" else 0.66), pad=3)
        axes[key] = ax

    # pose data: every skeleton, the 3 nearest in orange, and the step
    ax = axes["pose"]
    # the focal zebra's and its neighbors' poses through the step, faint
    # and under the callout frame's poses
    for track, poses in sp.get("step_poses", {}).items():
        color = blue if track == focal else orange
        for k in poses:
            outline(ax, k, color, z=2, alpha=0.35, fill="none")
    outlines(ax)
    ax.plot(*path.T, color=blue, lw=0.9, alpha=0.6, zorder=5)
    arrow(ax, path[0], path[-1], blue, z=6)
    ax.plot(*path[0], "o", ms=4.0, color="white", mec=blue, mew=1.0, zorder=7)
    value(ax, "3 nearest", orange)
    (x0, x1), (y0, _) = step_tile_limits(sp, "pose", G_STEP_POSE_HALF_M)
    ax.plot([x1 - 2.6, x1 - 0.6], [y0 + 0.55] * 2, color="black", lw=2.0,
            solid_capstyle="butt", zorder=9)
    ax.text(x1 - 1.6, y0 + 0.85, "2 m", color="black", fontsize=sizes["tick"] * 0.7,
            ha="center", va="bottom", zorder=9)

    # speed: the focal zebra's 5 m step, and each neighbor's net displacement
    # over the same frames (their mean is neighbor speed)
    ax = axes["speed"]
    outlines(ax, highlight=False)
    for track, v in sp.get("displacement", {}).items():
        arrow(ax, mid(track) - 0.5 * v, mid(track) + 0.5 * v, orange,
              scale=12.0, width=1.8, z=6)
    arrow(ax, mid(focal) - 0.5 * step_vec, mid(focal) + 0.5 * step_vec, blue)
    # (top left: the step runs from bottom left to top right)
    value(ax, f"{sp['speed']:.1f}", blue)
    value(ax, f"{sp['neighbor_speed']:.1f} m/s", orange, right=True)

    # distance: to each of the 3 nearest (the geometric mean over the step)
    ax = axes["distance"]
    outlines(ax, highlight=False)
    for track in nbs:
        ax.plot(*np.array([mid(focal), mid(track)]).T, color=orange, lw=1.4,
                solid_capstyle="butt", zorder=6)
        ax.plot(*mid(track), "o", ms=4.5, color=orange, zorder=7)
    ax.plot(*mid(focal), "o", ms=4.5, color="white", mec="black", mew=0.5, zorder=7)
    value(ax, f"{sp['distance']:.1f} m")

    # alignment: each neighbor's body orientation averaged over the step,
    # one arrow centred on its body
    ax = axes["alignment"]
    outlines(ax, highlight=False)
    for track in nbs:
        u = 0.8 * compass(sp["orientation"][track])
        arrow(ax, mid(track) - u, mid(track) + u, orange, scale=12.0, width=1.8)
    value(ax, f"R = {sp['alignment']:.2f}")

    def degrees(heading):                      # clockwise from north
        return f"{np.degrees(heading) % 360:.0f}\u00b0"

    # neighbor direction: the mean of those orientations
    ax = axes["direction"]
    outlines(ax, highlight=False)
    for track in nbs:
        u = 0.8 * compass(sp["orientation"][track])
        arrow(ax, mid(track) - u, mid(track) + u, orange, scale=9.0, width=1.1, z=5.5)
        ax.patches[-1].set_alpha(0.5)
    u = 2.0 * compass(sp["group_dir"])
    middle = np.mean([mid(track) for track in nbs], axis=0)
    arrow(ax, middle - u, middle + u, orange)
    value(ax, degrees(sp["group_dir"]))

    # previous heading: the zebra's previous step, and the step that follows it (thin)
    ax = axes["previous"]
    ax.plot(*path.T, color=blue, lw=1.0, alpha=0.5, zorder=5)
    arrow(ax, path[0], path[-1], blue, scale=9.0, width=1.1, z=6)
    ax.patches[-1].set_alpha(0.5)
    arrow(ax, sp["previous_path"][0], sp["previous_path"][-1], light)
    ax.plot(*path[0], "o", ms=3.5, color="white", mec=blue, mew=0.9, zorder=8)
    value(ax, degrees(sp["previous_heading"]), light, right=True)

    # heading: the step, with the neighbor direction and the previous heading from the same point
    ax = axes["heading"]
    outlines(ax, highlight=False)
    o = mid(focal) - 0.5 * step_vec
    length = float(np.hypot(*step_vec))
    for direction, color in ((sp["group_dir"], orange), (sp["previous_heading"], light)):
        arrow(ax, o, o + 0.8 * length * compass(direction), color, scale=9.0, width=1.1, z=6.5)
    arrow(ax, o, o + step_vec, blue)
    value(ax, degrees(sp["heading"]), blue)

    # from the data to the features
    y = 0.5 * (G_STEP_POSE_RECT[1] + G_STEP_POSE_RECT[3])
    overlay.add_patch(FancyArrowPatch((G_STEP_POSE_RECT[2] + 4.0, y),
                                      (G_STEP_TILE_X[0] - 5.0, y), arrowstyle="-|>",
                                      mutation_scale=14.0, color="0.3", lw=1.4, zorder=9))
    return {key: dict(rect=rect, lims=step_tile_limits(sp, key, half))
            for key, rect, half, _ in step_tiles()}


def draw_callout_frame(page, key, spec, inset, color, *, image=False):
    """A real drone frame in a callout circle, with every tracked zebra's
    posture drawn as in b (:func:`pose_outline`, :data:`G_INSET_POSE`):
    filled white with a dark edge, the focal zebra's edge in ``color``,
    and its earlier and later poses (:data:`G_GHOST_STEP`,
    :data:`G_GHOST_N`) as fading outlines, tinted orange before and purple after the approach.
    In the composite the frame is placed as its source JPEG by
    :func:`embed_artwork`; ``image`` draws it here instead (standalone)."""
    cx, cy = spec["center"]
    r = spec["r"]
    ax = corner_axes(page, (cx - r, cy - r, cx + r, cy + r), zorder=9)
    ax.set_gid(f"frame-{key}")
    # The frame itself is placed as its source JPEG by embed_artwork.
    vx, vy, side = frame_view(inset)
    ax.set_xlim(vx, vx + side)
    ax.set_ylim(vy, vy + side)
    ax.set_aspect("equal")
    ax.axis("off")
    clip = Circle((0.5, 0.5), 0.5, transform=ax.transAxes)
    if image:
        from PIL import Image

        with Image.open(io.BytesIO(inset["jpeg"])) as im:
            pixels = np.asarray(im.convert("RGB"))
        photo = ax.imshow(pixels, extent=inset["extent"], origin="upper",
                          interpolation="antialiased", zorder=1)
        photo.set_clip_path(clip)
        ax.set_xlim(vx, vx + side)
        ax.set_ylim(vy, vy + side)
    style = G_INSET_POSE
    now = inset["keypoints"]
    trails = (inset["ghosts"], inset.get("future") or [])

    def moves(poses, track):
        """Largest centroid displacement (m) from the current pose over a trail."""
        c = now[track][0]
        d = [np.hypot(*(p[track][0] - c)) for p in poses if track in p]
        d = [v for v in d if np.isfinite(v)]
        return max(d) if d else 0.0

    moved = [{t for t in now if t != FOCAL_INDIVIDUAL and moves(poses, t) >= G_GHOST_MIN_MOVE}
             for poses in trails]
    if G_GHOST_NEIGHBORS[inset["key"]]:
        for poses, keep, name in zip(trails, moved, ("earlier", "later")):
            dropped = sorted(t for t in now if t != FOCAL_INDIVIDUAL
                             and t not in keep and any(t in p for p in poses))
            print(f"callout {inset['key']}: {name} trails left out (moved < "
                  f"{G_GHOST_MIN_MOVE:g} m): {', '.join(dropped) or 'none'}")
    for poses, keep in zip(trails, moved):
        for age, ghost in reversed(list(enumerate(poses, start=1))):
            alpha = style["ghost_alpha"][min(age, len(style["ghost_alpha"])) - 1]
            for track, kp in ghost.items():
                focal = track == FOCAL_INDIVIDUAL
                if track not in now or not (focal or (G_GHOST_NEIGHBORS[inset["key"]]
                                                      and track in keep)):
                    continue
                pose_outline(ax, kp, color if focal else style["ghost_edge"],
                             z=3 if focal else 2, alpha=alpha,
                             fill=color if focal else "none",
                             fill_alpha=style["ghost_fill_alpha"] if focal else None,
                             lw=style["ghost_lw"], tail_lw=0.8 * style["ghost_lw"],
                             clip=clip)
    for track, kp in now.items():
        focal = track == FOCAL_INDIVIDUAL
        lw = style["focal_lw"] if focal else style["lw"]
        pose_outline(ax, kp, color if focal else style["edge"], z=8 if focal else 6,
                     fill=style["fill"], fill_alpha=style["fill_alpha"], lw=lw,
                     tail_lw=0.8 * lw, clip=clip)


def style_panel_axes(ax, *, tick_color, tick_lw):
    """White axes with only the left and bottom spines, in ``tick_color``."""
    ax.set_facecolor("white")
    for side, spine in ax.spines.items():
        spine.set_visible(side in ("left", "bottom"))
        spine.set_linewidth(tick_lw)
        spine.set_color(tick_color)
    ax.tick_params(axis="both", which="major", length=5, width=tick_lw,
                   colors=tick_color)


SVG_NS = "http://www.w3.org/2000/svg"
XLINK = "{http://www.w3.org/1999/xlink}href"


def embed_artwork(svg, ctx, *, caption, photo_rect, map_scale=1.0):
    """Place JPEGs directly in SVG page space, shared by all four exports."""
    from PIL import Image

    ET.register_namespace("", SVG_NS)
    ET.register_namespace("xlink", "http://www.w3.org/1999/xlink")
    ns = "{" + SVG_NS + "}"
    root = ET.fromstring(svg)
    # Older Matplotlib versions hash object addresses into polar clip IDs.
    # Preserve every clip and reference, naming them in document order.
    clip_urls = {}
    for index, clip in enumerate(root.iter(ns + "clipPath")):
        name = f"mpl-clip-{index}"
        clip_urls[f"url(#{clip.get('id')})"] = f"url(#{name})"
        clip.set("id", name)
    for el in root.iter():
        if el.get("clip-path") in clip_urls:
            el.set("clip-path", clip_urls[el.get("clip-path")])
    root.set("role", "img")
    root.set("aria-labelledby", "figure-title figure-description")
    for tag, name, value in (("title", "figure-title", "Zebra escape response"),
                             ("desc", "figure-description", caption)):
        el = ET.Element(ns + tag, id=name)
        el.text = value
        root.insert(0, el)

    def jpeg(parent, path, **geometry):
        el = ET.SubElement(parent, ns + "image", geometry)
        el.set("preserveAspectRatio", "none")
        el.set(XLINK, "data:image/jpeg;base64," +
               base64.b64encode(path.read_bytes()).decode("ascii"))

    # Keep the map renderer's georeferencing and clip. Its backdrop is
    # white, including any no-data pixels in the RGBA mosaic.
    mosaic = root.find(f".//{ns}image")
    raster = Image.open(io.BytesIO(base64.b64decode(mosaic.get(XLINK).split(",")[1])))
    rgba = raster.convert("RGBA")
    rgb = Image.new("RGB", rgba.size, "white")
    rgb.paste(rgba, mask=rgba.getchannel("A"))
    buf = io.BytesIO()
    rgb.save(buf, "JPEG", quality=92, subsampling=0)
    mosaic.set(XLINK, "data:image/jpeg;base64," +
               base64.b64encode(buf.getvalue()).decode("ascii"))
    mosaic.attrib.pop("style", None)

    x0, y0, x1, y1 = photo_rect
    photo_parent = root.find(".//*[@id='photo-inset']")
    if photo_parent is None:
        photo_parent = root.find(".//*[@id='page-background']")
    defs = root.find(ns + "defs")
    clip = ET.SubElement(defs, ns + "clipPath", id="photo-crop")
    ET.SubElement(clip, ns + "rect", x=str(x0), y=str(y0),
                  width=str(x1 - x0), height=str(y1 - y0))
    photo_group = ET.SubElement(photo_parent, ns + "g", {"clip-path": "url(#photo-crop)"})
    cx0, cy0, cx1, cy1 = G_PHOTO_CROP
    w, h = (x1 - x0) / (cx1 - cx0), (y1 - y0) / (cy1 - cy0)
    jpeg(photo_group, ctx["photo"],
         x=str(x0 - cx0 * w), y=str(y0 - cy0 * h), width=str(w), height=str(h))
    # c: the cartoon ground map under each tile's marks, clipped to the tile
    sp = ctx.get("step_panel")
    for key, tile in (ctx.get("step_tiles") or {}).items():
        tx0, ty0, tx1, ty1 = tile["rect"]
        (lx0, lx1), (ly0, ly1) = tile["lims"]
        ex0, ex1, ey0, ey1 = sp["extent"]
        sx, sy = (tx1 - tx0) / (lx1 - lx0), (ty1 - ty0) / (ly1 - ly0)
        clip_id = f"step-crop-{key}"
        clip = ET.SubElement(defs, ns + "clipPath", id=clip_id)
        ET.SubElement(clip, ns + "rect", x=str(tx0), y=str(ty0),
                      width=str(tx1 - tx0), height=str(ty1 - ty0))
        group = ET.Element(ns + "g", {"clip-path": f"url(#{clip_id})"})
        root.find(f".//*[@id='step-{key}']").insert(0, group)
        el = ET.SubElement(group, ns + "image", {
            "x": str(tx0 + (ex0 - lx0) * sx), "y": str(ty0 + (ly1 - ey1) * sy),
            "width": str((ex1 - ex0) * sx), "height": str((ey1 - ey0) * sy)})
        el.set("preserveAspectRatio", "none")
        el.set(XLINK, "data:image/jpeg;base64," + base64.b64encode(sp["ground"]).decode("ascii"))
    for key, inset in (ctx.get("frame_insets") or {}).items():
        spec = G_INSETS[key]
        # Scaled with the map (as drawn in draw_figure).
        spec = dict(spec, center=map_point(spec["center"], map_scale),
                    r=spec["r"] * map_scale)
        cx, cy = spec["center"]
        clip_id = f"frame-crop-{key}"
        clip = ET.SubElement(defs, ns + "clipPath", id=clip_id)
        ET.SubElement(clip, ns + "circle", cx=str(cx), cy=str(cy), r=str(spec["r"]))
        group = ET.Element(ns + "g", {"clip-path": f"url(#{clip_id})"})
        root.find(f".//*[@id='frame-{key}']").insert(0, group)
        el = ET.SubElement(group, ns + "image", frame_image_geometry(spec, inset))
        el.set("preserveAspectRatio", "none")
        el.set(XLINK, "data:image/jpeg;base64," +
               base64.b64encode(inset["jpeg"]).decode("ascii"))
    return ET.tostring(root, encoding="unicode") + "\n"


def muted_mosaic(img):
    """Desaturate and darken the RGB(A) mosaic by :data:`G_MAP` factors."""
    a = np.asarray(img).astype(float)
    rgb = a[..., :3]
    grey = rgb @ np.array([0.299, 0.587, 0.114])
    rgb = grey[..., None] + G_MAP["saturation"] * (rgb - grey[..., None])
    a[..., :3] = np.clip(rgb * G_MAP["brightness"], 0, 255)
    return a.astype(np.uint8)


def draw_group_panels(page, g, sizes):
    """Panels d-j (see :data:`GROUP_CAPTION`); h-j by :func:`draw_density_sweeps`."""
    from zebra_group_escape import plots

    pre, post = plots.PRE_COLOR, plots.POST_COLOR

    def line_axes(rect):
        ax = corner_axes(page, rect, zorder=5)
        style_panel_axes(ax, tick_color="0.22", tick_lw=1.0)
        # The predictor is the alignment of each step's 3 nearest
        # neighbors over the step, panel e's per frame.
        ax.set_xlabel("Neighbor alignment", fontsize=sizes["axis"], labelpad=4)
        return ax

    if "before_after" in g:
        from zebra_group_escape import before_after_plots

        before_after_plots.draw_composite_row(
            page, g["before_after"], sizes, ring=G_BA_RING, ring_x=G_BA_RING_X, axes=G_BA_R,
            style_bar=style_panel_axes)

    # d: the causal diagram.
    ax_c = corner_axes(page, G_DAG_RECT, zorder=5)
    plots.draw_dag(ax_c, fontsize=sizes["degree"] * 0.85)

    # e: speed and neighbor alignment over the mapped flight, with the
    # observed mean resultant length of headings around the neighbor direction.
    ax_s = corner_axes(page, G_TS_SPEED, zorder=5)
    ax_d = corner_axes(page, G_TS_DIST, zorder=5, sharex=ax_s)
    ax_a = corner_axes(page, G_TS_ALIGN, zorder=5, sharex=ax_s)
    ax_f = corner_axes(page, G_TS_HEADING, zorder=5, sharex=ax_s)
    plots.draw_time_series(ax_s, ax_a, g["speeds"], g["group_ts"], ax_d=ax_d, ax_f=ax_f,
                           lw_individual=0.35, lw_median=1.6)
    # The time axis ends at the whole minute where the data end (10 min),
    # with no margin past it.
    # It starts where the data start.
    xs = [np.asarray(line.get_xdata(), float) for ax in (ax_s, ax_d, ax_a, ax_f)
          for line in ax.lines if np.size(line.get_xdata()) > 2]
    t_start = min(float(np.nanmin(x)) for x in xs)
    t_end = max(float(np.nanmax(x)) for x in xs)
    ax_s.set_xlim(t_start, float(np.ceil(t_end - 1e-6)))   # to the next whole minute (10)
    for ax in (ax_s, ax_d, ax_a, ax_f):
        style_panel_axes(ax, tick_color="0.22", tick_lw=1.0)
        ax.yaxis.label.set_size(sizes["axis"])
        ax.xaxis.label.set_size(sizes["axis"])
    for ax, label in ((ax_s, "Speed\n(m/s)"), (ax_d, "Neighbor\ndistance (m)"),
                      (ax_a, "Neighbor\nalignment"), (ax_f, "Relative heading\n(mean cosine)")):
        ax.set_ylabel(label, fontsize=sizes["axis"] * 0.7, labelpad=4, linespacing=1.0,
                      rotation=0, ha="right", va="center", multialignment="right")
    for ax in (ax_s, ax_d, ax_a):
        ax.tick_params(labelbottom=False)
    ax_f.set_xlabel("Time from approach (min)", fontsize=sizes["axis"], labelpad=3)
    for x, text, color in ((-20.0, "Pre-approach", pre), (5.0, "Post-approach", post)):
        ax_s.text(x, 1.04, text, color=color, ha="center", va="bottom",
                  fontsize=sizes["tick"] * 0.9, weight="bold",
                  transform=ax_s.get_xaxis_transform())
    # Speed and distance: three ticks (0, a middle one and the top), like the
    # alignment rows, at the largest round step that fits twice.
    for ax in (ax_s, ax_d):
        hi = ax.get_ylim()[1]
        step = max(t for t in (0.5, 1.0, 2.0, 2.5, 5.0, 10.0, 20.0, 25.0, 50.0)
                   if 2 * t <= hi or t == 0.5)
        ax.set_yticks([0.0, step, 2 * step], [f"{v:g}" for v in (0.0, step, 2 * step)])
    ax_a.set_ylim(0.0, 1.05)
    ax_a.set_yticks([0.0, 0.5, 1.0], ["0", "0.5", "1.0"])
    ax_f.set_ylim(-0.5, 1.05)
    ax_f.set_yticks([0.0, 0.5, 1.0], ["0", "0.5", "1.0"])
    for ax in (ax_s, ax_d, ax_a, ax_f):
        ax.tick_params(axis="y", labelsize=sizes["tick"] * 0.85)
    page.fig.align_ylabels([ax_s, ax_d, ax_a, ax_f])
    # Horizontal labels, right-aligned left of the widest tick labels (the
    # distance axis's "50"), so "Relative heading" fits beside its row.
    for ax in (ax_s, ax_d, ax_a, ax_f):
        ax.yaxis.set_label_coords(-0.07, 0.5)

    # g: contributions to the approach effect.
    ax_x = corner_axes(page, G_FOREST, zorder=5)
    style_panel_axes(ax_x, tick_color="0.22", tick_lw=1.0)
    plots.draw_decomposition(ax_x, g["decomposition"], ms=6.0, lw=1.2, xlabel=False,
                             summary=False, label_fontsize=sizes["tick"] * 0.85)
    ax_x.spines["left"].set_visible(False)
    ax_x.tick_params(axis="x", labelsize=sizes["tick"] * 0.9)
    ax_x.set_xlabel("Density at neighbor direction (rad$^{-1}$)", fontsize=sizes["axis"],
                    labelpad=3)

    # f: leave-one-individual-out comparison of the models (ELPD
    # difference from the best, +/- 1 SE of the paired difference across
    # individuals).
    ax_e = corner_axes(page, G_LOO_RECT, zorder=5)
    style_panel_axes(ax_e, tick_color="0.22", tick_lw=1.0)
    # From the full model, at the top, to the one without predictors.
    loo_t = g["loo"].set_index("model").loc[list(consensus.MODELS)[::-1]].reset_index()
    ye = np.arange(len(loo_t))
    ax_e.errorbar(loo_t["delta_elpd"], ye, xerr=loo_t["se_delta"].fillna(0.0),
                  fmt="o", color=plots.OBS_COLOR, ecolor=plots.OBS_COLOR, capsize=2.5,
                  elinewidth=1.0, markersize=4.5)
    ax_e.axvline(0.0, ls=(0, (3, 2)), lw=0.8, color="0.45", zorder=0)
    ax_e.set_yticks(ye, [plots.MODEL_LABELS.get(str(m), str(m)) for m in loo_t["model"]],
                    fontsize=sizes["tick"] * 0.85)
    ax_e.set_ylim(len(loo_t) - 0.5, -0.5)
    ax_e.tick_params(axis="y", length=0)
    ax_e.spines["left"].set_visible(False)
    ax_e.set_xlabel("ELPD difference", fontsize=sizes["axis"],
                    labelpad=4)

    draw_density_sweeps(page, g, sizes)


def draw_density_sweeps(page, g, sizes):
    """Panels h-j, on the page (see :func:`plot_density_sweeps` for the
    standalone version and the keys of ``g``)."""
    from zebra_group_escape import plots

    pre, post = plots.PRE_COLOR, plots.POST_COLOR
    grid = {"grid_color": "0.81", "grid_lw": 0.85}
    marks = (("before", pre, plots.PRE_MARK, MS_GROUP_PRE, MS_EMP_PRE),
             ("after", post, plots.POST_MARK, MS_GROUP_POST, MS_EMP_POST))

    def polar_axes(center, e=G_POLAR_EDGE_PT):
        cx, cy = center
        ax = corner_axes(page, (cx - e, cy - e, cx + e, cy + e),
                         projection="polar", zorder=5)
        # Relative headings: zero (the other zebras' direction) at the top,
        # clockwise; spokes every 90 deg.
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        ax.set_rlim(0, POLAR_RMAX)
        ax.set_rticks(POLAR_RTICKS)
        ax.set_xticks(np.deg2rad([0.0, 90.0, 180.0, 270.0]))
        ax.set_xticklabels([""] * 4)
        ax.set_yticklabels([])
        ax.grid(True, color=grid["grid_color"], linewidth=grid["grid_lw"])
        ax.spines["polar"].set_edgecolor(grid["grid_color"])
        ax.spines["polar"].set_linewidth(grid["grid_lw"])
        ax.tick_params(axis="both", which="major", length=0, pad=0)
        return ax

    # g, h, i: predictive density at the neighbor direction (heading 0,
    # per radian) at the population level against
    # neighbor alignment, speed (the individual's and its neighbors') and
    # neighbor distance (log axes), each curve over its own range, the other
    # predictors at their observed values; posterior mean and 90% HDI band.
    # Below each, how the steps are distributed over the predictor before and
    # after the approach; along the top of each, small polars of the predicted relative
    # headings at both ends and the midpoint of each curve, tied to
    # their points on the curve, as in the locust marching summary.
    from scipy.stats import gaussian_kde

    uniform = 1.0 / (2.0 * np.pi)
    colors = {k: c for k, c, *_ in marks}
    light = {k: plots.color_shades(c, 3, lo=0.45)[0] for k, c, *_ in marks}
    # In the order of panels e and g: speed, neighbor distance, alignment.
    panels = curve_panels(g)
    theta = g["rel"]["speed"]["theta"]
    th = np.append(theta, theta[0])
    mtop = max(r.max() for _, _, _, key, _, _ in panels
               for k in ("before", "after") for _, r in g["rel"][key][k])
    # The polars sit in the curve axes' empty space: the curves keep their
    # size and the axes end as high as they can with every polar above the
    # curves and bands under it.
    lay = group_layout(g)
    top, bottom_y = lay["top"], lay["gi_bottom"]
    yticks = list(np.arange(0.0, top + 1e-9, 0.5))
    ytop = top * (bottom_y - G_CURVES[0][1]) / G_CURVE_DATA_H
    strip_y = tuple(bottom_y + dy for dy in G_GI_STRIP)
    for i_p, ((name, xlabel, curves, key, column, logx), rect) in enumerate(
            zip(panels, G_CURVES)):
        rect = (rect[0], rect[1], rect[2], bottom_y)
        x0, y0, x1, y1 = rect
        ax = corner_axes(page, rect, zorder=5)
        style_panel_axes(ax, tick_color="0.22", tick_lw=1.0)
        ax.axhline(uniform, color="0.45", lw=0.8, ls=(0, (3, 2)))
        for k, color, *_ in marks:
            gx, m, lo, hi = curves[k]
            ax.fill_between(gx, lo, hi, color=color, alpha=0.25, linewidth=0)
            ax.plot(gx, m, color=color, lw=2.0)
        lo_x = min(c[0][0] for c in curves.values())
        hi_x = max(c[0][-1] for c in curves.values())
        if logx:
            ax.set_xscale("log")
            ax.set_xlim(lo_x / 1.1, hi_x * 1.1)
            ticks = [t for t in (0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0)
                     if lo_x / 1.1 <= t <= hi_x * 1.1]
            ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
            ax.xaxis.set_minor_locator(plt.NullLocator())
        else:
            ax.set_xlim(0.0, 1.0)
            ax.set_xticks([0.0, 0.5, 1.0], ["0", "0.5", "1.0"])
        ax.set_ylim(0.0, ytop)
        ax.set_yticks(yticks, [f"{t:.1f}" for t in yticks])
        # The y axis runs to the top of the highest curve or band (the
        # polars sit above it), not only to the last tick: stopping at the
        # last tick left the post-approach curves of g and h above the axis.
        ax.spines["left"].set_bounds(0.0, top)
        ax.tick_params(axis="x", which="both", labelbottom=False)
        if i_p > 0:
            # Shared y scale: tick labels on g only.
            ax.tick_params(axis="y", labelleft=False)
        if i_p == 0:
            ax.set_ylabel("Predictive density (rad$^{-1}$)",
                          fontsize=sizes["axis"], labelpad=6)
            ax.text(0.98, uniform, "Uniform", color="0.45", ha="right", va="bottom",
                    fontsize=sizes["tick"] * 0.75, transform=ax.get_yaxis_transform())
        # The step-density strip: a Gaussian kernel density of logit
        # alignment mapped back with the Jacobian 1 / (x (1 - x)) (alignment
        # is bounded in (0, 1)), or of log speed / log distance drawn per
        # unit log value (matching the log axis); Scott's rule; over the
        # range of the curve.
        ax_k = corner_axes(page, (x0, strip_y[0], x1, strip_y[1]),
                           sharex=ax, zorder=5)
        for k, color, *_ in marks:
            v = g["df"].loc[g["df"]["Approach"] == (k == "after"), column].to_numpy(float)
            gx = curves[k][0]
            if logx:
                kde = gaussian_kde(np.log(np.maximum(v, 1e-3)))
                xs = np.geomspace(gx[0], gx[-1], 400)
                dens = kde(np.log(xs))
            else:
                eps = 1e-4
                vc = np.clip(v, eps, 1 - eps)
                kde = gaussian_kde(np.log(vc / (1 - vc)))
                xs = np.linspace(gx[0], gx[-1], 400)
                dens = kde(np.log(xs / (1 - xs))) / (xs * (1 - xs))
            ax_k.fill_between(xs, dens, color=color, alpha=0.25, linewidth=0)
            ax_k.plot(xs, dens, color=color, lw=1.1)
        ax_k.set_ylim(0.0, None)
        style_panel_axes(ax_k, tick_color="0.22", tick_lw=1.0)
        for side in ("top", "right"):
            ax_k.spines[side].set_visible(False)
        ax_k.tick_params(axis="x", which="both", labelbottom=True)
        ax_k.set_xlabel(xlabel, fontsize=sizes["axis"], labelpad=4)
        # No y axis: the strip only shows where the steps are.
        ax_k.spines["left"].set_visible(False)
        ax_k.tick_params(axis="y", which="both", left=False, labelleft=False)
        # Polars between the strip and the curves, ordered by the
        # predictor, in two staggered rows (leaders from the upper row pass
        # between the polars of the lower one).
        items = sorted((val, k, r) for k in ("before", "after") for val, r in g["rel"][key][k])
        n = len(items)
        upper = higher_curve(curves, logx)
        edge = min((x1 - x0) / n - 0.8, G_MINI_EDGE)
        to_axes = ax.transAxes.inverted()
        for i, (val, k, r) in enumerate(items):
            cx = x0 + (i + 0.5) / n * (x1 - x0)
            cy = G_MINI_ROWS[0 if k == upper else 1]
            gx, m = curves[k][0], curves[k][1]
            yv = float(np.interp(np.log(val) if logx else val,
                                 np.log(gx) if logx else gx, m))
            fx, fy = to_axes.transform(ax.transData.transform((val, yv)))
            px, py = x0 + fx * (x1 - x0), y0 + (1.0 - fy) * (y1 - y0)
            bottom = cy + edge * G_POLAR_RING / (G_POLAR_RING + 1.02)
            (ax0, ay0), (ax1, ay1) = page.point(cx, bottom), page.point(px, py)
            page.fig.add_artist(Line2D([ax0, ax1], [ay0, ay1], color=light[k], lw=0.8,
                                       transform=page.fig.transFigure, zorder=5.5))
            ax.plot([val], [yv], "o", color=colors[k], ms=3.0, mec="white", mew=0.5,
                    zorder=8)
            axp = polar_axes((cx, cy), e=edge)
            axp.set_zorder(6)
            axp.grid(False)
            axp.spines["polar"].set_visible(False)
            axp.set_xticks([])
            axp.set_yticks([])
            axp.set_ylim(0.0, G_POLAR_RING + 1.02)
            axp.set_facecolor("none")
            axp.plot(th, np.full_like(th, G_POLAR_RING), color="#aaaaaa", lw=0.5)
            # Thin line at 0 (the neighbor direction).
            axp.plot([0.0, 0.0], [0.0, G_POLAR_RING + 1.02], color=light[k], lw=0.6,
                     zorder=0)
            axp.plot(th, G_POLAR_RING + np.append(r, r[0]) / mtop, color=colors[k], lw=0.9)


#: Axis label, column of the step table, log axis and ticks of each swept predictor.
JOINT_AXES = {
    "speed": ("Speed (m/s)", "FocalSpeed_mps", True, (0.1, 0.3, 1.0, 3.0)),
    "distance": ("Neighbor distance (m)", "NeighborDistance_m", True, (3.0, 10.0, 30.0)),
    "alignment": ("Neighbor alignment", "NeighborAlignment_R", False, (0.0, 0.5, 1.0)),
}


def joint_tick(t, name):
    """Tick label as in h-j ("1.0" for full alignment)."""
    return "1.0" if name == "alignment" and t == 1.0 else f"{t:g}"


def approach_cmap(color):
    """White to ``color`` to a darker shade of it."""
    from matplotlib.colors import LinearSegmentedColormap, to_rgb

    c = np.array(to_rgb(color))
    return LinearSegmentedColormap.from_list("approach", [(1, 1, 1), c, c * 0.45])


def step_kde(values, grid, name):
    """Gaussian kernel density of the steps over ``grid``, as the h-j strips."""
    from scipy.stats import gaussian_kde

    v = np.asarray(values, float)
    if name == "alignment":
        eps = 1e-4
        vc = np.clip(v, eps, 1 - eps)
        g = np.clip(grid, eps, 1 - eps)
        return gaussian_kde(np.log(vc / (1 - vc)))(np.log(g / (1 - g))) / (g * (1 - g))
    return gaussian_kde(np.log(np.maximum(v, 1e-3)))(np.log(grid))


def draw_joint_maps(page, g, sizes):
    """The supplement on pairs of predictors (:func:`plot_joint_maps`): the
    predictive density at the neighbor direction, a row of maps per pair."""
    from zebra_group_escape import plots

    colors = {"before": plots.PRE_COLOR, "after": plots.POST_COLOR}
    cmaps = {k: approach_cmap(c) for k, c in colors.items()}
    joint = g["joint"]
    vmax = max(float(np.max(np.where(v["inside"], v["density"], 0.0)))
               for grids in joint.values() for v in grids.values())
    vmin = 0.0
    fig = page.fig
    axes_before = list(fig.axes)
    (w, height), s = G_JOINT_SIZE, G_JOINT_STRIP
    df = g["df"]
    for letter, (xn, yn), y0 in zip("abc", G_JOINT_PAIRS, G_JOINT_Y0):
        y1 = y0 + height
        page.text(8.0, y0 - 14.0, letter + ".", ha="left", va="center",
                  fontsize=sizes["letter"] * 0.85, weight="bold")
        grids = joint[(xn, yn)]
        xlab, xcol, xlog, xticks = JOINT_AXES[xn]
        ylab, ycol, ylog, yticks = JOINT_AXES[yn]
        xlo = min(v["x"][0] for v in grids.values())
        xhi = max(v["x"][-1] for v in grids.values())
        ylo = min(v["y"][0] for v in grids.values())
        yhi = max(v["y"][-1] for v in grids.values())

        def lims(ax_set, lo, hi, log):
            if log:
                ax_set(lo / 1.08, hi * 1.08)
            else:
                ax_set(0.0, 1.0)

        for j, k in enumerate(("before", "after")):
            v = grids[k]
            x0 = G_JOINT_X0[j]
            ax = corner_axes(page, (x0, y0, x0 + w, y1), zorder=5)
            style_panel_axes(ax, tick_color="0.22", tick_lw=1.0)
            dens = np.ma.masked_where(~v["inside"], v["density"])
            # Vector filled contours on fine levels (the exports keep only
            # the JPEG photographs as images).
            ax.contourf(v["x"], v["y"], dens, levels=np.linspace(vmin, vmax, 41),
                        cmap=cmaps[k], vmin=vmin, vmax=vmax, antialiased=True)
            ax.contour(v["x"], v["y"], v["inside"].astype(float), levels=[0.5],
                       colors="0.6", linewidths=0.6)
            if xlog:
                ax.set_xscale("log")
            if ylog:
                ax.set_yscale("log")
            lims(ax.set_xlim, xlo, xhi, xlog)
            lims(ax.set_ylim, ylo, yhi, ylog)
            ax.set_xticks(xticks, [joint_tick(t, xn) for t in xticks])
            ax.set_yticks(yticks, [joint_tick(t, yn) for t in yticks])
            ax.xaxis.set_minor_locator(plt.NullLocator())
            ax.yaxis.set_minor_locator(plt.NullLocator())
            ax.tick_params(axis="x", labelbottom=False)
            ax.tick_params(axis="y", labelsize=sizes["tick"] * 0.8, labelleft=(j == 0))
            if j == 0:
                ax.set_ylabel(ylab, fontsize=sizes["axis"] * 0.85, labelpad=3)
            steps = df[df["Approach"].to_numpy() == (k == "after")]
            # Below: the steps over x; beside: over y.
            ax_b = corner_axes(page, (x0, y1 + 2.0, x0 + w, y1 + 2.0 + s),
                               sharex=ax, zorder=5)
            gx = np.geomspace(xlo, xhi, 300) if xlog else np.linspace(0.005, 0.995, 300)
            dx = step_kde(steps[xcol], gx, xn)
            ax_b.fill_between(gx, dx, color=colors[k], alpha=0.25, linewidth=0)
            ax_b.plot(gx, dx, color=colors[k], lw=0.9)
            ax_b.set_ylim(0.0, dx.max() * 1.05)
            ax_s = corner_axes(page, (x0 + w + 2.0, y0, x0 + w + 2.0 + s, y1),
                               sharey=ax, zorder=5)
            gy = np.geomspace(ylo, yhi, 300) if ylog else np.linspace(0.005, 0.995, 300)
            dy = step_kde(steps[ycol], gy, yn)
            ax_s.fill_betweenx(gy, dy, color=colors[k], alpha=0.25, linewidth=0)
            ax_s.plot(dy, gy, color=colors[k], lw=0.9)
            ax_s.set_xlim(0.0, dy.max() * 1.05)
            for a, keep in ((ax_b, "bottom"), (ax_s, "left")):
                style_panel_axes(a, tick_color="0.22", tick_lw=1.0)
                for side, spine in a.spines.items():
                    spine.set_visible(side == keep)
            ax_b.tick_params(axis="y", left=False, labelleft=False)
            ax_b.tick_params(axis="x", which="both", labelsize=sizes["tick"] * 0.8)
            ax_s.tick_params(axis="x", bottom=False, labelbottom=False)
            ax_s.tick_params(axis="y", which="both", labelleft=False)
            ax_s.spines["left"].set_visible(False)
            ax_s.tick_params(axis="y", which="both", left=False)
            page.text(x0 + w / 2.0, y1 + s + 30.0, xlab, ha="center",
                      va="center", fontsize=sizes["axis"] * 0.85)
    for x0, k, title in zip(G_JOINT_X0, ("before", "after"), ("Pre-approach", "Post-approach")):
        page.text(x0 + w / 2.0, G_JOINT_Y0[0] - 16.0, title, ha="center",
                  va="center", color=colors[k], fontsize=sizes["tick"] * 0.9, weight="bold")
    # Colour bars: one before and one after the approach, on the shared density scale.
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize

    cx0, cy0, cx1, cy1 = G_JOINT_CBAR
    cbar_axes = []
    maps = [a for a in fig.axes if a not in axes_before]
    h = cy1 - cy0
    for i, k in enumerate(("before", "after")):
        top = cy0 + i * (h + 3.0)
        cax = corner_axes(page, (cx0, top, cx1, top + h), zorder=5)
        cbar_axes.append(cax)
        cb = fig.colorbar(ScalarMappable(Normalize(vmin, vmax), cmaps[k]), cax=cax,
                          orientation="horizontal")
        cb.outline.set_linewidth(0.6)
        cb.solids.set_rasterized(False)   # vector, like the maps
        cb.ax.tick_params(length=2, width=0.6, labelsize=sizes["tick"] * 0.7,
                          labelbottom=(i == 1), labeltop=False, bottom=(i == 1))
        # Label the whole bar: whole-number ticks up to its top (half steps
        # when the densities stay below 2).
        step = 1.0 if vmax >= 2.0 else 0.5
        cb.set_ticks(np.arange(0.0, vmax + 1e-9, step))
        cb.ax.xaxis.set_major_formatter(
            "{x:.0f}" if step == 1.0 else "{x:.1f}")
        page.text(cx0 - 4.0, top + h / 2.0,
                  "Pre" if k == "before" else "Post", color=colors[k], ha="right",
                  va="center", fontsize=sizes["tick"] * 0.7, weight="bold")
    label = page.text(cx1 + 6.0, cy0 + h + 1.5,
                      "Predictive density\n(rad$^{-1}$)", ha="left", va="center",
                      fontsize=sizes["tick"] * 0.7, linespacing=1.0)
    check_joint_clear(fig, cbar_axes + [label], maps)


def check_joint_clear(fig, cbar_parts, maps):
    """Fail if the colour bars (with ticks and labels) touch any map's axes."""
    r = fig.canvas.get_renderer()
    boxes = [p.get_tightbbox(r) if hasattr(p, "get_tightbbox") else p.get_window_extent(r)
             for p in cbar_parts]
    hits = [(i, j) for i, cb in enumerate(boxes) for j, ax in enumerate(maps)
            if cb.overlaps(ax.get_tightbbox(r))]
    if hits:
        raise RuntimeError(f"color bar overlaps panel axes: {hits}")
    print(f"color bars clear of {len(maps)} map/marginal axes "
          f"(incl. ticks and labels)")


#: The h-j panels: x label, curves, polar summaries, step column, log axis.
def curve_panels(g):
    return tuple((name, label, g["curves"][name]["pop"], name, column, logx) for name, label, column, logx in (
        ("speed", "Speed (m/s)", "FocalSpeed_mps", True),
        ("distance", "Neighbor distance (m)", "NeighborDistance_m", True),
        ("alignment", "Neighbor alignment", "NeighborAlignment_R", False)))


#: Page y of the h-j x labels' bottom below the curve axes' bottom (the
#: strip, its tick labels and the label under it).
G_GI_LABEL_BELOW = G_GI_STRIP[1] + 40.0
#: Map's top-left corner, the fixed point when the map is scaled.
G_MAP_ORIGIN = (MAP_RECT[0], MAP_RECT[1])


def group_layout(g):
    """Where h-j and the page end, and the scale of the map.

    Returns ``{"gi_bottom", "top", "map_scale", "page_h"}``: the curve axes'
    bottom (:func:`compact_curve_bottom`), the top of the highest band, the
    factor the map (and what is drawn on it in page units: callouts, scale
    bar, north arrow) is scaled by about its top-left corner so that it ends
    at :data:`G_MAP_BOTTOM`, and the page height.
    """
    panels = curve_panels(g)
    top = max(c[3].max() for _, _, curves, *_ in panels for c in curves.values())
    bottom = compact_curve_bottom(
        [(rect, curves, g["rel"][key], logx) for (_, _, curves, key, _, logx), rect
         in zip(panels, G_CURVES)], top)
    scale = (G_MAP_BOTTOM - MAP_RECT[1]) / (MAP_RECT[3] - MAP_RECT[1])
    return {"gi_bottom": bottom, "top": top, "map_scale": scale,
            "page_h": bottom + G_GI_LABEL_BELOW + 8.0}


def map_point(p, scale):
    """Page point ``p`` after the map is scaled about :data:`G_MAP_ORIGIN`."""
    ox, oy = G_MAP_ORIGIN
    return (ox + scale * (p[0] - ox), oy + scale * (p[1] - oy))


def map_rect(rect, scale):
    """``rect`` with its corners moved by :func:`map_point`."""
    return (*map_point(rect[:2], scale), *map_point(rect[2:], scale))


def map_photo_rect(page, map_ax, scale):
    """Page rect of a's photograph: :data:`G_PHOTO_INSET`'s size (scaled with
    the map), its top-right corner on the drawn map's top-right corner."""
    px0, py0, px1, py1 = map_rect(G_PHOTO_INSET, scale)
    pos = map_ax.get_position()
    right = pos.x1 * page.width
    top = (1.0 - pos.y1) * page.height
    return (right - (px1 - px0), top, right, top + (py1 - py0))


def curve_xlim(curves, logx):
    """The x limits of a h-j panel (as set when it is drawn)."""
    lo = min(c[0][0] for c in curves.values())
    hi = max(c[0][-1] for c in curves.values())
    return (lo / 1.1, hi * 1.1) if logx else (0.0, 1.0)


def polar_slots(rel, x0, x1):
    """``[(cx, value, "before" or "after", density)]``: the h-j polars, ordered by the predictor."""
    items = sorted((val, k, r) for k in ("before", "after") for val, r in rel[k])
    n = len(items)
    return [(x0 + (i + 0.5) / n * (x1 - x0), val, k, r)
            for i, (val, k, r) in enumerate(items)], n


def compact_curve_bottom(panels, top):
    """Page y of the h-j curve axes' bottom: as high as the polars allow.

    ``panels`` is ``[(rect, curves, rel, logx)]``. Value ``v`` sits
    ``v / top * G_CURVE_DATA_H`` above the axes' bottom ``y1`` (the curves
    keep one size), and for each polar the highest band (and curve) under
    its width must stay :data:`G_MINI_CLEAR` below it, so each polar sets a
    lowest ``y1``; the largest of them is used for every panel.
    """
    need = []
    for (x0, y0, x1, _), curves, rel, logx in panels:
        lo, hi = curve_xlim(curves, logx)
        to_data = ((lambda f: np.exp(np.log(lo) + f * (np.log(hi) - np.log(lo))))
                   if logx else (lambda f: lo + f * (hi - lo)))
        slots, n = polar_slots(rel, x0, x1)
        upper = higher_curve(curves, logx)
        edge = min((x1 - x0) / n - 0.8, G_MINI_EDGE)
        need.append(y0 + G_CURVE_DATA_H)
        for cx, _, k, _ in slots:
            cy = G_MINI_ROWS[0 if k == upper else 1]
            xs = to_data((np.linspace(cx - edge / 2, cx + edge / 2, 25) - x0) / (x1 - x0))
            vmax = 0.0
            for gx, m, lo_b, hi_b in curves.values():
                inside = (xs >= gx[0]) & (xs <= gx[-1])
                if inside.any():
                    q = np.log(xs[inside]) if logx else xs[inside]
                    p = np.log(gx) if logx else gx
                    vmax = max(vmax, float(np.interp(q, p, hi_b).max()),
                               float(np.interp(q, p, m).max()))
            need.append(cy + edge / 2 + G_MINI_CLEAR + vmax / top * G_CURVE_DATA_H)
    return float(max(need))


def higher_curve(curves, logx):
    """Which curve (``"before"`` or ``"after"``) is higher where both ranges end together.

    Its polars go in the upper row of h-j, so the rows stack
    like the curves they are tied to. The curves are compared at the top of
    the range that both cover (where they cross in g, the end the polars'
    leaders reach last).
    """
    hi = min(curves[k][0][-1] for k in ("before", "after"))
    at = {k: float(np.interp(np.log(hi) if logx else hi,
                             np.log(curves[k][0]) if logx else curves[k][0],
                             curves[k][1])) for k in ("before", "after")}
    return max(at, key=at.get)


# ---------------------------------------------------------------------------
# Standalone panels (the notebook draws these on figures of their own)
# ---------------------------------------------------------------------------
# Each draws one part of the composite with the composite's own drawing
# code, on a figure that shows that part's window of the page (one page
# point per point).


def page_window(x0, y0, x1, y1):
    """A new figure showing the window from ``(x0, y0)`` to ``(x1, y1)`` of the
    composite's page, so the composite's drawing code works on it unchanged."""
    return Page(x1 - x0, y1 - y0, left=x0, top=y0)


def standalone_rc():
    """The composite's type sizes, in the current font family."""
    return mpl.rc_context({"font.size": FS["tick"],
                           "mathtext.default": "regular"})


def plot_callouts(insets, *, r=G_INSETS["before"]["r"], gap=28.0, pad=6.0, title_h=26.0):
    """The two callouts of a: the drone frames at the pre- and
    post-approach callout frames (:data:`G_INSET_FRAMES`) with every tracked
    zebra's pose drawn as in b and the focal zebra's earlier and later
    poses, tinted orange before and purple after the approach (:func:`draw_callout_frame`).

    ``insets`` is :func:`load_frame_insets`'s output. Returns the figure.
    """
    from zebra_group_escape import plots

    colors = {"before": plots.PRE_COLOR, "after": plots.POST_COLOR}
    x1, y1 = 2.0 * pad + 4.0 * r + gap, 2.0 * pad + 2.0 * r + title_h
    with standalone_rc():
        page = page_window(0.0, 0.0, x1, y1)
        overlay = page.canvas(zorder=10)
        for i, key in enumerate(("before", "after")):
            centre = (pad + r + i * (2.0 * r + gap), pad + title_h + r)
            draw_callout_frame(page, key, {"center": centre, "r": r}, insets[key],
                               colors[key], image=True)
            overlay.add_patch(Circle(centre, r, fill=False, ec=colors[key],
                                     lw=G_MAP["ring_lw"], zorder=9))
            label = "Pre-approach" if key == "before" else "Post-approach"
            overlay.text(centre[0], pad + title_h / 2.0 - 2.0,
                         f"{label}, frame {insets[key]['frame']:,}",
                         color=colors[key], ha="center", va="center", weight="bold")
    return page.fig


def plot_before_after(idata, df, save_path="figures/zebra/zebra_before_after.pdf"):
    """b: each flight's directions before and after the approach, and the
    predictive density between and within individuals, from the fit ``idata`` of
    :mod:`before_after` to the step table ``df``. Returns the figure."""
    from zebra_group_escape import before_after, before_after_plots, plots

    individuals = before_after.individual_table(df)
    x0, y0, x1, y1 = G_BA_RING_X[0] - 70.0, 36.0, G_BA_R[1][2] + 8.0, 196.0
    with standalone_rc():
        page = page_window(x0, y0, x1, y1)
        before_after_plots.draw_composite_row(
            page, before_after.quantities(idata, individuals), FS, ring=G_BA_RING,
            ring_x=G_BA_RING_X, axes=G_BA_R, style_bar=style_panel_axes)
    plots._save(page.fig, save_path is not None, save_path)
    return page.fig


def plot_step_panel(step_panel):
    """c: one step's predictors from the pose data (the pose view and the
    tiles of the predictors and the heading; :func:`draw_step_panel`).

    ``step_panel`` is :func:`load_step_panel`'s output. Returns the figure.
    """
    rects = [rect for _, rect, *_ in step_tiles()]
    x0 = min(r[0] for r in rects) - 8.0
    y0 = min(r[1] for r in rects) - 22.0
    x1 = max(r[2] for r in rects) + 8.0
    y1 = max(r[3] for r in rects) + 8.0
    with standalone_rc():
        page = page_window(x0, y0, x1, y1)
        overlay = page.canvas(zorder=10)
        tiles = draw_step_panel(page, overlay, step_panel, FS)
    # The cartoon ground map under each tile's marks (the composite places
    # it as a JPEG in the SVG, :func:`embed_artwork`).
    from PIL import Image

    with Image.open(io.BytesIO(step_panel["ground"])) as im:
        ground = np.asarray(im.convert("RGB"))
    for ax in page.fig.axes:
        key = (ax.get_gid() or "").removeprefix("step-")
        if key in tiles:
            ax.imshow(ground, extent=step_panel["extent"], origin="upper",
                      interpolation="antialiased", zorder=0)
            (lx0, lx1), (ly0, ly1) = tiles[key]["lims"]
            ax.set_xlim(lx0, lx1)
            ax.set_ylim(ly0, ly1)
            ax.set_aspect("auto")
    return page.fig


def plot_density_sweeps(df, curves, rel):
    """h-j: the predictive density at the neighbor direction against speed,
    neighbor distance and neighbor alignment, with the steps' kernel
    densities under each and the predicted relative headings as small
    polars (:func:`draw_density_sweeps`, the composite's code).

    ``curves`` and ``rel`` hold, for each predictor, the output of
    ``consensus_results.density_curves`` and ``consensus_results.relative_densities``;
    ``df`` is the step table (for the kernel densities). Returns the figure.
    """
    g = {"df": df, "curves": curves, "rel": rel}
    lay = group_layout(g)
    x0, x1 = G_CURVES[0][0] - 62.0, G_CURVES[-1][2] + 8.0
    y0 = min(G_MINI_ROWS) - G_MINI_EDGE / 2.0 - 6.0
    y1 = lay["gi_bottom"] + G_GI_LABEL_BELOW + 6.0
    with standalone_rc():
        page = page_window(x0, y0, x1, y1)
        draw_density_sweeps(page, g, FS)
    return page.fig


def plot_joint_maps(df, joint):
    """The predictive density at the neighbor direction over each pair of
    predictors (a: speed and neighbor distance, b: speed and neighbor
    alignment, c: neighbor distance and neighbor alignment), before and after
    the approach, with the steps' kernel densities beside each map and the
    shared colour bars. A figure supplement to h-j of the main figure.

    ``joint`` maps each pair in :data:`G_JOINT_PAIRS` to
    ``consensus_results.joint_density``'s output; ``df`` is the step table.
    Returns the figure.
    """
    with standalone_rc():
        page = page_window(0.0, 0.0, *G_JOINT_PAGE)
        draw_joint_maps(page, {"df": df, "joint": joint}, FS)
    return page.fig


def draw_figure(ctx, *, family="Arial"):
    """Render the composite to an SVG string (fonts outlined, no text)."""
    from zebra_group_escape import plots

    lay = group_layout(ctx["group"])
    ms = lay["map_scale"]
    sizes = FS
    pre, post = plots.PRE_COLOR, plots.POST_COLOR

    rc = {"font.family": family,
          "font.size": sizes["tick"],
          "legend.fontsize": sizes["map_legend"],
          "svg.fonttype": "path",
          "mathtext.fontset": "custom", "mathtext.rm": family,
          "mathtext.it": family, "mathtext.default": "regular",
          "svg.hashsalt": "unwrap-zebra-publication-v1"}
    with mpl.rc_context(rc):
        page = Page(G_PAGE_W, lay["page_h"], dpi=72)
        fig = page.fig
        fig.patch.set_facecolor("white")

        # -- layer 0: page backing ----------------------------------------
        base = page.canvas(zorder=0)
        base.set_gid("page-background")
        base.add_patch(Rectangle((0, 0), page.width, page.height,
                                 facecolor="white", edgecolor="none",
                                 zorder=1))
        x0, y0, x1, y1 = map_rect(MAP_FRAME_RECT, ms)
        base.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, facecolor="white",
                                 edgecolor="none", zorder=2))

        # -- panel a: the map of the steps ----------------------------------------
        map_ax = corner_axes(page, map_rect(MAP_RECT, ms), aspect="equal",
                             zorder=4)
        # A muted mosaic so the steps read first. The steps are those of the
        # models (data.build_step_table).
        df = ctx["group"]["df_all"]
        plots.draw_step_map(
            map_ax, df[df["Flight"] == MAP_FLIGHT], FOCAL_INDIVIDUAL,
            img=muted_mosaic(ctx["img"]), extent=ctx["extent"],
            **{k: G_MAP[k] for k in ("focal_lw", "edge_lw", "neighbor_alpha", "neighbor_lw")})
        map_ax.images[0].set_interpolation("none")
        plots.finish_step_map(map_ax, PANEL_XLIM, PANEL_YLIM)
        plots.step_map_legend(map_ax, lw=G_MAP["focal_lw"], loc="center",
                              bbox_to_anchor=G_MAP_LEGEND_ANCHOR, fancybox=True,
                              framealpha=0.85)

        # -- panels d-j: the group models -----------------------------------
        draw_group_panels(page, ctx["group"], sizes)

        # -- overlay: callouts, scale bar, north arrow, text ----------------
        overlay = page.canvas(zorder=10)
        # resolve the aspect-adjusted map box before mapping page points
        fig.canvas.draw()
        for key in ("before", "after"):
            spec = dict(INSET_PRE if key == "before" else INSET_POST, **G_INSETS[key])
            spec = dict(spec, center=map_point(spec["center"], ms), r=spec["r"] * ms,
                        side=spec["side"] * ms,
                        arrow=tuple(map_point(p, ms) for p in spec["arrow"]))
            color = pre if key == "before" else post
            draw_callout(map_ax, overlay, page, key, spec, ctx["anchors"][key], color,
                         body_arrow=False, cone_lw=G_MAP["cone_lw"],
                         ring_lw=G_MAP["ring_lw"], halo_lw=G_MAP["halo_lw"])
            draw_callout_frame(page, key, spec, ctx["frame_insets"][key], color)
        ctx["step_tiles"] = draw_step_panel(page, overlay, ctx["step_panel"], sizes)
        # a: the photograph, an inset in the map (placed by embed_artwork),
        # flush with the top-right corner of the drawn (aspect-adjusted) map,
        # with no border.
        photo_rect = map_photo_rect(page, map_ax, ms)
        ctx["map_photo_rect"] = photo_rect
        photo_ax = corner_axes(page, photo_rect, zorder=9)
        photo_ax.set_gid("photo-inset")
        photo_ax.axis("off")

        for (x, y, w, h), col in zip(SCALE_RECTS, SCALE_RECT_COLORS):
            # Scaled with the map, so the bar still spans 20 m.
            (x, y), w, h = map_point((x, y), ms), w * ms, h * ms
            overlay.add_patch(Rectangle((x, y), w, h, facecolor=col,
                                        edgecolor="black", linewidth=1.2,
                                        zorder=8))
        overlay.text(*map_point(SCALE_LABEL, ms), "20 m",
                     ha="center", va="center", fontsize=sizes["scale"],
                     color="black", zorder=8)
        overlay.text(*map_point((NORTH_X, NORTH_Y), ms), "N", ha="center", va="center",
                     fontsize=sizes["north"], color="black", zorder=8)
        overlay.add_patch(FancyArrowPatch(
            map_point((NORTH_X, NORTH_BASE_Y), ms), map_point((NORTH_X, NORTH_TIP_Y), ms),
            arrowstyle=ArrowStyle.Simple(head_length=NORTH_HEAD_LEN * ms,
                                         head_width=NORTH_HEAD_WIDTH * ms,
                                         tail_width=NORTH_TAIL_WIDTH * ms),
            mutation_scale=1.0, shrinkA=0, shrinkB=0,
            facecolor="black", edgecolor="black", linewidth=MAP_ARROW_SCALE,
            joinstyle="miter", zorder=8))

        # (panel e has the key of the colors)
        for text, tx, ty in G_HEADINGS:
            overlay.text(tx, ty, text, ha="left", va="center",
                         fontsize=sizes["title"], weight="bold",
                         color="black", zorder=9)
        for character, lx, ly, color in G_LETTERS:
            overlay.text(lx, ly, character + ".", ha="left", va="center",
                         fontsize=sizes["letter"], weight="bold", color=color,
                         zorder=9)

        buffer = io.StringIO()
        fig.savefig(buffer, format="svg",
                    metadata={"Date": None,
                              "Creator":
                                  "unwrap zebra_publication_figure.py"})
        plt.close(fig)
    return embed_artwork(buffer.getvalue(), ctx, caption=group_caption(ctx["group"]),
                         map_scale=ms, photo_rect=ctx["map_photo_rect"])


def html_page(svg, *, caption):
    return f'''<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Zebra escape response</title>
<style>body{{margin:0;background:#f5f5f4;color:#262626;font:15px/1.65 Arial,sans-serif}}
main{{max-width:1180px;margin:40px auto;padding:0 24px}}figure{{margin:0}}.figure{{background:white;padding:20px;border:1px solid #e6e6e6}}svg{{display:block;width:100%;height:auto}}figcaption{{max-width:96ch;margin:24px auto}}a{{color:#665017}}</style>
<main><nav><a href="zebra_publication.svg">SVG</a> · <a href="zebra_publication.pdf">PDF</a></nav>
<figure><div class="figure">{svg}</div><figcaption>{caption}</figcaption></figure></main></html>'''


def write_outputs(output_dir, ctx, svg, metadata, *, family):
    """Write the SVG/PDF/PNG/HTML exports and the provenance JSON.

    Returns the output stem (the exports live at ``zebra_publication.{svg,
    pdf, png, html, json}`` next to it).
    """
    import cairosvg
    import pymupdf as fitz

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    stem = output_dir / "zebra_publication"
    stem.with_suffix(".svg").write_text(svg)
    cairosvg.svg2pdf(bytestring=svg.encode(),
                     write_to=str(stem.with_suffix(".pdf")))
    restore_jpeg_images(stem.with_suffix(".pdf"), svg)
    with fitz.open(stem.with_suffix(".pdf")) as document:
        document[0].get_pixmap(matrix=fitz.Matrix(PREVIEW_SCALE, PREVIEW_SCALE)).save(
            str(stem.with_suffix(".png")))
    stem.with_suffix(".html").write_text(html_page(svg, caption=metadata["caption"]))
    metadata["outputs_sha256"] = {s: sha256(stem.with_suffix(s))
                                  for s in (".svg", ".pdf", ".png",
                                            ".html")}
    stem.with_suffix(".json").write_text(json.dumps(metadata, indent=2) + "\n")
    return stem


# ---------------------------------------------------------------------------
# Entry point: the composite
# ---------------------------------------------------------------------------
def main_composite(argv=None):
    from zebra_group_escape import before_after

    parser = argparse.ArgumentParser(
        description="Rebuild the zebra group-escape publication figure from the "
                    "pinned data and the pinned fits (no sampling).")
    parser.add_argument("--data-root", type=Path,
                        default=ROOT / ".cache/zebra-figure" / DATA_REVISION)
    parser.add_argument("--download", action="store_true",
                        help="fetch any missing pinned unwrap-data files")
    parser.add_argument("--output-dir", type=Path,
                        default=ROOT / "assets" / "zebra_group_escape",
                        help="export directory (default: assets/zebra_group_escape)")
    parser.add_argument("--group-fit-dir", type=Path,
                        help="directory with the zebra_consensus_*.nc fits "
                             "(default: the pinned ones, consensus.fetch_fits)")
    parser.add_argument("--cache-dir", type=Path,
                        default=ROOT / ".cache/zebra-figure/summaries",
                        help="where the summaries computed from the fits are "
                             "kept; they are recomputed when the fits, the "
                             "data or the code change")
    parser.add_argument("--before-after-fit", type=Path,
                        help="the zebra_before_after_by_flight_integrated.nc fit of panel b "
                             "(default: the pinned one, before_after.PIN_FILE)")
    parser.add_argument("--no-cache", action="store_true",
                        help="compute every summary again and store nothing")
    parser.add_argument("--font-dir", type=Path,
                        help="directory of licensed font files")
    parser.add_argument("--font-family", default="Arial")
    args = parser.parse_args(argv)

    fonts = resolve_fonts(args.font_dir, args.font_family)
    root = prepare_inputs(args.data_root, download=args.download)
    step_inputs = prepare_step_inputs(root, download=args.download)
    artwork = check_assets()
    # The convergence gate is the notebook's, on each of the group
    # fits (load_group_context): zero divergences, and no estimate with bulk
    # ESS < 400 or R-hat > 1.01.
    ctx = build_context(root, group_fit_dir=args.group_fit_dir,
                        cache_dir=None if args.no_cache else args.cache_dir,
                        before_after_fit=args.before_after_fit or before_after.fetch_fit())

    svg = draw_figure(ctx, family=args.font_family)
    metadata = {
        "figure": "zebra_circ_stats_figure",
        "data_repository": "jgraving/unwrap-data",
        "data_revision": DATA_REVISION,
        "panel_a_revision": PANEL_A_REVISION,
        "inputs_sha256": INPUT_HASHES,
        "step_table_revision": SUPP_DATA_REVISION,
        "step_table_inputs_sha256": step_inputs,
        "code_revision": pinned.code_revision(ROOT),
        "python": platform.python_version(),
        "font_family": args.font_family,
        "fonts": fonts,
        "packages": {name: importlib.metadata.version(name) for name in
                     ("numpy", "scipy", "pandas", "matplotlib", "xarray",
                      "h5netcdf", "h5py", "arviz", "cairosvg", "pymupdf")},
        "map_window": {"flight": MAP_FLIGHT, "focal_individual": FOCAL_INDIVIDUAL,
                       "frame_max": FRAME_MAX,
                       "xlim": list(PANEL_XLIM), "ylim": list(PANEL_YLIM),
                       "mosaic_qlim": list(MOSAIC_YLIM),
                       "mosaic_max_side_px": MOSAIC_MAX_SIDE_PX,
                       "mosaic_embed_side_px": MOSAIC_EMBED_SIDE},
        "artwork": artwork,
        "inset_anchors": ctx["anchors"],
        "scare_frame_note": SCARE_FRAME_NOTE,
        "caption": group_caption(ctx["group"]),
    }
    g = ctx["group"]
    metadata["before_after"] = g["before_after_summary"]
    metadata["group_models"] = {
        "fit_revision": GROUP_FIT_REVISION,
        "fit_sha256": g["fit_sha256"],
        "gates": g["gates"].to_dict(orient="records"),
        "n_steps": int(len(g["df"])),
        "loio": g["loo"][["model", "elpd", "se", "delta_elpd",
                          "se_delta", "pareto_k_max", "n_k_over_0.7"]]
                .to_dict(orient="records"),
        "approach_decomposition": {
            "stat": g["decomposition"]["stat"],
            "levels": {k: dict(zip(("mean", "hdi_low", "hdi_high"), map(float, v)))
                       for k, v in g["decomposition"]["R"].items()},
            "contributions": g["decomposition"]["contrib"].to_dict("records")},
        "concentrations": g["concentrations"].to_dict(orient="records"),
        "predictive_density_at_neighbor_direction": {
            name: {k: dict(zip(("grid", "mean", "low", "high"), ([float(v) for v in a] for a in c)))
                   for k, c in curve["pop"].items()} for name, curve in g["curves"].items()},
    }
    stem = write_outputs(args.output_dir, ctx, svg, metadata, family=args.font_family)
    print(f"Wrote SVG, PDF, PNG, HTML and provenance JSON: {stem}")


# ---------------------------------------------------------------------------
# Supplements
# ---------------------------------------------------------------------------
SUPPLEMENTS_DOC = """Render the four zebra supplementary figures from a pinned, stored fit.

Nothing is refitted: the fit of the full model (``consensus.FULL``)
is read from a stored posterior whose SHA-256 is pinned below, and every
other input file (observations, fonts) is pinned the same way. The command
stops before any work if a pinned file is missing or differs.

Figures (file names as in the paper repository, ``figures/``):

* ``zebra_ppc.png``: ``plots.plot_ppc``, called as in
  ``zebra_group_escape.ipynb``;
* ``zebra_concentrations.png``: ``plots.plot_kappas``, ``kappa_neighbor`` and
  ``kappa_previous`` before and after the approach, in the population and for each individual;
* ``zebra_density_curves.png``: ``plots.plot_density_curves_supplement``,
  with the inputs :func:`load_group_context` computes;
* ``zebra_joint_density.png``: :func:`joint_maps`, the predictive density
  over pairs of predictors.

The study code saves PDFs; each PDF is
rasterized at 150 dpi with poppler's ``pdftoppm``. The figure functions
write through their module's ``_save``; this command replaces that hook (for the
duration of the call) with one that writes with fixed PDF metadata, so two
runs give identical bytes. A provenance file
``zebra_group_escape_supplements.json`` records the input hashes, seeds,
code revision and output hashes.
"""

#: jgraving/unwrap-data revision every data and fit file below comes from.
SUPP_DATA_REVISION = "df425cc5feca1e05644c63e20e116f69f7268398"
SUPP_STEM = "zebra_group_escape_supplements"
SUPP_FIGURES = ("zebra_ppc.png", "zebra_concentrations.png",
                "zebra_density_curves.png", "zebra_joint_density.png")
#: The zebra figures' draws use the functions'
#: default seeds (recorded in the provenance file).
SUPP_SEEDS = {"ppc_stats": 123, "ppc_direction_stats": 123,
               "ppc_individual_alignment": 123, "density_curves": 1, "joint_density": 3}
SUPP_MIN_SPEED = G_MIN_SPEED
PNG_DPI = 150

#: Files under --zebra-fit-dir (only the full model is read).
FIT_INPUTS = {f"zebra_consensus_{consensus.FIT_FILES[consensus.FULL]}.nc":
              GROUP_FIT_HASHES.get(f"zebra_consensus_{consensus.FIT_FILES[consensus.FULL]}.nc")}
#: Files under --font-dir.
FONT_INPUTS = {
    "arial.ttf": "35c0f3559d8db569e36c31095b8a60d441643d95f59139de40e23fada819b833",
    "arialbd.ttf": "4044aa6b5bebbc36980206b45b0aaaaa5681552a48bcadb41746d5d1d71fd7b4",
    "arialbi.ttf": "2f371cd9d96b3ac544519d85c16dc43ceacdfcea35090ee8ddf3ec5857c50328",
    "ariali.ttf": "70ade233175a6a6675e4501461af9326e6f78b1ffdf787ca0da5ab0fc8c9cfd6",
}
#: Files under --data-root read by data.build_step_table:
#: the approach frames, the species list, and the postures and bearings of
#: every Grevy's zebra track of the four flights.
DATA_INPUTS = {
    "zebra_bearings/postures/observation066-0.parquet":
        "c1dcc099b9498fc475df78ed8de1084ada7fa4cf1ca8ad270e1f6354ffaabd87",
    "zebra_bearings/postures/observation066-1.parquet":
        "adcb496e415b00559dc169ccaed07072652185f7932ac25c717b7fae4a038ce4",
    "zebra_bearings/postures/observation066-10.parquet":
        "ff192b3e18ba8fea0295bb2363a2118866e32bcadba00a81a322026bbec9dbe2",
    "zebra_bearings/postures/observation066-11.parquet":
        "db6be8f3ab2f3953afbfd392f649ea64bc554efdf09b47c98e0d273e9de05303",
    "zebra_bearings/postures/observation066-12.parquet":
        "6b627c52d0855b829b3bf8cf027ba63150b466da93c608567f31464111ab0030",
    "zebra_bearings/postures/observation066-13.parquet":
        "7feee96155d6ce2906daeaec270077335dc7e61a43ebd58b6a984a997763a828",
    "zebra_bearings/postures/observation066-14.parquet":
        "88d24e4f221e12831e25a4393a020099523a17c6eadc83c7b2000e4e80aa5732",
    "zebra_bearings/postures/observation066-15.parquet":
        "6b1a33e64a95f8c26e0376f1b4f874896e36a1738f858c54be745b540b49deeb",
    "zebra_bearings/postures/observation066-16.parquet":
        "258652f0657b1125d7db8c614c0a71de39d46e6cda7f20977d1757d35680b5ae",
    "zebra_bearings/postures/observation066-17.parquet":
        "488f06257515333e507ffbfca81d72b76a32e3790910e43abda348beb8f3efb6",
    "zebra_bearings/postures/observation066-2.parquet":
        "d963362795505a3bcd320fcdf28dcfb909663c136d1064069883d1fd5610697c",
    "zebra_bearings/postures/observation066-3.parquet":
        "0c02431e809c9fe88ab9317a950ccb5f7e654ec11c94a72fa13162c577569b38",
    "zebra_bearings/postures/observation066-4.parquet":
        "9c0992d5fbbafdcd53c589c388cdd8909893e260902fdd7f00b28a5e92abf450",
    "zebra_bearings/postures/observation066-5.parquet":
        "ffecb964d003cfa89846be62e7109913657961912f8ac079b2db2e692abce9c9",
    "zebra_bearings/postures/observation066-6.parquet":
        "c48a98b2ed29cfc57b513716f744eb6ca13d6c9752f24c925b58d9e4e3ecf790",
    "zebra_bearings/postures/observation066-7.parquet":
        "c9f167af0a8b44ec743e5e5d440ddc5f559b8b9b872a92250831c4837b30d386",
    "zebra_bearings/postures/observation066-8.parquet":
        "1cde8a89ee77bb649d10da3889df54a94763b9b5d40810992632b1d03ce4a54c",
    "zebra_bearings/postures/observation066-9.parquet":
        "4726430c3f1e55479b01168fb5ecc3c716e07a90760f3bd19dc8104246fcadc0",
    "zebra_bearings/postures/observation074-0.parquet":
        "031b2ab2b9cfdfd72476bd68d37716a1423645ab8acb4e9505b95e121e023f8d",
    "zebra_bearings/postures/observation074-1.parquet":
        "6969a74919a93e8a8e3f863d3417115cb9985ac2ee6245cafa946a40e69ce643",
    "zebra_bearings/postures/observation074-10.parquet":
        "985dc3880bae386b5d4d82bad613a411cd473211c1a90a03a666c8b7979f8093",
    "zebra_bearings/postures/observation074-11.parquet":
        "cdcb15a5b8f6c9b04a24d5a68e74e73acca36971a252f44fac1be4f8bae3e12d",
    "zebra_bearings/postures/observation074-2.parquet":
        "46f8e35ad6f41b1f551650270aa738c8c6f34765ea5c97c67f42b069362e58d9",
    "zebra_bearings/postures/observation074-3.parquet":
        "572a645090f887f5f80ef00c800a7b55ca539756922b13451d60ddf1cd2df8a0",
    "zebra_bearings/postures/observation074-4.parquet":
        "2617c1eba140778be85eb8b1442e1c01c8240b14a0871223489acdfdfb3eefd5",
    "zebra_bearings/postures/observation074-5.parquet":
        "83993117c0754a55f136601317eb2bce9810693c16c6a1e068110fc56e6f8347",
    "zebra_bearings/postures/observation074-6.parquet":
        "0fbb8a9752b0870eabe78b9f1877c327b8dcb2b26957a1f57dd3ca94ab00de72",
    "zebra_bearings/postures/observation074-7.parquet":
        "eacc989e0c9e6bb5dc21f5d6ed1a11f7d782b9eb7300998970c0bb05b4be26c5",
    "zebra_bearings/postures/observation074-8.parquet":
        "a382acde62dfee975069cf1a7a220acf34ff44c054f112cccca1491c0afd6db4",
    "zebra_bearings/postures/observation074-9.parquet":
        "4da2b542d2ee4dddb58195135ee4ea933540ec03c5d4b3d2d79047d2d2580489",
    "zebra_bearings/postures/observation083-0.parquet":
        "f4166652bc5ce811fefc032d3109549b960e79f6ecce411fb65c31a854f1501b",
    "zebra_bearings/postures/observation083-1.parquet":
        "d683c5cfcedf4ea4a5edfd9593d8f94db62a58e027d3e9e294df32e683b898a2",
    "zebra_bearings/postures/observation083-2.parquet":
        "051581f28b263a741dffb3feba09bd521f63ce1134deafc7c60c4a1fb1a86cf9",
    "zebra_bearings/postures/observation083-3.parquet":
        "534b8306e25d1bfa7b44ea1d4f51eaf654170796360753514bacef540e3688a1",
    "zebra_bearings/postures/observation083-4.parquet":
        "d58bf933276bc0ea6892083d9b5b152138b30b259c4daddced106befa0cd6d03",
    "zebra_bearings/postures/observation083-5.parquet":
        "fd2630a5c97973c06eae48539420aed0e499d041b7c60fb30573779d6de150cc",
    "zebra_bearings/postures/observation083-6.parquet":
        "6081a212eca5f49c20025e5775eb1e744fe95f9a4314d0a95134eebb3c861cf2",
    "zebra_bearings/postures/observation083-66.parquet":
        "b403e22d5aa0a9713d060d5eca8d64181b66c907bfc95f03c4912b1bffa53fa7",
    "zebra_bearings/postures/observation083-7.parquet":
        "9b0411bb623c261e06d098b76d704fb5a038f6d96964b5e49139edc8e3105878",
    "zebra_bearings/postures/observation083-8.parquet":
        "78c455a4cb10fd005efbfe7c0ba7c11cc382daaa268db2cdbd63e213cd97adb0",
    "zebra_bearings/postures/observation083-9.parquet":
        "f838bc81425b102e2f3198591cd868bde6723f5c9a3ff5215f6201abbf7630d8",
    "zebra_bearings/postures/observation088-0.parquet":
        "009149fe37f1b6afeaa5c9749d391069d89363b877361f991526edfa9c7ea957",
    "zebra_bearings/postures/observation088-1.parquet":
        "7b032e2901e431659f8f0b42dcb0fd690ecb3fa483dbb90c0090eb3434401314",
    "zebra_bearings/postures/observation088-10.parquet":
        "cccbfd4b5bc5ff226bbf3958a25761d9b18a934ed9d453d348043ba27ea45167",
    "zebra_bearings/postures/observation088-11.parquet":
        "eb604cc1491615632a89c30e9e85fcfb6d004eb7b6a5a2bf37c79794e94bc1b3",
    "zebra_bearings/postures/observation088-12.parquet":
        "51c8dfdbbdb4b16a37bf044646ef9801e947efbbd162375fdc552a538d7ba639",
    "zebra_bearings/postures/observation088-13.parquet":
        "141305b3a6542710c75307ada2096b149ca4ce3cce9ec548310aedabcc5c6fc9",
    "zebra_bearings/postures/observation088-14.parquet":
        "8a0fc61d6bb3507326655e6772b333c3fe1628857525964a25dc677e72a7b369",
    "zebra_bearings/postures/observation088-15.parquet":
        "26d5cf065467abb6cad5704eb1e06b1dee865ea926c1df263035e3b1985d1128",
    "zebra_bearings/postures/observation088-16.parquet":
        "0024620d50a7960caa35d931f6274c34f0aa7d0cc45114cb92c32c35bc5fd6c0",
    "zebra_bearings/postures/observation088-17.parquet":
        "be6ff111288648352f268d58f1cc6147b140852de767183b2fdaa834a50e9b06",
    "zebra_bearings/postures/observation088-2.parquet":
        "295ea4397fd83cd124d82c2650355689e1f381e19c5470317450570cbebcd538",
    "zebra_bearings/postures/observation088-3.parquet":
        "d71692102f92ca5a1d8df80362e9cec76c729fe58594cdcc62dc5d9f4840f177",
    "zebra_bearings/postures/observation088-4.parquet":
        "b930bad44b180bb182aa8702afad095ae5b6a640756c51d0d1d2879919e2194a",
    "zebra_bearings/postures/observation088-5.parquet":
        "7c3e667c14577a4c77058d272fb53c0009e624f0455f072590f7f71d732275b2",
    "zebra_bearings/postures/observation088-6.parquet":
        "36062e9bf66f22fb8f393090b35b1ba6c2250bf06e3b09588c858f56020e900e",
    "zebra_bearings/postures/observation088-7.parquet":
        "d34970dc380e95be1092e1d4b9c257ec663a19c259a9719a31703c60020ee9a9",
    "zebra_bearings/postures/observation088-8.parquet":
        "c19eff1aa35f61825ce3a44c3c0ae3e38b4ce3b047f7537666d285320efe9b99",
    "zebra_bearings/postures/observation088-9.parquet":
        "863790c54009016827e74b1a7d90a9d478f51879b8a7eb3e06eb2763ba73d0ab",
    "zebra_bearings/raw/observation066-0.parquet":
        "469c89cd8b622b01fcf1fc0bf0e389bcc2470c11219112a5d70807e8564127ec",
    "zebra_bearings/raw/observation066-1.parquet":
        "cd676b2d0fc4a5d1725f257baef428602d54059c3e971106aa27c7beb68a1e10",
    "zebra_bearings/raw/observation066-10.parquet":
        "2498b8f174f39a0bc8575b251e5444493b762fcba264333084ca74cfe7fa61b0",
    "zebra_bearings/raw/observation066-11.parquet":
        "2736f064cc9c6417c8ae16f28bbe75d41076fe0e515f4fde3cdb58085cee083c",
    "zebra_bearings/raw/observation066-12.parquet":
        "c6a86eaf62f3ab063fb41b911f165898f41fe600a6415d197e25645880fc291a",
    "zebra_bearings/raw/observation066-13.parquet":
        "f54344a06bf105a870a30b6ca240816a28579f2a6b5ed79b8b5bd2c82d27213b",
    "zebra_bearings/raw/observation066-14.parquet":
        "240f2480fd67ba1ff7838ecab9aa52a30be6736079e334a7eab7b5af789602ac",
    "zebra_bearings/raw/observation066-15.parquet":
        "4f944c1c4fcc647b196db00cb7f61e97660eff8f86dab8220bf3a057d5eadd80",
    "zebra_bearings/raw/observation066-16.parquet":
        "2e1d837f1538569a7a6966dc87df18cd8b0d46607eda9248f236c8477b00f520",
    "zebra_bearings/raw/observation066-17.parquet":
        "a174926f10cee3cb954c06bc35cbb4db906d4bd5fa7daf1544c38d6186d3d51e",
    "zebra_bearings/raw/observation066-2.parquet":
        "36f9e13fbb735450ba251a43f86ffc44774b64e8441d8adb26d9b6f1ca558036",
    "zebra_bearings/raw/observation066-3.parquet":
        "8aa939b637b609a86d5986f6a69504db6276c0b65ca9a95c3694d5b9ddbecd98",
    "zebra_bearings/raw/observation066-4.parquet":
        "760abcb4b7085ab5bb166ce779bea1f07d79487dbc1a29080452c7efa7425e55",
    "zebra_bearings/raw/observation066-5.parquet":
        "75b59ce1753435d3314a0a96991d8a33a048a9f41647584d31face681dcf3701",
    "zebra_bearings/raw/observation066-6.parquet":
        "70c6ce0d0bfaef9e533bf944ce831ed2309ed17bb918776893be231b6e2398a5",
    "zebra_bearings/raw/observation066-7.parquet":
        "4210285c3f5c8e1f79f28dbf48cfc2411a7bc74218b5e24495d650f69719620e",
    "zebra_bearings/raw/observation066-8.parquet":
        "a1c4fc1509479d0d922739287bb88c929c6efe619d5d177f4bfbb8e2435cb569",
    "zebra_bearings/raw/observation066-9.parquet":
        "4f6ad57b4ddae699e1a4a85309ec0c958b4b9b15a95779fcf397ac7bfb18bb8c",
    "zebra_bearings/raw/observation074-0.parquet":
        "18be447529f7472d781139e90039be521e578758504ff5baa1fb0f8260116d7a",
    "zebra_bearings/raw/observation074-1.parquet":
        "130672310e5e6539f851f7e0d117e7ec8b3bdc75dd737ab60c85bae0496b1e5d",
    "zebra_bearings/raw/observation074-10.parquet":
        "02cf431cd42e2c2076d465384fcc6f57da6ce14ebb2605f41a8a7a9232ec7bd3",
    "zebra_bearings/raw/observation074-11.parquet":
        "a72bb63b886c56ed9d8e3a1b3505835f5e697596f97c531c5c6ef7b541af61dc",
    "zebra_bearings/raw/observation074-2.parquet":
        "504e6051a81c9dade9cdbb90807f2df699b8099bd9cbda3499ea19891f091f78",
    "zebra_bearings/raw/observation074-3.parquet":
        "fbae65aac246f47c89335c7f6f1c3a232c0eeb723c9c019902d3c9d457a59320",
    "zebra_bearings/raw/observation074-4.parquet":
        "01550675f10b783f390d5cc36d6f50a650d6f914438c01960431422c8150240f",
    "zebra_bearings/raw/observation074-5.parquet":
        "eaf84579487f604a1cf795686e7d84ae4d7a5c8797d0c10e3a44afdd7d65c678",
    "zebra_bearings/raw/observation074-6.parquet":
        "81e92045d81e30bb8b378252f5be1f177fcb40d9462396c803d39803bc419701",
    "zebra_bearings/raw/observation074-7.parquet":
        "49cc0829a74c96f0b329679763084b3f005dfe5055d3aa0b5b585589141eb587",
    "zebra_bearings/raw/observation074-8.parquet":
        "57967ed68335062caf854e9d83702a78a018944a12cf9da45341fb1a3fa27e4b",
    "zebra_bearings/raw/observation074-9.parquet":
        "6ab1f7d8b255b07a876c80435a820f71982eabcac2433cec1333d11df2f37509",
    "zebra_bearings/raw/observation083-0.parquet":
        "fce19830ca10b33e9fa742c6739f7422117856b10348bfeb31edd24dec0ca0e3",
    "zebra_bearings/raw/observation083-1.parquet":
        "07b8e2c4e590dd1fc219e9667f93b623d900a21165e7f490fe3f1c760fb88b69",
    "zebra_bearings/raw/observation083-2.parquet":
        "eb91214920b76f2143144d87ee6171f69663e29cfc6188a0291784b7ce68286e",
    "zebra_bearings/raw/observation083-3.parquet":
        "7f21a04773929f8a5d3bc720a6699f3b585401e9af318249e60c487070752a88",
    "zebra_bearings/raw/observation083-4.parquet":
        "688e26e30ecc6c6364db8aa1ed5e2c7ce227c909690e583c809006690272d701",
    "zebra_bearings/raw/observation083-5.parquet":
        "498074c61d986e2509cb62bd0940fa7568d616887ebffd87ed317023298babda",
    "zebra_bearings/raw/observation083-6.parquet":
        "c42e0c728e68df940aa45388949a055e98289d9a087f9c2fba7f0eb94a4a2dba",
    "zebra_bearings/raw/observation083-66.parquet":
        "b7eaea1ebd29a1777b87400f74837ecf3566dbbf77259ed594f857662ef0c5e0",
    "zebra_bearings/raw/observation083-7.parquet":
        "db73606505ea1e5dc558bd06014622d2ecb4ea2dfbb72131dc46887023324aef",
    "zebra_bearings/raw/observation083-8.parquet":
        "f9d1ef99e930b49b993151582820359065ccf3dd404d6e3efc7da12df4ae7b32",
    "zebra_bearings/raw/observation083-9.parquet":
        "b0f60957e2e9cec0032728155fc73d87339fd991de3615927c5a449cf55608c7",
    "zebra_bearings/raw/observation088-0.parquet":
        "852ccd30371ae568e5f25d9688b946c912ed35e62d0f1b3058c3b16d223e017e",
    "zebra_bearings/raw/observation088-1.parquet":
        "7dbcafada56e5a115f7faaed3fc7bac4df4571fb6f4ee0475b46168858f7b7cf",
    "zebra_bearings/raw/observation088-10.parquet":
        "a38fa10ae36f52087cc633e5d448fd925e4958a7c5610e8cfdcb93758d15952b",
    "zebra_bearings/raw/observation088-11.parquet":
        "5d4a20700eb3bff4a79ca54133cd2d2fd26532e16b64b074d6dfd06997a8d9a4",
    "zebra_bearings/raw/observation088-12.parquet":
        "8fdbff49f1abf9ee6219795d2ef30303a8cb718a40a7d1c317ca7558c8e49899",
    "zebra_bearings/raw/observation088-13.parquet":
        "f0e3cb808f6c7921cd95dcbfd4fd655896a06dfe56783e081c6e2ace3a3f53eb",
    "zebra_bearings/raw/observation088-14.parquet":
        "6405d60e6037c2c66460586df41be54a563e30c3a5ceb240f2894fa1ac74a55c",
    "zebra_bearings/raw/observation088-15.parquet":
        "25bbadfd189c77e8dc0b1b8ef8b468a115eb3f9e86171858651a8b6f52860ca4",
    "zebra_bearings/raw/observation088-16.parquet":
        "5e54e45feace1d3b090605136a8c1782b0a520a1b4cf44e140db78daf2059538",
    "zebra_bearings/raw/observation088-17.parquet":
        "8543418cd2ca19e11aa1080b0f123f2620623c02190741230dde35cc8fc798b2",
    "zebra_bearings/raw/observation088-2.parquet":
        "c4206d9b977aeb761d9c99dbf193cd6691ff46ec23f56ffb4b11a83060a19271",
    "zebra_bearings/raw/observation088-3.parquet":
        "f1c22717c6168f11d925d2bb7a012b79ad02bdb3bf70fa78ef5f8e6bf42ba631",
    "zebra_bearings/raw/observation088-4.parquet":
        "989d098018db81079c3f4680416ea63a77cd0e471ca6ef072db64793dfba7af8",
    "zebra_bearings/raw/observation088-5.parquet":
        "cf7c327ac064f8c331fa7002ada51ecdcebfaafb83a75fe5b1f43e0bb09cebe6",
    "zebra_bearings/raw/observation088-6.parquet":
        "58b07d05619eee249371d255aba6016057dd78afd66d85302c5587b92ba78f7b",
    "zebra_bearings/raw/observation088-7.parquet":
        "f22b91eb524142b6b2d54c8d84b2b713f4edb19ce46db282957429444198eefa",
    "zebra_bearings/raw/observation088-8.parquet":
        "6a0175fd6e7151830c888eeb38cbf9414df728be4368dcb6c09f36771136fbd2",
    "zebra_bearings/raw/observation088-9.parquet":
        "9458cac455479de27905d650b7da76e0383c6dcce11e518d30358e890006c006",
    "zebra_bearings/scare_frames.csv":
        "b6e21ba718753f3d51ad4e37200777d2f5688ba76f606a192b1122554383aa4a",
    "zebra_bearings/spp_ids.csv":
        "71fbd52282dba11827b54b5d89e283d5c74a9b5820c703658a7762abf80469df",
}


def data_files_read(root):
    """The per-track files ``build_step_table`` reads (from spp_ids.csv)."""
    from zebra_group_escape import data as preprocess

    files = ["zebra_bearings/scare_frames.csv", "zebra_bearings/spp_ids.csv"]
    for obs in preprocess.FLIGHTS:
        for track in preprocess.grevys_individuals(obs, Path(root)):
            n = track.rsplit("-", 1)[1]
            files += [f"zebra_bearings/postures/{obs}-{n}.parquet",
                      f"zebra_bearings/raw/{track}.parquet"]
    return sorted(files)


def rasterize(pdf, png):
    """150 dpi PNG of a one-page PDF (poppler)."""
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(["pdftoppm", "-png", "-r", str(PNG_DPI), "-singlefile",
                        str(pdf), str(Path(tmp) / "page")], check=True)
        shutil.move(str(Path(tmp) / "page.png"), str(png))


# ---------------------------------------------------------------------------
# Zebras
# ---------------------------------------------------------------------------
def render_figures(data_root, fit_dir, out_dir, only):
    from zebra_group_escape import consensus_results, data as preprocess
    from zebra_group_escape import plots, ppc, ppc_plots, result_plots

    df = preprocess.with_previous_heading(preprocess.build_step_table(data_root=Path(data_root)))
    fit_file = next(iter(FIT_INPUTS))
    best = consensus.read_fit(consensus.FULL, fit_dir)
    gate = consensus.gate(best)
    if gate["divergences"] or gate["flagged"]:
        raise SystemExit(f"{consensus.FULL}: {gate['divergences']} divergences, "
                         f"{gate['flagged']} estimates fail the notebook gate")
    plots.set_style()
    results = {}
    with tempfile.TemporaryDirectory() as tmp:
        def draw(name, module, call):
            if name not in only:
                return
            pdf = Path(tmp) / f"{Path(name).stem}.pdf"
            with redirect_save(module, pdf):
                fig = call()
            plt.close(fig)
            results[name] = {"pdf_fonts": check_pdf_fonts(pdf)}
            rasterize(pdf, Path(out_dir) / name)

        def draw_ppc():
            pop, ind = ppc.ppc_stats(best, df)
            dir_pop, dir_ind = ppc.ppc_direction_stats(best, df)
            dir_neighbor, _ = ppc.ppc_direction_stats(best, df, by="neighbor_direction")
            thirds = ppc.ppc_individual_alignment(best, df)
            return plots.plot_ppc(pop, ind, thirds, dir_pop, dir_ind, dir_neighbor)

        draw("zebra_ppc.png", ppc_plots, draw_ppc)
        draw("zebra_concentrations.png", result_plots, lambda: plots.plot_kappas(
            consensus_results.concentration_effect(best, df),
            consensus_results.individual_concentrations(best, df)))
        draw("zebra_density_curves.png", result_plots, lambda: plots.plot_density_curves_supplement(
            *(consensus_results.density_curves(best, df, name, min_speed=SUPP_MIN_SPEED)
              for name in ("alignment", "speed", "distance"))))
        draw("zebra_joint_density.png", plots, lambda: joint_maps(best, df)[0])
    return {"figures": results, "model": consensus.FULL, "fit": Path(fit_file).stem,
            "n_steps": int(len(df)),
            "gate": {k: (float(v) if isinstance(v, float) else int(v)) for k, v in gate.items()}}


SUPP_SOURCES = ("notebooks/zebra_group_escape/figures.py",
                "notebooks/zebra_group_escape/before_after.py",
                "notebooks/zebra_group_escape/plots.py",
                "notebooks/zebra_group_escape/plot_common.py",
                "notebooks/zebra_group_escape/map_plots.py",
                "notebooks/zebra_group_escape/design_plots.py",
                "notebooks/zebra_group_escape/ppc_plots.py",
                "notebooks/zebra_group_escape/result_plots.py",
                "notebooks/zebra_group_escape/consensus.py",
                "notebooks/zebra_group_escape/consensus_results.py",
                "notebooks/zebra_group_escape/joint_density.py",
                "notebooks/zebra_group_escape/ppc.py",
                "notebooks/zebra_group_escape/data.py",
                "unwrap/loo.py", "unwrap/integrals/adaptive/__init__.py",
                "unwrap/integrals/vonmises.py", "unwrap/posterior.py",
                "unwrap/circular.py", "unwrap/intervals.py",
                "unwrap/vonmises.py", "unwrap/predictive.py", "unwrap/plots/__init__.py",
                "unwrap/pinned.py", "unwrap/plots/export.py")


def main_supplements(argv=None):
    parser = argparse.ArgumentParser(description=SUPPLEMENTS_DOC.split("\n\n")[0])
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--data-root", type=Path, required=True,
                        help=f"unwrap-data checkout at {SUPP_DATA_REVISION}")
    parser.add_argument("--zebra-fit-dir", type=Path,
                        help=f"directory with {next(iter(FIT_INPUTS))} (default: the pinned fits of consensus.fetch_fits)")
    parser.add_argument("--font-dir", type=Path, required=True,
                        help="directory with arial.ttf, arialbd.ttf, ariali.ttf, arialbi.ttf")
    parser.add_argument("--only", nargs="+", choices=SUPP_FIGURES, default=list(SUPP_FIGURES),
                        help="render only these figures")
    args = parser.parse_args(argv)
    only = [f for f in SUPP_FIGURES if f in args.only]
    fit_dir = args.zebra_fit_dir or consensus.fetch_fits() / "fit_cache"

    # Every pinned input is checked before any work.
    fonts = register_pinned_fonts(args.font_dir, FONT_INPUTS)
    inputs = {"fonts": fonts["files_sha256"]}
    individual = [f for f in only if f.startswith("zebra")]
    if individual:
        inputs.setdefault("data_root", {}).update(
            check_files(args.data_root, DATA_INPUTS, "zebra data inputs"))
        # The pinned species list decides which track files are read: all pinned.
        unpinned = sorted(set(data_files_read(args.data_root)) - set(DATA_INPUTS))
        if unpinned:
            raise SystemExit(f"zebra step table reads unpinned files: {unpinned}")
        inputs["zebra_fit_dir"] = check_files(fit_dir, FIT_INPUTS, "zebra fits")
    inputs["data_root"] = dict(sorted(inputs.get("data_root", {}).items()))

    out_dir = args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    record = {"script": "notebooks/zebra_group_escape/figures.py supplements",
              "data_repository": "jgraving/unwrap-data",
              "data_revision": SUPP_DATA_REVISION, "code_revision": {
                  "commit": pinned.code_revision(ROOT),
                  "sources_differ_from_commit": pinned.code_changed(ROOT, *SUPP_SOURCES)},
              "figures": only, "inputs_sha256": inputs, "fonts": fonts,
              "rasterization": {"tool": "pdftoppm", "dpi": PNG_DPI},
              "seeds": {}, "details": {}}
    timings = {}
    if individual:
        t = time.perf_counter()
        info = render_figures(args.data_root, fit_dir, out_dir, individual)
        timings["zebra"] = time.perf_counter() - t
        record["seeds"]["zebra"] = SUPP_SEEDS
        for name, fig_info in info.pop("figures").items():
            record["details"][name] = {**info, **fig_info}
    record["outputs_sha256"] = {f: sha256(out_dir / f) for f in only}
    record["source_sha256"] = {rel: sha256(ROOT / rel) for rel in SUPP_SOURCES}
    record["python"] = platform.python_version()
    record["packages"] = {name: importlib.metadata.version(name) for name in (
        "numpy", "scipy", "pandas", "matplotlib", "arviz", "xarray", "bambi", "pymc",
        "pytensor", "seaborn")}
    record["pdftoppm"] = subprocess.run(["pdftoppm", "-v"], capture_output=True,
                                        text=True).stderr.splitlines()[0]
    (out_dir / f"{SUPP_STEM}.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    for name, seconds in timings.items():
        print(f"{name}: {seconds:.1f} s")
    for f in only:
        print(f"wrote {out_dir / f}")
    return 0


SUBCOMMANDS = ("composite", "supplements")


def main(argv=None):
    """``figures.py [composite|supplements] ...``; without a subcommand the
    composite is drawn (the former ``zebra_publication_figure.py``)."""
    argv = list(sys.argv[1:] if argv is None else argv)
    command = argv.pop(0) if argv and argv[0] in SUBCOMMANDS else "composite"
    return (main_supplements if command == "supplements" else main_composite)(argv)


# --- Standalone panels the notebook draws ---------------------------------


def plot_dag_panel(save_path="figures/zebra/zebra_dag.pdf"):
    """Panel d on its own, at its size in the main figure: the causal diagram
    (``plots.draw_dag``). Saved to ``save_path`` (None: not saved). Returns the figure.
    """
    from zebra_group_escape import plots

    x0, y0, x1, y1 = G_DAG_RECT
    w, h, m = x1 - x0, y1 - y0, 14.0
    fig = plt.figure(figsize=((w + 2 * m) / 72, (h + 2 * m) / 72))
    ax = fig.add_axes([m / (w + 2 * m), m / (h + 2 * m),
                       w / (w + 2 * m), h / (h + 2 * m)])
    plots.draw_dag(ax, fontsize=FS["degree"] * 0.85)
    plots._save(fig, save_path is not None, save_path)
    return fig


def density_sweeps(idata, df, save_path="figures/zebra/zebra_density_sweeps.pdf"):
    """Panels h-j on their own, from the full model (``consensus.FULL``).

    Saved to ``save_path`` (None: not saved). Returns the figure.
    """
    from zebra_group_escape import consensus_results, plots

    names = ("speed", "distance", "alignment")
    fig = plot_density_sweeps(
        df, {n: consensus_results.density_curves(idata, df, n, min_speed=G_MIN_SPEED, each_individual=False)
             for n in names},
        {n: consensus_results.relative_densities(idata, df, n, min_speed=G_MIN_SPEED, range_q=G_ALIGN_RANGE_Q)
         for n in names})
    plots._save(fig, save_path is not None, save_path)
    return fig


def joint_maps(idata, df, save_path="figures/zebra/zebra_joint_density.pdf"):
    """The supplement on pairs of predictors, from the full model (``consensus.FULL``).

    The predictive density at the neighbor direction over each pair of
    predictors in :data:`G_JOINT_PAIRS` (``consensus_results.joint_density``),
    drawn by :func:`plot_joint_maps`. Saved to ``save_path`` (None: not
    saved). Returns ``(fig, joint)``, with ``joint`` the grids by pair.
    """
    from zebra_group_escape import consensus_results, plots

    joint = {(x, y): consensus_results.joint_density(idata, df, x, y) for x, y in G_JOINT_PAIRS}
    fig = plot_joint_maps(df, joint)
    plots._save(fig, save_path is not None, save_path)
    return fig, joint


if __name__ == "__main__":
    raise SystemExit(main())
