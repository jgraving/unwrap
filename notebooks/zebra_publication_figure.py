"""Reproduce the zebra escape publication figure from the saved fit.

This rebuilds the circstats paper's zebra composite figure (900 x 1080
points, committed as ``assets/reference.pdf``) from stored data only: the
aerial mosaic, the posture trajectories, the per-frame bearings and the
cached hierarchical von Mises fit, all pinned to a ``jgraving/unwrap-data``
revision with SHA-256 checksums. Nothing is sampled, refit, or downloaded
outside that revision.

Layout: the published composite's own page-point geometry (measured from
the reference PDF; see ``ZEBRA_FIGURE.md`` for the measurement notes, the
inset anchor frames, the asset provenance, and the fitted-number
baseline):

* a  the escape map (mosaic, trajectories, distance-placed orientation
     arrows) with the two circular callout insets and their body-heading
     arrows, drawn by the ``draw_escape_map`` stack from ``zebra_plots``
     (zebra map PR #154);
* b  the species photograph (provided raster asset);
* c  the equally weighted mean direction of the focal group (polar KDE);
* d  group-level alignment (resultant length of the 18 fitted individual
     mean directions);
* e  the 18 individual mean directions (per-track polar KDEs plus the
     observed circular-mean headings);
* f  individual-level concentration (paired means with 90% HDIs).

c-f are evaluated by :mod:`zebra_posthoc.summary_stats` from the cached
posterior; the pre/post markers and labels follow the house convention
(orange square = before the approach, purple circle = after).

Exports: SVG (fonts outlined), PDF (the original JPEG sources restored to
their image objects), a PNG preview rendered from the PDF, self-contained
HTML with the caption, and a provenance JSON recording fonts, package
versions, input hashes and the numerical summaries.

Run from the repository root; see ``ZEBRA_FIGURE.md`` for provenance.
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
import re
import subprocess
import urllib.request
import xml.etree.ElementTree as ET

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import (ArrowStyle, Circle, ConnectionPatch, FancyArrowPatch,
                                FancyBboxPatch, Rectangle)
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ASSETS = Path(__file__).parent / "assets" / "zebra_publication"

#: jgraving/unwrap-data revision carrying the map data (PR #11) and the
#: zebra fit cache. The zebra fit blobs in this revision are byte-identical
#: to those of revision 31eb4bdb4a0fe9a0c0bd20df7f101dbd884a8dcc (the
#: beetle/locust figures' data pin).
DATA_REVISION = "86c41b5f43eb61191405b9bc85baf730a492a06f"
#: The group style's panel a callout frames (``zebra_panel_a/``: two single
#: drone video frames, cropped, and their map extents) were added later, in
#: this unwrap-data commit (jgraving/unwrap-data#27).
PANEL_A_REVISION = "c8447a0d75b519ee0c0ce7ee15c3d52ee095b5aa"
#: ``zebra_bearings/scare_frames.csv`` and ``spp_ids.csv`` (read by
#: ``zebra_preprocess.load_scare_frames``) are not in :data:`DATA_REVISION`
#: either; they are fetched from :data:`PANEL_A_REVISION`, where they are
#: identical to unwrap-data ``main``.
LATER_REVISION_FILES = ("zebra_bearings/scare_frames.csv",
                        "zebra_bearings/spp_ids.csv")

INPUT_HASHES = {
    'zebra_panel_a/088-5_f13100.jpg': '1c03f2760342f3cb9568d3a805094869e301346de444a4fb3cd0c14ad0af0c0e',
    'zebra_panel_a/088-5_f76470.jpg': '0dbeb2096f30d21a0113e4941a60a86f827914aaddabf046e232cdef9895343e',
    'zebra_panel_a/extents.json': '75ddc4f625675eeeff2e011b24e7f9c96915ba5667787a2cf33380fc641bac41',
    'fit_cache/zebra_escape_fit.meta.json': '324d49f261c5deebdcbe0c6dfb3607a4bc34a68183dbf8856929b8390652e23a',
    'fit_cache/zebra_escape_fit.nc': '0c01dd8463651a817f90776e1089928e84b05a594bf1f86ad7e08bbdfe7ec71b',
    'zebra_bearings/mosaic/manifest.json': 'b705d1ea3df720ca212f510da9d00333b13c125c0831a5e74c9295d7e94e0bb3',
    'zebra_bearings/mosaic/tile_000.png': 'bebd6a8ce262377a130c90dc4f853e0109275ee6e07fea4ffdadc3ce3ef09bb8',
    'zebra_bearings/mosaic/tile_001.png': 'd49774d1977608374b97ee123573705155c8963e4a1dc338937d1046ba55705e',
    'zebra_bearings/mosaic/tile_002.png': '1798bae732618d9b8d3ef856ad3148cae88581d674914ae9b6a4dd1a33cfc0a2',
    'zebra_bearings/mosaic/tile_003.png': 'eb4729f4dbc851fd592a2e42e24f2112b307d0f23cde738794a21097dc3a3327',
    'zebra_bearings/mosaic/tile_004.png': '8d30110bad0939dc1938052477f632bcd78ccd94a23a7f79640f37f3e39a0c45',
    'zebra_bearings/mosaic/tile_005.png': 'ae3f1fc72c0e0019c5dc424f583386b86f7d9e48d97eae71b58ce8e9959100dc',
    'zebra_bearings/mosaic/tile_006.png': 'c471cc957edc439ba17a3288007e7bf10bcb4f91c92f6d6915b5e4fb03ccb507',
    'zebra_bearings/mosaic/tile_007.png': '9099290a363c3c379fb95a5a39b75302bf19a5a0b9bdb65a3f7c95c56f79ceeb',
    'zebra_bearings/postures/observation088-0.parquet': '2c57928ab2d74c8b044ffcf3098488cd2a05e3188878c18175b9e79b7b28881d',
    'zebra_bearings/postures/observation088-1.parquet': 'c118f5f35d7a71800c4bfc0bc29d86561e9f45c27b7f40ffc9fce10fc004af49',
    'zebra_bearings/postures/observation088-10.parquet': '2a28a61d208e83a5d37081763510d9bffe660d437c6e29fa9d162dbaded46cd8',
    'zebra_bearings/postures/observation088-11.parquet': 'd1a11113260e2302fcb35f549dfd2462d16c989d67478601f167bb28ff9b9ba3',
    'zebra_bearings/postures/observation088-12.parquet': 'e49500ef46b085de061d2a59e3e79502866de6bf9b80f67bec6dcc473b9bafc5',
    'zebra_bearings/postures/observation088-13.parquet': '6c9d9560e76ddfab2dd2bb7a2b18b9dee37c7157323a260a1c79e1b62af11b04',
    'zebra_bearings/postures/observation088-14.parquet': '8a3b8a7f02f6284f9621c892e99292ede5a167da39b984ee6b6d0fc255e32a58',
    'zebra_bearings/postures/observation088-15.parquet': '2bd1946e4e535d0f1c4e534a8c7be3d6b38c1359d97e3a4ac5011bb9757113a0',
    'zebra_bearings/postures/observation088-16.parquet': '1f4827307b4ba14733ac5eba7af424d426e62a06f4b1a8c8ad7a87d56e30760b',
    'zebra_bearings/postures/observation088-17.parquet': '774c47eb96726d0b57190c362476e69b745a4642e987be9a28e9388a2ca8d484',
    'zebra_bearings/postures/observation088-2.parquet': 'ef0a78d89288abcfccbf1073ea72f766556adcbb30f9d657d21e7a9b1f48f5a3',
    'zebra_bearings/postures/observation088-3.parquet': 'da6abd0a0b6c69e473901509e185b48fb44bb38df5b2b4a89588902a19cb2591',
    'zebra_bearings/postures/observation088-4.parquet': 'b4b1533242ab8c6ade1a6e649910799106e5ae693f6323e9d38cf593645f7c0e',
    'zebra_bearings/postures/observation088-5.parquet': '3655f9116b01d83262f7f29cdd83e112c0a104d5409a4ea44d9b08745e26487f',
    'zebra_bearings/postures/observation088-6.parquet': '6f7d6653b6bd5824c9eee19db77e98c2c0e706f1937ea9503b838f02da851aac',
    'zebra_bearings/postures/observation088-7.parquet': 'e213126655a389e9910ad9c7c5878dedff961cafeeb82477f562d237f2a075fe',
    'zebra_bearings/postures/observation088-8.parquet': '098bb98ad180678c00b23f9643831c96a5e42985e8ec848663cccf79bfc693f9',
    'zebra_bearings/postures/observation088-9.parquet': '8b3d2588ab80e2139fd47ef78f419428f35e9bbe20cd348fd36ee85abc36739b',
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
    'zebra_bearings/zebra_bearings_blocks.parquet': '51beb1e2b92fd2d71e4620d7c4e2cbdf2c1b62ec5ecafbac86b8e205847a7e6d',
    'zebra_bearings/scare_frames.csv': 'b6e21ba718753f3d51ad4e37200777d2f5688ba76f606a192b1122554383aa4a',
    'zebra_bearings/spp_ids.csv': '71fbd52282dba11827b54b5d89e283d5c74a9b5820c703658a7762abf80469df',
}

# ---------------------------------------------------------------------------
# Published map window (map section of notebooks/zebra_escape.ipynb)
# ---------------------------------------------------------------------------
OBS = "observation088"
FOCAL_TRACK = f"{OBS}-5"
FPS = 30.0
FRAME_MAX = 90698                 # last usable tracking frame
PANEL_XLIM = (267525.0, 267680.0)    # UTM 37N meters
PANEL_YLIM = (37300.0, 37770.0)
MOSAIC_YLIM = (37290.0, 37770.0)     # mosaic read window (10 m clip below)
MOSAIC_MAX_SIDE_PX = 2600       # downsampled mosaic side (house value)
#: The published composite embeds the mosaic as a 640 x 1940 px raster.
# Limit the input raster before clipping it to the displayed map window.
MOSAIC_EMBED_SIDE = 1940         # long side of the embedded mosaic, px
FOCAL_LW = 2.5                 # focal trajectory width (measured on the paper)
#: Trajectory vertex spacing (meters) for the composite's map panel:
# one meter is 2.26 points at the panel's 0.443 m/pt, so the
# distance-decimated polylines stay subpixel-faithful at panel
# scale. The 18 tracks cover ~48.4 km of travel; at this spacing the
# vector export keeps ~48k line segments, the size at which the SVG
# backend (one element per collection segment) stays in the house
# artwork range. The published composite flattens its own
# trajectories into a ~640-px-wide raster with no finer detail.
MAP_VERTEX_SPACING_M = 1.0

# ---------------------------------------------------------------------------
# Layout of the published composite, in page points, origin top-left
# (measured from the reference PDF; see ZEBRA_FIGURE.md).
# ---------------------------------------------------------------------------
PAGE_W, PAGE_H = 900.0, 1080.0
MAP_RECT = (15.9, 12.3, 365.8, 1073.0)
MAP_FRAME_RECT = (13.7, 10.1, 367.9, 1075.2)
PHOTO_RECT = (393.4, 12.3, 877.9, 335.3)
GRID_BACKING_RECT = (376.0, 370.7, 872.2, 1074.4)

POLAR_C = (503.6, 544.45)     # panel c polar axis centre
POLAR_E = (503.6, 902.3)      # panel e polar axis centre
POLAR_R_EDGE_PT = 82.7        # axis edge (r = 2.5 in KDE units)
POLAR_RMAX = 2.5
POLAR_RTICKS = (1.0, 2.0)     # grid circles at KDE density 0 and 1
POLAR_GRID_COLOR = "0.51"
POLAR_GRID_LW = 1.375
R_DOT = 2.25                  # radius carrying the mean-direction dots

BAR_D = (702.0, 439.2, 867.4, 649.7)
BAR_F = (702.0, 797.1, 867.4, 1007.6)

# degree labels: (text, centre x, centre y) measured from the PDF
DEGREE_LABELS_C = [
    ("0°", 503.6, 436.8), ("45°", 579.8, 466.8),
    ("90°", 611.3, 542.9), ("135°", 579.8, 619.1),
    ("180°", 503.6, 650.6), ("225°", 427.5, 619.1),
    ("270°", 395.9, 542.9), ("315°", 427.5, 466.8)]
DEGREE_LABELS_E = [(t, x, y + (POLAR_E[1] - POLAR_C[1]))
                   for t, x, y in DEGREE_LABELS_C]
COMPASS_LABELS = [("N", 0, -96), ("E", 96, 0),
                  ("S", 0, 96), ("W", -96, 0)]
RADIAL_LABEL_C = [("0", 520.5, 505.8), ("1.0", 539.4, 475.2)]
RADIAL_LABEL_E = [(t, x, y + (POLAR_E[1] - POLAR_C[1]))
                  for t, x, y in RADIAL_LABEL_C]

# titles: (text, centre x, centre y), 17.5 pt regular, centred
TITLES = [
    ("Group-level\nmean direction", 503.6, 388.4),
    ("Group-level alignment", 784.7, 383.1),
    ("Individual-level\nmean direction", 503.5, 746.3),
    ("Individual-level\nconcentration", 784.7, 744.3)]

# panel letters: (char, left x, centre y, color), 32 pt bold
LETTERS = [
    ("a", 31.8, 38.0, "white"),
    ("b", 408.8, 38.0, "white"),
    ("c", 390.6, 380.2, "black"),
    ("d", 649.1, 380.2, "black"),
    ("e", 390.6, 743.2, "black"),
    ("f", 653.6, 743.2, "black")]

GRID_COLOR = "black"
TICK_LW = 1.5

# Page coordinates (pt, y down). The full photographs extend beyond
# their circular masks. Rotations and arrow endpoints are from the artwork.
INSET_PRE = dict(center=(115.04, 331.45), r=65.25, side=208.7775, rotation=-90,
                 arrow=((81.36, 316.29), (129.57, 342.03)), anchor_frame=17623,
                 asset="drone_inset_pre.jpg")
INSET_POST = dict(center=(115.04, 743.02), r=67.16, side=214.9035, rotation=-45,
                  arrow=((149.63, 713.68), (108.58, 750.25)), anchor_frame=80780,
                  asset="drone_inset_post.jpg")
RING_LW = 5.0
CONE_LW = 3.0
ANCHOR_WINDOW_FRAMES = 15       # +/- 0.5 s at 30 fps
#: Group style: the callouts show real drone frames of the focal zebra
#: (``FOCAL_TRACK``) with every tracked zebra's posture drawn on top. The
#: two crops are north-up, 16 m square, georeferenced in the posture
#: coordinates (``zebra_panel_a/extents.json`` in unwrap-data); frame 13100
#: is a fast walk 33 min before the approach, frame 76470 the group walking,
#: packed (6 within 3.5 m), 2.1 min after it. (The published callout frame
#: 17623 has the zebra under a tree.)
G_INSET_FRAMES = {"pre": 13100, "post": 76470}
G_INSET_DIR = "zebra_panel_a"
#: Diameter of the ground shown in each circle, in focal-zebra trunk lengths
#: (the midpoint of its shoulders to the midpoint of its hips, kp4/kp5 to
#: kp6/kp7), so the focal zebra's body is drawn the same length in both
#: callouts; centred on the focal zebra (the middle of its keypoints'
#: bounding box, snout to tail tip). The trunk is 1.020 m in frame 13100 and
#: 1.041 m in frame 76470, so the views are 5.44 m and 5.55 m across (5.33,
#: the average of the earlier fixed 5 m and 6 m views in trunk lengths).
G_INSET_VIEW_BODIES = 5.33
#: Group-style callout circles: larger than the published ones so the
#: postures read (page pt; the post circle is nudged up off the track).
G_INSETS = {"pre": dict(center=(115.04, 331.45), r=92.0),
            "post": dict(center=(115.04, 735.0), r=92.0)}
#: Earlier and later poses drawn fading behind and ahead of each callout
#: zebra: twelve poses each way, every 4 frames (30 fps; 1.6 s either side)
#: around 13100 (a fast walk) and 76470 (the group walking, packed, after the
#: approach), the nearest nearly solid and the farthest nearly clear. Earlier
#: poses are drawn only where they lie behind the current tail base, later
#: ones only ahead of the current snout, so neither covers the current body.
#: Later poses past the end of a track are left out. Before the approach the
#: neighbours barely move, so only the focal trail is drawn.
G_GHOST_STEP = {"pre": 4, "post": 4}
G_GHOST_N = 12
G_GHOST_NEIGHBORS = {"pre": False, "post": True}
#: Zebra skeleton (DeepPoseKit-Data datasets/zebra/skeleton.csv), as
#: pairs of posture keypoints: kp1 snout, kp2 head, kp3 neck, kp4/kp5
#: shoulders, kp6/kp7 hips, kp8 tail base, kp9 tail tip (kp0 is the centroid).
G_SKELETON = ((1, 2), (2, 3), (3, 4), (3, 5), (8, 6), (8, 7), (8, 9))
#: A neighbour's earlier (or later) poses are drawn only if its centroid
#: (kp0) moves at least this far (m) from its current position over that
#: trail, so standing animals stay uncluttered. The focal trail is always
#: drawn.
G_GHOST_MIN_MOVE = 1.0

# Map legend centre x=103.35 pt in the 349.9-pt map panel.
MAP_LEGEND_ANCHOR = (0.25, 0.5)
#: Group style: on the open ground left of the track, between the callouts.
G_MAP_LEGEND_ANCHOR = (0.22, 0.51)
# The reference scales the original map's point-based arrow styling by
# 1.519. The heading arrows' nominal length is still 12 UTM meters.
MAP_ARROW_SCALE = 1.5188
#: Map styling of the "group" style (lighter than the published artwork).
G_MAP = dict(arrows_every_m=8.0, arrow_scale=1.4, arrow_edge=0.9,
             other_alpha=0.75, other_lw=0.6, focal_lw=1.8,
             ring_lw=3.2, cone_lw=2.0, halo_lw=0.0,
             saturation=0.55, brightness=0.72)

# scale bar and north arrow, measured
SCALE_RECTS = ((296.5, 1014.2, 22.5, 8.7), (319.0, 1014.2, 22.6, 8.7))
SCALE_RECT_COLORS = ("white", "black")
SCALE_LABEL = (319.05, 1039.35)
NORTH_X = 319.05
NORTH_Y = 911.4                 # "N" text centre
NORTH_TIP_Y = 930.48
NORTH_BASE_Y = 988.19
NORTH_HEAD_LEN = 21.27
NORTH_HEAD_WIDTH = 18.23
NORTH_TAIL_WIDTH = 3.80

# bottom Pre/Post legend (box, lines, markers, texts), measured
LEGEND_BOX = (542.8, 1042.6, 731.1, 1072.6)
LEGEND_EDGE = (0.8, 0.8, 0.8)
LEGEND_PRE_LINE = (549.8, 1056.0, 584.8, 1056.0)
LEGEND_POST_LINE = (643.6, 1056.0, 678.6, 1056.0)
LEGEND_PRE_MARK = (562.9, 1051.6, 8.8, 8.8)      # square (x, y, w, h)
LEGEND_POST_MARK = (656.7, 1051.6, 8.7, 8.7)     # circle (x, y, d, d)
LEGEND_TEXTS = [("Pre", 608.95, 1056.1), ("Post", 706.6, 1056.1)]

# typography, measured from the PDF
FS = dict(letter=32.0, title=17.5, degree=17.5, radial=15.0,
          tick=17.5, axis=17.5, bottom_legend=17.5, scale=15.2,
          north=18.2, map_legend=15.2)
COMPANION_FS = dict(letter=22.0, title=15.0, degree=13.0,
                    tick=14.0, axis=14.0, bottom_legend=14.0, scale=13.0,
                    north=15.0, map_legend=13.0)

# marker sizes (points) and line widths, measured
MS_GROUP_PRE = 9.9          # c/d pre square side, pt
MS_GROUP_POST = 8.8         # c/d post circle: s = pi/4 d^2, d = 9.9 pt
MS_EMP_PRE = 7.6            # e pre square side, pt
MS_EMP_POST = 6.6           # e post circle, d = 7.4 pt
MS_CONC_PRE = 9.1           # f pre square side, pt
MS_CONC_POST = 8.1          # f post circle, d = 9.1 pt
LW_GROUP_LOOP = 4.0
LW_IND_LOOP = 0.8
IND_LOOP_ALPHA = 0.5        # house value; the paper's baseline ring is
#                            # the salmon blend of 36 overlapped loops
LW_HDI = 2.0
LW_PAIRED = 1.4

JITTER_SEED = 123               # per-track paired-offset seed (house value)
PREVIEW_SCALE = 2               # 1800 x 2160 px at the published page size
JITTER_SD = 0.15

#: The figure caption (fresh wording; the older manuscript caption called
#: panel c a "population mean", which the finite focal-group estimand is
#: not).
MODEL_ANGLE_NOTE = ("Panels c and e show model angles clockwise from 0° "
                    "at the top. Panel a uses geographic compass bearings.")
COMPASS_ANGLE_NOTE = "Panels a, c and e use geographic compass bearings."
CAPTION = (
    "Escape response of a focal group of 18 Grevy's zebra (*Equus grevyi*) "
    "filmed from overhead drones at the Mpala Conservancy, Kenya. "
    "(a) Georeferenced trajectories of the 18 tracked zebra on the aerial "
    "orthomosaic of the grazing site: the focal animal of this panel in "
    "black, the rest of the group in white, with the focal animal's body "
    "orientation every 5 m of straight-line travel as arrows (orange before "
    "the approach stimulus, purple after). The circular insets (orange / "
    "purple) magnify the moments indicated by each callout and show the "
    "body-heading arrow drawn at that moment. (b) A Grevy's zebra. "
    "(c) Posterior distribution of the equally weighted mean direction of "
    "the 18 focal zebras before and after the approach: the loop traces the "
    "relative density of the group-mean-direction posterior draws (radial "
    "scale 0 to 1) and the marker the posterior mean direction. "
    "(d) Group-level alignment: the resultant length of the 18 fitted "
    "individual mean directions, with the posterior mean before and after "
    "the approach. (e) Individual-level mean directions: the posterior "
    "density of each fitted individual mean direction (loops) and each "
    "animal's observed circular-mean heading (markers). " + MODEL_ANGLE_NOTE + " "
    "(f) Individual-level "
    "concentration: each animal's posterior mean resultant length with 90% "
    "HDI, before and after the approach, paired within animal across "
    "conditions. Panels c-f are evaluated from a saved hierarchical von "
    "Mises fit of the block-averaged body orientations (4 chains x 1,000 "
    "draws, zero divergent transitions); the 'group' in c-d is the finite "
    "focal group, not a population parameter."
)
COMPANION_CAPTION = CAPTION.replace(MODEL_ANGLE_NOTE, COMPASS_ANGLE_NOTE)

SCARE_FRAME_NOTE = (
    "The per-frame pre_scare flag (used for the map's pre/post arrow "
    "splitting, as in PR #154) flips at frame 53902 for all 18 "
    "observation088 tracks. scare_frames.csv lists observation088 at frame "
    "72703; the figure follows the per-frame flag and the discrepancy is "
    "recorded as published."
)


# ---------------------------------------------------------------------------
# "group" style: panels c-g from the step-level group models
# ---------------------------------------------------------------------------
#: The five cached step-level fits of zebra_escape.ipynb ("Approach only", "Self",
#: "+ neighbor speed", "+ others' motion", "+ neighbor alignment") on 5 m steps, pooled over the
#: four flights, on a log kappa link: every concentration predictor (own
#: speed, neighbor speed, neighbor distance, neighbor alignment) has an
#: approach interaction and a per-zebra slope, and focal speed also enters as
#: a quadratic (``zebra_masked5m_M0..M4``; tracking glitches masked, see
#: ``zebra_preprocess.mask_glitches``). They are read from
#: ``--group-fit-dir`` (default: ``<data-root>/fit_cache``); nothing is
#: refit. The files are checked against these hashes. They come from the
#: run of d8227af on kn-cgpu01 (seed 42, 4 x 2,000 draws, target_accept 0.95)
#: and were merged into unwrap-data in jgraving/unwrap-data#26
#: (:data:`GROUP_FIT_REVISION`). M3 ("+ neighbor speed", the same spec and
#: seed) was fitted later on kn-cgpu01 and added on the unwrap-data branch
#: :data:`GROUP_FIT_M3_BRANCH` (:data:`GROUP_FIT_M3_REVISION`), and so was
#: M4 ("Approach only": no concentration predictors but the approach) after it.
GROUP_FIT_PREFIX = "zebra_masked5m"
GROUP_FIT_REVISION = "a83c354f1c51ee74594d2f9fa40d0e6b1ec7beb3"
GROUP_FIT_M3_BRANCH = "zebra-masked5m-m3"
GROUP_FIT_M3_REVISION = "1fc058c43fc83ca9b7d50bceb52bb72ee34017bc"
GROUP_FIT_HASHES = {
    "zebra_masked5m_M0.meta.json":
        "c0e26e0f071b2fdc2f5199ceea15342a1727a6a1fddae6ab756354595253af61",
    "zebra_masked5m_M0.nc":
        "f45ccbdeb5616c875b1c984817a32e8a4f51070757192c81de30109e796f38d9",
    "zebra_masked5m_M1.meta.json":
        "e8d59a851478cdcc32e12f280ca9fa33110da8d95211d0336548f8c73ae04fd5",
    "zebra_masked5m_M1.nc":
        "ceb377124547fb8d1ab169d72c15dce2d0625bf970dfb211e225f13ae98cc4b0",
    "zebra_masked5m_M2.meta.json":
        "94b79bf977d40f4033ae130373e07f7ed80ac0703ca4dbe2e46c7567eecff092",
    "zebra_masked5m_M2.nc":
        "610f002332abb623282de141e6e020baf1905201a7f190e3e5b9731b5f073b9a",
    "zebra_masked5m_M3.meta.json":
        "f5ff73664f4d6fdb0baed9b6c4e07636657cc8c255de0127d6f0f762763b794f",
    "zebra_masked5m_M3.nc":
        "14cb9cc225b585729b96dbfb692cdf6f6b1cd86bee11b6277b5dfb771a4503e0",
    "zebra_masked5m_M4.meta.json":
        "b1acc78a883baa346c57d6bb12a2b4ec3f0a769c02fde5dadfaa8afe8826b6e9",
    "zebra_masked5m_M4.nc":
        "73cb7a976a951f30a347059b63f3016a78602b227b71bbc450f408cce60c6c08",
}
#: Flight whose compass directions panels d-g show (the mapped flight).
GROUP_DIRECTION_OBS = "observation088"
GROUP_GRID_CX = 624.1                     # centre of the right-hand grid
#: b: the photograph, shrunk (same 3:2 aspect) to make room for the DAG.
G_PHOTO_RECT = (393.4, 12.3, 633.4, 172.3)
G_DAG_RECT = (640.0, 22.0, 880.0, 176.0)    # c: causal diagram
G_TS_SPEED = (474.0, 220.0, 880.0, 258.0)   # d: speed time series axes
G_TS_DIST = (474.0, 268.0, 880.0, 306.0)    # d: neighbor distance axes
G_TS_ALIGN = (474.0, 316.0, 880.0, 354.0)   # d: neighbor alignment axes
#: d: each individual's neighbor alignment (thin lines) is that of its
#: nearest few neighbors (display only; the models' predictor is the
#: leave-one-out alignment of all others). Five rather than three: the
#: resultant length of k random headings is about 0.5 for k = 3 and 0.4
#: for k = 5, so k = 3 sits near 1 much of the time.
G_TS_NEIGHBOR_K = 5
G_TS_FOLLOW = (474.0, 364.0, 880.0, 404.0)  # d: heading alignment axes
#: e: one polar per period (pre, post), each spanning that period's range
#: of group alignment as drawn in g (2nd to 98th percentile): the
#: two ends and the midpoint (light to dark).
#: e: a 2 x 2 of polars, columns pre/post, rows neighbor alignment / speed.
G_POLARS_E = ((470.0, 545.0), (580.0, 545.0))
G_POLARS_E_SPEED = ((470.0, 630.0), (580.0, 630.0))
#: e: the leave-one-individual-out model comparison.
G_LOO_RECT = (500.0, 500.0, 630.0, 628.0)   # same bottom as f, nearly its height
#: Polars between the step-density strip and the curves of g-i, in two
#: staggered rows: row centres and largest half-width (pt).
#: The period whose curve is higher (at the top of the range both periods
#: cover, :func:`_upper_period`) takes the upper row. The rows sit inside
#: the curve axes, in the empty space above the curves (the y scale leaves
#: room for them). The curve axes are as short as they can be with every
#: polar clear of the curves and bands below it (:func:`_compact_curve_bottom`).
#: The upper row's top is 18 pt under the g-i letters (y 694), the gap e and
#: f leave under theirs.
G_MINI_ROWS = (725.0, 753.0)   # centres (pt) of the upper and lower rows of polars
G_MINI_CLEAR = 4.0             # gap (pt) between a polar and the band under it
#: Height (pt) of the highest band above 0, as in the layout with the polars
#: in a band of their own above the axes (190 pt axes, 5% headroom).
G_CURVE_DATA_H = 181.0
G_MINI_EDGE = 26.0
#: Slowest speed drawn (m/s): below it a zebra is standing.
G_MIN_SPEED = 0.03
G_POLAR_D = G_POLARS_E[0]
G_POLAR_EDGE_PT = 36.0
G_POLAR_RING = 0.5            # e: zero-density ring radius (peak at +1)
G_ALIGN_RANGE_Q = (0.02, 0.98)
G_FOREST = (748.0, 496.0, 880.0, 628.0)      # f: log-kappa effects
#: g, h, i: predictive density against neighbor alignment, speed and
#: neighbor distance (curve axes), with a step-density strip under each.
#: (The bottom, 964, is replaced when drawn: :func:`_compact_curve_bottom`.)
G_CURVES = ((434.0, 712.0, 572.0, 964.0), (588.0, 712.0, 726.0, 964.0),
            (742.0, 712.0, 880.0, 964.0))
#: The step-density strips sit 6-38 pt under the curve axes (whose bottom
#: is set by :func:`_compact_curve_bottom`).
#: j-l: predictive density over pairs of predictors, a full-width row under
#: the map: (x, y) of each pair; per pair the pre- and post-approach maps
#: side by side, each with its steps' densities below (x) and to the right
#: (y). The group page is taller by this row. The values below are for the
#: map at full size; the row, its letters and the page's bottom move up by
#: as much as the map is shortened (:func:`_group_layout`).
G_PAGE_H = 1314.0
G_JOINT_PAIRS = (("speed", "distance"), ("speed", "alignment"),
                 ("distance", "alignment"))
G_JOINT_X0 = (70.0, 410.0, 750.0)    # left edge of each pair's pre-approach map
G_JOINT_Y = (1132.0, 1232.0)         # top and bottom of the maps
G_JOINT_W = 100.0                    # map width
G_JOINT_GAP = 26.0                   # from the pre map's side strip to the post map
G_JOINT_STRIP = 20.0                 # marginal strips (below and beside)
G_JOINT_LETTERS_Y = 1100.0
G_JOINT_CBAR = (842.0, 1093.0, 958.0, 1099.0)   # colour bars: pre, then post below
#: Row titles, left-aligned beside the row's first letter.
G_HEADINGS = [("Model comparison", 416.0, 482.0),
              ("Approach effect contribution", 674.5, 482.0)]
G_COLUMN_TITLES = []
G_LETTERS = [("a", 31.8, 38.0, "white"), ("b", 404.0, 30.0, "white"),
             ("c", 640.0, 30.0, "black"), ("d", 390.6, 202.0, "black"),
             ("e", 390.6, 482.0, "black"), ("f", 649.1, 482.0, "black"),
             ("g", 390.6, 694.0, "black"), ("h", 580.0, 694.0, "black"),
             ("i", 734.0, 694.0, "black")]

#: The group style is wider than the published page: the right-hand column
#: (b-i) is stretched horizontally from x = 390 pt so panels d-i get more
#: room; the map (a) and the photograph (b) keep their size.
G_PAGE_W = 1060.0
_G_X0 = 390.0
_G_SCALE = (G_PAGE_W - 20.0 - _G_X0) / (880.0 - _G_X0)


def _widen_x(x):
    return _G_X0 + (x - _G_X0) * _G_SCALE


def _widen_rect(rect):
    x0, y0, x1, y1 = rect
    return (_widen_x(x0), y0, _widen_x(x1), y1)


G_DAG_RECT = (650.0, G_DAG_RECT[1], G_PAGE_W - 20.0, G_DAG_RECT[3])
G_TS_SPEED, G_TS_DIST, G_TS_ALIGN, G_TS_FOLLOW, G_LOO_RECT, G_FOREST = (
    _widen_rect(r) for r in (G_TS_SPEED, G_TS_DIST, G_TS_ALIGN, G_TS_FOLLOW,
                             G_LOO_RECT, G_FOREST))
G_CURVES = tuple(_widen_rect(r) for r in G_CURVES)
# Headings keep their 25.5 pt offset from their row letters (e at 390.6, f
# at 649.1 before widening).
G_HEADINGS = [(t, _widen_x(x - 25.5) + 25.5, y) for t, x, y in G_HEADINGS]
G_LETTERS = [(c, x if c in "ab" else 652.0 if c == "c" else _widen_x(x), y, col)
             for c, x, y, col in G_LETTERS]
G_LETTERS += [(c, x0 - 54.0, G_JOINT_LETTERS_Y, "black")
              for c, x0 in zip("jkl", G_JOINT_X0)]
G_HEADINGS += [("Predictive density over pairs of predictors",
                G_JOINT_X0[0] - 54.0 + 25.5, G_JOINT_LETTERS_Y)]
#: Angle labels of the relative-heading polars (0 = the other zebras' mean
#: direction at the top, clockwise), as (text, dx, dy) on the compass grid.
G_ANGLE_LABELS = [("0\u00b0", 0.0, -96.0), ("+90\u00b0", 96.0, 0.0),
                  ("\u00b1180\u00b0", 0.0, 96.0), ("\u221290\u00b0", -96.0, 0.0)]
GROUP_CAPTION = (
    "Escape responses of Grevy's zebra (*Equus grevyi*) filmed from "
    'overhead drones at the Mpala Conservancy, Kenya. The models pool four '
    'drone flights (observations 066, 074, 083 and 088; 59 individuals: 18,'
    ' 12, 11 and 18 respectively); panels a and d show one approach '
    '(observation088, 18 tracked individuals), and panels e-l all four '
    'flights. (a) Georeferenced trajectories on the aerial orthomosaic of '
    'the grazing site: the focal individual in black, its neighbors (the rest'
    " of the group) in white, with the focal individual's body orientation every 8 m of "
    'straight-line travel as arrows (orange before the approach, purple '
    'after). The circular insets show the drone video frame at the moment '
    'indicated by each callout (upper: a fast walk 33 min before the approach; '
    'lower: walking in a dense group 2.1 min after it, with six individuals '
    'within 3.5 m), 5.4 m (upper) and 5.6 m (lower) across (5.33 times the focal '
    'individual\'s trunk length, shoulders to hips, so it is drawn the same '
    'length in both) and centred on the '
    "focal individual, north up, with every tracked individual's posture (nine "
    'keypoints: snout, head, neck, shoulders, hips, tail base and tail tip) '
    'drawn on it, the focal individual in colour. Fading skeletons behind and ahead of '
    'the focal individual (and, after the approach, its neighbours) show '
    'its earlier and later poses over 1.6 s either side. '
    "(b) A Grevy's zebra. (c) The causal question. The approach "
    'can change heading concentration directly, or through the state of the group: speed, '
    "neighbor distance and neighbor alignment (mediators). The dashed double-headed edge marks "
    "two variables with shared causes that the data cannot separate, the focal individual's speed "
    "and its neighbors' speed, so they enter the decomposition (f) as one mediator (shaded box). "
    'Terms used throughout: '
    'the neighbor direction and neighbor alignment are the circular mean and '
    'resultant length of the other individuals\' body orientations; the '
    'relative heading is an individual\'s heading minus the neighbor direction; '
    'heading concentration is how concentrated relative headings are around 0 (the von '
    'Mises kappa in the model, the resultant length A(kappa) in the data). '
    'Speed and neighbor distance also affect neighbor alignment, so the models '
    'adjust for them. (d) One approach: speed and neighbor '
    'distance (geometric-mean distance to the other tracked individuals) of '
    'each individual (thin lines; thick, the median), neighbor alignment '
    '(thin, of each individual\'s 5 nearest neighbors; thick, of all '
    'tracked individuals) in 5 s bins, in '
    'minutes from the approach (dashed line), and in blue heading alignment: the '
    'mean cosine of relative headings (each step\'s heading minus the '
    'neighbor direction; 1 when every step follows the neighbors, 0 when '
    'headings are unrelated to them, negative when they point away) of 5 m steps started every second, weighted as the '
    'spatial steps are (by steps per second), over centred 30 s windows, per '
    'individual (thin) and pooled (thick); for illustration, the models use '
    'the spatial steps. '
    '(e-l) Each track was resampled '
    "into 5 m steps; the response is each step's heading, and the group "
    "direction and neighbor alignment are taken over that step's frames. "
    'The mean direction is the neighbor direction '
    'plus a shift for the approach and the individual (flights pooled). log '
    'kappa is linear in the approach, the standardised log(1 + speed) and its '
    "square, the standardised log(1 + neighbors' speed), the standardised "
    'log(1 + neighbor distance) (the geometric-mean distance to the tracked '
    'group mates) and the standardised log group concentration (the von '
    'Mises kappa whose mean resultant length is the neighbor alignment), each '
    'with its approach interaction, with a per-individual intercept and '
    'per-individual slopes on the approach and each predictor except the '
    'squared speed. (e) Model comparison by PSIS leave-one-individual-out '
    'cross-validation: the difference in expected log predictive density '
    '(ELPD) from the best model, +/- 1 SE of the paired difference across '
    'individuals, from a model with the approach only, adding one at a time the focal '
    'individual\'s speed (with its square), the neighbors\' speed, the '
    'neighbor distance and the neighbor alignment.'
    ' (f) What drives the approach response: the predictive density at the '
    'neighbor direction (averaged over ±15° of it) for a new individual before '
    'and after the approach (points, 90% HDI), and the parts of the change '
    '(bars, posterior mean; lines, 90% HDI; blue raises the density, red lowers '
    'it; each label has the colour of its bar): the direct effect of the approach itself, the mediators together '
    '(the indirect effect), split into the changes in speed, neighbor distance '
    'and neighbor alignment (lighter bars), and the total effect from before '
    'to after the approach, under the line. Speed '
    "combines the focal individual's speed and its neighbors' speed: the two "
    'rise together when the group flees (correlation 0.91 over all steps), so '
    'the data cannot separate their '
    'contributions and they are moved as one. {decomposition} The split '
    'follows causal Shapley values (Heskes et al. 2020) under the ordering '
    'approach, then the mediators as one block, then heading '
    'concentration: the approach and the mediator block share the total '
    'effect (direct and indirect); within the block, each mediator\'s share '
    'is its Shapley value under an interventional rule, with the unmoved '
    'mediators kept at their pre-approach values. The parts '
    'add up to the total. The per-mediator split is an attribution, not a '
    'path-specific effect, because the mediators have no known order. The '
    'direct effect is the change in heading concentration if the approach '
    'happened and nothing else about the group changed. The approach\'s '
    'effect on heading concentration runs through the mediators (speed, '
    'neighbor alignment and neighbor distance), whose combined contribution '
    'exceeds the total; the direct effect is negative: at the same speed, '
    'neighbor distance and neighbor alignment, headings were less concentrated '
    'around the neighbor direction after the approach than before. Focal speed '
    'enters the model as a quadratic, which leave-one-individual-out cross-validation '
    'prefers modestly over a straight line; with a straight line, the total is '
    'the same and speed takes a larger share from the direct effect '
    '(supplement). Limitations: the '
    'focal individual and its neighbors influence each other, and the '
    'environment is not measured. The log-kappa coefficients are in the supplement. '
    '(g-i) Predictive density at the '
    'neighbor direction (averaged over ±15° of it, rad^-1) for a new individual '
    'against speed (g; the individual\'s and its neighbors\' speed set '
    'together), neighbor distance (h) and neighbor alignment (i), log axes for '
    'g and h; each period over the range of the predictor seen in it (2nd to '
    '98th percentile; speeds from 0.03 m/s); each curve averages the predicted '
    'density over the other predictors at their values observed in that period, '
    'so it is an average over them, not a slice at fixed values of them; '
    'posterior mean and 90% HDI band; dashed line, '
    'uniform density 1/(2π). Going from where the orange curve sits over the '
    'pre-approach steps to where the purple curve sits over the post-approach '
    'steps combines the move along each curve (that predictor\'s contribution) '
    'and the gap between the curves (the other contributions and the direct '
    'effect). Below each panel, the distribution of the steps over the '
    'predictor in each period (Gaussian kernel density of logit alignment, '
    'mapped back to the 0-1 scale, median alignment {medians}; of log speed and log '
    'distance, per unit log value), over the range of the period\'s curve. '
    'Above the curves, predicted relative headings (0° at the top, clockwise, '
    'density drawn outward from a grey ring) at both ends and the midpoint '
    '(geometric for g and h) of each period\'s curve, each tied to its point on '
    'the curve, the period whose curve is higher in the upper row. '
    '(j-l) The model is a surface over all the predictors, not a set of '
    'curves: the same predictive density (posterior mean) over pairs of '
    'predictors, speed and neighbor distance (j), speed and neighbor alignment '
    '(k), and neighbor distance and neighbor alignment (l), before (orange) and '
    'after (purple) the approach, showing how the prediction varies jointly '
    'over each pair. The third predictor is averaged over its values observed '
    'in that period, not held fixed. Each map covers the region holding 98% of '
    'the period\'s steps (two-dimensional Gaussian kernel density, on log speed '
    'and distance and logit alignment; grey outline), so it does not '
    'extrapolate. Below and '
    'beside each map, the period\'s steps over each predictor, as under g-i. '
    'Each individual\'s curves are in the supplement, and the '
    'observed densities are compared with the model in the supplementary posterior predictive '
    'check. The models place the von Mises mean directly on the linear '
    'predictor (identity link); directions are wrapped to (-180°, 180°] for'
    ' display only. Panels f-l come from the full model (4 chains x '
    '2,000 draws, zero divergent transitions).'
)


def group_caption(g):
    """:data:`GROUP_CAPTION` with the numbers that come from the fits filled
    in from the group context ``g``: panel f's total, direct and indirect
    effects (posterior mean and 90% HDI) and panel g's median neighbor
    alignment of each period."""
    c = g["decomposition"]["contrib"].set_index("factor")
    df = g["df"]
    med = [float(np.median(df.loc[df["Approach"] == post, "GroupAlignment"]))
           for post in (0, 1)]

    def fmt(k):
        m, lo, hi = c.loc[k, ["mean", "lo", "hi"]]
        return f"{m:+.2f} [{lo:.2f}, {hi:.2f}]".replace("-", "\u2212")

    text = (f"Total effect {fmt('Total')}, direct {fmt('Direct')}, indirect "
            f"(all mediators together) {fmt('Indirect')} (rad^-1, posterior "
            "mean [90% HDI]).")
    return (GROUP_CAPTION.replace("{decomposition}", text)
            .replace("{medians}", f"{med[0]:.2f} before, {med[1]:.2f} after"))


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def prepare_inputs(root, *, download=False):
    """Check the pinned unwrap-data inputs against :data:`INPUT_HASHES`.

    Missing files are fetched from ``jgraving/unwrap-data`` at
    :data:`DATA_REVISION` when ``download`` is set; existing files are
    verified in place and never overwritten.
    """
    root = Path(root)
    for relative, expected in INPUT_HASHES.items():
        path = root / relative
        if not path.exists():
            if not download:
                raise FileNotFoundError(
                    f"Missing {path}; supply --download or --data-root")
            revision = (PANEL_A_REVISION if (relative.startswith(f"{G_INSET_DIR}/")
                                             or relative in LATER_REVISION_FILES)
                        else DATA_REVISION)
            url = (f"https://raw.githubusercontent.com/jgraving/"
                   f"unwrap-data/{revision}/{relative}")
            with urllib.request.urlopen(url, timeout=60) as response:
                data = response.read()
            if hashlib.sha256(data).hexdigest() != expected:
                raise ValueError(f"Downloaded checksum mismatch: {relative}")
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
        if sha256(path) != expected:
            raise ValueError(
                f"Checksum mismatch: {path}; existing files are never "
                f"overwritten")
    return root


def resolve_fonts(directory=None, family="Arial"):
    """Register ``directory`` fonts and record the resolved family faces.

    A missing face raises instead of silently substituting; the resolved
    font files and their hashes land in the provenance.
    """
    if directory:
        for path in font_manager.findSystemFonts(fontpaths=[str(directory)]):
            font_manager.fontManager.addfont(path)
    fonts = {}
    for weight in ("normal", "bold"):
        try:
            path = font_manager.findfont(
                font_manager.FontProperties(family=family, weight=weight),
                fallback_to_default=False)
        except ValueError as exc:
            raise ValueError(
                f"{family} unavailable; supply licensed fonts with "
                f"--font-dir") from exc
        fonts[weight] = {"file": Path(path).name, "sha256": sha256(path)}
    return fonts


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
def load_fit(root):
    """Load the cached fit, reject divergent caches, read the fit metadata."""
    import arviz as az

    fit_path = root / "fit_cache" / "zebra_escape_fit.nc"
    idata = az.from_netcdf(fit_path)
    if "diverging" in idata.sample_stats:
        divergences = int(idata.sample_stats.diverging.values.sum())
    else:
        divergences = 0
    if divergences:
        raise ValueError(
            f"Cached fit has {divergences} divergences; review before plotting")
    metadata = json.loads((root / "fit_cache"
                           / "zebra_escape_fit.meta.json").read_text())
    return idata, metadata, divergences


def load_group_context(root, group_fit_dir=None, cache_dir=None):
    """Load and check the three step-level fits and build panels c-g's data.

    The fits are hashed (and checked against :data:`GROUP_FIT_HASHES`
    where pinned), must have zero
    divergences and pass the notebook's gate (bulk ESS >= 400 and R-hat
    <= 1.01 on every estimate). The step table is rebuilt from the pinned
    positions and bearings (the notebook's ``build_zebra_step_table``),
    model selection is PSIS leave-one-zebra-out from the draws
    (``zebra_posthoc.loio_comparison``), and the
    panel summaries come from ``zebra_posthoc.group_summary_stats``.

    With ``cache_dir`` the summaries are read from disk when the fits, the
    step table and the code that computes them are unchanged
    (``zebra_summary_cache``), so a change of style redraws without
    recomputing them. The fit hashes are always checked.
    """
    import sys

    import arviz as az

    sys.path.insert(0, str(Path(__file__).parent))
    import zebra_posthoc as posthoc
    import zebra_preprocess as preprocess
    from zebra_summary_cache import SummaryCache, table_hash

    fit_dir = Path(group_fit_dir) if group_fit_dir else Path(root) / "fit_cache"
    fit_hashes = {}
    for name, expected in GROUP_FIT_HASHES.items():
        path = fit_dir / name
        if not path.is_file():
            raise FileNotFoundError(
                f"Missing {path}; pass --group-fit-dir (the notebook's "
                f"fit cache, {GROUP_FIT_PREFIX}_M0..M4)")
        fit_hashes[name] = sha256(path)
        if expected is not None and fit_hashes[name] != expected:
            raise ValueError(f"Checksum mismatch: {path}")

    df = preprocess.build_zebra_step_table(data_root=Path(root))
    cache = SummaryCache(cache_dir, {"fits": fit_hashes, "steps": table_hash(df)})
    fits, gates = {}, {}
    for name, code in ((n, posthoc.CACHE_CODES[n]) for n in posthoc.MODELS):
        idata = az.from_netcdf(fit_dir / f"{GROUP_FIT_PREFIX}_{code}.nc")
        gate = cache(posthoc.fit_gate, idata, model=name)
        if gate["divergences"] or gate["flagged"]:
            raise ValueError(f"{name}: {gate['divergences']} divergences, "
                             f"{gate['flagged']} estimates fail the notebook gate")
        fits[name] = (None, idata)
        gates[name] = {"divergences": gate["divergences"],
                       "max_r_hat": gate["max_r_hat"],
                       "min_ess_bulk": gate["min_ess_bulk"],
                       "meta": json.loads((fit_dir / f"{GROUP_FIT_PREFIX}_{code}.meta.json")
                                          .read_text())}
    # Model selection: PSIS leave-one-zebra-out (each zebra's offsets
    # integrated out).
    loo = cache(posthoc.loio_comparison, fits, df)
    best = fits["+ neighbor alignment"][1]
    # Compass directions only mean something within one flight: panels d-g
    # show the mapped flight, with its fitted flight offsets.
    # f-i: all four flights pooled, speed averaged over the observed speeds.
    rel = cache(posthoc.relative_heading_densities, best, df)
    # e: each period across its own range of group alignment (the range
    # drawn in g), speed (the zebra's and its neighbors' moved together) and
    # neighbor distance: both ends and the midpoint.
    over_range = posthoc.relative_densities_over_range
    align_rel = cache(over_range, best, df, predictor="alignment", range_q=G_ALIGN_RANGE_Q)
    speed_rel = cache(over_range, best, df, predictor="speed", range_q=G_ALIGN_RANGE_Q,
                      min_value=G_MIN_SPEED)
    distance_rel = cache(over_range, best, df, predictor="distance", range_q=G_ALIGN_RANGE_Q)
    individuals = cache(posthoc.individual_density_curves, best, df)
    # h, j: predictive density at the neighbor direction against speed.
    speed_curves = cache(posthoc.speed_density_curves, best, df, min_speed=G_MIN_SPEED)
    distance_curves = cache(posthoc.predictor_density_curves, best, df, predictor="distance")
    effects = cache(posthoc.approach_effects, best, df)
    # j-l: the same density over pairs of predictors (GPU when JAX has one).
    # (The cache keys on keyword arguments, so the pair goes by keyword.)
    joint = {(x, y): cache(posthoc.joint_density_grid, best, df, x=x, y=y)
             for x, y in G_JOINT_PAIRS}
    bins = cache(posthoc.observed_alignment_bins_boot, df, stat="density")
    speeds, group_ts = preprocess.flight_time_series(GROUP_DIRECTION_OBS,
                                                     data_root=Path(root),
                                                     neighbor_k=G_TS_NEIGHBOR_K)
    sel = df["Observation"] == GROUP_DIRECTION_OBS
    scare = preprocess.load_scare_frames(Path(root))[GROUP_DIRECTION_OBS]
    # f: the approach's total effect on the density at the group direction,
    # split into direct and indirect effects and attributed to the mediators.
    decomposition = cache(posthoc.approach_decomposition, best, df)
    if cache_dir is not None:
        print(f"Summaries: {len(cache.hits)} read from {cache_dir}, "
              f"{len(cache.misses)} computed")
    return {"df": df, "loo": loo, "rel": rel, "effects": effects,
            "decomposition": decomposition,
            "align_rel": align_rel, "speed_rel": speed_rel,
            "speed_curves": speed_curves, "distance_curves": distance_curves,
            "joint": joint,
            "distance_rel": distance_rel, "individuals": individuals,
            "bins": bins, "gates": gates,
            "speeds": speeds, "group_ts": group_ts,
            "fit_dir": str(fit_dir), "fit_sha256": fit_hashes}


#: Mean-direction terms of the cached zebra fit. They are angles, so their
#: R-hat and ESS use the circular versions, which ignore whole turns.
ANGULAR_VARS = ("Intercept", "PostStimulus", "1|Track", "PostStimulus|Track")


def fit_diagnostics(idata, angular=ANGULAR_VARS):
    """Independent ArviZ reads of the cached fit's convergence statistics.

    These are checks of the existing fit (recorded for provenance), not a
    new sample. The angles (``angular``) get the circular R-hat and ESS
    (``unwrap.circular.circular_rhat`` / ``circular_ess``), because their
    chains can agree on a direction while sitting a whole turn apart, which
    the standard R-hat misreads. Every other variable gets plain split
    R-hat, rank-normalized R-hat and bulk/tail ESS over every level.
    """
    import arviz as az
    from unwrap.circular import circular_ess, circular_rhat

    posterior = idata.posterior
    angular = [v for v in angular if v in posterior]
    linear = posterior.to_dataset().drop_vars(angular)

    def _to_dataset(obj):
        # arviz 1.x returns diagnostics as an xarray DataTree rooted at the
        # posterior (one level per variable and random-effect level)
        if hasattr(obj, "ds"):
            return obj.ds
        return obj

    circ_rhat, circ_bulk, circ_tail = [], [], []
    for var in angular:
        da = posterior[var].transpose("chain", "draw", ...)
        flat = da.values.reshape(da.sizes["chain"], da.sizes["draw"], -1)
        for k in range(flat.shape[-1]):
            circ_rhat.append(circular_rhat(flat[..., k]))
            circ_bulk.append(circular_ess(flat[..., k], "bulk"))
            circ_tail.append(circular_ess(flat[..., k], "tail"))

    return {
        "angular_variables": list(angular),
        "max_rhat_circular": max(circ_rhat) if circ_rhat else None,
        "min_ess_bulk_circular": min(circ_bulk) if circ_bulk else None,
        "min_ess_tail_circular": min(circ_tail) if circ_tail else None,
        "max_rhat_split": float(_to_dataset(az.rhat(linear))
                                .to_array().max()),
        "max_rhat_rank": float(_to_dataset(az.rhat(linear, method="rank"))
                               .to_array().max()),
        "min_ess_bulk": float(_to_dataset(az.ess(linear, method="bulk"))
                              .to_array().min()),
        "min_ess_tail": float(_to_dataset(az.ess(linear, method="tail"))
                              .to_array().min()),
        "arviz": importlib.metadata.version("arviz"),
    }


def summary_numbers(idata, df_blocks):
    """The numerical baseline behind panels c-f, for the provenance.

    Uses :func:`zebra_posthoc.summary_stats` (the same path the notebook
    figure uses), plus the observed-heading counts and the paired
    per-animal turn (circular mean of the per-track post-minus-pre
    observed-mean directions). Directions are reported in degrees
    on the figure's polar axis (zero at north, clockwise) -- the
    scale the loops and markers are drawn on -- so the JSON and
    the picture agree.
    """
    import zebra_posthoc as posthog
    from unwrap.circular import circ_mean as _circ_mean

    prep = posthog.summary_stats(idata, df_blocks)

    def axis_deg(angle_rad):
        # degrees on the figure's polar axis (zero at north,
        # clockwise -- the data angle as plotted on that scale)
        return float(np.rad2deg(angle_rad) % 360.0)

    diffs = []
    for m_pre, m_post in zip(prep["emp_mu_pre"], prep["emp_mu_post"]):
        if np.isnan(m_pre) or np.isnan(m_post):
            continue
        # wrap the per-track turn onto the circle before averaging
        diffs.append(float(np.angle(np.exp(1j * (m_post - m_pre)))))
    paired_turn = (axis_deg(_circ_mean(np.asarray(diffs)))
                   if diffs else None)

    return {
        "stats": prep,
        "group_mean_direction_deg": {
            "pre": axis_deg(prep["mu_group_pre_mean"]),
            "post": axis_deg(prep["mu_group_post_mean"]),
        },
        "group_alignment": {
            key: float(prep[key]) for key in
            ("R_group_pre_mean", "R_group_pre_lo", "R_group_pre_hi",
             "R_group_post_mean", "R_group_post_lo", "R_group_post_hi")},
        "individual_concentration": {
            "R_mean_pre": [float(v) for v in prep["R_ind_pre_mean"]],
            "R_mean_post": [float(v) for v in prep["R_ind_post_mean"]],
            "R_hdi_pre": [[float(a), float(b)]
                          for a, b in np.asarray(prep["R_ind_pre_hdi"])],
            "R_hdi_post": [[float(a), float(b)]
                           for a, b in np.asarray(prep["R_ind_post_hdi"])],
        },
        "empirical_mean_direction_deg": {
            "pre": [None if np.isnan(v) else axis_deg(v)
                    for v in np.asarray(prep["emp_mu_pre"], dtype=float)],
            "post": [None if np.isnan(v) else axis_deg(v)
                     for v in np.asarray(prep["emp_mu_post"], dtype=float)],
        },
        "observed_headings_n": {
            "pre": int((df_blocks["PostStimulus"] == 0).sum()),
            "post": int((df_blocks["PostStimulus"] == 1).sum()),
        },
        "paired_permanent_turn_deg": paired_turn,
        "tracks": [str(t) for t in np.sort(df_blocks["Track"].unique())],
        "nT": int(prep["nT"]),
    }


def build_context(data_root, *, mosaic_max_side_px=MOSAIC_MAX_SIDE_PX,
                  group=False, group_fit_dir=None, cache_dir=None):
    """Load every input and assemble the drawing context.

    Returns a dict with the mosaic array + extent, the posture/bearing
    tables, the summary numbers (including the posterior-draw arrays
    needed to draw c-f), the inset anchor positions and arrow bearings,
    and the raster asset paths.
    """
    import sys

    sys.path.insert(0, str(Path(__file__).parent))
    from unwrap.datasets import (load_zebra_bearings, load_zebra_bearings_raw,
                                 load_zebra_mosaic, load_zebra_postures)

    root = Path(data_root)
    idata, fit_meta, divergences = load_fit(root)
    df_blocks = load_zebra_bearings(data_root=root).copy().reset_index(drop=True)
    numbers = summary_numbers(idata, df_blocks)

    img, extent = load_zebra_mosaic(
        data_root=root, xlim=PANEL_XLIM, ylim=MOSAIC_YLIM,
        max_side_px=mosaic_max_side_px)
    img = _downsample_side(img, MOSAIC_EMBED_SIDE)
    inputs = sorted(Path(name) for name in INPUT_HASHES)
    posture_tracks = [int(path.stem.removeprefix(f"{OBS}-")) for path in inputs
                      if path.parent == Path("zebra_bearings/postures")]
    bearing_tracks = [path.stem for path in inputs
                      if path.parent == Path("zebra_bearings/raw")]
    df_pos = load_zebra_postures(data_root=root, observation=OBS,
                                 tracks=posture_tracks)
    # Drop tracking glitches and break the lines at jumps, as the models do
    # (zebra_preprocess.mask_glitches).
    import zebra_preprocess as _pre
    df_pos = df_pos[np.isfinite(df_pos["kp0_x"]) & np.isfinite(df_pos["kp0_y"])]
    df_pos, _ = _pre.mask_glitches(df_pos)
    df_bearings = load_zebra_bearings_raw(data_root=root, tracks=bearing_tracks)
    if group:
        # The raw pre_scare flag flips at observation053's frame for every
        # flight (see SCARE_FRAME_NOTE); the group style splits the map at
        # this flight's own approach frame instead, as the models do.
        import zebra_preprocess as preprocess
        scare = preprocess.load_scare_frames(root)[OBS]
        df_bearings = df_bearings.assign(pre_scare=df_bearings["frame"] < scare)

    pos = df_pos.loc[df_pos["track_number"] == FOCAL_TRACK] \
                .sort_values("frame")
    bear = df_bearings.loc[df_bearings["track_number"] == FOCAL_TRACK] \
                     .sort_values("frame").set_index("frame")
    anchors = {}
    for key, spec in (("pre", INSET_PRE), ("post", INSET_POST)):
        f0 = int(G_INSET_FRAMES[key] if group else spec["anchor_frame"])
        if f0 not in set(pos["frame"]):
            raise ValueError(f"Anchor frame {f0} missing from the focal track")
        row = pos.loc[pos["frame"] == f0]
        x, y = float(row["kp0_x"].iloc[0]), float(row["kp0_y"].iloc[0])
        window = bear.loc[
            (bear.index >= f0 - ANCHOR_WINDOW_FRAMES)
            & (bear.index <= f0 + ANCHOR_WINDOW_FRAMES),
            "compass_bearing"].dropna().to_numpy(float)
        if window.size < 10:
            raise ValueError(f"Too few bearings around anchor frame {f0}")
        math = np.deg2rad(90.0 - window)
        mean_bearing = float(
            (90.0 - np.rad2deg(np.arctan2(np.sin(math).mean(),
                                          np.cos(math).mean()))) % 360.0)
        anchors[key] = {"frame": f0, "pos": [x, y],
                        "arrow_bearing_deg": mean_bearing,
                        "n_window": int(window.size)}

    return {
        "idata": idata, "img": img, "extent": tuple(float(v) for v in extent),
        "df_pos": df_pos, "df_bearings": df_bearings,
        "numbers": numbers, "anchors": anchors,
        "photo": ASSETS / "zebra_photo.jpg",
        "inset_assets": {key: ASSETS / spec["asset"]
                         for key, spec in (("pre", INSET_PRE),
                                           ("post", INSET_POST))},
        "fit_meta": fit_meta, "divergences": divergences,
        "group": (load_group_context(root, group_fit_dir, cache_dir)
                  if group else None),
        "frame_insets": load_frame_insets(root) if group else None,
    }


def load_frame_insets(root):
    """The real callout frames of the group style and the postures on them.

    Reads the two north-up crops and their extents from
    ``<root>/zebra_panel_a`` and, for each callout frame, every tracked
    zebra's ten posture keypoints (``zebra_bearings/postures``) in the same
    coordinates.
    """
    import pandas as pd
    from PIL import Image

    root = Path(root)
    folder = root / G_INSET_DIR
    extents = json.loads((folder / "extents.json").read_text())
    postures = pd.concat(
        [pd.read_parquet(path) for path in
         sorted((root / "zebra_bearings" / "postures").glob(f"{OBS}-*.parquet"))],
        ignore_index=True)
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


# ---------------------------------------------------------------------------
# Drawing helpers
# ---------------------------------------------------------------------------
def _downsample_side(img, max_side):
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


def _figure_rect(rect):
    """PDF page rect (x0, y0, x1, y1, y down) -> matplotlib figure fraction."""
    x0, y0, x1, y1 = rect
    return [x0 / PAGE_W, (PAGE_H - y1) / PAGE_H,
            (x1 - x0) / PAGE_W, (y1 - y0) / PAGE_H]


def _figure_point(point):
    """PDF page point (x, y, y down) -> matplotlib figure fraction."""
    return point[0] / PAGE_W, (PAGE_H - point[1]) / PAGE_H


def _tangent_endpoints(apex, center, radius):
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


def _draw_inset(map_ax, overlay, fig, key, spec, anchor, color, *,
                cone_lw, ring_lw, halo_lw=0.0, body_arrow=True):
    """One circular callout: tangent cone on the map, inset image, ring,
    and (``body_arrow``) body-heading arrow on the overlay plane."""
    cx, cy = spec["center"]
    r = spec["r"]

    # tangent cone, in the map's UTM coordinates (under the inset disc)
    apex = np.asarray(anchor["pos"], float)
    to_data = map_ax.transData.inverted()

    def page_to_data(px, py):
        disp = fig.transFigure.transform((px / PAGE_W, (PAGE_H - py) / PAGE_H))
        return to_data.transform(disp)

    center_data = np.asarray(page_to_data(cx, cy), float)
    radius_data = float(page_to_data(cx + r, cy)[0] - center_data[0])
    for end in _tangent_endpoints(apex, center_data, radius_data):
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


def _trunk_length(kp):
    """Shoulder midpoint to hip midpoint (m) of one pose's keypoints."""
    return float(np.hypot(*((kp[4] + kp[5]) / 2.0 - (kp[6] + kp[7]) / 2.0)))


def _frame_view(inset):
    """Lower-left map corner and side of a callout's view square
    (:data:`G_INSET_VIEW_BODIES` focal trunk lengths), centred on the focal
    zebra's body."""
    kp = inset["keypoints"][FOCAL_TRACK]
    body = kp[1:]
    centre = (np.nanmin(body, axis=0) + np.nanmax(body, axis=0)) / 2.0
    side = G_INSET_VIEW_BODIES * _trunk_length(kp)
    return centre[0] - side / 2.0, centre[1] - side / 2.0, side


def _frame_image_geometry(spec, inset):
    """Page-space ``<image>`` geometry of a callout frame (y down)."""
    cx, cy = spec["center"]
    r = spec["r"]
    vx, vy, side = _frame_view(inset)
    scale = 2.0 * r / side
    x0, x1, y0, y1 = inset["extent"]
    return {"x": f"{cx - r + (x0 - vx) * scale:.4f}",
            "y": f"{cy - r + (vy + side - y1) * scale:.4f}",
            "width": f"{(x1 - x0) * scale:.4f}",
            "height": f"{(y1 - y0) * scale:.4f}"}


def _draw_frame_inset(fig, key, spec, inset, color):
    """A real drone frame in a callout circle, with every tracked zebra's
    posture: the skeleton (:data:`G_SKELETON`) in white, the focal zebra's
    in the period colour, each on a thin dark outline so it reads on the
    ground."""
    import matplotlib.patheffects as pe

    cx, cy = spec["center"]
    r = spec["r"]
    ax = fig.add_axes(_figure_rect((cx - r, cy - r, cx + r, cy + r)), zorder=9)
    ax.set_gid(f"frame-{key}")
    # The frame itself is placed as its source JPEG by _embed_artwork.
    vx, vy, side = _frame_view(inset)
    ax.set_xlim(vx, vx + side)
    ax.set_ylim(vy, vy + side)
    ax.set_aspect("equal")
    ax.axis("off")
    clip = Circle((0.5, 0.5), 0.5, transform=ax.transAxes)
    pt_per_m = 2.0 * r / side

    def behind(kp):
        """Tail base and unit vector towards the neck of a current pose."""
        u = kp[3] - kp[8]
        return kp[8], u / np.hypot(*u)

    def ahead(kp):
        """Snout and unit vector towards the tail: keeps what lies in front."""
        u = kp[3] - kp[8]
        return kp[1], -u / np.hypot(*u)

    def segments(kp, edges, cut):
        out = []
        for a, b in edges:
            seg = kp[[a, b]].copy()
            if cut is not None:
                origin, u = cut
                d = (seg - origin) @ u
                if d.min() >= 0:
                    continue
                if d.max() > 0:      # trim the part ahead of the tail base
                    i = int(d.argmax())
                    seg[i] = seg[1 - i] + (seg[i] - seg[1 - i]) * (-d[1 - i]) / (d[i] - d[1 - i])
            out.append(seg)
        return out

    def skeleton(kp, c, lw, alpha, zorder, *, outline=0.0, edges=G_SKELETON, cut=None):
        if not np.isfinite(kp[1:]).all():
            return
        segs = segments(kp, edges, cut)
        if not segs:
            return
        effects = ([pe.Stroke(linewidth=lw + outline, foreground="black", alpha=0.6 * alpha),
                    pe.Normal()] if outline else None)
        lines = LineCollection(segs, colors=[c], linewidths=lw, alpha=alpha,
                               capstyle="round", joinstyle="round",
                               zorder=zorder, path_effects=effects)
        lines.set_clip_path(clip)
        ax.add_collection(lines)

    # Line widths scale with the zoom so a skeleton keeps its weight.
    base = pt_per_m / 34.0
    now = inset["keypoints"]
    n = len(inset["ghosts"])
    trails = ((inset["ghosts"], behind), (inset.get("future") or [], ahead))

    def moves(poses, track):
        """Largest centroid displacement (m) from the current pose over a trail."""
        c = now[track][0]
        d = [np.hypot(*(p[track][0] - c)) for p in poses if track in p]
        d = [v for v in d if np.isfinite(v)]
        return max(d) if d else 0.0

    moved = {id(poses): {t for t in now if t != FOCAL_TRACK
                         and moves(poses, t) >= G_GHOST_MIN_MOVE}
             for poses, _ in trails}
    if G_GHOST_NEIGHBORS[inset["key"]]:
        for (poses, _), name in zip(trails, ("earlier", "later")):
            dropped = sorted(t for t in now if t != FOCAL_TRACK
                             and t not in moved[id(poses)] and any(t in p for p in poses))
            print(f"callout {inset['key']}: {name} trails left out (moved < "
                  f"{G_GHOST_MIN_MOVE:g} m): {', '.join(dropped) or 'none'}")
    for poses, side in trails:
        for age, ghost in reversed(list(enumerate(poses, start=1))):
            # Farthest pose nearly clear, the nearest nearly solid.
            alpha = 0.9 * (1.0 - age / (n + 1)) ** 1.3
            for track, kp in ghost.items():
                focal = track == FOCAL_TRACK
                if track not in now or not (focal or G_GHOST_NEIGHBORS[inset["key"]]):
                    continue
                if not focal and track not in moved[id(poses)]:
                    continue
                skeleton(kp, color if focal else "white", (1.5 if focal else 0.9) * base,
                         alpha * (1.0 if focal else 0.7), 3 if focal else 2,
                         edges=G_SKELETON + ((3, 8),), cut=side(now[track]))
    for track, kp in now.items():
        if track != FOCAL_TRACK:
            skeleton(kp, "white", 1.5 * base, 1.0, 6, outline=1.0 * base)
    skeleton(now[FOCAL_TRACK], color, 2.4 * base, 1.0, 8, outline=1.4 * base)


def _style_polar(ax, *, grid_color, grid_lw, compass):
    # The model uses mathematical angles (east = 0, increasing CCW).
    # Plot in those coordinates to display geographic directions.
    ax.set_theta_zero_location("E" if compass else "N")
    ax.set_theta_direction(1 if compass else -1)
    ax.set_rlim(0, POLAR_RMAX)
    ax.set_rticks(POLAR_RTICKS)
    angles = np.deg2rad(np.arange(0.0, 360.0, 90.0 if compass else 45.0))
    ax.set_xticks(angles)
    ax.set_xticklabels([""] * len(angles))  # spokes only; labels are manual
    ax.set_yticklabels([])                # radial labels are manual
    ax.grid(True, color=grid_color, linewidth=grid_lw)
    ax.spines["polar"].set_visible(compass)
    if compass:
        ax.spines["polar"].set_edgecolor(grid_color)
        ax.spines["polar"].set_linewidth(grid_lw)
    ax.tick_params(axis="x", which="major", length=0, pad=0)
    ax.tick_params(axis="y", which="major", length=0, pad=0)


def _style_bar(ax, *, tick_color, tick_lw):
    ax.set_facecolor("white")
    for side, spine in ax.spines.items():
        spine.set_visible(side in ("left", "bottom"))
        spine.set_linewidth(tick_lw)
        spine.set_color(tick_color)
    ax.tick_params(axis="both", which="major", length=5, width=tick_lw,
                   colors=tick_color)


SVG_NS = "http://www.w3.org/2000/svg"
XLINK = "{http://www.w3.org/1999/xlink}href"


def _embed_artwork(svg, ctx, *, caption, photo_rect=PHOTO_RECT, inset_photos=True,
                   map_scale=1.0):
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
    jpeg(root.find(".//*[@id='page-background']"), ctx["photo"],
         x=str(x0), y=str(y0), width=str(x1 - x0), height=str(y1 - y0))
    defs = root.find(ns + "defs")
    for key, spec in ((("pre", INSET_PRE), ("post", INSET_POST)) if inset_photos else ()):
        cx, cy = spec["center"]
        side = spec["side"]
        clip_id = f"crop-{key}"
        clip = ET.SubElement(defs, ns + "clipPath", id=clip_id)
        ET.SubElement(clip, ns + "circle", cx=str(cx), cy=str(cy), r=str(spec["r"]))
        group = ET.Element(ns + "g", {"clip-path": f"url(#{clip_id})"})
        root.find(f".//*[@id='inset-{key}']").insert(0, group)
        jpeg(group, ctx["inset_assets"][key], x=str(-side / 2), y=str(-side / 2),
             width=str(side), height=str(side),
             transform=f"translate({cx} {cy}) rotate({spec['rotation']})")
    for key, inset in (ctx.get("frame_insets") or {}).items():
        spec = G_INSETS[key]
        # Scaled with the map (as drawn in draw_figure).
        spec = dict(spec, center=_map_point(spec["center"], map_scale),
                    r=spec["r"] * map_scale)
        cx, cy = spec["center"]
        clip_id = f"frame-crop-{key}"
        clip = ET.SubElement(defs, ns + "clipPath", id=clip_id)
        ET.SubElement(clip, ns + "circle", cx=str(cx), cy=str(cy), r=str(spec["r"]))
        group = ET.Element(ns + "g", {"clip-path": f"url(#{clip_id})"})
        root.find(f".//*[@id='frame-{key}']").insert(0, group)
        el = ET.SubElement(group, ns + "image", _frame_image_geometry(spec, inset))
        el.set("preserveAspectRatio", "none")
        el.set(XLINK, "data:image/jpeg;base64," +
               base64.b64encode(inset["jpeg"]).decode("ascii"))
    return ET.tostring(root, encoding="unicode") + "\n"


def _muted_mosaic(img):
    """Desaturate and darken the RGB(A) mosaic by :data:`G_MAP` factors."""
    a = np.asarray(img).astype(float)
    rgb = a[..., :3]
    grey = rgb @ np.array([0.299, 0.587, 0.114])
    rgb = grey[..., None] + G_MAP["saturation"] * (rgb - grey[..., None])
    a[..., :3] = np.clip(rgb * G_MAP["brightness"], 0, 255)
    return a.astype(np.uint8)


def _draw_group_panels(fig, g, sizes):
    """Panels c-i of the "group" style (see :data:`GROUP_CAPTION`)."""
    import zebra_plots as plots

    pre, post = plots.PRE_COLOR, plots.POST_COLOR
    rel, eff, bins = g["rel"], g["effects"], g["bins"]
    grid = {"grid_color": "0.81", "grid_lw": 0.85}
    marks = (("pre", pre, plots.PRE_MARK, MS_GROUP_PRE, MS_EMP_PRE),
             ("post", post, plots.POST_MARK, MS_GROUP_POST, MS_EMP_POST))

    def polar_axes(center, e=G_POLAR_EDGE_PT):
        cx, cy = center
        ax = fig.add_axes(_figure_rect((cx - e, cy - e, cx + e, cy + e)),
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

    def line_axes(rect):
        ax = fig.add_axes(_figure_rect(rect), zorder=5)
        _style_bar(ax, tick_color="0.22", tick_lw=1.0)
        # The predictor is the alignment of the other zebras (the focal
        # zebra left out), unlike panel d's whole-neighbor alignment.
        ax.set_xlabel("Neighbor alignment", fontsize=sizes["axis"], labelpad=4)
        return ax

    # c: the causal diagram (speed is adjusted for as a common cause).
    ax_c = fig.add_axes(_figure_rect(G_DAG_RECT), zorder=5)
    plots.draw_dag(ax_c, fontsize=sizes["degree"] * 0.85, icons=True,
                   response_color=plots.ESTIMATE_COLOR)

    # d: speed and neighbor alignment over the mapped flight, with the
    # observed mean resultant length of headings around the neighbor direction.
    ax_s = fig.add_axes(_figure_rect(G_TS_SPEED), zorder=5)
    ax_d = fig.add_axes(_figure_rect(G_TS_DIST), zorder=5, sharex=ax_s)
    ax_a = fig.add_axes(_figure_rect(G_TS_ALIGN), zorder=5, sharex=ax_s)
    ax_f = fig.add_axes(_figure_rect(G_TS_FOLLOW), zorder=5, sharex=ax_s)
    plots.draw_time_series(ax_s, ax_a, g["speeds"], g["group_ts"], ax_d=ax_d, ax_f=ax_f,
                           lw_zebra=0.35, lw_median=1.6)
    for ax in (ax_s, ax_d, ax_a, ax_f):
        _style_bar(ax, tick_color="0.22", tick_lw=1.0)
        ax.yaxis.label.set_size(sizes["axis"])
        ax.xaxis.label.set_size(sizes["axis"])
    for ax, label in ((ax_s, "Speed\n(m/s)"), (ax_d, "Neighbor\ndistance (m)"),
                      (ax_a, "Neighbor\nalignment"), (ax_f, "Heading\nalignment")):
        ax.set_ylabel(label, fontsize=sizes["axis"] * 0.7, labelpad=4, linespacing=1.0,
                      rotation=0, ha="right", va="center", multialignment="right")
    for ax in (ax_s, ax_d, ax_a):
        ax.tick_params(labelbottom=False)
    ax_f.set_xlabel("Time from approach (min)", fontsize=sizes["axis"], labelpad=3)
    for x, text, color in ((-20.0, "Pre-approach", pre), (5.0, "Post-approach", post)):
        ax_s.text(x, 1.04, text, color=color, ha="center", va="bottom",
                  fontsize=sizes["tick"] * 0.9, weight="bold",
                  transform=ax_s.get_xaxis_transform())
    ax_a.set_ylim(0.0, 1.05)
    ax_a.set_yticks([0.0, 0.5, 1.0], ["0", "0.5", "1.0"])
    ax_f.set_ylim(-0.5, 1.05)
    ax_f.set_yticks([0.0, 0.5, 1.0], ["0", "0.5", "1.0"])
    for ax in (ax_s, ax_d, ax_a, ax_f):
        ax.tick_params(axis="y", labelsize=sizes["tick"] * 0.85)
    fig.align_ylabels([ax_s, ax_d, ax_a, ax_f])
    # Horizontal labels, right-aligned left of the widest tick labels (the
    # distance axis's "50"), so "Heading concentration" fits beside its row.
    for ax in (ax_s, ax_d, ax_a, ax_f):
        ax.yaxis.set_label_coords(-0.07, 0.5)

    # f: contributions to the approach effect (the log-kappa
    # coefficients are in the supplement, zebra_kappa_effects).
    ax_x = fig.add_axes(_figure_rect(G_FOREST), zorder=5)
    _style_bar(ax_x, tick_color="0.22", tick_lw=1.0)
    plots.draw_decomposition(ax_x, g["decomposition"], ms=6.0, lw=1.2, xlabel=False,
                             summary=False, label_fontsize=sizes["tick"] * 0.85)
    ax_x.spines["left"].set_visible(False)
    ax_x.tick_params(axis="x", labelsize=sizes["tick"] * 0.9)
    ax_x.set_xlabel("Predictive density (rad$^{-1}$)", fontsize=sizes["axis"],
                    labelpad=3)

    # e: leave-one-individual-out comparison of the three models (ELPD
    # difference from the best, +/- 1 SE of the paired difference across
    # individuals).
    ax_e = fig.add_axes(_figure_rect(G_LOO_RECT), zorder=5)
    _style_bar(ax_e, tick_color="0.22", tick_lw=1.0)
    loo_t = g["loo"].sort_values("delta_elpd", ascending=False).reset_index(drop=True)
    ye = np.arange(len(loo_t))
    ax_e.errorbar(loo_t["delta_elpd"], ye, xerr=loo_t["se_delta"].fillna(0.0),
                  fmt="o", color=plots.OBS_COLOR, ecolor=plots.OBS_COLOR, capsize=2.5,
                  elinewidth=1.0, markersize=4.5)
    ax_e.axvline(0.0, ls=(0, (3, 2)), lw=0.8, color="0.45", zorder=0)
    ax_e.set_yticks(ye, [plots.MODEL_LABELS.get(str(m), str(m)).replace(" & ", "\n& ") for m in loo_t["model"]],
                    fontsize=sizes["tick"] * 0.85)
    ax_e.set_ylim(len(loo_t) - 0.5, -0.5)
    ax_e.tick_params(axis="y", length=0)
    ax_e.spines["left"].set_visible(False)
    ax_e.set_xlabel("ELPD difference", fontsize=sizes["axis"],
                    labelpad=4)

    # g, h, i: predictive density at the neighbor direction (averaged over
    # the +/-15 degree window, per radian) for a new individual against
    # neighbor alignment, speed (the individual's and its neighbors') and
    # neighbor distance (log axes), each period over its own range, the other
    # predictors at their observed values; posterior mean and 90% HDI band.
    # Above each, how the steps are distributed over the predictor in each
    # period; along the top of each, small polars of the predicted relative
    # headings at both ends and the midpoint of each period's curve, tied to
    # their points on the curve, as in the locust density-order summary.
    from scipy.stats import gaussian_kde

    uniform = 1.0 / (2.0 * np.pi)
    colors = {k: c for k, c, *_ in marks}
    light = {k: plots._shades(c, 3, lo=0.45)[0] for k, c, *_ in marks}
    # In the order of panels d and f: speed, neighbor distance, alignment.
    panels = _gi_panels(g)
    theta = rel["theta"]
    th = np.append(theta, theta[0])
    mtop = max(r.max() for _, _, _, key, _, _ in panels
               for k in ("pre", "post") for _, r in g[key][k])
    # The polars sit in the curve axes' empty space: the curves keep their
    # size and the axes end as high as they can with every polar above the
    # curves and bands under it.
    lay = _group_layout(g)
    top, bottom_y = lay["top"], lay["gi_bottom"]
    yticks = [t for t in (0.0, 0.5, 1.0, 1.5, 2.0) if t <= top]
    ytop = top * (bottom_y - G_CURVES[0][1]) / G_CURVE_DATA_H
    strip_y = (bottom_y + 6.0, bottom_y + 38.0)
    for i_p, ((name, xlabel, curves, key, column, logx), rect) in enumerate(
            zip(panels, G_CURVES)):
        rect = (rect[0], rect[1], rect[2], bottom_y)
        x0, y0, x1, y1 = rect
        ax = fig.add_axes(_figure_rect(rect), zorder=5)
        _style_bar(ax, tick_color="0.22", tick_lw=1.0)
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
        # The y axis stops at the last tick, below the polars.
        ax.spines["left"].set_bounds(0.0, yticks[-1])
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
        # range of the period's curve.
        ax_k = fig.add_axes(_figure_rect((x0, strip_y[0], x1, strip_y[1])),
                            sharex=ax, zorder=5)
        for k, color, *_ in marks:
            v = g["df"].loc[g["df"]["Approach"] == (k == "post"), column].to_numpy(float)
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
        _style_bar(ax_k, tick_color="0.22", tick_lw=1.0)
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
        items = sorted((val, k, r) for k in ("pre", "post") for val, r in g[key][k])
        n = len(items)
        upper = _upper_period(curves, logx)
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
            (ax0, ay0), (ax1, ay1) = _figure_point((cx, bottom)), _figure_point((px, py))
            fig.add_artist(Line2D([ax0, ax1], [ay0, ay1], color=light[k], lw=0.8,
                                  transform=fig.transFigure, zorder=5.5))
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
_JOINT_AXES = {
    "speed": ("Speed (m/s)", "Speed", True, (0.1, 0.3, 1.0, 3.0)),
    "distance": ("Neighbor distance (m)", "GroupDistance", True, (3.0, 10.0, 30.0)),
    "alignment": ("Neighbor alignment", "GroupAlignment", False, (0.0, 0.5, 1.0)),
}


def _joint_tick(t, name):
    """Tick label as in g-i ("1.0" for full alignment)."""
    return "1.0" if name == "alignment" and t == 1.0 else f"{t:g}"


def _period_cmap(color):
    """White to the period colour to a darker shade of it."""
    from matplotlib.colors import LinearSegmentedColormap, to_rgb

    c = np.array(to_rgb(color))
    return LinearSegmentedColormap.from_list("period", [(1, 1, 1), c, c * 0.45])


def _step_kde(values, grid, name):
    """Gaussian kernel density of the steps over ``grid``, as the g-i strips."""
    from scipy.stats import gaussian_kde

    v = np.asarray(values, float)
    if name == "alignment":
        eps = 1e-4
        vc = np.clip(v, eps, 1 - eps)
        g = np.clip(grid, eps, 1 - eps)
        return gaussian_kde(np.log(vc / (1 - vc)))(np.log(g / (1 - g))) / (g * (1 - g))
    return gaussian_kde(np.log(np.maximum(v, 1e-3)))(np.log(grid))


def _draw_joint_row(fig, g, sizes, shift=0.0):
    """Panels j-l: predictive density at the neighbor direction over predictor pairs."""
    import zebra_plots as plots

    colors = {"pre": plots.PRE_COLOR, "post": plots.POST_COLOR}
    cmaps = {k: _period_cmap(c) for k, c in colors.items()}
    joint = g["joint"]
    vmax = max(float(np.max(np.where(v["inside"], v["density"], 0.0)))
               for grids in joint.values() for v in grids.values())
    vmin = 0.0
    axes_before = list(fig.axes)
    y0, y1 = (y - shift for y in G_JOINT_Y)
    s = G_JOINT_STRIP
    df = g["df"]
    for (xn, yn), left in zip(G_JOINT_PAIRS, G_JOINT_X0):
        grids = joint[(xn, yn)]
        xlab, xcol, xlog, xticks = _JOINT_AXES[xn]
        ylab, ycol, ylog, yticks = _JOINT_AXES[yn]
        xlo = min(v["x"][0] for v in grids.values())
        xhi = max(v["x"][-1] for v in grids.values())
        ylo = min(v["y"][0] for v in grids.values())
        yhi = max(v["y"][-1] for v in grids.values())

        def lims(ax_set, lo, hi, log):
            if log:
                ax_set(lo / 1.08, hi * 1.08)
            else:
                ax_set(0.0, 1.0)

        for j, k in enumerate(("pre", "post")):
            v = grids[k]
            x0 = left + j * (G_JOINT_W + 2.0 + s + G_JOINT_GAP)
            ax = fig.add_axes(_figure_rect((x0, y0, x0 + G_JOINT_W, y1)), zorder=5)
            _style_bar(ax, tick_color="0.22", tick_lw=1.0)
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
            ax.set_xticks(xticks, [_joint_tick(t, xn) for t in xticks])
            ax.set_yticks(yticks, [_joint_tick(t, yn) for t in yticks])
            ax.xaxis.set_minor_locator(plt.NullLocator())
            ax.yaxis.set_minor_locator(plt.NullLocator())
            ax.tick_params(axis="x", labelbottom=False)
            ax.tick_params(axis="y", labelsize=sizes["tick"] * 0.8, labelleft=(j == 0))
            if j == 0:
                ax.set_ylabel(ylab, fontsize=sizes["axis"] * 0.85, labelpad=3)
            steps = df[df["Approach"].to_numpy() == (k == "post")]
            # Below: the period's steps over x; beside: over y.
            ax_b = fig.add_axes(_figure_rect((x0, y1 + 2.0, x0 + G_JOINT_W, y1 + 2.0 + s)),
                                sharex=ax, zorder=5)
            gx = np.geomspace(xlo, xhi, 300) if xlog else np.linspace(0.005, 0.995, 300)
            dx = _step_kde(steps[xcol], gx, xn)
            ax_b.fill_between(gx, dx, color=colors[k], alpha=0.25, linewidth=0)
            ax_b.plot(gx, dx, color=colors[k], lw=0.9)
            ax_b.set_ylim(0.0, dx.max() * 1.05)
            ax_s = fig.add_axes(_figure_rect((x0 + G_JOINT_W + 2.0, y0,
                                              x0 + G_JOINT_W + 2.0 + s, y1)),
                                sharey=ax, zorder=5)
            gy = np.geomspace(ylo, yhi, 300) if ylog else np.linspace(0.005, 0.995, 300)
            dy = _step_kde(steps[ycol], gy, yn)
            ax_s.fill_betweenx(gy, dy, color=colors[k], alpha=0.25, linewidth=0)
            ax_s.plot(dy, gy, color=colors[k], lw=0.9)
            ax_s.set_xlim(0.0, dy.max() * 1.05)
            for a, keep in ((ax_b, "bottom"), (ax_s, "left")):
                _style_bar(a, tick_color="0.22", tick_lw=1.0)
                for side, spine in a.spines.items():
                    spine.set_visible(side == keep)
            ax_b.tick_params(axis="y", left=False, labelleft=False)
            ax_b.tick_params(axis="x", which="both", labelsize=sizes["tick"] * 0.8)
            ax_s.tick_params(axis="x", bottom=False, labelbottom=False)
            ax_s.tick_params(axis="y", which="both", labelleft=False)
            ax_s.spines["left"].set_visible(False)
            ax_s.tick_params(axis="y", which="both", left=False)
        # One x label under the pair.
        mid = left + G_JOINT_W + 1.0 + (2.0 + s + G_JOINT_GAP) / 2.0
        fig.text(*_figure_point((mid, y1 + s + 34.0)), xlab, ha="center", va="center",
                 fontsize=sizes["axis"] * 0.85)
    # Colour bars: one per period, on the shared density scale.
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize

    cx0, cy0, cx1, cy1 = G_JOINT_CBAR
    cbar_axes = []
    maps = [a for a in fig.axes if a not in axes_before]
    cy0, cy1 = cy0 - shift, cy1 - shift
    h = cy1 - cy0
    for i, k in enumerate(("pre", "post")):
        top = cy0 + i * (h + 3.0)
        cax = fig.add_axes(_figure_rect((cx0, top, cx1, top + h)), zorder=5)
        cbar_axes.append(cax)
        cb = fig.colorbar(ScalarMappable(Normalize(vmin, vmax), cmaps[k]), cax=cax,
                          orientation="horizontal")
        cb.outline.set_linewidth(0.6)
        cb.solids.set_rasterized(False)   # vector, like the maps
        cb.ax.tick_params(length=2, width=0.6, labelsize=sizes["tick"] * 0.7,
                          labelbottom=(i == 1), labeltop=False, bottom=(i == 1))
        cb.set_ticks([0.0, 0.5, 1.0, 1.5] if vmax > 1.5 else [0.0, 0.5, 1.0])
        fig.text(*_figure_point((cx0 - 4.0, top + h / 2.0)),
                 "Pre" if k == "pre" else "Post", color=colors[k], ha="right",
                 va="center", fontsize=sizes["tick"] * 0.7, weight="bold")
    label = fig.text(*_figure_point((cx1 + 6.0, cy0 + h + 1.5)),
                     "Predictive density\n(rad$^{-1}$)", ha="left", va="center",
                     fontsize=sizes["tick"] * 0.7, linespacing=1.0)
    _check_joint_clear(fig, cbar_axes + [label], maps)


def _check_joint_clear(fig, cbar_parts, maps):
    """Fail if the colour bars (with ticks and labels) touch any j-l axes."""
    r = fig.canvas.get_renderer()
    boxes = [p.get_tightbbox(r) if hasattr(p, "get_tightbbox") else p.get_window_extent(r)
             for p in cbar_parts]
    hits = [(i, j) for i, cb in enumerate(boxes) for j, ax in enumerate(maps)
            if cb.overlaps(ax.get_tightbbox(r))]
    if hits:
        raise RuntimeError(f"j-l colour bar overlaps panel axes: {hits}")
    print(f"j-l colour bars clear of {len(maps)} map/marginal axes "
          f"(incl. ticks and labels)")


#: The g-i panels: x label, curves, polar summaries, step column, log axis.
def _gi_panels(g):
    return (
        ("speed", "Speed (m/s)", g["speed_curves"]["pop"], "speed_rel", "Speed", True),
        ("distance", "Neighbor distance (m)", g["distance_curves"]["pop"], "distance_rel",
         "GroupDistance", True),
        ("align", "Neighbor alignment", g["effects"]["density"], "align_rel",
         "GroupAlignment", False))


#: Page y of the g-i x labels' bottom below the curve axes' bottom (strip
#: 6-38 pt below, tick labels and the label under it).
G_GI_LABEL_BELOW = 78.0
#: Map's top-left corner, the fixed point when the map is scaled.
G_MAP_ORIGIN = (MAP_RECT[0], MAP_RECT[1])


def _group_layout(g):
    """Where g-i end, and the map scale that ends the map level with them.

    Returns ``{"gi_bottom", "map_scale", "shift"}``: the curve axes'
    bottom (:func:`_compact_curve_bottom`), the factor the map (and what
    is drawn on it in page units: callouts, scale bar, north arrow) is
    scaled by about its top-left corner so that it ends at the g-i x
    labels, and how far up the j-l row and the page's bottom move.
    """
    panels = _gi_panels(g)
    top = max(c[3].max() for _, _, curves, *_ in panels for c in curves.values())
    bottom = _compact_curve_bottom(
        [(rect, curves, g[key], logx) for (_, _, curves, key, _, logx), rect
         in zip(panels, G_CURVES)], top)
    map_bottom = bottom + G_GI_LABEL_BELOW
    scale = (map_bottom - MAP_RECT[1]) / (MAP_RECT[3] - MAP_RECT[1])
    return {"gi_bottom": bottom, "top": top, "map_scale": scale,
            "shift": MAP_RECT[3] - map_bottom}


def _map_point(p, scale):
    ox, oy = G_MAP_ORIGIN
    return (ox + scale * (p[0] - ox), oy + scale * (p[1] - oy))


def _map_rect(rect, scale):
    return (*_map_point(rect[:2], scale), *_map_point(rect[2:], scale))


def _curve_xlim(curves, logx):
    """The x limits of a g-i panel (as set when it is drawn)."""
    lo = min(c[0][0] for c in curves.values())
    hi = max(c[0][-1] for c in curves.values())
    return (lo / 1.1, hi * 1.1) if logx else (0.0, 1.0)


def _mini_slots(rel, x0, x1):
    """``[(cx, value, period, density)]``: the g-i polars, ordered by the predictor."""
    items = sorted((val, k, r) for k in ("pre", "post") for val, r in rel[k])
    n = len(items)
    return [(x0 + (i + 0.5) / n * (x1 - x0), val, k, r)
            for i, (val, k, r) in enumerate(items)], n


def _compact_curve_bottom(panels, top):
    """Page y of the g-i curve axes' bottom: as high as the polars allow.

    ``panels`` is ``[(rect, curves, rel, logx)]``. Value ``v`` sits
    ``v / top * G_CURVE_DATA_H`` above the axes' bottom ``y1`` (the curves
    keep one size), and for each polar the highest band (and curve) under
    its width must stay :data:`G_MINI_CLEAR` below it, so each polar sets a
    lowest ``y1``; the largest of them is used for every panel.
    """
    need = []
    for (x0, y0, x1, _), curves, rel, logx in panels:
        lo, hi = _curve_xlim(curves, logx)
        to_data = ((lambda f: np.exp(np.log(lo) + f * (np.log(hi) - np.log(lo))))
                   if logx else (lambda f: lo + f * (hi - lo)))
        slots, n = _mini_slots(rel, x0, x1)
        upper = _upper_period(curves, logx)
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


def _upper_period(curves, logx):
    """The period whose curve is higher where the two periods' ranges end together.

    The polars of that period go in the upper row of g-i, so the rows stack
    like the curves they are tied to. The curves are compared at the top of
    the range both periods cover (where they cross in g, the end the polars'
    leaders reach last).
    """
    hi = min(curves[k][0][-1] for k in ("pre", "post"))
    at = {k: float(np.interp(np.log(hi) if logx else hi,
                             np.log(curves[k][0]) if logx else curves[k][0],
                             curves[k][1])) for k in ("pre", "post")}
    return max(at, key=at.get)


def draw_figure(ctx, *, family="Arial", style="published"):
    """Render the composite to an SVG string (fonts outlined, no text)."""
    import zebra_plots as plots

    if style not in ("published", "companion", "group"):
        raise ValueError(f"Unknown zebra figure style: {style!r}")
    group = style == "group"
    companion = style in ("companion", "group")
    global PAGE_W, PAGE_H
    PAGE_W = G_PAGE_W if group else 900.0
    lay = _group_layout(ctx["group"]) if group else {"map_scale": 1.0, "shift": 0.0}
    ms, shift = lay["map_scale"], lay["shift"]
    PAGE_H = G_PAGE_H - shift if group else 1080.0
    sizes = COMPANION_FS if companion else FS
    polar_grid = ({"grid_color": "0.81", "grid_lw": 0.85} if companion
                  else {"grid_color": POLAR_GRID_COLOR, "grid_lw": POLAR_GRID_LW})
    bar_axes = ({"tick_color": "0.22", "tick_lw": 1.0} if companion
                else {"tick_color": GRID_COLOR, "tick_lw": TICK_LW})
    interval_lw = 1.6 if companion else LW_HDI
    numbers = ctx["numbers"]
    prep = numbers["stats"]
    nT = int(prep["nT"])
    theta = prep["theta"]
    pre, post = plots.PRE_COLOR, plots.POST_COLOR

    rc = {"font.family": family,
          "font.size": sizes["tick"],
          "legend.fontsize": sizes["map_legend"],
          "svg.fonttype": "path",
          "mathtext.fontset": "custom", "mathtext.rm": family,
          "mathtext.it": family, "mathtext.default": "regular",
          "svg.hashsalt": "unwrap-zebra-publication-v1"}
    with mpl.rc_context(rc):
        fig = plt.figure(figsize=(PAGE_W / 72.0, PAGE_H / 72.0), dpi=72)
        fig.patch.set_facecolor("white")

        def page_axes(zorder):
            ax = fig.add_axes([0.0, 0.0, 1.0, 1.0], zorder=zorder)
            ax.set_xlim(0.0, PAGE_W)
            ax.set_ylim(PAGE_H, 0.0)
            ax.axis("off")
            ax.set_facecolor("none")
            return ax

        # -- layer 0: page backing ----------------------------------------
        base = page_axes(0)
        base.set_gid("page-background")
        base.add_patch(Rectangle((0, 0), PAGE_W, PAGE_H,
                                 facecolor="white", edgecolor="none",
                                 zorder=1))
        for rect in (_map_rect(MAP_FRAME_RECT, ms), GRID_BACKING_RECT):
            x0, y0, x1, y1 = rect
            base.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0,
                                     facecolor="white", edgecolor="none",
                                     zorder=2))

        # -- panel a: the escape map ----------------------------------------
        map_ax = fig.add_axes(_figure_rect(_map_rect(MAP_RECT, ms)), aspect="equal",
                              zorder=4)
        # The group style lightens the map: a muted mosaic so the tracks
        # read first, fainter non-focal tracks, and fewer, finer arrows.
        a_scale = G_MAP["arrow_scale"] if group else MAP_ARROW_SCALE
        plots.draw_escape_map(
            map_ax, _muted_mosaic(ctx["img"]) if group else ctx["img"],
            ctx["extent"], ctx["df_pos"],
            ctx["df_bearings"], FOCAL_TRACK,
            arrow_mode="distance",
            arrows_every_m=G_MAP["arrows_every_m"] if group else 5.0,
            arrow_length=12.0,
            tail_width_pt=1.2 * a_scale,
            head_width_pt=6.0 * a_scale,
            head_length_pt=7.5 * a_scale,
            arrow_shrink_pt=2.0 * a_scale,
            arrow_edge_width=(G_MAP["arrow_edge"] if group
                              else 0.7 * MAP_ARROW_SCALE),
            arrow_alpha=1.0 if group else 0.87,
            other_alpha=G_MAP["other_alpha"] if group else 0.7,
            other_lw=G_MAP["other_lw"] if group else 0.8,
            focal_lw=G_MAP["focal_lw"] if group else 2.2,
            other_stride=3, focal_stride=2, frame_max=FRAME_MAX,
            decimate_m=MAP_VERTEX_SPACING_M)
        map_ax.images[0].set_interpolation("none")
        plots._finish_escape_map(
            map_ax, ctx["extent"], PANEL_XLIM, PANEL_YLIM, None,
            "black", G_MAP["focal_lw"] if group else FOCAL_LW, "white", pre, post,
            tight_layout=False, legend_loc="center",
            legend_anchor=G_MAP_LEGEND_ANCHOR if group else MAP_LEGEND_ANCHOR, fancybox=True,
            legend_arrow_size=9 if companion else 8 * MAP_ARROW_SCALE,
            legend_arrow_edge_width=MAP_ARROW_SCALE,
            framealpha=0.85, scale_bar=False, compass=False,
            period_labels=(("Pre-approach", "Post-approach") if group
                           else ("Pre-stimulus", "Post-stimulus")))

        if group:
            _draw_group_panels(fig, ctx["group"], sizes)
            _draw_joint_row(fig, ctx["group"], sizes, shift=shift)
        else:
            # -- panel c: group-level mean direction (polar) -------------------
            ax_c = fig.add_axes(_figure_rect(
                (POLAR_C[0] - POLAR_R_EDGE_PT, POLAR_C[1] - POLAR_R_EDGE_PT,
                 POLAR_C[0] + POLAR_R_EDGE_PT, POLAR_C[1] + POLAR_R_EDGE_PT)),
                projection="polar", zorder=5)
            _style_polar(ax_c, **polar_grid, compass=companion)
            group_lw = 3.0 if companion else LW_GROUP_LOOP
            ax_c.plot(theta, prep["r_group_pre"], color=pre, lw=group_lw)
            ax_c.plot(theta, prep["r_group_post"], color=post, lw=group_lw)
            ax_c.scatter([prep["mu_group_pre_mean"]], [R_DOT],
                         s=MS_GROUP_PRE ** 2, facecolor=pre, edgecolor="none",
                         marker=plots.PRE_MARK, zorder=5)
            ax_c.scatter([prep["mu_group_post_mean"]], [R_DOT],
                         s=MS_GROUP_POST ** 2, facecolor=post, edgecolor="none",
                         marker=plots.POST_MARK, zorder=5)

            # -- panel d: group-level alignment ---------------------------------
            ax_d = fig.add_axes(_figure_rect(BAR_D), zorder=5)
            _style_bar(ax_d, **bar_axes)
            ax_d.set_xlim(-0.5, 1.5)
            ax_d.set_ylim(0.0, 1.0)
            ax_d.set_xticks([0.0, 1.0])
            ax_d.set_xticklabels(["Pre", "Post"])
            ax_d.set_yticks([0.0, 0.5, 1.0])
            ax_d.set_ylabel("Mean resultant length", labelpad=10, fontsize=sizes["axis"])
            ax_d.vlines(0.0, prep["R_group_pre_lo"], prep["R_group_pre_hi"],
                        color=pre, lw=interval_lw, alpha=0.95, zorder=2)
            ax_d.vlines(1.0, prep["R_group_post_lo"], prep["R_group_post_hi"],
                        color=post, lw=interval_lw, alpha=0.95, zorder=2)
            ax_d.scatter([0.0], [prep["R_group_pre_mean"]], s=MS_GROUP_PRE ** 2,
                         facecolor=pre, edgecolor="none", marker=plots.PRE_MARK,
                         zorder=3)
            ax_d.scatter([1.0], [prep["R_group_post_mean"]], s=MS_GROUP_POST ** 2,
                         facecolor=post, edgecolor="none",
                         marker=plots.POST_MARK, zorder=3)

            # -- panel e: individual-level mean directions (polar) --------------
            ax_e = fig.add_axes(_figure_rect(
                (POLAR_E[0] - POLAR_R_EDGE_PT, POLAR_E[1] - POLAR_R_EDGE_PT,
                 POLAR_E[0] + POLAR_R_EDGE_PT, POLAR_E[1] + POLAR_R_EDGE_PT)),
                projection="polar", zorder=5)
            _style_polar(ax_e, **polar_grid, compass=companion)
            for j in range(nT):
                ax_e.plot(theta, prep["r_ind_pre"][j], color=pre, lw=LW_IND_LOOP,
                          alpha=IND_LOOP_ALPHA)
                ax_e.plot(theta, prep["r_ind_post"][j], color=post,
                          lw=LW_IND_LOOP, alpha=IND_LOOP_ALPHA)
            for m_pre, m_post in zip(prep["emp_mu_pre"], prep["emp_mu_post"]):
                if not np.isnan(m_pre):
                    ax_e.scatter([m_pre], [R_DOT], s=MS_EMP_PRE ** 2,
                                 facecolor=pre, edgecolor="none",
                                 marker=plots.PRE_MARK, zorder=5)
                if not np.isnan(m_post):
                    ax_e.scatter([m_post], [R_DOT], s=MS_EMP_POST ** 2,
                                 facecolor=post, edgecolor="none",
                                 marker=plots.POST_MARK, zorder=5)

            # -- panel f: individual-level concentration -------------------------
            ax_f = fig.add_axes(_figure_rect(BAR_F), zorder=5)
            _style_bar(ax_f, **bar_axes)
            ax_f.set_xlim(-0.5, 1.5)
            ax_f.set_ylim(0.0, 1.0)
            ax_f.set_xticks([0.0, 1.0])
            ax_f.set_xticklabels(["Pre", "Post"])
            ax_f.set_yticks([0.0, 0.5, 1.0])
            ax_f.set_ylabel("Mean resultant length", labelpad=10, fontsize=sizes["axis"])
            rng = np.random.default_rng(JITTER_SEED)
            delta = rng.normal(0.0, JITTER_SD, size=nT)
            for j in range(nT):
                ax_f.plot([delta[j], 1.0 + delta[j]],
                          [prep["R_ind_pre_mean"][j],
                           prep["R_ind_post_mean"][j]],
                          color="0.60" if companion else "black",
                          lw=0.8 if companion else LW_PAIRED, zorder=0)
            for j in range(nT):
                lo, hi = prep["R_ind_pre_hdi"][j]
                ax_f.vlines(delta[j], lo, hi, color=pre, lw=interval_lw, zorder=1)
                ax_f.scatter([delta[j]], [prep["R_ind_pre_mean"][j]],
                             s=MS_CONC_PRE ** 2, facecolor=pre, edgecolor="none",
                             marker=plots.PRE_MARK, zorder=2)
            for j in range(nT):
                lo, hi = prep["R_ind_post_hdi"][j]
                ax_f.vlines(1.0 + delta[j], lo, hi, color=post, lw=interval_lw,
                            zorder=1)
                ax_f.scatter([1.0 + delta[j]], [prep["R_ind_post_mean"][j]],
                             s=MS_CONC_POST ** 2, facecolor=post, edgecolor="none",
                             marker=plots.POST_MARK, zorder=2)


        # -- overlay: insets, scale bar, north arrow, legend, text ----------
        overlay = page_axes(10)
        # resolve the aspect-adjusted map box before mapping page points
        fig.canvas.draw()
        for key in ("pre", "post"):
            spec = INSET_PRE if key == "pre" else INSET_POST
            if group:
                spec = dict(spec, **G_INSETS[key])
                spec = dict(spec, center=_map_point(spec["center"], ms), r=spec["r"] * ms,
                            side=spec["side"] * ms,
                            arrow=tuple(_map_point(p, ms) for p in spec["arrow"]))
            _draw_inset(map_ax, overlay, fig, key, spec,
                        ctx["anchors"][key],
                        pre if key == "pre" else post,
                        body_arrow=not group,
                        cone_lw=(G_MAP["cone_lw"] if group else
                                 1.75 if companion else CONE_LW),
                        ring_lw=(G_MAP["ring_lw"] if group else
                                 3.0 if companion else RING_LW),
                        halo_lw=G_MAP["halo_lw"] if group else 0.0)
            if group:
                _draw_frame_inset(fig, key, spec, ctx["frame_insets"][key],
                                  pre if key == "pre" else post)

        for (x, y, w, h), col in zip(SCALE_RECTS, SCALE_RECT_COLORS):
            # Scaled with the map, so the bar still spans 20 m.
            (x, y), w, h = _map_point((x, y), ms), w * ms, h * ms
            overlay.add_patch(Rectangle((x, y), w, h, facecolor=col,
                                        edgecolor="black", linewidth=1.2,
                                        zorder=8))
        overlay.text(*_map_point(SCALE_LABEL, ms), "20 m",
                     ha="center", va="center", fontsize=sizes["scale"],
                     color="black", zorder=8)
        overlay.text(*_map_point((NORTH_X, NORTH_Y), ms), "N", ha="center", va="center",
                     fontsize=sizes["north"], color="black", zorder=8)
        overlay.add_patch(FancyArrowPatch(
            _map_point((NORTH_X, NORTH_BASE_Y), ms), _map_point((NORTH_X, NORTH_TIP_Y), ms),
            arrowstyle=ArrowStyle.Simple(head_length=NORTH_HEAD_LEN * ms,
                                         head_width=NORTH_HEAD_WIDTH * ms,
                                         tail_width=NORTH_TAIL_WIDTH * ms),
            mutation_scale=1.0, shrinkA=0, shrinkB=0,
            facecolor="black", edgecolor="black", linewidth=MAP_ARROW_SCALE,
            joinstyle="miter", zorder=8))

        if group:
            pass  # periods are labelled in panel d
        elif companion:
            handles = [
                Line2D([], [], color=col, lw=2.7, marker=marker,
                       markersize=7, markeredgewidth=0, label=label)
                for col, marker, label in (
                    (pre, plots.PRE_MARK, "Pre-approach" if group else "Pre"),
                    (post, plots.POST_MARK, "Post-approach" if group else "Post"))
            ]
            key = overlay.legend(handles=handles, loc="center",
                                 bbox_to_anchor=(0.71, 0.026 if group else 0.022),
                                 ncols=2, frameon=False,
                                 fontsize=sizes["bottom_legend"],
                                 title=None,
                                 title_fontsize=sizes["bottom_legend"],
                                 borderpad=0.1, labelspacing=0.2)
        else:
            bx0, by0, bx1, by1 = LEGEND_BOX
            overlay.add_patch(FancyBboxPatch(
                (bx0, by0), bx1 - bx0, by1 - by0,
                boxstyle="round,pad=0,rounding_size=6.0", mutation_aspect=1.0,
                facecolor="white", edgecolor=LEGEND_EDGE, linewidth=2.5,
                zorder=8))
            for (x0, ya, x1, yb), col in zip((LEGEND_PRE_LINE,
                                              LEGEND_POST_LINE), (pre, post)):
                overlay.plot([x0, x1], [ya, yb], color=col, lw=4.0,
                             solid_capstyle="butt", zorder=9)
            x, y, w, h = LEGEND_PRE_MARK
            overlay.add_patch(Rectangle((x, y), w, h, facecolor=pre,
                                        edgecolor="none", zorder=9))
            x, y, d, _ = LEGEND_POST_MARK
            overlay.add_patch(Circle((x + d / 2, y + d / 2), d / 2,
                                     facecolor=post, edgecolor="none", zorder=9))
            for text, tx, ty in LEGEND_TEXTS:
                overlay.text(tx, ty, text, ha="center", va="center",
                             fontsize=sizes["bottom_legend"], color="black",
                             zorder=9)

        if group:
            for text, tx, ty in [(t, x, y - shift if y > 1000 else y)
                                 for t, x, y in G_HEADINGS]:
                overlay.text(tx, ty, text, ha="left", va="center",
                             fontsize=sizes["title"], weight="bold",
                             color="black", zorder=9)
            for text, tx, ty in G_COLUMN_TITLES:
                overlay.text(tx, ty, text, ha="center", va="center",
                             fontsize=sizes["title"], weight="bold",
                             linespacing=1.1, color="black", zorder=9)
        for index, (text, tx, ty) in enumerate([] if group else TITLES):
            if companion:
                ty = (371.0, 727.0)[index // 2]
            overlay.text(tx, ty, text, ha="center",
                         va="top" if companion else "center",
                         fontsize=sizes["title"], color="black",
                         weight="bold" if companion else "normal",
                         linespacing=1.05, zorder=9)
        letters = ([(c, x, y - shift if c in "jkl" else y, col)
                    for c, x, y, col in G_LETTERS] if group else LETTERS)
        for character, lx, ly, color in letters:
            if companion and not group and character in "cdef":
                ly = 380.0 if character in "cd" else 736.0
                if character in "df":
                    lx = 649.1
            overlay.text(lx, ly, character + ".", ha="left", va="center",
                         fontsize=sizes["letter"], weight="bold", color=color,
                         zorder=9)
        if group:
            angle_labels = []
        elif companion:
            angle_labels = [(text, cx + dx, cy + dy)
                            for cx, cy in (POLAR_C, POLAR_E)
                            for text, dx, dy in COMPASS_LABELS]
        else:
            angle_labels = DEGREE_LABELS_C + DEGREE_LABELS_E
        for text, tx, ty in angle_labels:
            overlay.text(tx, ty, text, ha="center", va="center",
                         fontsize=sizes["degree"], color="black", zorder=9)
        if not companion:
            for text, tx, ty in RADIAL_LABEL_C + RADIAL_LABEL_E:
                overlay.text(tx, ty, text, ha="center", va="center",
                             fontsize=sizes["radial"], color="black", zorder=9)

        buffer = io.StringIO()
        fig.savefig(buffer, format="svg",
                    metadata={"Date": None,
                              "Creator":
                                  "unwrap zebra_publication_figure.py"})
        plt.close(fig)
    caption = (group_caption(ctx["group"]) if group else
               COMPANION_CAPTION if companion else CAPTION)
    return _embed_artwork(buffer.getvalue(), ctx, caption=caption, inset_photos=not group,
                          map_scale=ms,
                          photo_rect=G_PHOTO_RECT if group else PHOTO_RECT)


# ---------------------------------------------------------------------------
# PDF export helpers
# ---------------------------------------------------------------------------
_PDF_ID_RE = re.compile(rb"/ID\[<([0-9A-Fa-f]{32})>"
                        rb"<([0-9A-Fa-f]{32})>\]")
# MuPDF writes each /ID slot as a hex string, but when the random bytes
# allow it, it writes a slot as a literal string instead, e.g.
# ``/ID[<C291...>(2ywf\250...)]``. Match either form in either slot.
_PDF_ID_SLOT = rb"(?:<[0-9A-Fa-f]*>|\((?:\\.|[^\\)])*\))"
_PDF_ANY_ID_RE = re.compile(rb"/ID\[" + _PDF_ID_SLOT + rb"\s*" + _PDF_ID_SLOT
                            + rb"\]", re.DOTALL)
# The hashed base zeroes everything between the outer brackets of the
# hex array, ``<`` + 66 zeros + ``>``, as earlier exports did.
_ZEROED_ID = b"/ID[<" + b"0" * 66 + b">]"


def _stabilize_pdf_id(data):
    """Pin the trailer /ID array to a content-derived hash.

    MuPDF derives the /ID from write-time details, the last
    non-deterministic bytes of the export. Both slots are set to the
    16-byte (slot-width) truncation of the SHA-256 of the document
    with the ID array zeroed, so the file is a
    pure function of its content.

    MuPDF sometimes writes a slot as a literal string rather than hex.
    The array is then rewritten in hex, which can change its length.
    That is only safe in a classic trailer dictionary, which follows the
    cross-reference table, so no byte offset in the file points past it.
    """
    matches = _PDF_ANY_ID_RE.findall(data)
    if len(matches) != 1:
        raise ValueError(f"expected one trailer /ID, found {len(matches)}")
    m = _PDF_ANY_ID_RE.search(data)
    resized = _PDF_ID_RE.fullmatch(m.group(0)) is None
    if resized:
        trailer = data.rfind(b"trailer")
        startxref = data.rfind(b"startxref")
        if not (0 <= trailer < m.start() and m.end() <= startxref):
            raise ValueError(
                "a literal-string /ID outside the trailer dictionary "
                "cannot be resized safely")
    head, tail = data[:m.start()], data[m.end():]
    base = head + _ZEROED_ID + tail
    digest = hashlib.sha256(base).hexdigest()[:32].upper().encode("ascii")
    out = head + b"/ID[<" + digest + b"><" + digest + b">]" + tail
    if not resized and len(out) != len(data):
        raise ValueError("ID stabilisation changed the byte length")
    return out


def restore_pdf_source_images(pdf_path, svg):
    """Restore each SVG JPEG only to a PDF image with identical decoded pixels.

    CairoSVG stores decoded RGB pixels in the PDF. Matching those pixels
    before copying the JPEG stream preserves every placement and clip,
    including rotated crops and the orientation of the mosaic.
    """
    import pymupdf as fitz
    from PIL import Image

    with fitz.open(pdf_path) as doc:
        page = doc[0]
        rasters = {}
        for row in page.get_images(full=True):
            pix = fitz.Pixmap(doc, row[0])
            key = (pix.width, pix.height, hashlib.sha256(pix.samples).digest())
            rasters.setdefault(key, set()).add(row[0])

        scratch = doc.new_page()
        used = set()
        for el in ET.fromstring(svg).iter("{" + SVG_NS + "}image"):
            mime, encoded = el.get(XLINK).split(",", 1)
            if mime != "data:image/jpeg;base64":
                raise ValueError("Expected an embedded JPEG in the zebra figure")
            data = base64.b64decode(encoded)
            with Image.open(io.BytesIO(data)) as im:
                key = (*im.size, hashlib.sha256(im.convert("RGB").tobytes()).digest())
            targets = rasters.get(key)
            if not targets:
                raise ValueError("No PDF raster matches the decoded SVG JPEG")
            src = scratch.insert_image(fitz.Rect(0, 0, 1, 1), stream=data)
            for dst in targets:
                doc.xref_copy(src, dst)
                doc.xref_set_key(dst, "Interpolate", "true")
            used.update(targets)
        if used != {xref for targets in rasters.values() for xref in targets}:
            raise ValueError("PDF contains an unexpected raster")
        doc.delete_page(-1)
        doc.set_metadata(dict(doc.metadata, creationDate="", modDate=""))
        data = doc.tobytes(garbage=4, deflate=True)
    pdf_path.write_bytes(_stabilize_pdf_id(data))


def _html_page(svg, *, caption):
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
    restore_pdf_source_images(stem.with_suffix(".pdf"), svg)
    with fitz.open(stem.with_suffix(".pdf")) as document:
        document[0].get_pixmap(matrix=fitz.Matrix(PREVIEW_SCALE, PREVIEW_SCALE)).save(
            str(stem.with_suffix(".png")))
    caption = metadata.get("caption", CAPTION)
    stem.with_suffix(".html").write_text(_html_page(svg, caption=caption))
    metadata["outputs_sha256"] = {s: sha256(stem.with_suffix(s))
                                  for s in (".svg", ".pdf", ".png",
                                            ".html")}
    stem.with_suffix(".json").write_text(json.dumps(metadata, indent=2) + "\n")
    return stem


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------
def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Rebuild the zebra escape publication figure from the "
                    "saved fit and pinned data (no sampling).")
    parser.add_argument("--data-root", type=Path,
                        default=ROOT / ".cache/zebra-figure" / DATA_REVISION)
    parser.add_argument("--download", action="store_true",
                        help="fetch any missing pinned unwrap-data files")
    parser.add_argument("--output-dir", type=Path,
                        help="export directory (default: assets/zebra-publication "
                             "or assets/zebra-companion, depending on style)")
    parser.add_argument("--style", choices=("published", "companion", "group"),
                        default="published",
                        help="published reference, companion styling, or the "
                             "step-level group models (panels c-i)")
    parser.add_argument("--group-fit-dir", type=Path,
                        help="directory with the zebra_masked5m_M0..M4 fit caches "
                             "(default: <data-root>/fit_cache)")
    parser.add_argument("--cache-dir", type=Path,
                        default=ROOT / ".cache/zebra-figure/summaries",
                        help="where the group style keeps the summaries it "
                             "computes from the fits; they are recomputed when "
                             "the fits, the data or the code change")
    parser.add_argument("--no-cache", action="store_true",
                        help="compute every summary again and store nothing")
    parser.add_argument("--font-dir", type=Path,
                        help="directory of licensed font files")
    parser.add_argument("--font-family", default="Arial")
    args = parser.parse_args(argv)

    fonts = resolve_fonts(args.font_dir, args.font_family)
    root = prepare_inputs(args.data_root, download=args.download)
    artwork = check_assets()
    ctx = build_context(root, group=args.style == "group",
                        group_fit_dir=args.group_fit_dir,
                        cache_dir=None if args.no_cache else args.cache_dir)

    # the notebook's convergence gate on the cached fit (same read as
    # zebra_escape.ipynb): no estimate may be flagged on bulk ESS or R-hat
    from unwrap.circular import circular_summary
    summary_df = circular_summary(
        ctx["idata"],
        var_names=["Intercept", "PostStimulus", "1|Track_kappa", "1|Track",
                   "PostStimulus|Track_kappa", "PostStimulus|Track",
                   "kappa_Intercept", "kappa_PostStimulus",
                   "kappa_1|Track_sigma", "kappa_1|Track",
                   "kappa_PostStimulus|Track_sigma",
                   "kappa_PostStimulus|Track"],
        # Every mean-direction term is an angle, the per-zebra post-stimulus
        # offsets included: circular R-hat and ESS, which ignore whole turns.
        circ_var_names=["Intercept", "PostStimulus", "1|Track",
                        "PostStimulus|Track"],
    )
    flagged = len(summary_df[(summary_df["ess_bulk"] < 400)
                             | (summary_df["r_hat"] > 1.01)])
    if flagged:
        raise ValueError(
            f"{flagged} cached-fit estimates fail the notebook convergence "
            f"gate (bulk ESS < 400 or R-hat > 1.01)")

    svg = draw_figure(ctx, family=args.font_family, style=args.style)
    post = ctx["idata"].posterior
    numbers = ctx["numbers"]
    metadata = {
        "figure": "zebra_circ_stats_figure",
        "style": args.style,
        "layout": ("Published 900 x 1080-point composite geometry, measured "
                   "from the reference PDF (see ZEBRA_FIGURE.md)"),
        "data_repository": "jgraving/unwrap-data",
        "data_revision": DATA_REVISION,
        "panel_a_revision": PANEL_A_REVISION,
        "inputs_sha256": INPUT_HASHES,
        "code_revision": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "python": platform.python_version(),
        "font_family": args.font_family,
        "fonts": fonts,
        "packages": {name: importlib.metadata.version(name) for name in
                     ("numpy", "scipy", "pandas", "matplotlib", "xarray",
                      "h5netcdf", "h5py", "arviz", "cairosvg", "pymupdf")},
        "posterior_chains": int(post.sizes["chain"]),
        "posterior_draws_per_chain": int(post.sizes["draw"]),
        "fit_meta": ctx["fit_meta"],
        "divergences": ctx["divergences"],
        "convergence": fit_diagnostics(ctx["idata"]),
        "notebook_gate_flagged_rows": 0,
        "map_window": {"observation": OBS, "focal_track": FOCAL_TRACK,
                       "frame_max": FRAME_MAX,
                       "xlim": list(PANEL_XLIM), "ylim": list(PANEL_YLIM),
                       "mosaic_qlim": list(MOSAIC_YLIM),
                       "mosaic_max_side_px": MOSAIC_MAX_SIDE_PX,
                       "mosaic_embed_side_px": MOSAIC_EMBED_SIDE,
                       "trajectory_vertex_spacing_m": MAP_VERTEX_SPACING_M},
        "artwork": artwork,
        "inset_layout": {"pre": INSET_PRE, "post": INSET_POST},
        "inset_anchors": ctx["anchors"],
        "inset_anchor_note": (
            "Anchor frames back-solved from the published callout cone "
            "apexes: frame 17623 sits ~7.8 m from the apex fitted to the "
            "paper's pre-cone, frame 80780 ~5 m from the post-cone apex "
            "at the path bend. The paper's hand-drawn cone lines deviate "
            "2.5-4 degrees from the exact tangents from the anchor "
            "positions. Measured compass bearings are recorded in inset_anchors. "
            "The two inset arrows follow the animals in the rotated photographs "
            "as drawn in the reference."),
        "scare_frame_note": SCARE_FRAME_NOTE,
        "summary_numbers": {k: v for k, v in numbers.items()
                            if k != "stats"},
        "caption": {"companion": COMPANION_CAPTION,
                    "group": (group_caption(ctx["group"])
                              if args.style == "group" else None)}.get(args.style, CAPTION),
    }
    if args.style == "group":
        g = ctx["group"]
        metadata["group_models"] = {
            "fit_revision": GROUP_FIT_REVISION,
            "fit_revision_m3": {"branch": GROUP_FIT_M3_BRANCH,
                                "commit": GROUP_FIT_M3_REVISION},
            "fit_sha256": ctx["group"]["fit_sha256"],
            "gates": g["gates"],
            "n_steps": int(len(g["df"])),
            "loio": g["loo"][["model", "elpd_loio", "se", "delta_elpd",
                              "se_delta", "pareto_k_max", "n_k_over_0.7"]]
                    .to_dict(orient="records"),
            "relative_mean_direction_deg": {
                k: [float(np.rad2deg(v)) for v in g["rel"][f"mu_pop_{k}"]]
                for k in ("pre", "post")},
            "observed_relative_mean_direction_deg": {
                k: float(np.rad2deg(g["rel"][f"emp_pop_{k}"])) for k in ("pre", "post")},
            "approach_decomposition": {
                "stat": g["decomposition"]["stat"],
                "levels": {k: dict(zip(("mean", "hdi_low", "hdi_high"), map(float, v)))
                           for k, v in g["decomposition"]["R"].items()},
                "contributions": g["decomposition"]["contrib"].to_dict("records")},
            "log_kappa_effects": [
                {"term": t, "mean": m, "hdi_low": lo, "hdi_high": hi}
                for t, m, lo, hi in g["effects"]["effects"]],
            "population_alignment_curve": {
                k: dict(zip(("grid", "mean", "low", "high"),
                            ([float(v) for v in a] for a in g["effects"]["curves"][k])))
                for k in ("pre", "post")},
            "kappa_ratio_post_pre": dict(zip(
                ("grid", "mean", "low", "high"),
                ([float(v) for v in a] for a in g["effects"]["ratio"]))),
            "predictive_density_at_group_direction": {
                k: dict(zip(("grid", "mean", "low", "high"),
                            ([float(v) for v in a] for a in g["effects"]["density"][k])))
                for k in ("pre", "post")},
            "predictive_density_difference_post_minus_pre": dict(zip(
                ("grid", "mean", "low", "high"),
                ([float(v) for v in a] for a in g["effects"]["density_diff"]))),
            "observed_density_bins_15deg": g["bins"].to_dict(orient="records"),
        }
    if args.style == "companion":
        group = numbers["group_mean_direction_deg"]
        individual = numbers["empirical_mean_direction_deg"]
        metadata["plotted_compass_bearings_deg"] = {
            "group_mean": {phase: (90.0 - angle) % 360.0
                           for phase, angle in group.items()},
            "individual_observed_mean": {
                phase: [None if angle is None else (90.0 - angle) % 360.0
                        for angle in angles]
                for phase, angles in individual.items()},
        }
    output_dir = args.output_dir
    if output_dir is None:
        output_dir = ROOT / "assets" / {
            "companion": "zebra-companion",
            "group": "zebra-group-publication"}.get(args.style, "zebra-publication")
    stem = write_outputs(output_dir, ctx, svg, metadata, family=args.font_family)
    print(f"Wrote SVG, PDF, PNG, HTML and provenance JSON: {stem}")


if __name__ == "__main__":
    main()
