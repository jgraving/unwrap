"""Paper figures of the zebra group-escape study, one CLI::

    python notebooks/zebra_group_escape/figures.py [composite] --data-root DIR --group-fit-dir DIR ...
    python notebooks/zebra_group_escape/figures.py supplements --output-dir DIR ...

``composite`` (the default) rebuilds the paper's zebra figure from
stored data only: the aerial mosaic, the posture trajectories, the per-frame
bearings, two drone frames, and the five step-level group fits of the
notebook, all pinned to ``jgraving/unwrap-data`` revisions with SHA-256
checksums. Nothing is sampled, refit, or downloaded outside those revisions.

* a  the escape map (mosaic, trajectories, distance-placed orientation
     arrows) with two circular callouts of real drone frames and the
     postures on them, drawn by the ``draw_escape_map`` stack of ``plots``;
* b  one step's predictors from the pose data (outlined poses, 3 nearest);
* c-l  the step-level group models (see :data:`GROUP_CAPTION`), from
     summaries of the fits computed by ``posthoc`` (cached on disk, see
     ``summary_cache``; JAX is used when it is installed, on a GPU if there
     is one).

Every fit must pass the notebook's convergence gate (zero divergences,
bulk ESS >= 400 and R-hat <= 1.01 on every estimate) before anything is
drawn. Exports: SVG (fonts outlined), PDF (the JPEG sources restored to
their image objects), a PNG preview rendered from the PDF, self-contained
HTML with the caption, and a provenance JSON recording fonts, package
versions, input hashes and the numerical summaries.

``supplements`` draws two supplementary figures from the "+ neighbor
alignment" fit (see the section of that name below).

Run from the repository root; see ``FIGURE.md`` in this folder for
provenance.
"""
from __future__ import annotations

import argparse
import base64
import os
import hashlib
import importlib.metadata
import io
import json
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
from contextlib import contextmanager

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
from unwrap.pinned import check_files, sha256
from unwrap.plots import register_pinned_fonts, resolve_fonts

HERE = Path(__file__).resolve().parent
NB = HERE.parent
ROOT = NB.parent
if str(NB) not in sys.path:
    sys.path.insert(0, str(NB))  # the study package
ASSETS = NB / "assets" / "zebra_publication"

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
# Layout, in page points, origin top-left (the published composite's,
# measured from the reference PDF and widened; see FIGURE.md).
# ---------------------------------------------------------------------------
PAGE_W, PAGE_H = 900.0, 1080.0
#: Page point at the figure's top-left corner: (0, 0) for the composite; the
#: standalone panels (:func:`_page`) draw a window of the page.
PAGE_X0, PAGE_Y0 = 0.0, 0.0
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
ANCHOR_WINDOW_FRAMES = 15       # +/- 0.5 s at 30 fps
#: The callouts show real drone frames of the focal zebra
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
#: Callout circles: larger than the published figure's so the
#: postures read (page pt; the post circle is nudged up off the track).
G_INSETS = {"pre": dict(center=(115.04, 331.45), r=92.0),
            "post": dict(center=(115.04, 735.0), r=92.0)}
#: Earlier and later poses drawn behind and ahead of each callout zebra, as
#: in b: two poses each way, every 24 frames (30 fps; 0.8 s apart, 1.6 s
#: either side) around 13100 (a fast walk) and 76470 (the group walking,
#: packed, after the approach), so each trail is five poses about as far
#: apart as b's five through the step. The nearer pose is fainter than the
#: current one and the farther fainter still. Later poses past the end of a
#: track are left out. Before the approach the neighbours barely move, so
#: only the focal trail is drawn.
G_GHOST_STEP = {"pre": 24, "post": 24}
G_GHOST_N = 2
G_GHOST_NEIGHBORS = {"pre": False, "post": True}
#: Callout poses, drawn as b's outlines (:func:`_pose_outline`): the current
#: poses filled white with a dark edge, the focal zebra's edge in the period
#: colour; earlier and later poses fainter, the focal zebra's filled with a
#: pale tint of the period colour, the neighbours' edge only (line widths in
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
G_MAP = dict(arrows_every_m=8.0, arrow_scale=1.2, arrow_edge=0.9,
             other_alpha=0.75, other_lw=0.6, focal_lw=1.8,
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
    "frame 72703. The map splits pre- and post-approach arrows at the "
    "scare_frames.csv frame (72703), the frame the models use."
)


# ---------------------------------------------------------------------------
# Panels c-l: the step-level group models
# ---------------------------------------------------------------------------
#: The five cached step-level fits of zebra_group_escape.ipynb ("Approach only", "Self",
#: "+ neighbor speed", "+ others' motion", "+ neighbor alignment") on 5 m steps, pooled over the
#: four flights, on a log kappa link: every concentration predictor (own
#: speed, neighbor speed, neighbor distance, neighbor alignment) has an
#: approach interaction and a per-zebra slope, and focal speed also enters as
#: a quadratic (tracking glitches masked, see ``data.mask_glitches``). They
#: are read from ``--group-fit-dir`` (default: ``<data-root>/fit_cache``);
#: nothing is refit, and the files are checked against these hashes. The
#: earlier all-neighbor fits (``zebra_masked5m_M0..M4``, log1p) are in
#: unwrap-data (jgraving/unwrap-data#26 and the branch zebra-masked5m-m3).
#: The default fits take their group predictors from each step's 3 nearest
#: neighbors (``data.NEIGHBOR_K``) and enter own speed, neighbor speed (a
#: shifted geometric mean, ``data.NEIGHBOR_DISPLACEMENT_SHIFT_M``) and
#: neighbor distance on the log scale, with own speed as a straight line
#: and neighbor alignment as the angular spread of their headings
#: (``zebra_masked5m_k3_log_lin_spread_M0..M4``), sampled at unwrap 4d7c22a
#: on 161 (seed 42, 4 x 2,000 draws, target_accept
#: 0.95) and pinned in jgraving/unwrap-fits (:data:`GROUP_FIT_REPO`)
#: (:data:`GROUP_FIT_REVISION`; all five, so
#: ``GROUP_FIT_M3_REVISION`` is the same commit). The earlier
#: ``zebra_masked5m_k3_M0..M4`` (log1p, arithmetic-mean neighbor speed) are
#: in unwrap-data 10b10ab.
GROUP_FIT_PREFIX = "zebra_masked5m_k3_log_lin_spread"
GROUP_FIT_REPO = "jgraving/unwrap-fits"
GROUP_FIT_REVISION = "4985ac2550699f78043814232555b890acdeb960"
GROUP_FIT_M3_REVISION = "4985ac2550699f78043814232555b890acdeb960"
GROUP_FIT_M3_BRANCH = "main"
GROUP_FIT_HASHES = {
    "zebra_masked5m_k3_log_lin_spread_M0.meta.json":
        "cb856d562b98db3109e032f14ad59540688b6536df92a57cdd3380e989ae4a39",
    "zebra_masked5m_k3_log_lin_spread_M0.nc":
        "8b2cdae064550a2dc27df6258784633f489fc927a4f3a41a0b9936633dd98476",
    "zebra_masked5m_k3_log_lin_spread_M1.meta.json":
        "afa8ef01b0bc7ef3e71d1d7786591be2281ec349b97f984f88e26d6a54bc8381",
    "zebra_masked5m_k3_log_lin_spread_M1.nc":
        "7c31c60480dd56b70a0519d16d2caecb587505d13215a4b1415df6c2be2d5097",
    "zebra_masked5m_k3_log_lin_spread_M2.meta.json":
        "c597a0c6368228e475543eb0baee610431733f173c001c925ff0e130a96f01a7",
    "zebra_masked5m_k3_log_lin_spread_M2.nc":
        "1962e298e46a85f25941aaecf2d386efe38870b26744462c8da703ffd017c977",
    "zebra_masked5m_k3_log_lin_spread_M3.meta.json":
        "82dcdb6679208cd418c6e0148350d072826e619dbb01c52aea334cbad2558da5",
    "zebra_masked5m_k3_log_lin_spread_M3.nc":
        "06f230e87ce7f4e1504780d4f2931fc0b8d45a2da0728c4cffcf4a82d3c39dfe",
    "zebra_masked5m_k3_log_lin_spread_M4.meta.json":
        "448e6f672924d66e5d680826151a677b329e01ed0d91ee0e89f8c095c7496d65",
    "zebra_masked5m_k3_log_lin_spread_M4.nc":
        "6a3c0e3a23864972835f3a2ab7e7d811040d449a8e1f72649eaec052a5fa40c5",
}
#: The all-neighbor fits (``UNWRAP_ZEBRA_NEIGHBOR_K=all``; the sensitivity
#: analysis) with the same log-scale, linear-speed predictors, pinned in
#: unwrap-fits (all five in one commit):
GROUP_FIT_PREFIX_ALL = "zebra_masked5m_log_lin_spread"
GROUP_FIT_REVISION_ALL = "4985ac2550699f78043814232555b890acdeb960"
GROUP_FIT_M3_BRANCH_ALL = "main"
GROUP_FIT_M3_REVISION_ALL = "4985ac2550699f78043814232555b890acdeb960"
GROUP_FIT_HASHES_ALL = {
    "zebra_masked5m_log_lin_spread_M0.meta.json":
        "8ad727f0f038464242a19395ef0b131379286d21087dfb36f0cce9c25f536335",
    "zebra_masked5m_log_lin_spread_M0.nc":
        "7517a2176048136ab5d0575287a6bba8e6b32cdbf30746bf42ffba3780507c16",
    "zebra_masked5m_log_lin_spread_M1.meta.json":
        "04cea83f973d5cf92bb51bec89842c5ffd7a860593f2678e4c9a265604ce7dcb",
    "zebra_masked5m_log_lin_spread_M1.nc":
        "3f9981ef995c5f1be345402a695f40debca045ab78b97a473f770b9f69400043",
    "zebra_masked5m_log_lin_spread_M2.meta.json":
        "47b86a2a8b6ac22d4f5e358d9bf7b0bdd9452097f1e3c31906089d4cd729295f",
    "zebra_masked5m_log_lin_spread_M2.nc":
        "dc6fc7651f47294e533e79d552d553a05b229fdf538f815ef544fbf765c96c94",
    "zebra_masked5m_log_lin_spread_M3.meta.json":
        "58f542b1a758206cf654ad9894a742da97c98c6f4a773def7797dba222248aa0",
    "zebra_masked5m_log_lin_spread_M3.nc":
        "f62da9637d674bcd05e89815ad29bda5e6e83e6486e6ea84f03c35bcf4b6025c",
    "zebra_masked5m_log_lin_spread_M4.meta.json":
        "835242ce9d80183457516e3f17bc48b377cc3e608580d6ede263e113ac6eb264",
    "zebra_masked5m_log_lin_spread_M4.nc":
        "e27d68b80cf187c8b90430a8f905e866f16476930bc5c3797f759dfe3e152e01",
}
if os.environ.get("UNWRAP_ZEBRA_NEIGHBOR_K", "").strip().lower() == "all":
    GROUP_FIT_PREFIX, GROUP_FIT_REVISION = GROUP_FIT_PREFIX_ALL, GROUP_FIT_REVISION_ALL
    GROUP_FIT_M3_REVISION, GROUP_FIT_HASHES = GROUP_FIT_M3_REVISION_ALL, GROUP_FIT_HASHES_ALL
    GROUP_FIT_M3_BRANCH = GROUP_FIT_M3_BRANCH_ALL
#: Flight whose compass directions panels e-h show (the mapped flight).
GROUP_DIRECTION_OBS = "observation088"
GROUP_GRID_CX = 624.1                     # centre of the right-hand grid
#: a: the species photograph, an inset in the map's top-right corner
#: (unscaled map page coordinates; scaled with the map), showing the
#: crop G_PHOTO_CROP of the photograph (x0, y0, x1, y1 as image fractions;
#: same aspect as the inset).
G_PHOTO_INSET = (238.0, 14.0, 357.0, 98.0)
G_PHOTO_CROP = (0.15, 0.0, 0.95, 0.85)
#: b: how one step's predictors come from the pose data. The pre-approach
#: callout frame of a, the focal zebra's 5 m step through it, and four
#: tiles zoomed on the focal zebra and its 3 nearest neighbors.
G_STEP_FRAME = 13100
G_STEP_POSE_RECT = (350.0, 40.0, 478.0, 168.0)   # pose data (page pt)
G_STEP_POSE_HALF_M = 3.6                         # half the pose view (m)
G_STEP_TILE = 70.0                               # feature tile side (pt)
G_STEP_TILE_X = (500.0, 580.0)                   # tile columns' left edges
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
                     "alignment": (0.0, -0.9), "heading": (0.3, -1.0)}
G_DAG_RECT = (640.0, 16.5, 880.0, 170.5)    # d: causal diagram (top in line with c)
G_TS_SPEED = (474.0, 220.0, 880.0, 258.0)   # e: speed time series axes
G_TS_DIST = (474.0, 268.0, 880.0, 306.0)    # e: neighbor distance axes
G_TS_ALIGN = (474.0, 316.0, 880.0, 354.0)   # e: neighbor alignment axes
#: d: neighbor distance, neighbor alignment and the neighbor direction of
#: heading alignment come from each individual's 3 nearest neighbors, the
#: neighbors the models' group predictors use (``data.NEIGHBOR_K``). Per
#: frame here rather than per step, so the alignment of 3 sits near 1 much of
#: the time (3 random headings already give about 0.5).
G_TS_NEIGHBOR_K = 3
G_TS_FOLLOW = (474.0, 364.0, 880.0, 404.0)  # e: heading alignment axes
#: e: one polar per period (pre, post), each spanning that period's range
#: of group alignment as drawn in g (2nd to 98th percentile): the
#: two ends and the midpoint (light to dark).
#: e: a 2 x 2 of polars, columns pre/post, rows neighbor alignment / speed.
G_POLARS_E = ((470.0, 545.0), (580.0, 545.0))
G_POLARS_E_SPEED = ((470.0, 630.0), (580.0, 630.0))
#: e: the leave-one-individual-out model comparison.
G_LOO_RECT = (500.0, 500.0, 630.0, 650.0)   # same bottom as f, nearly its height
#: Polars between the step-density strip and the curves of h-j, in two
#: staggered rows: row centres and largest half-width (pt).
#: The period whose curve is higher (at the top of the range both periods
#: cover, :func:`_upper_period`) takes the upper row. The rows sit inside
#: the curve axes, in the empty space above the curves (the y scale leaves
#: room for them). The curve axes are as short as they can be with every
#: polar clear of the curves and bands below it (:func:`_compact_curve_bottom`).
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
#: :func:`_compact_curve_bottom`.)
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
#: horizontally, their left edge (x = 390 pt as laid out) moved to _G_X1 so
#: their letters line up with b's.
G_PAGE_W = 1060.0
_G_X0 = 390.0
_G_X1 = 346.0
_G_SCALE = (G_PAGE_W - 20.0 - _G_X1) / (880.0 - _G_X0)
#: Then b-f are enlarged together, about the top of the page, to fill the
#: width beside the map (a), which ends level with e and f: their left edge
#: moves from _G_X1 to _G_BLOCK_X. Type keeps its size.
_G_BLOCK_X = 318.0
_G_BLOCK_Y = 12.0
#: b, the before/after model (:mod:`before_after`), is a row above the other
#: panels beside the map, which move down by its height (pt).
G_BA_HEIGHT = 190.0
#: b: centres (x) and box side of the four flights' rings, and the axes of the
#: concentrations between and within individuals.
G_BA_RING_X = (372.0, 480.0, 588.0, 696.0)
G_BA_RING = (42.0, 130.0)      # top and side
G_BA_R = ((816.0, 62.0, 916.0, 152.0), (942.0, 62.0, 1042.0, 152.0))
_G_BLOCK_SCALE = (G_PAGE_W - 20.0 - _G_BLOCK_X) / (G_PAGE_W - 20.0 - _G_X1)


def _widen_x(x):
    return _G_X1 + (x - _G_X0) * _G_SCALE


def _widen_rect(rect):
    x0, y0, x1, y1 = rect
    return (_widen_x(x0), y0, _widen_x(x1), y1)


def _block_x(x):
    return _G_BLOCK_X + (x - _G_X1) * _G_BLOCK_SCALE


def _block_y(y):
    return _G_BLOCK_Y + G_BA_HEIGHT + (y - _G_BLOCK_Y) * _G_BLOCK_SCALE


def _block_rect(rect):
    x0, y0, x1, y1 = rect
    return (_block_x(x0), _block_y(y0), _block_x(x1), _block_y(y1))


G_DAG_RECT = _block_rect((670.0, G_DAG_RECT[1], G_PAGE_W - 20.0, G_DAG_RECT[3]))
G_TS_SPEED, G_TS_DIST, G_TS_ALIGN, G_TS_FOLLOW, G_LOO_RECT, G_FOREST = (
    _block_rect(_widen_rect(r)) for r in (G_TS_SPEED, G_TS_DIST, G_TS_ALIGN,
                                          G_TS_FOLLOW, G_LOO_RECT, G_FOREST))
G_STEP_POSE_RECT = _block_rect(G_STEP_POSE_RECT)
G_STEP_TILE *= _G_BLOCK_SCALE
G_STEP_TILE_X = tuple(map(_block_x, G_STEP_TILE_X))
G_STEP_TILE_Y = tuple(map(_block_y, G_STEP_TILE_Y))
# Headings keep their 25.5 pt offset from their row letters.
G_HEADINGS = [(t, _block_x(_widen_x(x - 25.5)) + 25.5, _block_y(y)) for t, x, y in G_HEADINGS]
G_HEADINGS.append(("Headings pre- and post-approach", _G_BLOCK_X + 25.5, 22.0))
G_LETTERS = [(c, x if c == "a" else
              _block_x(x if c == "b" else 662.0 if c == "c" else _widen_x(x)),
              y if c == "a" else _block_y(y), col)
             for c, x, y, col in G_LETTERS]
# Panel b is the before/after model, so the others move up one letter.
G_LETTERS = [(c if c == "a" else chr(ord(c) + 1), x, y, col) for c, x, y, col in G_LETTERS]
G_LETTERS += [("b", _G_BLOCK_X, 22.0, "black")]
# g-i (now h-j) follow the bottom of the row above.
_G_CURVE_SHIFT = G_FOREST[3] + 38.0 - 754.3
G_CURVES = tuple((x0, y0 + _G_CURVE_SHIFT, x1, y1 + _G_CURVE_SHIFT)
                 for x0, y0, x1, y1 in G_CURVES)
G_MINI_ROWS = tuple(y + _G_CURVE_SHIFT for y in G_MINI_ROWS)
G_CURVE_LETTERS_Y += _G_CURVE_SHIFT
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
    'flights. (a) Georeferenced trajectories on the aerial orthomosaic of '
    'the grazing site: the focal individual in black, its neighbors (the rest'
    " of the group) in white, with the focal individual's body orientation every 8 m of "
    'straight-line travel as arrows (orange before the approach, purple '
    'after). The circular insets show the drone video frame at the moment '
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
    "(top right) shows a Grevy's zebra. "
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
    'R of the three) and the relative heading (the step, blue, against the '
    'neighbor direction, dark gray, with the angle between them shaded), all on '
    'a simplified map of vegetation (green) and bare ground from the frame. '
    "(d) The causal question. The approach "
    'can change heading concentration directly, or through the state of the group: speed, '
    "neighbor distance and neighbor alignment (mediators). The dashed double-headed edge marks "
    "two variables with shared causes that the data cannot separate, the focal individual's speed "
    "and its neighbors' speed, so they enter the decomposition (g) as one mediator (shaded box). "
    'Terms used throughout: '
    'the neighbor direction and neighbor alignment are the circular mean and '
    'resultant length of the other individuals\' body orientations; the '
    'relative heading is an individual\'s heading minus the neighbor direction; '
    'heading concentration is how concentrated relative headings are around 0 (the von '
    'Mises kappa in the model, the resultant length A(kappa) in the data). '
    'Speed and neighbor distance also affect neighbor alignment, so the models '
    'adjust for them. (e) One approach, measured as the models measure a '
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
    'neighbor alignment. Heading alignment '
    "(blue) is the mean cosine of the steps' headings relative to their "
    "neighbors' direction (1 when steps follow the neighbors, 0 when "
    'unrelated to them, negative when they point away) over centered 30 s '
    'windows, per individual (thin) and pooled (thick). Time is in minutes '
    'from the approach (dashed line). '
    '(f-j) Each track was resampled '
    "into 5 m steps; the response is each step's heading, and the group "
    "direction, neighbor alignment, neighbor distance and neighbors' speed are "
    "taken over that step's frames from its 3 nearest neighbors (by mean "
    "distance over those frames; all of them when fewer were tracked). "
    'The mean direction is the neighbor direction '
    'plus a shift for the approach and the individual (flights pooled). log '
    'kappa is linear in the approach, the standardised log speed, the '
    "standardised log neighbors' speed (the geometric-mean speed "
    'of the 3 nearest neighbors), the standardised log neighbor distance (the '
    'geometric-mean distance to the 3 nearest neighbors) and the standardised '
    'neighbor alignment (entered as the angular spread of the neighbors\' '
    'headings, sqrt(2(1 - R)), with its sign reversed; the figure shows R), each '
    'with its approach interaction, with a per-individual intercept and '
    'per-individual slopes on the approach and each predictor. (f) Model '
    'comparison by PSIS leave-one-individual-out cross-validation: the difference in expected log predictive density '
    '(ELPD) from the best model, +/- 1 SE of the paired difference across '
    'individuals, from a model with the approach only, adding one at a time the focal '
    'individual\'s speed, the neighbors\' speed, the neighbor distance and '
    'the neighbor alignment.'
    ' (g) What drives the approach response: the predictive density at the '
    'neighbor direction (heading 0) for a new individual before '
    'and after the approach (points, 90% HDI), and the parts of the change '
    '(bars, posterior mean; lines, 90% HDI; blue raises the density, red lowers '
    'it; each label has the color of its bar): the direct effect of the approach itself, the mediators together '
    '(the indirect effect), split into the changes in speed, neighbor distance '
    'and neighbor alignment (lighter bars), and the total effect from before '
    'to after the approach, under the line. Speed '
    "combines the focal individual's speed and its neighbors' speed: the two "
    'rise together when the group flees (correlation {speed_corr} over all steps), so '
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
    'around the neighbor direction after the approach than before. '
    'Limitations: the '
    'focal individual and its neighbors influence each other, and the '
    'environment is not measured. The log-kappa coefficients are in the supplement. '
    '(h-j) Predictive density at the '
    'neighbor direction (heading 0, rad^-1) for a new individual '
    'against speed (h; the individual\'s and its neighbors\' speed set '
    'together), neighbor distance (i) and neighbor alignment (j), log axes for '
    'h and i; each period over the range of the predictor seen in it (2nd to '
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
    'density drawn outward from a gray ring) at both ends and the midpoint '
    '(geometric for h and i) of each period\'s curve, each tied to its point on '
    'the curve, the period whose curve is higher in the upper row. '
    'Each individual\'s curves and the same density over pairs of predictors '
    'are in the supplement, and the '
    'observed densities are compared with the model in the supplementary posterior predictive '
    'check. The models place the von Mises mean directly on the linear '
    'predictor (identity link); directions are wrapped to (-180°, 180°] for'
    ' display only. Panels g-j come from the full model (4 chains x '
    '2,000 draws, zero divergent transitions).'
)


def group_caption(g):
    """:data:`GROUP_CAPTION` with the numbers that come from the fits filled
    in from the group context ``g``: panel g's total, direct and indirect
    effects (posterior mean and 90% HDI), panel h's median neighbor
    alignment of each period and the Pearson correlation of own and
    neighbors' speed (``SpeedZ``, ``NeighborSpeedZ``) over all steps."""
    c = g["decomposition"]["contrib"].set_index("factor")
    df = g["df"]
    med = [float(np.median(df.loc[df["Approach"] == post, "GroupAlignment"]))
           for post in (0, 1)]
    speed_corr = float(np.corrcoef(df["SpeedZ"], df["NeighborSpeedZ"])[0, 1])

    def fmt(k):
        m, lo, hi = c.loc[k, ["mean", "lo", "hi"]]
        return f"{m:+.2f} [{lo:.2f}, {hi:.2f}]".replace("-", "\u2212")

    text = (f"Total effect {fmt('Total')}, direct {fmt('Direct')}, indirect "
            f"(all mediators together) {fmt('Indirect')} (rad^-1, posterior "
            "mean [90% HDI]).")
    return (GROUP_CAPTION.replace("{decomposition}", text)
            .replace("{medians}", f"{med[0]:.2f} before, {med[1]:.2f} after")
            .replace("{speed_corr}", f"{speed_corr:.2f}"))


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
    """Check every file the step table reads against :data:`ZEBRA_DATA_INPUTS`.

    The composite scores the step table of all four flights against the
    group fits, so the 066, 074 and 083 tracks are pinned as well as the
    088 tracks of the map (:data:`INPUT_HASHES`, which alone decides the
    map's tracks). Missing files are fetched at :data:`SUPP_DATA_REVISION`
    when ``download`` is set. Raises before any summary is computed when a
    file is missing or changed, or when the species list names a track file
    that is not pinned. Returns the checked hashes.
    """
    root = pinned.fetch(root, ZEBRA_DATA_INPUTS, SUPP_DATA_REVISION, download=download)
    unpinned = sorted(set(zebra_files_read(root)) - set(ZEBRA_DATA_INPUTS))
    if unpinned:
        raise ValueError(f"zebra step table reads unpinned files: {unpinned}")
    return dict(sorted(ZEBRA_DATA_INPUTS.items()))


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
    """Load and check the five step-level fits and build the model panels' data.

    The fits are hashed (and checked against :data:`GROUP_FIT_HASHES`
    where pinned), must have zero
    divergences and pass the notebook's gate (bulk ESS >= 400 and R-hat
    <= 1.01 on every estimate). The step table is rebuilt from the pinned
    positions and bearings (the notebook's ``build_zebra_step_table``),
    model selection is PSIS leave-one-zebra-out from the draws
    (``posthoc.loio_comparison``), and the
    panel summaries come from ``posthoc.group_summary_stats``.

    With ``cache_dir`` the summaries are read from disk when the fits, the
    step table and the code that computes them are unchanged
    (``summary_cache``), so a change of layout redraws without
    recomputing them. The fit hashes are always checked.
    """
    import arviz as az

    from zebra_group_escape import data as preprocess
    from zebra_group_escape import posthoc
    from zebra_group_escape.summary_cache import SummaryCache, table_hash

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
    # Compass directions only mean something within one flight: panels e-h
    # show the mapped flight, with its fitted flight offsets.
    # f-i: all four flights pooled, speed averaged over the observed speeds.
    rel = cache(posthoc.relative_heading_densities, best, df)
    # f: each period across its own range of group alignment (the range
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
    bins = cache(posthoc.observed_alignment_bins_boot, df, stat="density")
    speeds, group_ts = preprocess.flight_time_series(GROUP_DIRECTION_OBS,
                                                     data_root=Path(root),
                                                     neighbor_k=G_TS_NEIGHBOR_K)
    sel = df["Observation"] == GROUP_DIRECTION_OBS
    scare = preprocess.load_scare_frames(Path(root))[GROUP_DIRECTION_OBS]
    # g: the approach's total effect on the density at the group direction,
    # split into direct and indirect effects and attributed to the mediators.
    decomposition = cache(posthoc.approach_decomposition, best, df)
    if cache_dir is not None:
        print(f"Summaries: {len(cache.hits)} read from {cache_dir}, "
              f"{len(cache.misses)} computed")
    extra = {}
    if before_after_fit is not None:
        from zebra_group_escape import before_after

        steps = before_after.cell_groups(df)
        idata = az.from_netcdf(before_after_fit)
        checks = before_after.sampling_checks(idata)
        if not checks["passed"]:
            raise ValueError(f"The before/after fit fails its checks: {checks}")
        extra["before_after"] = (steps, before_after.quantities(idata, steps))
        extra["before_after_summary"] = {
            "fit_sha256": hashlib.sha256(Path(before_after_fit).read_bytes()).hexdigest(),
            "checks": checks, "flights": before_after.summarize(idata, steps)}
    return {**extra, "df": df, "loo": loo, "rel": rel, "effects": effects,
            "decomposition": decomposition,
            "align_rel": align_rel, "speed_rel": speed_rel,
            "speed_curves": speed_curves, "distance_curves": distance_curves,
            "distance_rel": distance_rel, "individuals": individuals,
            "bins": bins, "gates": gates,
            "speeds": speeds, "group_ts": group_ts,
            "fit_dir": str(fit_dir), "fit_sha256": fit_hashes}


def build_context(data_root, *, mosaic_max_side_px=MOSAIC_MAX_SIDE_PX,
                  group_fit_dir=None, cache_dir=None, before_after_fit=None):
    """Load every input and assemble the drawing context.

    Returns a dict with the mosaic array + extent, the posture/bearing
    tables, the inset anchor positions and arrow bearings, the callout
    frames, and the group models' summaries (:func:`load_group_context`).
    """
    from unwrap.datasets import (load_zebra_group_escape_mosaic,
                                 load_zebra_group_escape_postures,
                                 load_zebra_group_escape_raw)
    from zebra_group_escape import data as preprocess

    root = Path(data_root)
    img, extent = load_zebra_group_escape_mosaic(
        data_root=root, xlim=PANEL_XLIM, ylim=MOSAIC_YLIM,
        max_side_px=mosaic_max_side_px)
    img = _downsample_side(img, MOSAIC_EMBED_SIDE)
    inputs = sorted(Path(name) for name in INPUT_HASHES)
    posture_tracks = [int(path.stem.removeprefix(f"{OBS}-")) for path in inputs
                      if path.parent == Path("zebra_bearings/postures")]
    bearing_tracks = [path.stem for path in inputs
                      if path.parent == Path("zebra_bearings/raw")]
    df_pos = load_zebra_group_escape_postures(data_root=root, observation=OBS,
                                              tracks=posture_tracks)
    # Drop tracking glitches and break the lines at jumps, as the models do
    # (data.mask_glitches).
    df_pos = df_pos[np.isfinite(df_pos["kp0_x"]) & np.isfinite(df_pos["kp0_y"])]
    df_pos, _ = preprocess.mask_glitches(df_pos)
    df_bearings = load_zebra_group_escape_raw(data_root=root, tracks=bearing_tracks)
    # The raw pre_scare flag flips at frame 53902, not at this flight's
    # approach (see SCARE_FRAME_NOTE); the map is split at this flight's own
    # approach frame instead, as the models do.
    scare = preprocess.load_scare_frames(root)[OBS]
    df_bearings = df_bearings.assign(pre_scare=df_bearings["frame"] < scare)

    pos = df_pos.loc[df_pos["track_number"] == FOCAL_TRACK] \
                .sort_values("frame")
    bear = df_bearings.loc[df_bearings["track_number"] == FOCAL_TRACK] \
                     .sort_values("frame").set_index("frame")
    anchors = {}
    for key in ("pre", "post"):
        f0 = int(G_INSET_FRAMES[key])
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
        "img": img, "extent": tuple(float(v) for v in extent),
        "df_pos": df_pos, "df_bearings": df_bearings,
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
    postures = pd.read_parquet(folder / f"postures_{OBS}.parquet")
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
    ``data.build_zebra_step_table`` does, takes the focal zebra's 5 m step
    that spans :data:`G_STEP_FRAME`, and ranks the other zebras by mean log
    distance over the step (``nearest_neighbors.knn_features``). The values drawn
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
    tracks = data.grevys_tracks(OBS, root)
    idx = [int(t.rsplit("-", 1)[1]) for t in tracks]
    pos = load_zebra_group_escape_postures(root, observation=OBS, tracks=idx)
    pos = pos[["frame", "track_number", "kp0_x", "kp0_y"]]
    pos = pos[np.isfinite(pos["kp0_x"]) & np.isfinite(pos["kp0_y"])]
    last = min(int(pos["frame"].max()), int(data.FRAME_MAX))
    pos, glitches = data.mask_glitches(pos[pos["frame"] <= last])
    pos = data.smooth_positions(pos, data.SMOOTH_FRAMES)
    xy = data._frame_grid(pos, ["kp0_x", "kp0_y"], tracks, last + 1)
    raw = load_zebra_group_escape_raw(root, sort=False, tracks=tracks)
    bad = pd.MultiIndex.from_frame(glitches[["track_number", "frame"]])
    raw = raw[~pd.MultiIndex.from_arrays(
        [raw["track_number"].astype(str), raw["frame"]]).isin(bad)]
    raw = raw.assign(b=np.deg2rad(raw["compass_bearing"].to_numpy(float)))
    bearings = data._frame_grid(raw, ["b"], tracks, last + 1)[..., 0]

    steps = data.build_zebra_step_table(observations=(OBS,), data_root=root)
    step = steps[(steps["Track"] == FOCAL_TRACK) & (steps["FrameStart"] <= G_STEP_FRAME)
                 & (steps["FrameEnd"] >= G_STEP_FRAME)].iloc[0]
    a, b = int(step["FrameStart"]), int(step["FrameEnd"])
    t = tracks.index(FOCAL_TRACK)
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
    for name, value, ref in (("neighbor direction", group_dir, step["GroupHeading"]),
                             ("alignment", align, step["GroupAlignment"]),
                             ("distance", dist, step["GroupDistance"])):
        if not np.isclose(value, float(ref), atol=1e-9):
            raise ValueError(f"step panel {name} {value} != step table {ref}")

    folder = root / G_INSET_DIR
    extents = json.loads((folder / "extents.json").read_text())
    file, entry = next((f, e) for f, e in extents.items()
                       if int(e["frame"]) == G_STEP_FRAME)
    jpeg = (folder / file).read_bytes()
    postures = pd.read_parquet(folder / f"postures_{OBS}.parquet")
    now = {str(r.track_number): np.array([[getattr(r, f"kp{k}_x"), getattr(r, f"kp{k}_y")]
                                          for k in range(10)], float)
           for r in postures.loc[postures["frame"] == G_STEP_FRAME].itertuples()}
    # Poses of the focal zebra and its 3 nearest through the step, from its
    # first frame to its last (or the last stored pose, if sooner).
    stored = postures["frame"].to_numpy()
    last_pose = int(stored[(stored >= a) & (stored <= b)].max())
    pose_frames = np.unique(np.round(np.linspace(a, last_pose, G_STEP_GHOSTS)).astype(int))
    keep = {FOCAL_TRACK, *[tracks[j] for j in nb]}
    ghosts = {}
    for r in postures.loc[postures["frame"].isin(pose_frames)].itertuples():
        if str(r.track_number) in keep:
            ghosts.setdefault(str(r.track_number), []).append(np.array(
                [[getattr(r, f"kp{k}_x"), getattr(r, f"kp{k}_y")] for k in range(10)], float))
    # Neighbor speed: the shifted geometric mean of the net displacements of
    # the 3 nearest over the step's frames (data.shifted_geometric_speed,
    # nearest_neighbors.knn_features).
    move = {tracks[j]: xy[j, b] - xy[j, a] for j in nb
            if np.isfinite(xy[j, [a, b]]).all()}
    nspeed = data.shifted_geometric_speed([np.hypot(*v) for v in move.values()],
                                          max(b - a, 1) / data.FPS)
    if not np.isclose(nspeed, float(step["NeighborSpeed"]), atol=1e-9):
        raise ValueError(f"step panel neighbor speed {nspeed} != step table "
                         f"{step['NeighborSpeed']}")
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
        "focal": FOCAL_TRACK, "neighbors": nb_names,
        "path": xy[t, a:b + 1].copy(),
        "orientation": dict(zip(nb_names, orient.tolist())),
        "group_dir": group_dir, "speed": float(step["Speed"]),
        "neighbor_speed": float(step["NeighborSpeed"]),
        "distance": float(step["GroupDistance"]), "alignment": float(step["GroupAlignment"]),
        "rel_heading": float(step["RelHeading"]), "heading": float(step["Heading"]),
        "frames": (a, b), "displacement": move,
    }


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
    x0, x1 = x0 - PAGE_X0, x1 - PAGE_X0
    y0, y1 = y0 - PAGE_Y0, y1 - PAGE_Y0
    return [x0 / PAGE_W, (PAGE_H - y1) / PAGE_H,
            (x1 - x0) / PAGE_W, (y1 - y0) / PAGE_H]


def _figure_point(point):
    """PDF page point (x, y, y down) -> matplotlib figure fraction."""
    return (point[0] - PAGE_X0) / PAGE_W, (PAGE_H - (point[1] - PAGE_Y0)) / PAGE_H


@contextmanager
def _page(x0, y0, x1, y1):
    """Draw the page window ``(x0, y0, x1, y1)`` (pt, y down) on a figure of
    its own size: the standalone panels reuse the composite's page layout."""
    global PAGE_W, PAGE_H, PAGE_X0, PAGE_Y0
    saved = PAGE_W, PAGE_H, PAGE_X0, PAGE_Y0
    PAGE_X0, PAGE_Y0, PAGE_W, PAGE_H = x0, y0, x1 - x0, y1 - y0
    try:
        yield
    finally:
        PAGE_W, PAGE_H, PAGE_X0, PAGE_Y0 = saved


def _page_figure(x0, y0, x1, y1):
    """A figure one page point per point, with a page-coordinate overlay
    axes for arrows and labels."""
    fig = plt.figure(figsize=((x1 - x0) / 72.0, (y1 - y0) / 72.0))
    overlay = fig.add_axes([0.0, 0.0, 1.0, 1.0], zorder=10)
    overlay.set_xlim(x0, x1)
    overlay.set_ylim(y1, y0)
    overlay.axis("off")
    return fig, overlay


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


def _step_tiles():
    """Page rects, half-widths (m) and titles of b's pose view and four tiles."""
    (x0, x1), (y0, y1), side = G_STEP_TILE_X, G_STEP_TILE_Y, G_STEP_TILE
    rect = lambda x, y: (x, y, x + side, y + side)
    return [("pose", G_STEP_POSE_RECT, G_STEP_POSE_HALF_M, "Pose \u2192 step"),
            ("speed", rect(x0, y0), G_STEP_TILE_HALF_M, "Speed"),
            ("distance", rect(x1, y0), G_STEP_TILE_HALF_M, "Distance"),
            ("alignment", rect(x0, y1), G_STEP_TILE_HALF_M, "Alignment"),
            ("heading", rect(x1, y1), G_STEP_TILE_HALF_M, "Heading")]


def _step_view(sp, key, half):
    """Data limits of a b tile: the pose view centred on the focal zebra and
    its 3 nearest, each feature tile on the same point."""
    kp = sp["keypoints"]
    centre = np.mean([kp[t][0] for t in [sp["focal"], *sp["neighbors"]]], axis=0)
    centre = centre + np.array(G_STEP_VIEW_SHIFT.get(key, (0.0, 0.0)))
    return (centre[0] - half, centre[0] + half), (centre[1] - half, centre[1] + half)


def _pose_outline(ax, k, edge, *, z=3, alpha=1.0, fill="white", fill_alpha=None,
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


def _draw_step_panel(fig, overlay, sp, sizes):
    """c: the pose data of one frame and the four predictors of the focal
    zebra's step through it, with each zebra drawn as an outline from its
    keypoints (no photograph: a's callouts already show the frame). Blue is
    the focal zebra and its
    step, dark grey its 3 nearest neighbors (:data:`G_STEP_NEIGHBOR_COLOR`)."""
    from zebra_group_escape import plots

    # Neighbors in dark grey: orange and purple mean pre- and post-approach.
    blue, orange = plots.ESTIMATE_COLOR, G_STEP_NEIGHBOR_COLOR
    kp, focal, nbs = sp["keypoints"], sp["focal"], sp["neighbors"]
    path = sp["path"]
    step_vec = path[-1] - path[0]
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
        _pose_outline(ax, k, edge, z=z, alpha=alpha, fill=fill)

    def outlines(ax, highlight=True):
        # The feature tiles show only the focal zebra and its 3 nearest.
        for track, k in kp.items():
            if highlight:
                outline(ax, k, blue if track == focal else orange if track in nbs else "0.6")
            elif track == focal or track in nbs:
                outline(ax, k, "0.6")

    axes = {}
    for key, rect, half, title in _step_tiles():
        ax = fig.add_axes(_figure_rect(rect), zorder=9)
        ax.set_gid(f"step-{key}")
        (x0, x1), (y0, y1) = _step_view(sp, key, half)
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, y1)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.patch.set_visible(False)
        for spine in ax.spines.values():
            spine.set_linewidth(0.8)
            spine.set_zorder(11)
        ax.set_title(title, fontsize=sizes["tick"] * 0.85, pad=3)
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
    (x0, x1), (y0, _) = _step_view(sp, "pose", G_STEP_POSE_HALF_M)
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

    # heading: the step (blue) and the neighbor direction (orange) from one
    # origin, with the wedge between them shaded
    ax = axes["heading"]
    outlines(ax, highlight=False)
    # the 3 neighbors' step-mean orientations (lighter, on their bodies) whose
    # mean is the neighbor direction
    for track in nbs:
        u = 0.8 * compass(sp["orientation"][track])
        arrow(ax, mid(track) - u, mid(track) + u, orange, scale=10.0, width=1.3, z=5.5)
        ax.patches[-1].set_alpha(0.75)
    o = mid(focal) - 0.5 * step_vec
    length = float(np.hypot(*step_vec))
    th_step = float(np.arctan2(step_vec[0], step_vec[1]))
    arc = np.linspace(th_step, th_step - sp["rel_heading"], 24)
    ax.add_patch(Polygon(np.vstack([o, o + length * np.column_stack([np.sin(arc), np.cos(arc)])]),
                         closed=True, fc=orange, ec="none", alpha=0.3, zorder=6.2))
    arrow(ax, o, o + length * compass(sp["group_dir"]), orange, scale=10.0, width=1.2, z=6.5)
    arrow(ax, o, o + step_vec, blue, scale=10.0, width=1.2)
    value(ax, f"\u03b8 = {np.degrees(sp['rel_heading']):+.0f}\u00b0".replace("-", "\u2212"))

    # from the data to the features
    y = 0.5 * (G_STEP_POSE_RECT[1] + G_STEP_POSE_RECT[3])
    overlay.add_patch(FancyArrowPatch((G_STEP_POSE_RECT[2] + 4.0, y),
                                      (G_STEP_TILE_X[0] - 5.0, y), arrowstyle="-|>",
                                      mutation_scale=14.0, color="0.3", lw=1.4, zorder=9))
    return {key: dict(rect=rect, lims=_step_view(sp, key, half))
            for key, rect, half, _ in _step_tiles()}


def _draw_frame_inset(fig, key, spec, inset, color, *, image=False):
    """A real drone frame in a callout circle, with every tracked zebra's
    posture drawn as in b (:func:`_pose_outline`, :data:`G_INSET_POSE`):
    filled white with a dark edge, the focal zebra's edge in the period
    colour, and its earlier and later poses (:data:`G_GHOST_STEP`,
    :data:`G_GHOST_N`) as fading outlines, tinted in the period colour.
    In the composite the frame is placed as its source JPEG by
    :func:`_embed_artwork`; ``image`` draws it here instead (standalone)."""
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

    moved = [{t for t in now if t != FOCAL_TRACK and moves(poses, t) >= G_GHOST_MIN_MOVE}
             for poses in trails]
    if G_GHOST_NEIGHBORS[inset["key"]]:
        for poses, keep, name in zip(trails, moved, ("earlier", "later")):
            dropped = sorted(t for t in now if t != FOCAL_TRACK
                             and t not in keep and any(t in p for p in poses))
            print(f"callout {inset['key']}: {name} trails left out (moved < "
                  f"{G_GHOST_MIN_MOVE:g} m): {', '.join(dropped) or 'none'}")
    for poses, keep in zip(trails, moved):
        for age, ghost in reversed(list(enumerate(poses, start=1))):
            alpha = style["ghost_alpha"][min(age, len(style["ghost_alpha"])) - 1]
            for track, kp in ghost.items():
                focal = track == FOCAL_TRACK
                if track not in now or not (focal or (G_GHOST_NEIGHBORS[inset["key"]]
                                                      and track in keep)):
                    continue
                _pose_outline(ax, kp, color if focal else style["ghost_edge"],
                              z=3 if focal else 2, alpha=alpha,
                              fill=color if focal else "none",
                              fill_alpha=style["ghost_fill_alpha"] if focal else None,
                              lw=style["ghost_lw"], tail_lw=0.8 * style["ghost_lw"],
                              clip=clip)
    for track, kp in now.items():
        focal = track == FOCAL_TRACK
        lw = style["focal_lw"] if focal else style["lw"]
        _pose_outline(ax, kp, color if focal else style["edge"], z=8 if focal else 6,
                      fill=style["fill"], fill_alpha=style["fill_alpha"], lw=lw,
                      tail_lw=0.8 * lw, clip=clip)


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


def _embed_artwork(svg, ctx, *, caption, photo_rect, map_scale=1.0):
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
    for key, tile in (ctx.get("_step_tiles") or {}).items():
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
    """Panels d-j (see :data:`GROUP_CAPTION`); h-j by :func:`_draw_density_sweeps`."""
    from zebra_group_escape import plots

    pre, post = plots.PRE_COLOR, plots.POST_COLOR

    def line_axes(rect):
        ax = fig.add_axes(_figure_rect(rect), zorder=5)
        _style_bar(ax, tick_color="0.22", tick_lw=1.0)
        # The predictor is the alignment of each step's 3 nearest
        # neighbors over the step, panel e's per frame.
        ax.set_xlabel("Neighbor alignment", fontsize=sizes["axis"], labelpad=4)
        return ax

    if "before_after" in g:
        from zebra_group_escape import before_after_plots

        before_after_plots.draw_composite_row(
            fig, g["before_after"], sizes, ring=G_BA_RING, ring_x=G_BA_RING_X, axes=G_BA_R,
            figure_rect=_figure_rect, style_bar=_style_bar)

    # d: the causal diagram (speed is adjusted for as a common cause).
    ax_c = fig.add_axes(_figure_rect(G_DAG_RECT), zorder=5)
    plots.draw_dag(ax_c, fontsize=sizes["degree"] * 0.85, icons=True,
                   response_color=plots.ESTIMATE_COLOR, stack_speeds=True)

    # e: speed and neighbor alignment over the mapped flight, with the
    # observed mean resultant length of headings around the neighbor direction.
    ax_s = fig.add_axes(_figure_rect(G_TS_SPEED), zorder=5)
    ax_d = fig.add_axes(_figure_rect(G_TS_DIST), zorder=5, sharex=ax_s)
    ax_a = fig.add_axes(_figure_rect(G_TS_ALIGN), zorder=5, sharex=ax_s)
    ax_f = fig.add_axes(_figure_rect(G_TS_FOLLOW), zorder=5, sharex=ax_s)
    plots.draw_time_series(ax_s, ax_a, g["speeds"], g["group_ts"], ax_d=ax_d, ax_f=ax_f,
                           lw_zebra=0.35, lw_median=1.6)
    # The time axis ends at the whole minute where the data end (10 min),
    # with no margin past it.
    # It starts where the data start.
    xs = [np.asarray(line.get_xdata(), float) for ax in (ax_s, ax_d, ax_a, ax_f)
          for line in ax.lines if np.size(line.get_xdata()) > 2]
    t_start = min(float(np.nanmin(x)) for x in xs)
    t_end = max(float(np.nanmax(x)) for x in xs)
    ax_s.set_xlim(t_start, float(np.ceil(t_end - 1e-6)))   # to the next whole minute (10)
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
    fig.align_ylabels([ax_s, ax_d, ax_a, ax_f])
    # Horizontal labels, right-aligned left of the widest tick labels (the
    # distance axis's "50"), so "Heading concentration" fits beside its row.
    for ax in (ax_s, ax_d, ax_a, ax_f):
        ax.yaxis.set_label_coords(-0.07, 0.5)

    # g: contributions to the approach effect (the log-kappa
    # coefficients are in the supplement, zebra_kappa_effects).
    ax_x = fig.add_axes(_figure_rect(G_FOREST), zorder=5)
    _style_bar(ax_x, tick_color="0.22", tick_lw=1.0)
    plots.draw_decomposition(ax_x, g["decomposition"], ms=6.0, lw=1.2, xlabel=False,
                             summary=False, label_fontsize=sizes["tick"] * 0.85)
    ax_x.spines["left"].set_visible(False)
    ax_x.tick_params(axis="x", labelsize=sizes["tick"] * 0.9)
    ax_x.set_xlabel("Predictive density (rad$^{-1}$)", fontsize=sizes["axis"],
                    labelpad=3)

    # f: leave-one-individual-out comparison of the three models (ELPD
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

    _draw_density_sweeps(fig, g, sizes)


def _draw_density_sweeps(fig, g, sizes):
    """Panels h-j, on the page (see :func:`plot_density_sweeps` for the
    standalone version and the keys of ``g``)."""
    from zebra_group_escape import plots

    pre, post = plots.PRE_COLOR, plots.POST_COLOR
    rel = g["rel"]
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

    # g, h, i: predictive density at the neighbor direction (heading 0,
    # per radian) for a new individual against
    # neighbor alignment, speed (the individual's and its neighbors') and
    # neighbor distance (log axes), each period over its own range, the other
    # predictors at their observed values; posterior mean and 90% HDI band.
    # Above each, how the steps are distributed over the predictor in each
    # period; along the top of each, small polars of the predicted relative
    # headings at both ends and the midpoint of each period's curve, tied to
    # their points on the curve, as in the locust marching summary.
    from scipy.stats import gaussian_kde

    uniform = 1.0 / (2.0 * np.pi)
    colors = {k: c for k, c, *_ in marks}
    light = {k: plots._shades(c, 3, lo=0.45)[0] for k, c, *_ in marks}
    # In the order of panels e and g: speed, neighbor distance, alignment.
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
    yticks = list(np.arange(0.0, top + 1e-9, 0.5))
    ytop = top * (bottom_y - G_CURVES[0][1]) / G_CURVE_DATA_H
    strip_y = tuple(bottom_y + dy for dy in G_GI_STRIP)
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
    """Tick label as in h-j ("1.0" for full alignment)."""
    return "1.0" if name == "alignment" and t == 1.0 else f"{t:g}"


def _period_cmap(color):
    """White to the period colour to a darker shade of it."""
    from matplotlib.colors import LinearSegmentedColormap, to_rgb

    c = np.array(to_rgb(color))
    return LinearSegmentedColormap.from_list("period", [(1, 1, 1), c, c * 0.45])


def _step_kde(values, grid, name):
    """Gaussian kernel density of the steps over ``grid``, as the h-j strips."""
    from scipy.stats import gaussian_kde

    v = np.asarray(values, float)
    if name == "alignment":
        eps = 1e-4
        vc = np.clip(v, eps, 1 - eps)
        g = np.clip(grid, eps, 1 - eps)
        return gaussian_kde(np.log(vc / (1 - vc)))(np.log(g / (1 - g))) / (g * (1 - g))
    return gaussian_kde(np.log(np.maximum(v, 1e-3)))(np.log(grid))


def _draw_joint_maps(fig, g, sizes):
    """The supplement on pairs of predictors (:func:`plot_joint_maps`): the
    predictive density at the neighbor direction, a row of maps per pair."""
    from zebra_group_escape import plots

    colors = {"pre": plots.PRE_COLOR, "post": plots.POST_COLOR}
    cmaps = {k: _period_cmap(c) for k, c in colors.items()}
    joint = g["joint"]
    vmax = max(float(np.max(np.where(v["inside"], v["density"], 0.0)))
               for grids in joint.values() for v in grids.values())
    vmin = 0.0
    axes_before = list(fig.axes)
    (w, height), s = G_JOINT_SIZE, G_JOINT_STRIP
    df = g["df"]
    for letter, (xn, yn), y0 in zip("abc", G_JOINT_PAIRS, G_JOINT_Y0):
        y1 = y0 + height
        fig.text(*_figure_point((8.0, y0 - 14.0)), letter + ".", ha="left", va="center",
                 fontsize=sizes["letter"] * 0.85, weight="bold")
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
            x0 = G_JOINT_X0[j]
            ax = fig.add_axes(_figure_rect((x0, y0, x0 + w, y1)), zorder=5)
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
            ax_b = fig.add_axes(_figure_rect((x0, y1 + 2.0, x0 + w, y1 + 2.0 + s)),
                                sharex=ax, zorder=5)
            gx = np.geomspace(xlo, xhi, 300) if xlog else np.linspace(0.005, 0.995, 300)
            dx = _step_kde(steps[xcol], gx, xn)
            ax_b.fill_between(gx, dx, color=colors[k], alpha=0.25, linewidth=0)
            ax_b.plot(gx, dx, color=colors[k], lw=0.9)
            ax_b.set_ylim(0.0, dx.max() * 1.05)
            ax_s = fig.add_axes(_figure_rect((x0 + w + 2.0, y0,
                                              x0 + w + 2.0 + s, y1)),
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
            fig.text(*_figure_point((x0 + w / 2.0, y1 + s + 30.0)), xlab, ha="center",
                     va="center", fontsize=sizes["axis"] * 0.85)
    for x0, k, title in zip(G_JOINT_X0, ("pre", "post"), ("Pre-approach", "Post-approach")):
        fig.text(*_figure_point((x0 + w / 2.0, G_JOINT_Y0[0] - 16.0)), title, ha="center",
                 va="center", color=colors[k], fontsize=sizes["tick"] * 0.9, weight="bold")
    # Colour bars: one per period, on the shared density scale.
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize

    cx0, cy0, cx1, cy1 = G_JOINT_CBAR
    cbar_axes = []
    maps = [a for a in fig.axes if a not in axes_before]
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
        # Label the whole bar: whole-number ticks up to its top (half steps
        # when the densities stay below 2).
        step = 1.0 if vmax >= 2.0 else 0.5
        cb.set_ticks(np.arange(0.0, vmax + 1e-9, step))
        cb.ax.xaxis.set_major_formatter(
            "{x:.0f}" if step == 1.0 else "{x:.1f}")
        fig.text(*_figure_point((cx0 - 4.0, top + h / 2.0)),
                 "Pre" if k == "pre" else "Post", color=colors[k], ha="right",
                 va="center", fontsize=sizes["tick"] * 0.7, weight="bold")
    label = fig.text(*_figure_point((cx1 + 6.0, cy0 + h + 1.5)),
                     "Predictive density\n(rad$^{-1}$)", ha="left", va="center",
                     fontsize=sizes["tick"] * 0.7, linespacing=1.0)
    _check_joint_clear(fig, cbar_axes + [label], maps)


def _check_joint_clear(fig, cbar_parts, maps):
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
def _gi_panels(g):
    return (
        ("speed", "Speed (m/s)", g["speed_curves"]["pop"], "speed_rel", "Speed", True),
        ("distance", "Neighbor distance (m)", g["distance_curves"]["pop"], "distance_rel",
         "GroupDistance", True),
        ("align", "Neighbor alignment", g["effects"]["density"], "align_rel",
         "GroupAlignment", False))


#: Page y of the h-j x labels' bottom below the curve axes' bottom (the
#: strip, its tick labels and the label under it).
G_GI_LABEL_BELOW = G_GI_STRIP[1] + 40.0
#: Map's top-left corner, the fixed point when the map is scaled.
G_MAP_ORIGIN = (MAP_RECT[0], MAP_RECT[1])


def _group_layout(g):
    """Where h-j and the page end, and the scale of the map.

    Returns ``{"gi_bottom", "top", "map_scale", "page_h"}``: the curve axes'
    bottom (:func:`_compact_curve_bottom`), the top of the highest band, the
    factor the map (and what is drawn on it in page units: callouts, scale
    bar, north arrow) is scaled by about its top-left corner so that it ends
    at :data:`G_MAP_BOTTOM`, and the page height.
    """
    panels = _gi_panels(g)
    top = max(c[3].max() for _, _, curves, *_ in panels for c in curves.values())
    bottom = _compact_curve_bottom(
        [(rect, curves, g[key], logx) for (_, _, curves, key, _, logx), rect
         in zip(panels, G_CURVES)], top)
    scale = (G_MAP_BOTTOM - MAP_RECT[1]) / (MAP_RECT[3] - MAP_RECT[1])
    return {"gi_bottom": bottom, "top": top, "map_scale": scale,
            "page_h": bottom + G_GI_LABEL_BELOW + 8.0}


def _map_point(p, scale):
    ox, oy = G_MAP_ORIGIN
    return (ox + scale * (p[0] - ox), oy + scale * (p[1] - oy))


def _map_rect(rect, scale):
    return (*_map_point(rect[:2], scale), *_map_point(rect[2:], scale))


def _photo_rect(map_ax, scale):
    """Page rect of a's photograph: :data:`G_PHOTO_INSET`'s size (scaled with
    the map), its top-right corner on the drawn map's top-right corner."""
    px0, py0, px1, py1 = _map_rect(G_PHOTO_INSET, scale)
    pos = map_ax.get_position()
    right = PAGE_X0 + pos.x1 * PAGE_W
    top = PAGE_Y0 + (1.0 - pos.y1) * PAGE_H
    return (right - (px1 - px0), top, right, top + (py1 - py0))


def _curve_xlim(curves, logx):
    """The x limits of a h-j panel (as set when it is drawn)."""
    lo = min(c[0][0] for c in curves.values())
    hi = max(c[0][-1] for c in curves.values())
    return (lo / 1.1, hi * 1.1) if logx else (0.0, 1.0)


def _mini_slots(rel, x0, x1):
    """``[(cx, value, period, density)]``: the h-j polars, ordered by the predictor."""
    items = sorted((val, k, r) for k in ("pre", "post") for val, r in rel[k])
    n = len(items)
    return [(x0 + (i + 0.5) / n * (x1 - x0), val, k, r)
            for i, (val, k, r) in enumerate(items)], n


def _compact_curve_bottom(panels, top):
    """Page y of the h-j curve axes' bottom: as high as the polars allow.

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

    The polars of that period go in the upper row of h-j, so the rows stack
    like the curves they are tied to. The curves are compared at the top of
    the range both periods cover (where they cross in g, the end the polars'
    leaders reach last).
    """
    hi = min(curves[k][0][-1] for k in ("pre", "post"))
    at = {k: float(np.interp(np.log(hi) if logx else hi,
                             np.log(curves[k][0]) if logx else curves[k][0],
                             curves[k][1])) for k in ("pre", "post")}
    return max(at, key=at.get)


# ---------------------------------------------------------------------------
# Standalone panels (the notebook draws these on figures of their own)
# ---------------------------------------------------------------------------
# Each draws one part of the composite with the composite's own drawing
# code, on a figure that shows that part's window of the page (one page
# point per point; :func:`_page`).


def _standalone_rc():
    """The composite's type sizes, in the current font family."""
    return mpl.rc_context({"font.size": FS["tick"],
                           "mathtext.default": "regular"})


def plot_callouts(insets, *, r=G_INSETS["pre"]["r"], gap=28.0, pad=6.0, title_h=26.0):
    """The two callouts of a: the drone frames at the pre- and
    post-approach callout frames (:data:`G_INSET_FRAMES`) with every tracked
    zebra's pose drawn as in b and the focal zebra's earlier and later
    poses, tinted in the period colour (:func:`_draw_frame_inset`).

    ``insets`` is :func:`load_frame_insets`'s output. Returns the figure.
    """
    from zebra_group_escape import plots

    colors = {"pre": plots.PRE_COLOR, "post": plots.POST_COLOR}
    x1, y1 = 2.0 * pad + 4.0 * r + gap, 2.0 * pad + 2.0 * r + title_h
    with _standalone_rc(), _page(0.0, 0.0, x1, y1):
        fig, overlay = _page_figure(0.0, 0.0, x1, y1)
        for i, key in enumerate(("pre", "post")):
            centre = (pad + r + i * (2.0 * r + gap), pad + title_h + r)
            _draw_frame_inset(fig, key, {"center": centre, "r": r}, insets[key],
                              colors[key], image=True)
            overlay.add_patch(Circle(centre, r, fill=False, ec=colors[key],
                                     lw=G_MAP["ring_lw"], zorder=9))
            label = "Pre-approach" if key == "pre" else "Post-approach"
            overlay.text(centre[0], pad + title_h / 2.0 - 2.0,
                         f"{label}, frame {insets[key]['frame']:,}",
                         color=colors[key], ha="center", va="center", weight="bold")
    return fig


def plot_before_after(idata, df, save_path="figures/zebra/zebra_before_after.pdf"):
    """b: each flight's directions before and after the approach, and the
    predictive density between and within zebras, from the fit ``idata`` of
    :mod:`before_after` to the step table ``df``. Returns the figure."""
    from zebra_group_escape import before_after, before_after_plots, plots

    steps = before_after.cell_groups(df)
    x0, y0, x1, y1 = G_BA_RING_X[0] - 70.0, 36.0, G_BA_R[1][2] + 8.0, 196.0
    with _standalone_rc(), _page(x0, y0, x1, y1):
        fig, _ = _page_figure(x0, y0, x1, y1)
        before_after_plots.draw_composite_row(
            fig, (steps, before_after.quantities(idata, steps)), FS, ring=G_BA_RING,
            ring_x=G_BA_RING_X, axes=G_BA_R, figure_rect=_figure_rect, style_bar=_style_bar)
    plots._save(fig, save_path is not None, save_path)
    return fig


def plot_step_panel(step_panel):
    """c: one step's predictors from the pose data (the pose view and the
    speed, distance, alignment and heading tiles; :func:`_draw_step_panel`).

    ``step_panel`` is :func:`load_step_panel`'s output. Returns the figure.
    """
    rects = [rect for _, rect, *_ in _step_tiles()]
    x0 = min(r[0] for r in rects) - 8.0
    y0 = min(r[1] for r in rects) - 22.0
    x1 = max(r[2] for r in rects) + 8.0
    y1 = max(r[3] for r in rects) + 8.0
    with _standalone_rc(), _page(x0, y0, x1, y1):
        fig, overlay = _page_figure(x0, y0, x1, y1)
        tiles = _draw_step_panel(fig, overlay, step_panel, FS)
    # The cartoon ground map under each tile's marks (the composite places
    # it as a JPEG in the SVG, :func:`_embed_artwork`).
    from PIL import Image

    with Image.open(io.BytesIO(step_panel["ground"])) as im:
        ground = np.asarray(im.convert("RGB"))
    for ax in fig.axes:
        key = (ax.get_gid() or "").removeprefix("step-")
        if key in tiles:
            ax.imshow(ground, extent=step_panel["extent"], origin="upper",
                      interpolation="antialiased", zorder=0)
            (lx0, lx1), (ly0, ly1) = tiles[key]["lims"]
            ax.set_xlim(lx0, lx1)
            ax.set_ylim(ly0, ly1)
            ax.set_aspect("auto")
    return fig


def plot_density_sweeps(df, *, rel, speed_curves, distance_curves, effects,
                        speed_rel, distance_rel, align_rel):
    """h-j: the predictive density at the neighbor direction against speed,
    neighbor distance and neighbor alignment, with the steps' kernel
    densities under each and the predicted relative headings as small
    polars (:func:`_draw_density_sweeps`, the composite's code).

    The arguments are the summaries :func:`load_group_context` computes from
    the "+ neighbor alignment" fit with ``posthoc``:
    ``relative_heading_densities`` (``rel``), ``speed_density_curves``
    (``min_speed=G_MIN_SPEED``), ``predictor_density_curves`` (distance),
    ``approach_effects`` and ``relative_densities_over_range`` for speed,
    distance and alignment; ``df`` is the step table (for the kernel
    densities). Returns the figure.
    """
    g = {"df": df, "rel": rel, "speed_curves": speed_curves,
         "distance_curves": distance_curves, "effects": effects,
         "speed_rel": speed_rel, "distance_rel": distance_rel, "align_rel": align_rel}
    lay = _group_layout(g)
    x0, x1 = G_CURVES[0][0] - 62.0, G_CURVES[-1][2] + 8.0
    y0 = min(G_MINI_ROWS) - G_MINI_EDGE / 2.0 - 6.0
    y1 = lay["gi_bottom"] + G_GI_LABEL_BELOW + 6.0
    with _standalone_rc(), _page(x0, y0, x1, y1):
        fig, _ = _page_figure(x0, y0, x1, y1)
        _draw_density_sweeps(fig, g, FS)
    return fig


def plot_joint_maps(df, joint):
    """The predictive density at the neighbor direction over each pair of
    predictors (a: speed and neighbor distance, b: speed and neighbor
    alignment, c: neighbor distance and neighbor alignment), before and after
    the approach, with the steps' kernel densities beside each map and the
    shared colour bars. A figure supplement to h-j of the main figure.

    ``joint`` maps each pair in :data:`G_JOINT_PAIRS` to
    ``posthoc.joint_density_grid``'s output; ``df`` is the step table.
    Returns the figure.
    """
    with _standalone_rc(), _page(0.0, 0.0, *G_JOINT_PAGE):
        fig, _ = _page_figure(0.0, 0.0, *G_JOINT_PAGE)
        _draw_joint_maps(fig, {"df": df, "joint": joint}, FS)
    return fig


def draw_figure(ctx, *, family="Arial"):
    """Render the composite to an SVG string (fonts outlined, no text)."""
    from zebra_group_escape import plots

    global PAGE_W, PAGE_H
    PAGE_W = G_PAGE_W
    lay = _group_layout(ctx["group"])
    ms = lay["map_scale"]
    PAGE_H = lay["page_h"]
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
        x0, y0, x1, y1 = _map_rect(MAP_FRAME_RECT, ms)
        base.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, facecolor="white",
                                 edgecolor="none", zorder=2))

        # -- panel a: the escape map ----------------------------------------
        map_ax = fig.add_axes(_figure_rect(_map_rect(MAP_RECT, ms)), aspect="equal",
                              zorder=4)
        # A muted mosaic so the tracks read first, fainter non-focal tracks,
        # and few, fine arrows.
        a_scale = G_MAP["arrow_scale"]
        plots.draw_escape_map(
            map_ax, _muted_mosaic(ctx["img"]),
            ctx["extent"], ctx["df_pos"],
            ctx["df_bearings"], FOCAL_TRACK,
            arrow_mode="distance",
            arrows_every_m=G_MAP["arrows_every_m"],
            arrow_length=12.0,
            tail_width_pt=1.2 * a_scale,
            head_width_pt=6.0 * a_scale,
            head_length_pt=7.5 * a_scale,
            arrow_shrink_pt=2.0 * a_scale,
            arrow_edge_width=G_MAP["arrow_edge"],
            arrow_alpha=1.0,
            other_alpha=G_MAP["other_alpha"],
            other_lw=G_MAP["other_lw"],
            focal_lw=G_MAP["focal_lw"],
            other_stride=3, focal_stride=2, frame_max=FRAME_MAX,
            decimate_m=MAP_VERTEX_SPACING_M)
        map_ax.images[0].set_interpolation("none")
        plots._finish_escape_map(
            map_ax, ctx["extent"], PANEL_XLIM, PANEL_YLIM, None,
            "black", G_MAP["focal_lw"], "white", pre, post,
            tight_layout=False, legend_loc="center",
            legend_anchor=G_MAP_LEGEND_ANCHOR, fancybox=True,
            legend_arrow_size=9,
            legend_arrow_edge_width=MAP_ARROW_SCALE,
            framealpha=0.85, scale_bar=False, compass=False,
            period_labels=("Pre-approach", "Post-approach"))

        # -- panels d-j: the group models -----------------------------------
        _draw_group_panels(fig, ctx["group"], sizes)

        # -- overlay: callouts, scale bar, north arrow, text ----------------
        overlay = page_axes(10)
        # resolve the aspect-adjusted map box before mapping page points
        fig.canvas.draw()
        for key in ("pre", "post"):
            spec = dict(INSET_PRE if key == "pre" else INSET_POST, **G_INSETS[key])
            spec = dict(spec, center=_map_point(spec["center"], ms), r=spec["r"] * ms,
                        side=spec["side"] * ms,
                        arrow=tuple(_map_point(p, ms) for p in spec["arrow"]))
            color = pre if key == "pre" else post
            _draw_inset(map_ax, overlay, fig, key, spec, ctx["anchors"][key], color,
                        body_arrow=False, cone_lw=G_MAP["cone_lw"],
                        ring_lw=G_MAP["ring_lw"], halo_lw=G_MAP["halo_lw"])
            _draw_frame_inset(fig, key, spec, ctx["frame_insets"][key], color)
        ctx["_step_tiles"] = _draw_step_panel(fig, overlay, ctx["step_panel"], sizes)
        # a: the photograph, an inset in the map (placed by _embed_artwork),
        # flush with the top-right corner of the drawn (aspect-adjusted) map,
        # with no border.
        photo_rect = _photo_rect(map_ax, ms)
        ctx["_photo_rect"] = photo_rect
        photo_ax = fig.add_axes(_figure_rect(photo_rect), zorder=9)
        photo_ax.set_gid("photo-inset")
        photo_ax.axis("off")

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

        # (the periods are labelled in panel e)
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
    return _embed_artwork(buffer.getvalue(), ctx, caption=group_caption(ctx["group"]),
                          map_scale=ms, photo_rect=ctx["_photo_rect"])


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
    stem.with_suffix(".html").write_text(_html_page(svg, caption=metadata["caption"]))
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
                    "pinned data and the five group fits (no sampling).")
    parser.add_argument("--data-root", type=Path,
                        default=ROOT / ".cache/zebra-figure" / DATA_REVISION)
    parser.add_argument("--download", action="store_true",
                        help="fetch any missing pinned unwrap-data files")
    parser.add_argument("--output-dir", type=Path,
                        default=ROOT / "assets" / "zebra-group-publication",
                        help="export directory (default: assets/zebra-group-publication)")
    parser.add_argument("--group-fit-dir", type=Path,
                        help="directory with the zebra_masked5m_M0..M4 fit caches "
                             "(default: <data-root>/fit_cache)")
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
    # The convergence gate is the notebook's, on each of the five group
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
        "code_revision": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "python": platform.python_version(),
        "font_family": args.font_family,
        "fonts": fonts,
        "packages": {name: importlib.metadata.version(name) for name in
                     ("numpy", "scipy", "pandas", "matplotlib", "xarray",
                      "h5netcdf", "h5py", "arviz", "cairosvg", "pymupdf")},
        "map_window": {"observation": OBS, "focal_track": FOCAL_TRACK,
                       "frame_max": FRAME_MAX,
                       "xlim": list(PANEL_XLIM), "ylim": list(PANEL_YLIM),
                       "mosaic_qlim": list(MOSAIC_YLIM),
                       "mosaic_max_side_px": MOSAIC_MAX_SIDE_PX,
                       "mosaic_embed_side_px": MOSAIC_EMBED_SIDE,
                       "trajectory_vertex_spacing_m": MAP_VERTEX_SPACING_M},
        "artwork": artwork,
        "inset_anchors": ctx["anchors"],
        "scare_frame_note": SCARE_FRAME_NOTE,
        "caption": group_caption(ctx["group"]),
    }
    g = ctx["group"]
    metadata["before_after"] = g["before_after_summary"]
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
    stem = write_outputs(args.output_dir, ctx, svg, metadata, family=args.font_family)
    print(f"Wrote SVG, PDF, PNG, HTML and provenance JSON: {stem}")


# ---------------------------------------------------------------------------
# Supplements
# ---------------------------------------------------------------------------
SUPPLEMENTS_DOC = """Render the three zebra supplementary figures from a pinned, stored fit.

Nothing is refitted: the "+ neighbor alignment" fit (``zebra_masked5m_M2``)
is read from a stored posterior whose SHA-256 is pinned below, and every
other input file (observations, fonts) is pinned the same way. The command
stops before any work if a pinned file is missing or differs.

Figures (file names as in the paper repository, ``figures/``):

* ``zebra_ppc.png``: ``plots.plot_ppc``, called as in
  ``zebra_group_escape.ipynb``;
* ``zebra_density_curves.png``: ``plots.plot_density_curves_supplement``,
  with the inputs :func:`load_group_context` computes;
* ``zebra_joint_density.png``: :func:`joint_maps`, the predictive density
  over pairs of predictors.

The study code saves PDFs; as for ``assets/zebra-group/*.png``, the PDF is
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
SUPP_FIGURES = ("zebra_ppc.png", "zebra_density_curves.png", "zebra_joint_density.png")
#: The zebra figures' draws and bootstraps use the posthoc functions'
#: default seeds (recorded in the provenance file).
ZEBRA_SEEDS = {"ppc_stats": 123, "ppc_direction_stats": 123,
               "ppc_individual_alignment": 123, "individual_density_curves": 11,
               "predictor_density_curves": 1}
#: "+ neighbor alignment", the model whose PPC and curves the paper shows.
ZEBRA_BEST = "+ neighbor alignment"
ZEBRA_MIN_SPEED = G_MIN_SPEED
PNG_DPI = 150

#: Files under --zebra-fit-dir (same bytes as :data:`GROUP_FIT_HASHES`;
#: only the best model is read).
ZEBRA_FIT_INPUTS = {f"{GROUP_FIT_PREFIX}_M2{ext}": GROUP_FIT_HASHES[f"{GROUP_FIT_PREFIX}_M2{ext}"]
                    for ext in (".nc", ".meta.json")}
#: Files under --font-dir.
FONT_INPUTS = {
    "arial.ttf": "35c0f3559d8db569e36c31095b8a60d441643d95f59139de40e23fada819b833",
    "arialbd.ttf": "4044aa6b5bebbc36980206b45b0aaaaa5681552a48bcadb41746d5d1d71fd7b4",
    "arialbi.ttf": "2f371cd9d96b3ac544519d85c16dc43ceacdfcea35090ee8ddf3ec5857c50328",
    "ariali.ttf": "70ade233175a6a6675e4501461af9326e6f78b1ffdf787ca0da5ab0fc8c9cfd6",
}
#: Files under --data-root read by data.build_zebra_step_table:
#: the approach frames, the species list, and the postures and bearings of
#: every Grevy's zebra track of the four flights.
ZEBRA_DATA_INPUTS = {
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


def zebra_files_read(root):
    """The per-track files ``build_zebra_step_table`` reads (from spp_ids.csv)."""
    from zebra_group_escape import data as preprocess

    files = ["zebra_bearings/scare_frames.csv", "zebra_bearings/spp_ids.csv"]
    for obs in preprocess.OBSERVATIONS:
        for track in preprocess.grevys_tracks(obs, Path(root)):
            n = track.rsplit("-", 1)[1]
            files += [f"zebra_bearings/postures/{obs}-{n}.parquet",
                      f"zebra_bearings/raw/{track}.parquet"]
    return sorted(files)


def register_fonts(font_dir):
    """Register the pinned Arial files (:data:`FONT_INPUTS`) and require that
    Arial resolves to them (:func:`unwrap.plots.register_pinned_fonts`)."""
    return register_pinned_fonts(font_dir, FONT_INPUTS)


def save_pdf(fig, path):
    """``unwrap.plots.save_figure``'s PDF call without the creation date
    (matplotlib's default Creator and Producer are kept), so the bytes
    depend only on the content and the matplotlib version."""
    fig.savefig(path, dpi=300, bbox_inches="tight", pad_inches=0.01, transparent=False,
                metadata={"CreationDate": None})


class redirect_save:
    """Temporarily route a plots module's ``_save`` to ``path``.

    ``module`` must be the one that defines the figure function: ``plots``
    only re-exports it, so patching ``plots`` would change nothing."""

    def __init__(self, module, path):
        self.module, self.path, self.calls = module, Path(path), 0

    def __enter__(self):
        self.original = self.module._save

        def _save(fig, save, save_path):
            if save:
                save_pdf(fig, self.path)
                self.calls += 1
        self.module._save = _save
        return self

    def __exit__(self, *exc):
        self.module._save = self.original
        if exc[0] is None and self.calls != 1:
            raise RuntimeError(f"expected one save, got {self.calls}")


def pdffonts(path):
    """Font names ``pdffonts`` lists; raise if any is not an Arial face."""
    out = subprocess.run(["pdffonts", str(path)], check=True, capture_output=True,
                         text=True).stdout.splitlines()[2:]
    names = sorted({line.split()[0].split("+", 1)[-1] for line in out if line.strip()})
    other = [n for n in names if not n.startswith("Arial")]
    if other:
        raise SystemExit(f"{path.name}: non-Arial fonts {other}")
    return names


def compact_ppc_png(path):
    """Tighten the wide gaps between sections of the paper's zebra check.

    The 7 pt labels and the grid of individual zebras need their usual
    spacing. Only shorten fully white gaps wider than two lines of type,
    leaving 8 pt of separation. Never resample a panel or reconstruct text.
    """
    from PIL import Image

    with Image.open(path) as image:
        rgb = np.asarray(image.convert("RGB"))
    ink = np.flatnonzero(np.any(rgb != 255, axis=(1, 2)))
    keep = np.ones(len(rgb), dtype=bool)
    pixels_per_pt = PNG_DPI / 72
    for last, first in zip(ink[:-1], ink[1:]):
        if first - last - 1 > 14 * pixels_per_pt:
            keep[last + 1 + round(8 * pixels_per_pt):first] = False
    if not keep.all():
        Image.fromarray(rgb[keep]).save(path, dpi=(PNG_DPI, PNG_DPI))


def rasterize(pdf, png):
    """150 dpi PNG of a one-page PDF (poppler), as assets/zebra-group/*.png."""
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(["pdftoppm", "-png", "-r", str(PNG_DPI), "-singlefile",
                        str(pdf), str(Path(tmp) / "page")], check=True)
        shutil.move(str(Path(tmp) / "page.png"), str(png))


# ---------------------------------------------------------------------------
# Zebras
# ---------------------------------------------------------------------------
def render_zebra(data_root, fit_dir, out_dir, only):
    import arviz as az

    from zebra_group_escape import data as preprocess
    from zebra_group_escape import plots, posthoc, ppc_plots, result_plots

    code = posthoc.CACHE_CODES[ZEBRA_BEST]
    if code != "M2":
        raise SystemExit(f"{ZEBRA_BEST!r} maps to {code}, not the pinned M2 fit")
    df = preprocess.build_zebra_step_table(data_root=Path(data_root))
    best = az.from_netcdf(Path(fit_dir) / f"{GROUP_FIT_PREFIX}_{code}.nc")
    gate = posthoc.fit_gate(best, model=ZEBRA_BEST)
    if gate["divergences"] or gate["flagged"]:
        raise SystemExit(f"{ZEBRA_BEST}: {gate['divergences']} divergences, "
                         f"{gate['flagged']} estimates fail the notebook gate")
    plots.set_style()
    results = {}
    with tempfile.TemporaryDirectory() as tmp:
        if "zebra_ppc.png" in only:
            # zebra_group_escape.ipynb, posterior predictive check cell.
            ppc_pop, ppc_ind = posthoc.ppc_stats(best, df)
            ppc_dir_pop, ppc_dir_ind = posthoc.ppc_direction_stats(best, df)
            ppc_dir_group, _ = posthoc.ppc_direction_stats(best, df, by="group_direction")
            ppc_align = posthoc.ppc_individual_alignment(best, df)
            pdf = Path(tmp) / "zebra_group_ppc.pdf"
            with redirect_save(ppc_plots, pdf):
                fig = plots.plot_ppc(ppc_pop, ppc_ind, ppc_align,
                                     posthoc.group_summary_stats(best, df),
                                     ppc_dir_pop, ppc_dir_ind, ppc_dir_group,
                                     save_path="figures/zebra/zebra_group_ppc.pdf")
            plt.close(fig)
            results["zebra_ppc.png"] = {"pdf_fonts": pdffonts(pdf)}
            png = Path(out_dir) / "zebra_ppc.png"
            rasterize(pdf, png)
            compact_ppc_png(png)
        if "zebra_density_curves.png" in only:
            # The inputs load_group_context computes.
            effects = posthoc.approach_effects(best, df)
            individuals = posthoc.individual_density_curves(best, df)
            speed_curves = posthoc.speed_density_curves(best, df, min_speed=ZEBRA_MIN_SPEED)
            distance_curves = posthoc.predictor_density_curves(best, df, predictor="distance")
            pdf = Path(tmp) / "zebra_density_curves.pdf"
            with redirect_save(result_plots, pdf):
                fig = plots.plot_density_curves_supplement(
                    effects, individuals, speed_curves, distance_curves,
                    save_path="figures/zebra/zebra_density_curves.pdf")
            plt.close(fig)
            results["zebra_density_curves.png"] = {"pdf_fonts": pdffonts(pdf)}
            rasterize(pdf, Path(out_dir) / "zebra_density_curves.png")
        if "zebra_joint_density.png" in only:
            pdf = Path(tmp) / "zebra_joint_density.pdf"
            with redirect_save(plots, pdf):
                fig, _ = joint_maps(best, df)
            plt.close(fig)
            results["zebra_joint_density.png"] = {"pdf_fonts": pdffonts(pdf)}
            rasterize(pdf, Path(out_dir) / "zebra_joint_density.png")
    return {"figures": results, "model": ZEBRA_BEST, "fit": f"zebra_masked5m_{code}",
            "n_steps": int(len(df)),
            "gate": {k: (float(v) if isinstance(v, float) else int(v))
                     for k, v in gate.items() if k in ("divergences", "flagged",
                                                       "max_r_hat", "min_ess_bulk")}}


SUPP_SOURCES = ("notebooks/zebra_group_escape/figures.py",
                "notebooks/zebra_group_escape/models.py",
                "notebooks/zebra_group_escape/plots.py",
                "notebooks/zebra_group_escape/plot_common.py",
                "notebooks/zebra_group_escape/map_plots.py",
                "notebooks/zebra_group_escape/design_plots.py",
                "notebooks/zebra_group_escape/ppc_plots.py",
                "notebooks/zebra_group_escape/result_plots.py",
                "notebooks/zebra_group_escape/posthoc.py",
                "notebooks/zebra_group_escape/step_terms.py",
                "notebooks/zebra_group_escape/directions.py",
                "notebooks/zebra_group_escape/model_comparison.py",
                "notebooks/zebra_group_escape/response_curves.py",
                "notebooks/zebra_group_escape/joint_density.py",
                "notebooks/zebra_group_escape/ppc.py",
                "notebooks/zebra_group_escape/decomposition.py",
                "notebooks/zebra_group_escape/data.py",
                "unwrap/inference.py", "unwrap/circular.py", "unwrap/plots.py",
                "unwrap/pinned.py")


def supp_code_revision():
    """HEAD and whether this figure's own sources differ from it (other
    files are ignored, so unrelated work in the checkout does not change the
    record)."""
    try:
        rev = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
        dirty = subprocess.check_output(["git", "status", "--porcelain", "--", *SUPP_SOURCES],
                                        cwd=ROOT, text=True).strip()
    except (OSError, subprocess.CalledProcessError):
        return {"commit": None, "sources_differ_from_commit": None}
    return {"commit": rev, "sources_differ_from_commit": bool(dirty)}


def main_supplements(argv=None):
    parser = argparse.ArgumentParser(description=SUPPLEMENTS_DOC.split("\n\n")[0])
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--data-root", type=Path, required=True,
                        help=f"unwrap-data checkout at {SUPP_DATA_REVISION}")
    parser.add_argument("--zebra-fit-dir", type=Path,
                        help=f"directory with {GROUP_FIT_PREFIX}_M2.nc (default: <data-root>/fit_cache)")
    parser.add_argument("--font-dir", type=Path, required=True,
                        help="directory with arial.ttf, arialbd.ttf, ariali.ttf, arialbi.ttf")
    parser.add_argument("--only", nargs="+", choices=SUPP_FIGURES, default=list(SUPP_FIGURES),
                        help="render only these figures")
    args = parser.parse_args(argv)
    only = [f for f in SUPP_FIGURES if f in args.only]
    fit_dir = args.zebra_fit_dir or args.data_root / "fit_cache"

    # Every pinned input is checked before any work.
    fonts = register_fonts(args.font_dir)
    inputs = {"fonts": fonts["files_sha256"]}
    zebra = [f for f in only if f.startswith("zebra")]
    if zebra:
        inputs.setdefault("data_root", {}).update(
            check_files(args.data_root, ZEBRA_DATA_INPUTS, "zebra data inputs"))
        # The pinned species list decides which track files are read: all pinned.
        unpinned = sorted(set(zebra_files_read(args.data_root)) - set(ZEBRA_DATA_INPUTS))
        if unpinned:
            raise SystemExit(f"zebra step table reads unpinned files: {unpinned}")
        inputs["zebra_fit_dir"] = check_files(fit_dir, ZEBRA_FIT_INPUTS, "zebra fits")
    inputs["data_root"] = dict(sorted(inputs.get("data_root", {}).items()))

    out_dir = args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    record = {"script": "notebooks/zebra_group_escape/figures.py supplements",
              "data_repository": "jgraving/unwrap-data",
              "data_revision": SUPP_DATA_REVISION, "code_revision": supp_code_revision(),
              "figures": only, "inputs_sha256": inputs, "fonts": fonts,
              "rasterization": {"tool": "pdftoppm", "dpi": PNG_DPI},
              "seeds": {}, "details": {}}
    timings = {}
    if zebra:
        t = time.perf_counter()
        info = render_zebra(args.data_root, fit_dir, out_dir, zebra)
        timings["zebra"] = time.perf_counter() - t
        record["seeds"]["zebra"] = ZEBRA_SEEDS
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
    """Panel d on its own, at its size in the main figure.

    The causal diagram behind the concentration models: the approach acts on
    heading concentration directly and through speed, neighbor distance and
    neighbor alignment; the target is the bold alignment -> kappa arrow. Drawn
    at :data:`G_DAG_RECT` (points) with a margin for the nodes at the edge, an
    icon on each node, the two speeds stacked in one shaded box and the
    response in blue. Saved to ``save_path`` (None: not saved). Returns the
    figure.
    """
    from zebra_group_escape import plots

    x0, y0, x1, y1 = G_DAG_RECT
    w, h, m = x1 - x0, y1 - y0, 14.0
    fig = plt.figure(figsize=((w + 2 * m) / 72, (h + 2 * m) / 72))
    ax = fig.add_axes([m / (w + 2 * m), m / (h + 2 * m),
                       w / (w + 2 * m), h / (h + 2 * m)])
    plots.draw_dag(ax, fontsize=FS["degree"] * 0.85, icons=True,
                   response_color=plots.ESTIMATE_COLOR, stack_speeds=True)
    plots._save(fig, save_path is not None, save_path)
    return fig


def density_sweeps(idata, df, save_path="figures/zebra/zebra_density_sweeps.pdf"):
    """Panels h-j on their own, from the "+ neighbor alignment" fit.

    Computes the summaries :func:`load_group_context` computes for the main
    figure (``posthoc``: relative heading densities, the density at the
    neighbor direction against speed and neighbor distance, the approach
    effects and the densities over each predictor's range) and draws them
    with :func:`plot_density_sweeps`. Saved to ``save_path`` (None: not
    saved). Returns the figure.
    """
    from zebra_group_escape import plots, posthoc

    over_range = posthoc.relative_densities_over_range
    fig = plot_density_sweeps(
        df,
        rel=posthoc.relative_heading_densities(idata, df),
        speed_curves=posthoc.speed_density_curves(idata, df, min_speed=G_MIN_SPEED),
        distance_curves=posthoc.predictor_density_curves(idata, df, predictor="distance"),
        effects=posthoc.approach_effects(idata, df),
        speed_rel=over_range(idata, df, predictor="speed",
                             range_q=G_ALIGN_RANGE_Q, min_value=G_MIN_SPEED),
        distance_rel=over_range(idata, df, predictor="distance", range_q=G_ALIGN_RANGE_Q),
        align_rel=over_range(idata, df, predictor="alignment", range_q=G_ALIGN_RANGE_Q),
    )
    plots._save(fig, save_path is not None, save_path)
    return fig


def joint_maps(idata, df, save_path="figures/zebra/zebra_joint_density.pdf"):
    """The supplement on pairs of predictors, from the "+ neighbor alignment" fit.

    The predictive density at the neighbor direction over each pair of
    predictors in :data:`G_JOINT_PAIRS` (``posthoc.joint_density_grid``),
    drawn by :func:`plot_joint_maps`. Saved to ``save_path`` (None: not
    saved). Returns ``(fig, joint)``, with ``joint`` the grids by pair.
    """
    from zebra_group_escape import plots, posthoc

    joint = {(x, y): posthoc.joint_density_grid(idata, df, x=x, y=y)
             for x, y in G_JOINT_PAIRS}
    fig = plot_joint_maps(df, joint)
    plots._save(fig, save_path is not None, save_path)
    return fig, joint


if __name__ == "__main__":
    raise SystemExit(main())
