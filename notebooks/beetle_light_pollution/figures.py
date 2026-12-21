"""Paper figures of the beetle light-pollution study, one CLI::

    python notebooks/beetle_light_pollution/figures.py [composite] [--download] ...
    python notebooks/beetle_light_pollution/figures.py supplements --output-dir DIR ...

``composite`` (the default) rebuilds the seven-panel beetle figure and the
floodlight-density supplement from observed bearings and a saved fit (see
FIGURE.md in this folder). ``supplements`` draws the posterior predictive
check ``beetle_ppc_OFF_ON.pdf`` (see the section of that name below). No
sampling, notebook execution, browser, or manuscript checkout is needed:
both read pinned inputs and never refit.
"""
from __future__ import annotations

import argparse
from copy import deepcopy
import importlib.metadata
import io
import json
from pathlib import Path
import platform
import subprocess
import sys
import time
import xml.etree.ElementTree as ET

import matplotlib as mpl

# Headless rendering for the command line; in a notebook kernel (which
# imports this module for the standalone panels) keep the inline backend.
if "ipykernel" not in sys.modules:
    mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import xarray as xr

HERE = Path(__file__).resolve().parent
NB = HERE.parent
REPO = NB.parent
if str(NB) not in sys.path:
    sys.path.insert(0, str(NB))  # the study package and notebooks/stable_pdf.py

from beetle_light_pollution.plots import (  # noqa: E402
    OFF, ON, STUDY, STUDY_PATH, FLOOD_DIR, FLOOD_HALFWIDTH,
    _mean_hdi, _vonmises_interval_mass, floodlight_estimands, level_summaries, typical_mass,
)
from beetle_light_pollution.data import load_beetle_model_table  # noqa: E402
from beetle_light_pollution.posthoc import (  # noqa: E402
    beetle_directions, between_agreement, fitted_beetle_density, free_light_off,
    new_beetle_density, pooled_light_off,
    population_directions,
)
from unwrap.circular import A_of_kappa, circular_mean, resultant_length_angles, von_mises_kde
from unwrap.link.numpy import circular_modulo, softplus
from unwrap import pinned
from unwrap.pinned import sha256
from unwrap.plots import resolve_fonts

ASSET = NB / "assets" / "beetle_arena.svg"
FLOODLIGHT_ASSET = ASSET.with_name("beetle_floodlight.svg")
DATA_REVISION = "31eb4bdb4a0fe9a0c0bd20df7f101dbd884a8dcc"
#: The observations, from jgraving/unwrap-data at :data:`DATA_REVISION`.
INPUT_HASHES = {
    "beetle_security_light/SecurityLightBergsig.txt":
        "5a3acd579c166c4357204566fbf9eca1233d220af0faf48cffd87ccf2155f78f",
}
#: The treatment fit and the LOIO ELPD per beetle (``fit.py --loio``), from
#: jgraving/unwrap-fits at :data:`fit.FITS_PIN_REVISION`.
FIT_NAME = "beetles_light_fit"
FITS_HASHES = {
    "fit_cache/beetles_light_fit.nc":
        "f3efe31f9af4bf16b76e3a85df815736ff89166a4bb59f4776d7f7638397bd1d",
    "fit_cache/beetles_light_fit.meta.json":
        "d24580d174c82383c3342d2cf7be2ebd468422dc146368f66614b2039d53f895",
    "loio/beetle_light/loio_light.csv":
        "baf9e26c24eccb0b0158d40a393910aa76b9e522cc402686732270cc29ca9af0",
    "loio/beetle_light/loio_pooled.csv":
        "eb40677027f52f17a38814c5ae032a09bbd823c83f410f7fb465f89e2f286f25",
    "loio/beetle_light/loio_additive.csv":
        "bc364a13c8296d0dd6a57e4ad6612b257aecd9d706aa8ad9b7e06b128b6d03c7",
    "loio/beetle_light/loio_baseline.csv":
        "c5dfce0376938f39643f97f53301bffef16d80095f66ce7250692400c90c9f62",
}
#: Panel f rows, top to bottom, with their tick labels, inks and markers
#: (neutral, as in the bat figure's LOIO panel, so they don't
#: read as the light-off/light-on colours).
LOIO_MODELS = (("light", "Pooled light-on only"), ("pooled", "Pooled per treatment"),
               ("additive", "Pooled contrast"), ("baseline", "No treatment"))
LOIO_INKS = {"light": "#262626", "pooled": "#505050", "additive": "#7a7a7a",
             "baseline": "#a8a8a8"}
LOIO_MARKERS = {"light": "o", "pooled": "^", "additive": "D", "baseline": "s"}


def _loio_models(summary):
    """The rows of panel g present in ``summary``, in :data:`LOIO_MODELS` order."""
    return [(m, label) for m, label in LOIO_MODELS if m in summary]
INK = "#262626"
MUTED = "#686868"
RULE = "#dededc"
HALFWIDTH = FLOOD_HALFWIDTH
#: Bearings at which panel b's predictive density is evaluated.
PREDICTIVE_THETA = np.linspace(-np.pi, np.pi, 360, endpoint=False)
HDI_PROB = 0.90
KDE_KAPPA = 80.0
SVG = "http://www.w3.org/2000/svg"
ARENA_CENTRE = np.array([151.31826, 77.6316])
ARENA_RADII = np.array([128.976, 50.27067])
ARENA_BOUNDS = {condition: (x, 70, 110, 110 * 122 / 262)
                for condition, x in (("off", 20), ("on", 145))}
SCHEMATIC_PATH_WIDTH = 3.4
CAPTION = (
    "Artificial light shifts dung beetle orientation at multiple levels. "
    "(a) Each of ten beetles repeatedly exits the arena, with ten trials per "
    "lighting condition; four light-on bearings are missing. Matched light-off "
    "and light-on arena schematics show the two conditions experienced by the "
    "same beetles. Illustrative exits are dispersed with the light off and "
    "cluster toward the floodlight with the light on. Paths and beetle "
    "positions are schematic, not observed trajectories or a fitted sample. "
    "(b) Where a new individual exits: its predictive heading density in each "
    "condition, integrating its direction and concentration offsets over "
    "their fitted population distributions (lines, posterior means; bands, "
    "pointwise 90% intervals). With the light off the selected model has no "
    "shared direction, so a new individual's exits are uniform (justified in f). "
    "Dots show each beetle's observed circular mean bearing. Bearings increase clockwise "
    "from north, viewed from above. The lamp icon is schematic. The arc is "
    f"centered at {STUDY['sector_center_degrees']:g}° with a "
    f"{STUDY['sector_halfwidth_degrees']:g}° half-width, using the nominal "
    "south-southwest bearing reported by Foster et al. (2021), rather than a "
    "surveyed azimuth. Sector probabilities and intervals are conditional on "
    "this approximate center. "
    "In c-e, filled points and bars are the population (posterior means and "
    "90% highest-density intervals) and small points each beetle's posterior "
    "mean, from its own fitted direction and concentration. "
    "(c) Within-individual concentration of a typical individual (offsets at "
    "zero), converted to mean resultant length using I₁(κ)/I₀(κ). "
    "(d) Between-individual agreement: the agreement of a new individual's "
    "direction with the population direction, A(κ_μ), which is 0 with the "
    "light off (no shared direction). "
    "(e) Probability of an exit within the marked sector for a typical individual; "
    "with the light off it is the uniform 0.25 (dashed line). "
    "(f) Leave-one-individual-out (LOIO) cross-validation justifies the "
    "uniform light-off assumption. The names describe each beetle's mean "
    "direction offsets only; concentrations are partially pooled in every "
    "model. Pooled contrast: a baseline offset per beetle plus a light-contrast offset, so "
    "each beetle's light-on direction is its light-off direction plus a "
    "light offset; this ties the two together, and light-on agreement "
    "cannot exceed light-off agreement. Pooled per treatment: separate offsets "
    "for off and on, each partially pooled around that condition's population "
    "direction. Pooled light-on only: the selected model, shown in "
    "b-e, with the light-on offsets partially pooled and a free light-off "
    "direction per beetle (uniform for a new beetle). No treatment: no "
    "light terms. "
    "Expected log predictive density (ELPD) of a held-out "
    "individual's exits, with all of its offsets integrated out, summed over "
    "the ten beetles, shown as the paired difference from the selected "
    "model (bars, one standard error of the difference across beetles); "
    "below zero means worse predictions for a new individual. No beetle "
    "has Pareto k̂ above 0.7 under the selected model."
)


def prepare_inputs(root, *, download=False):
    """Fetch only the pinned files, or validate an existing local copy (never replaced).
    """
    from beetle_light_pollution import fit

    pinned.fetch(root, INPUT_HASHES, DATA_REVISION, download=download)
    return pinned.fetch(root, FITS_HASHES, fit.FITS_PIN_REVISION, download=download,
                        repo=pinned.FITS_REPO)


def posterior_arrays(post, *, sector_center=FLOOD_DIR):
    """The estimands of the figure, from :func:`plots.level_summaries`.

    Use named dimensions so chain/draw storage order cannot change the result.
    Each summary panel shows two levels. ``key`` summarises the ten fitted
    beetles per draw (the average of each beetle's value; for ``between`` the
    resultant length of their directions), ``key_individual`` holds each
    beetle and ``key_population`` (off, on) the population: a typical beetle
    (offsets at zero), or for ``between`` a new beetle's agreement with the
    population, ``None`` where the model has none (the light off under the
    treatment model, which gives each beetle its own light-off direction).
    ``mu`` holds the population directions (``None`` likewise) and
    ``predictive`` the heading density averaged over the fitted beetles
    (panel b).
    """
    if free_light_off(post):
        names = ("on", "kappa_Intercept", "kappa_Light", "off:Individual", "on|Individual",
                 "on|Individual_kappa")
    elif pooled_light_off(post):
        names = ("Intercept", "Light", "kappa_Intercept", "kappa_Light", "off|Individual",
                 "on|Individual", "off|Individual_kappa", "on|Individual_kappa")
    else:
        names = ("Intercept", "Light", "kappa_Intercept", "kappa_Light", "1|Individual",
                 "Light|Individual")
    for name in (*names, "kappa_1|Individual", "kappa_Light|Individual"):
        if name not in post:
            raise ValueError(f"Saved posterior is missing {name!r}")
        if not np.isfinite(post[name]).all():
            raise ValueError(f"Non-finite posterior values in {name!r}")
    levels = level_summaries(post, sector_center, HALFWIDTH)
    out = dict(levels)
    # c, e, f: a typical beetle (filled), each beetle (small points).
    for key in ("within", "mass", "density"):
        out[key] = np.stack(levels[f"{key}_population"])
    out["difference"] = out["mass"][1] - out["mass"][0]
    out["density_difference"] = out["density"][1] - out["density"][0]
    # d: a new beetle's agreement with the population (filled), and the ten
    # beetles' agreement with each other (open).
    if any(p is None for p in levels["between_population"]):  # the additive model
        out["between_sample"] = None
    else:
        out["between_sample"] = levels["between"]
        out["between"] = np.stack(levels["between_population"])
    out["mu"] = [None if m is None else m.ravel() for m in population_directions(post)]
    out["predictive"] = (new_beetle_density(post, PREDICTIVE_THETA)
                         if free_light_off(post) or pooled_light_off(post)
                         else fitted_beetle_density(post, PREDICTIVE_THETA))
    return out


def panel_heading(fig, x, y, letter, title, title_x, *, align="center", letter_gap=None,
                  fontsize=9.5, va="top"):
    heading = fig.text(title_x, y - (0.003 if va == "top" else 0), title, fontsize=fontsize,
                       weight="bold", va=va,
                       ha=align, color=INK, linespacing=1.2)
    letter_align = "left"
    if letter_gap is not None:
        # Keep the heading centred on its axes and place its letter a fixed
        # number of typographic points before the rendered title.
        box = heading.get_window_extent(renderer=fig.canvas.get_renderer())
        left = fig.transFigure.inverted().transform((box.x0, 0))[0]
        x = left - letter_gap / (72 * fig.get_figwidth())
        letter_align = "right"
    fig.text(x, y, letter + ".", fontsize=13, weight="bold", va=va,
             ha=letter_align, color=INK)


def placed_vector(asset, prefix, *, x, y, width, height, path_color=None):
    """Place the original path-only artwork with unique IDs for each copy.

    The four arena exit paths use a common, legible stroke width.
    """
    root = ET.parse(asset).getroot()
    for element in root.iter():
        original_id = element.get("id")
        if path_color is not None and original_id in {"path3", "path4", "path23", "path24"}:
            element.set("style", element.get("style")
                        .replace("stroke:#3e1f51", f"stroke:{path_color}")
                        .replace("stroke-width:1.33333", f"stroke-width:{SCHEMATIC_PATH_WIDTH}")
                        .replace("stroke-linecap:butt", "stroke-linecap:round")
                        .replace("stroke-linejoin:miter", "stroke-linejoin:round"))
        if original_id:
            element.set("id", f"{prefix}-{original_id}")
    root.set("id", prefix)
    for key, value in (("x", x), ("y", y), ("width", width), ("height", height)):
        root.set(key, str(value))
    root.set("overflow", "visible")
    return root


def svg_matrix(linear, translation):
    values = (*linear[:, 0], *linear[:, 1], *translation)
    return "matrix(" + " ".join(f"{v:.9g}" for v in values) + ")"


def rolling_beetle(original, prefix, index, position, radial, size):
    """Place four original articulated poses with the abdomen over the ball.

    Each view keeps its own compact, foreshortened leg artwork. Transform
    the legs together with their body, so their joints and proportions do
    not depend on the arena radius or on a synthetic radial skeleton.
    """
    poses = (
        dict(ball=14, body=(22, 21, 20), legs=(15, 16, 17, 18, 19),
             anchor=(221.41477, 115.67518), head=(199.5, 102), flip=(1, 1),
             abdomen=(211.61821, 106.32956), rest=(-7, -8),
             leg_shapes={18: "M 203.35827 104.24067 L 204.8 109.8 L 210.3 114.0"}),
        dict(ball=25, body=(26, 32, 33), legs=(27, 28, 29, 30, 31),
             anchor=(151.07448, 22.453), head=(150, 36), flip=(1, -1),
             abdomen=(150.7357, 28.51591), rest=(1, -8),
             leg_shapes={
                 27: "M 152.69067 35.371467 L 157.1 35.6 L 158.2 32.8",
                 28: "M 147.83747 35.852133 L 143.1 36.1 L 142.4 32.6",
                 # Broader rear pair, with both toes still on the ball.
                 30: "M 145.1332 30.884533 L 140.6 27.8 L 142.3 24.7",
                 31: "M 156.314 31.298667 L 161.0 28.0 L 159.5 25.1"}),
        dict(ball=34, body=(35, 41, 42), legs=(36, 37, 38, 39, 40),
             anchor=(82.74406, 32.1399), head=(87.5, 45), flip=(1, -1),
             abdomen=(85.29976, 36.01711), rest=(3.5, -7),
             leg_shapes={
                 38: "M 80.8 41.8 L 81.0 44.2 L 84.777467 43.808267",
                 39: "M 89.890933 43.4808 L 93.0 42.5 L 94.0 39.5",
                 40: "M 91.170133 38.514533 L 95.0 37.0 L 94.8 35.1"}),
        dict(ball=5, body=(8, 7, 6), legs=(9, 10, 11, 12, 13),
             anchor=(239.24303, 38.07613), head=(210.5, 40.5), flip=(-1, 1),
             abdomen=(221.47183, 29.21353), rest=(8, -8),
             leg_shapes={
                 # The middle leg steps toward the arena, clear of the two
                 # hind legs that reach back onto the ball.
                 11: "M 217.3 34.8 L 218.2 40.8 L 216.1 43.0",
                 12: "M 226.02587 31.765467 L 228.7 31.7 L 232.4 31.3"}),
    )
    pose = poses[index]
    mirror = np.diag(pose["flip"])
    source = mirror @ (np.array(pose["anchor"]) - np.array(pose["head"]))
    angle = np.angle(np.exp(1j * (np.arctan2(radial[1], radial[0])
                                  - np.arctan2(source[1], source[0]))))
    angle = np.clip(angle, -np.deg2rad(25), np.deg2rad(25))
    linear = size * np.array([[np.cos(angle), -np.sin(angle)],
                              [np.sin(angle), np.cos(angle)]]) @ mirror
    ball_shift = position - linear @ np.array(pose["anchor"])
    body_shift = (position + size * np.array(pose["rest"])
                  - linear @ np.array(pose["abdomen"]))
    beetle = ET.Element(f"{{{SVG}}}g", id=f"{prefix}-beetle-{index}",
                        attrib={"data-source-pose": str(pose["ball"])})

    def add_part(number, shift):
        part = deepcopy(original[f"{prefix}-path{number}"])
        part.set("id", f"{prefix}-beetle-{index}-path{number}")
        part.set("transform", svg_matrix(linear, shift))
        if number in pose["leg_shapes"]:
            # Adjust individual legs in the source pose's coordinates,
            # retaining its filled-triangle silhouette and stroke weight.
            part.set("d", pose["leg_shapes"][number])
        beetle.append(part)

    add_part(pose["ball"], ball_shift)
    # Keep the five visible leg silhouettes of each original view. Far-side
    # limbs are naturally occluded; drawing six separate legs would flatten
    # the perspective and turn the compact beetle into a radial starburst.
    for number in pose["legs"]:
        add_part(number, body_shift)
    for number in pose["body"]:
        add_part(number, body_shift)
    return beetle, linear @ np.array(pose["head"]) + body_shift


def arena_vector(condition):
    """Compose the treatment schematic from original vector paths.

    The on exits fan toward the nominal lamp bearing on the arena ellipse.
    Four original beetle views are adapted separately, with rear legs on the
    upper ball surfaces. Size and drawing order vary with foreground depth.
    """
    prefix = f"arena-light-{condition}"
    x, y, width, height = ARENA_BOUNDS[condition]
    root = placed_vector(ASSET, prefix, x=x, y=y, width=width, height=height,
                         path_color=OFF if condition == "off" else ON)
    if condition == "off":
        return root
    original = {element.get("id"): element for element in root}
    ground = original[f"{prefix}-path2"]
    title = root.find(f"{{{SVG}}}title")
    root[:] = [title, ground]
    # Original path IDs and foreground sprite anchors in SVG coordinates.
    path_ids = ("path3", "path4", "path23", "path24")
    bearings = FLOOD_DIR + np.deg2rad([-40, -12, 13, 40])
    beetles = []
    for index, (path_id, bearing) in enumerate(zip(path_ids, bearings)):
        rim = ARENA_CENTRE + ARENA_RADII * np.array([np.sin(bearing), -np.cos(bearing)])
        radial = rim - ARENA_CENTRE
        direction = radial / np.linalg.norm(radial)
        depth = (rim[1] - ARENA_CENTRE[1]) / ARENA_RADII[1]
        size = 0.94 + 0.08 * depth
        beetle, trail_end = rolling_beetle(original, prefix, index, rim, radial, size)
        # Two gentle cubic curves reach the back of each beetle. Monotone
        # progress along the exit ray avoids loops when the path is short.
        target = trail_end - ARENA_CENTRE
        normal = np.array([-direction[1], direction[0]])
        bend = 3.2 if index % 2 == 0 else -3.2
        points = [ARENA_CENTRE + fraction * target + offset * normal
                  for fraction, offset in ((0, 0), (0.15, bend), (0.35, -bend),
                                           (0.5, 0), (0.65, bend), (0.85, -bend), (1, 0))]
        coordinates = [" ".join(f"{value:.8g}" for value in point) for point in points]
        path = deepcopy(original[f"{prefix}-{path_id}"])
        path.set("d", f"M {coordinates[0]} C {' '.join(coordinates[1:4])} C {' '.join(coordinates[4:])}")
        root.append(path)
        beetles.append((rim[1], beetle))
    for _, beetle in sorted(beetles, key=lambda item: item[0]):
        root.append(beetle)
    return root


def schematic_lamp_position():
    """Project the nominal lamp bearing onto the same ellipse as the exits."""
    point = ARENA_CENTRE + 2.05 * ARENA_RADII * np.array([np.sin(FLOOD_DIR), -np.cos(FLOOD_DIR)])
    x, y, width, _ = ARENA_BOUNDS["on"]
    return np.array([x, y]) + (point - np.array([20, 8])) * width / 262


def draw_polar(fig, arrays, df, rect=None):
    """Panel b on ``fig``: the predictive heading density of a new beetle in
    each condition (density outward from a ring, posterior mean and 90%
    band) and each beetle's observed mean bearing on the outer rim, with the
    floodlight sector marked.
    ``rect`` is the axes rectangle in figure fractions (by default its place
    in the composite). Returns the figure position of the lamp label."""
    scale = TOP_LAYOUT_HEIGHT / FIG_HEIGHT
    rect = rect or [0.66, _top(0.54 + 0.375) - 0.375 * scale, 0.32, 0.375 * scale]
    ax = fig.add_axes(rect, projection="polar")
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_axis_off()
    theta = np.linspace(-np.pi, np.pi, 721)
    # Where a new beetle exits: its predictive heading density in each
    # condition (posterior mean, with a pointwise 90% band). With the light
    # off the selected model has no shared direction, so it is uniform, a
    # flat ring.
    predictive = arrays["predictive"]
    mean = predictive.mean(axis=1)
    band = np.stack([np.quantile(predictive, q, axis=1) for q in (0.05, 0.95)], axis=1)
    density = list(np.interp(theta, PREDICTIVE_THETA, m, period=2 * np.pi) for m in mean)
    bands = [np.stack([np.interp(theta, PREDICTIVE_THETA, b, period=2 * np.pi) for b in bb])
             for bb in band]
    scale = max(float(b.max()) for b in bands)
    base, amplitude, ring = 0.40, 0.48, 1.0
    for angle in np.arange(4) * np.pi / 2:
        ax.plot([angle, angle], [0, ring], lw=0.5, color=RULE, zorder=0)
    ax.plot(theta, np.full_like(theta, ring), lw=0.7, color="#c9c9c9", zorder=1)
    for condition, color in enumerate((OFF, ON)):
        low, high = (base + amplitude * b / scale for b in bands[condition])
        ax.fill_between(theta, low, high, color=color, alpha=0.25, linewidth=0)
        radius = base + amplitude * density[condition] / scale
        ax.plot(theta, radius, color=color, lw=1.7, solid_capstyle="round")
        for _, group in df[df.Light == condition].groupby("Individual", observed=True):
            bearing = circular_mean(group.HeadingRadians.to_numpy())
            ax.scatter([bearing], [ring], s=26, color=color, edgecolor="white", linewidth=0.45, zorder=5)
    # Clockwise compass bearings, viewed from above. Move S outside the
    # marked sector; the other labels sit just beyond the observation ring.
    for angle, label in zip(np.arange(4) * np.pi / 2, ("N", "E", "S", "W")):
        radius = 1.31 if label == "S" else 1.13
        ax.text(angle, radius, label, ha="center", va="center",
                color=MUTED, fontsize=7.5)
    sector = np.linspace(FLOOD_DIR - HALFWIDTH, FLOOD_DIR + HALFWIDTH, 100)
    ax.plot(sector, np.full_like(sector, 1.15), color=INK, lw=0.9)
    for angle in (sector[0], FLOOD_DIR, sector[-1]):
        ax.plot([angle, angle], [1.12, 1.18], color=INK, lw=0.9)
    ax.set_ylim(0, 1.36)
    # Polar axes shrink their box to remain circular at draw time. Apply that
    # aspect adjustment before converting the central spoke into figure
    # coordinates, so the lamp stays aligned with the rendered sector tick.
    ax.apply_aspect()
    point = ax.transData.transform((FLOOD_DIR, 1.39))
    return fig.transFigure.inverted().transform(point)


def draw_polar_legends(fig, conditions_at, levels_at):
    """Panel b's two legends: the light conditions (centred on
    ``conditions_at``) and population versus individual estimates (upper
    left corner at ``levels_at``), both in figure fractions."""
    handles = [Line2D([], [], color=c, marker="s", linestyle="none", ms=6,
                      markeredgewidth=0, label=t)
               for c, t in ((OFF, "Light off"), (ON, "Light on"))]
    fig.legend(handles=handles, loc="center", bbox_to_anchor=conditions_at,
               ncol=2, frameon=False, fontsize=8, handlelength=0.9,
               handletextpad=0.5, columnspacing=1.7)
    levels = [
        Line2D([], [], color=INK, lw=1.7, label="Population"),
        Line2D([], [], color=INK, lw=0, marker="o", ms=4,
               label="Individual"),
    ]
    fig.legend(handles=levels, loc="upper left", bbox_to_anchor=levels_at,
               frameon=False, fontsize=8, handlelength=1.6, labelspacing=1.4,
               borderaxespad=0, handletextpad=0.8)


#: Category rows of c-f, top to bottom, and the vertical extent shared by
#: every row panel so that the Off and On rows line up across panels.
ROWS = (0.0, 1.0)
ROW_LIMITS = (1.48, -0.42)  # inverted: the first category on top
#: Offset of the individual-level strip below its population estimate.
INDIVIDUAL_OFFSET = 0.3


#: Seed and height of the random vertical jitter of individual-level means.
JITTER_SEED, JITTER_WIDTH = 20261219, 0.16


def individual_jitter(n, row=0.0, width=JITTER_WIDTH):
    """Reproducible uniform jitter in a strip ``width`` tall, one draw per beetle."""
    rng = np.random.default_rng([JITTER_SEED, int(round(10 * row))])
    return rng.uniform(-0.5, 0.5, n) * width


def style_row_axes(ax):
    """Outward ticks and a bottom (value) spine only; the category rows
    need no axis line."""
    ax.tick_params(axis="both", length=3, width=0.7, direction="out", pad=3,
                   labelsize=8, colors=INK)
    ax.tick_params(axis="y", length=0, pad=4)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.spines["bottom"].set_visible(True)
    ax.spines["bottom"].set_linewidth(0.7)
    ax.spines["bottom"].set_color(INK)
    ax.grid(False)


def rows_index(row):
    """Condition index (0 off, 1 on) of a summary row."""
    return ROWS.index(row)


def draw_summary(fig, x, samples, label, *, difference=False, uniform=None,
                 individuals=None, lim=(0.0, 1.0), ticks=(0, 0.25, 0.5, 0.75, 1),
                 rect=None, categories=True, sample=None):
    """Population posterior mean and HDI, with individual posterior means below it.

    Values run horizontally (the measurement is the x-axis label), and the
    light-off and light-on rows are the categories on the y-axis.
    ``uniform`` is the reference level for a uniform heading distribution.
    ``individuals`` holds draws per beetle: (condition, draw, beetle), or
    (draw, beetle) for a difference. ``categories=False`` hides the row
    labels, for a panel that shares the rows of its left neighbour.
    ``sample`` (condition, draw) is drawn as an open point and interval in
    the strip below each row: a summary of the ten fitted beetles together.
    """
    left, bottom, width, height = rect or (x + 0.06, 0.2, 0.16, 0.17)
    ax = fig.add_axes([left, bottom, width, height])
    centre = sum(ROWS) / 2
    series = [(centre, samples, ON, individuals)] if difference else [
        (ROWS[0], samples[0], OFF, None if individuals is None else individuals[0]),
        (ROWS[1], samples[1], ON, None if individuals is None else individuals[1])]
    lower, top = lim
    step = ticks[1] - ticks[0]
    if difference:
        floor = min([min(_mean_hdi(samples, HDI_PROB))]
                    + [np.asarray(ind).mean(axis=0).min() for *_, ind in series if ind is not None])
        # A point barely below zero fits in the axis padding; only a real
        # negative value extends the axis (and adds a zero line).
        lower = 0.0 if floor > -0.03 * top else floor - 0.04 * top
    ticks = list(ticks)
    if lower < -step:
        ticks = list(np.arange(-step, lower, -step)[::-1]) + ticks
    # A little room past the outer ticks keeps end points clear of the spine.
    pad = 0.03 * (top - lower)
    # A little room left of the lowest value keeps a cap or beetle at zero
    # clear of the axis end.
    ax.set_xlim(lower - pad, top + pad)
    ax.set_ylim(*ROW_LIMITS)
    # Label every other tick of a crowded axis; the rest stay as minor ticks.
    labelled = ticks[::2] if len(ticks) > 3 and np.isclose(ticks[-1], 1.0) else ticks
    if not any(np.isclose(labelled, 0.0)) and any(np.isclose(ticks, 0.0)):
        labelled = ticks[1::2]
    ax.set_xticks(labelled, [f"{v:g}".replace("-", "−") for v in labelled])
    ax.set_xticks([v for v in ticks if not np.any(np.isclose(v, labelled))], minor=True)
    style_row_axes(ax)
    ax.tick_params(axis="x", which="minor", length=2, width=0.7, colors=INK)
    ax.spines["bottom"].set_bounds(min(lower, ticks[0]), ticks[-1])
    if lower < 0:
        ax.axvline(0, color=MUTED, lw=0.7, zorder=1)
    ax.set_xlabel(label, fontsize=8, color=INK, labelpad=4, linespacing=1.2)
    if uniform is not None:
        ax.axvline(uniform, color=MUTED, lw=0.9, linestyle=(0, (3, 3)), zorder=1)
        ax.text(uniform, ROW_LIMITS[1], "Uniform", ha="center", va="bottom",
                color=INK, fontsize=7.5)
    for row, draws, color, ind in series:
        if ind is not None:
            # Individual posterior means, jittered at random (fixed seed) in a
            # narrow strip below the population estimate. Random rather than
            # rank-ordered offsets, which would suggest a trend.
            means = np.asarray(ind).mean(axis=0)
            spread = individual_jitter(len(means), row)
            ax.scatter(means, row + INDIVIDUAL_OFFSET + spread, s=11, color=color, alpha=0.85,
                       edgecolor="white", linewidth=0.35, zorder=3, clip_on=False)
        if sample is not None and not difference:
            n_mean, n_lo, n_hi = _mean_hdi(sample[rows_index(row)], hdi_prob=HDI_PROB)
            y = row + INDIVIDUAL_OFFSET
            ax.plot([n_lo, n_hi], [y, y], color=color, lw=1.0, zorder=3.5, clip_on=False)
            ax.scatter([n_mean], [y], s=22, facecolor="white", edgecolor=color, linewidth=1.0,
                       zorder=4, clip_on=False)
        mean, lo, hi = _mean_hdi(draws, hdi_prob=HDI_PROB)
        # Draw the interval directly: a mean need not lie inside a shortest HDI.
        ax.plot([lo, hi], [row, row], color=color, lw=1.5, zorder=3.5, clip_on=False)
        for end in (lo, hi):
            ax.plot([end, end], [row - 0.13, row + 0.13], color=color, lw=1.5,
                    zorder=3.5, clip_on=False)
        ax.scatter([mean], [row], s=32, color=color, edgecolor="white", linewidth=0.45,
                   zorder=4, clip_on=False)
    rows = [row for row, *_ in series]
    ax.set_yticks(rows, (["On − off"] if difference else ["Off", "On"]) if categories else [])
    return ax


def loio_summary(root):
    """Total LOIO ELPD of each model and its paired difference
    from the best model, with the standard error across beetles."""
    import pandas as pd

    frames = {m: pd.read_csv(Path(root) / f"loio/beetle_light/loio_{m}.csv", dtype={"beetle": str})
              for m, _ in LOIO_MODELS
              if (Path(root) / f"loio/beetle_light/loio_{m}.csv").exists()}
    beetles = frames["light"]["beetle"].to_numpy()
    for m, f in frames.items():
        if not (f["beetle"].to_numpy() == beetles).all():
            raise ValueError(f"loio_{m}.csv lists the beetles in a different order")
    elpd = {m: f["elpd"].to_numpy(float) for m, f in frames.items()}
    best = max(elpd, key=lambda m: elpd[m].sum())
    n = beetles.size
    out = {}
    for m, f in frames.items():
        diff = elpd[m] - elpd[best]
        out[m] = {"elpd": float(elpd[m].sum()),
                  "se": float(np.sqrt(n * np.var(elpd[m], ddof=1))),
                  "delta_elpd": float(diff.sum()),
                  "se_delta_elpd": 0.0 if m == best else float(np.sqrt(n * np.var(diff, ddof=1))),
                  "max_pareto_k": float(f["pareto_k"].max()),
                  "n_pareto_k_above_0.7": int((f["pareto_k"] > 0.7).sum()),
                  "exact_refits": f.loc[f["method"] != "psis", "beetle"].tolist()}
    return out


def loio_intervals_overlap(summary):
    """Whether the models' ELPD ± 1 SE intervals overlap; only then does g
    show paired differences from the best model instead of each ELPD."""
    bounds = [(summary[m]["elpd"] - summary[m]["se"], summary[m]["elpd"] + summary[m]["se"])
              for m, _ in _loio_models(summary)]
    return max(lo for lo, _ in bounds) <= min(hi for _, hi in bounds)


#: ELPD difference beyond which g breaks its axis to show a model.
FAR_ELPD = 60


def _broken_scale(near_lo, far_lo, far_hi, *, far_width=0.7, gap=0.22):
    """Forward and inverse maps of a broken axis: identity from ``near_lo``
    up, then a short ``gap`` (a fraction of the near span) holding
    ``[far_hi, near_lo]``, then ``[far_lo, far_hi]`` compressed into
    ``far_width`` of the near span."""
    span = -near_lo
    g, w = gap * span, far_width * span
    r = w / (far_hi - far_lo)
    q = g / (near_lo - far_hi)

    def forward(x):
        x = np.asarray(x, float)
        return np.where(x >= near_lo, x,
                        np.where(x >= far_hi, near_lo - (near_lo - x) * q,
                                 near_lo - g - (far_hi - x) * r))

    def inverse(y):
        y = np.asarray(y, float)
        return np.where(y >= near_lo, y,
                        np.where(y >= near_lo - g, near_lo - (near_lo - y) / q,
                                 far_hi - (near_lo - g - y) / r))

    return forward, inverse


def draw_loio(fig, rect, summary, drop=0.0):
    """LOIO ELPD of each model as rows, in the axes style of c-f: the paired
    difference from the best model (± 1 SE of the difference across
    beetles). A model far below the rest (no treatment) is shown past a
    break in the axis, so the close comparisons are not squashed. ``drop`` is
    the fraction of ``rect``'s height by which the axes extend below the
    other panels' rows, at the same scale, to give the names room."""
    from matplotlib.transforms import blended_transform_factory

    ax = fig.add_axes(rect)
    models = _loio_models(summary)
    rows = [(summary[m]["delta_elpd"], summary[m]["se_delta_elpd"]) for m, _ in models]
    # The first label takes two lines, so the axes extend below the other
    # panels' rows (same scale) to keep an even, clear gap between the names.
    span = ROW_LIMITS[0] - ROW_LIMITS[1]
    limits = (ROW_LIMITS[0] + span * drop / (1 - drop), ROW_LIMITS[1])
    ys = (np.linspace(limits[1] + 0.32, limits[0] - 0.34, len(models))
          if len(models) > 2 else ROWS[:len(models)])
    far = [v - e <= -FAR_ELPD for v, e in rows]
    near = [v - e for (v, e), f in zip(rows, far) if not f]
    near_step = 10 if -min(near) <= 40 else 25
    near_lo = near_step * np.floor(min(near) / near_step)
    near_ticks = np.arange(near_lo, near_step / 2, near_step)
    labelled = [v for v in near_ticks if np.isclose(v / (2 * near_step), round(v / (2 * near_step)))]
    minor = [v for v in near_ticks if not np.any(np.isclose(v, labelled))]
    style_row_axes(ax)
    ax.spines["bottom"].set_visible(False)
    edge = blended_transform_factory(ax.transData, ax.transAxes)
    segments = [(near_lo, 0.0)]
    pad = 0.03 * -near_lo
    if any(far):
        lows = [v - e for (v, e), f in zip(rows, far) if f]
        highs = [v + e for (v, e), f in zip(rows, far) if f]
        far_lo, far_hi = 25 * np.floor(min(lows) / 25), 25 * np.ceil(max(highs) / 25)
        far_hi = min(far_hi, near_lo - near_step)
        forward, inverse = _broken_scale(near_lo, far_lo, far_hi)
        ax.set_xscale("function", functions=(forward, inverse))
        far_ticks = [v for v in np.arange(50 * np.ceil(far_lo / 50), far_hi + 1, 50)]
        # The label at the near end of the break would crowd the far labels.
        minor = minor + [v for v in labelled if np.isclose(v, near_lo)]
        labelled = [v for v in far_ticks if v % 100 == 0] + [
            v for v in labelled if not np.isclose(v, near_lo)]
        minor = [v for v in far_ticks if v % 100 != 0] + minor
        segments.insert(0, (far_lo, far_hi))
        ax.set_xlim(inverse(forward(far_lo) - pad), pad)
    else:
        ax.set_xlim(near_lo - pad, pad)
    ax.set_ylim(*limits)
    ax.set_xticks(labelled, [f"{v:g}".replace("-", "−") for v in labelled])
    ax.set_xticks(minor, minor=True)
    ax.tick_params(axis="x", which="minor", length=2, width=0.7, colors=INK)
    for lo, hi in segments:
        ax.plot([lo, hi], [0, 0], transform=edge, color=INK, lw=0.7, clip_on=False,
                solid_capstyle="butt")
    if len(segments) > 1:
        # Break marks: a short slash at each inner end of the two pieces.
        for x in (segments[0][1], segments[1][0]):
            ax.annotate("", xy=(x, 0), xycoords=edge, xytext=(0, 0), textcoords="offset points")
            ax.plot([x], [0], transform=edge, marker=(2, 0, -60), ms=6, mew=0.7, color=INK,
                    clip_on=False)
    ax.axvline(0, color=MUTED, lw=0.9, linestyle=(0, (3, 3)), zorder=1)
    for y, ((m, _), (mean, se)) in zip(ys, zip(models, rows)):
        color = LOIO_INKS[m]
        if se:
            ax.plot([mean - se, mean + se], [y, y], color=color, lw=1.5, zorder=3)
            for end in (mean - se, mean + se):
                ax.plot([end, end], [y - 0.13, y + 0.13], color=color, lw=1.5)
        ax.scatter([mean], [y], s=32, marker=LOIO_MARKERS[m], color=color,
                   edgecolor="white", linewidth=0.45, zorder=4, clip_on=False)
    ax.set_yticks(list(ys), [label for _, label in models])
    ax.set_xlabel("ELPD difference",
                  fontsize=8, color=INK, labelpad=4, linespacing=1.2)
    return ax


#: Figure size (inches). The top row (a, b) was laid out on a 4.8-inch
#: figure; :func:`_top` keeps it in place now that the bottom row of
#: horizontal panels needs less height.
FIG_WIDTH, FIG_HEIGHT = 7.2, 4.62
TOP_LAYOUT_HEIGHT = 4.8


def _top(y):
    """Figure fraction of a top-row position given on the 4.8-inch layout."""
    return 1 - (1 - y) * TOP_LAYOUT_HEIGHT / FIG_HEIGHT


#: Bottom-row axes widths (figure fraction, the value axis) with panel g,
#: and the axis label of f there.
FIVE_PANEL_WIDTHS = {"within": 0.14, "between": 0.14, "mass": 0.16, "difference": 0.12,
                     "loio": 0.15}
FIVE_PANEL_LABELS = {"difference": "Change in exit\nprobability (±45°)"}
# Headings and letters of the row share one baseline (inches from the bottom).
ROW_BOTTOM, ROW_HEIGHT, ROW_TITLE_Y = (v / FIG_HEIGHT for v in (0.86, 0.72, 1.76))
#: Height (inches) of the key to the levels of c-f, under the row.
LEVELS_KEY_Y = 0.13
LOIO_DROP = 0.3  # inches panel f's axis sits below the others, for its four names
ROW_TITLES = {}
HEADING_SIZE = 8.5  # the five headings of the row need a little less than a and b
LETTER_GAP = 4  # points between a panel letter and its heading


def _heading_width(fig, renderer, letter, title):
    """Width (figure fraction) of a letter, its gap and a heading."""
    texts = [fig.text(0, 0, title, fontsize=HEADING_SIZE, weight="bold"),
             fig.text(0, 0, letter + ".", fontsize=13, weight="bold")]
    width = sum(t.get_window_extent(renderer).width for t in texts)
    for t in texts:
        t.remove()
    return (width + LETTER_GAP * fig.dpi / 72) / (fig.get_figwidth() * fig.dpi)


def draw_levels_key(fig, y, *, x=0.36):
    """One-line key to the markers of c-f, centred at ``x`` (figure
    fractions)."""
    handles = [
        Line2D([0, 1], [0, 0], color=INK, lw=1.5, marker="o", ms=5.5,
               markeredgecolor="white", markeredgewidth=0.45,
               label="Population"),
        Line2D([], [], color=INK, lw=0, marker="o", ms=3.4, alpha=0.85,
               markeredgecolor="white", markeredgewidth=0.35, label="Individual"),
    ]
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(x, y), ncol=3, frameon=False,
               fontsize=7.5, handlelength=1.5, handletextpad=0.5, columnspacing=1.8)


def draw_five_panel_row(fig, arrays, panels, loio, *, left=0.012, right=0.992,
                        bottom=None, height=None, title_y=None):
    """Bottom row c-g (c-f when ``loio`` is None). Each axes is drawn, its tick and axis labels and its
    heading are measured, and the panels are then spaced so that equal gaps
    separate the widest of (labels + axes) and heading of neighbours.
    ``bottom``, ``height`` and ``title_y`` place the row on ``fig`` (figure
    fractions; by default its place in the composite)."""
    bottom = ROW_BOTTOM if bottom is None else bottom
    height = ROW_HEIGHT if height is None else height
    title_y = ROW_TITLE_Y if title_y is None else title_y
    renderer = fig.canvas.get_renderer()
    # With the model comparison, c-e move down by half of its extra depth so
    # the row's panels share a vertical centre.
    shift = 0.5 * LOIO_DROP / FIG_HEIGHT if loio is not None else 0.0
    items = []
    for letter, title, ylabel, key in panels:
        ax = draw_summary(fig, None, arrays[key], FIVE_PANEL_LABELS.get(key, ylabel),
                          difference=(key == "difference"),
                          uniform=0.25 if key == "mass" else None,
                          individuals=arrays.get(f"{key}_individual"),
                          rect=(0.4, bottom - shift, FIVE_PANEL_WIDTHS[key], height))
        items.append((ax, letter, title))
    if loio is not None:
        extra = LOIO_DROP / FIG_HEIGHT
        ax = draw_loio(fig, (0.4, bottom - extra, FIVE_PANEL_WIDTHS["loio"], height + extra),
                       loio, drop=extra / (height + extra))
        items.append((ax, chr(ord(panels[-1][0]) + 1), "Model comparison"))
    # The row's headings, shortened where five do not fit across the page.
    items = [(ax, letter, ROW_TITLES.get(title, title)) for ax, letter, title in items]
    # Headings sit above the axes, so a heading only has to clear the
    # neighbouring headings and the axes (with their labels) only the
    # neighbouring axes. Each pair of centres is at least as far apart as the
    # wider of the two needs; the slack is shared equally between the pairs.
    to_fig = fig.transFigure.inverted()
    axes_extent, title_half = [], []
    for ax, letter, title in items:
        box = ax.get_position()
        tight = to_fig.transform(ax.get_tightbbox(renderer).get_points())
        centre = box.x0 + box.width / 2
        axes_extent.append((centre - tight[0, 0], tight[1, 0] - centre))
        # The letter sits left of the centred heading: half the heading
        # width to the right, the rest to the left.
        heading = _heading_width(fig, renderer, letter, title)
        words = _heading_width(fig, renderer, "", title) - LETTER_GAP / (72 * fig.get_figwidth())
        title_half.append((heading - words / 2, words / 2))
    pad_axes, pad_title = 0.012, 0.02
    first = max(axes_extent[0][0], title_half[0][0])
    last = max(axes_extent[-1][1], title_half[-1][1])
    steps = [max(axes_extent[i][1] + axes_extent[i + 1][0] + pad_axes,
                 title_half[i][1] + title_half[i + 1][0] + pad_title)
             for i in range(len(items) - 1)]
    slack = (right - left) - first - last - sum(steps)
    if slack < 0:
        # Only with a wider typeface than Arial (the tests use DejaVu Sans).
        import warnings
        warnings.warn(f"bottom row is {-slack:.3f} of the width too wide; neighbors may touch")
        slack = 0.0
    centre = left + first
    for i, (ax, letter, title) in enumerate(items):
        box = ax.get_position()
        ax.set_position([centre - box.width / 2, box.y0, box.width, box.height])
        panel_heading(fig, None, title_y, letter, title, centre, letter_gap=LETTER_GAP,
                      fontsize=HEADING_SIZE, va="baseline")
        if i < len(steps):
            centre += steps[i] + slack / len(steps)


def build_svg(arrays, df, *, family="Arial", loio=None):
    """Compose a vector figure; text outlines preserve the exact chosen font.

    With ``arrays=None`` only the schematic of panel a is drawn (it needs no
    fit), for the notebook's description of the experiment."""
    style = {
        "font.family": family, "font.size": 8, "text.color": INK,
        "svg.fonttype": "path", "svg.hashsalt": "unwrap-beetles-publication-v1",
        "figure.facecolor": "white", "axes.facecolor": "white",
    }
    arena_lamp_xy = schematic_lamp_position()
    with mpl.rc_context(style):
        fig = plt.figure(figsize=(FIG_WIDTH, FIG_HEIGHT), dpi=160)
        panel_heading(fig, 0.025, _top(0.973), "a", "Repeated exit bearings",
                      0.27)
        for centre, label in ((75 / 518.4, "Light off"), (200 / 518.4, "Light on")):
            fig.text(centre, _top(0.845), label, ha="center", va="top",
                     fontsize=9, weight="bold", color=INK)
        fig.text(arena_lamp_xy[0] / 518.4, 1 - (arena_lamp_xy[1] + 16) / (FIG_HEIGHT * 72),
                 "Floodlight", ha="center",
                 va="top", fontsize=8, color=INK)
        if arrays is not None:
            panel_heading(fig, 0.545, _top(0.973), "b", "Reorientation", 0.82)
            lamp_xy = draw_polar(fig, arrays, df)
            fig.text(lamp_xy[0], lamp_xy[1] - 0.052 * TOP_LAYOUT_HEIGHT / FIG_HEIGHT, "Floodlight", ha="center",
                     va="top", fontsize=8.5, color=INK)
            draw_polar_legends(fig, (0.82, _top(0.918)), (0.535, _top(0.82)))
            panels = (
                ("c", "Within individuals", "Mean resultant length", "within"),
                ("d", "Between individuals", "Mean resultant length", "between"),
                ("e", "Floodlight attraction", "Exit probability (±45°)", "mass"),
            )
            draw_five_panel_row(fig, arrays, panels, loio)
            draw_levels_key(fig, LEVELS_KEY_Y / FIG_HEIGHT)
        buffer = io.StringIO()
        fig.savefig(buffer, format="svg", metadata={"Date": None, "Creator": "unwrap beetles_figure.py"})
        plt.close(fig)
    ET.register_namespace("", SVG)
    root = ET.fromstring(buffer.getvalue())
    root.set("role", "img")
    root.set("aria-labelledby", "figure-title figure-description")
    title = ET.Element(f"{{{SVG}}}title", id="figure-title")
    title.text = "Artificial light shifts dung beetle orientation at multiple levels"
    desc = ET.Element(f"{{{SVG}}}desc", id="figure-description")
    desc.text = CAPTION
    root.insert(0, title)
    root.insert(1, desc)
    # Matched treatment schematics from the same original vector artwork.
    # Coordinates are SVG points; paths illustrate the treatment result.
    for condition in ("off", "on"):
        root.append(arena_vector(condition))
    root.append(placed_vector(FLOODLIGHT_ASSET, "arena-floodlight",
                              x=arena_lamp_xy[0] - 10, y=arena_lamp_xy[1] - 10,
                              width=20, height=20))
    width, height = FIG_WIDTH * 72, FIG_HEIGHT * 72
    if arrays is not None:
        root.append(placed_vector(FLOODLIGHT_ASSET, "polar-floodlight",
                                  x=lamp_xy[0] * width - 13,
                                  y=(1 - lamp_xy[1]) * height - 13, width=26, height=26))
    return "\n".join(line.rstrip() for line in ET.tostring(root, encoding="unicode").splitlines()) + "\n"


SUPPLEMENT_CAPTION = (
    "Floodlight attraction summarized as predictive density at the lamp bearing. "
    "The same fit and posterior draws as panels e and f of the main figure, "
    f"evaluated at the {STUDY['sector_center_degrees']:g}° sector center instead of "
    f"integrated over ±{STUDY['sector_halfwidth_degrees']:g}°. "
    "(a) Predictive density per radian by condition; the dashed line marks the "
    "uniform density 1/(2π). (b) The paired draw-wise difference, on minus off. "
    "Large points and bars show population-level posterior means and 90% "
    "highest-density intervals (individual offsets set to zero); small points "
    "show each beetle's posterior mean, from its own fitted direction and "
    "concentration."
)


def _nice_ticks(top, count=4):
    step = 10 ** np.floor(np.log10(top / count))
    for factor in (1, 2, 2.5, 5, 10):
        if top / (step * factor) <= count:
            step *= factor
            break
    return tuple(np.round(np.arange(0, top + 1e-9, step), 6))


def draw_density_figure(arrays):
    """The floodlight-density supplement on a new figure: (a) the predictive
    density at the lamp bearing by condition and (b) its change with the
    light on. Filled points and bars summarise the ten fitted beetles
    (posterior mean, 90% HDI) and small points are each beetle's posterior
    mean."""
    density, individual = arrays["density"], arrays["density_individual"]
    top = max(individual.mean(axis=1).max(), *(_mean_hdi(d, HDI_PROB)[2] for d in density))
    ticks = _nice_ticks(top)
    while ticks[-1] < top:
        ticks = (*ticks, ticks[-1] + ticks[1])
    fig = plt.figure(figsize=(4.8, 2.0), dpi=160)
    for x, letter, title, ylabel, key, ind, kwargs in (
        (0.02, "a", "Density at the floodlight", "Predictive density (per radian)",
         "density", "density_individual", dict(uniform=1 / (2 * np.pi))),
        (0.52, "b", "Treatment effect", "Change in predictive density\n(per radian)",
         "density_difference", "density_difference_individual", dict(difference=True)),
    ):
        ax = draw_summary(fig, x, arrays[key], ylabel, individuals=arrays[ind],
                          lim=(0.0, ticks[-1]), ticks=ticks,
                          rect=(x + 0.11, 0.3, 0.32, 0.33), **kwargs)
        box = ax.get_position()
        panel_heading(fig, x, 0.86, letter, title, box.x0 + box.width / 2, letter_gap=4)
    return fig


def build_density_svg(arrays, *, family="Arial"):
    """Two-panel supplement: point density at the lamp bearing, population and individuals."""
    style = {
        "font.family": family, "font.size": 8, "text.color": INK,
        "svg.fonttype": "path", "svg.hashsalt": "unwrap-beetles-density-supplement-v1",
        "figure.facecolor": "white", "axes.facecolor": "white",
    }
    with mpl.rc_context(style):
        fig = draw_density_figure(arrays)
        buffer = io.StringIO()
        fig.savefig(buffer, format="svg", metadata={"Date": None, "Creator": "unwrap beetles_figure.py"})
        plt.close(fig)
    ET.register_namespace("", SVG)
    root = ET.fromstring(buffer.getvalue())
    root.set("role", "img")
    title = ET.Element(f"{{{SVG}}}title")
    title.text = "Floodlight attraction as point density"
    desc = ET.Element(f"{{{SVG}}}desc")
    desc.text = SUPPLEMENT_CAPTION
    root.insert(0, title)
    root.insert(1, desc)
    return "\n".join(line.rstrip() for line in ET.tostring(root, encoding="unicode").splitlines()) + "\n"


# ---------------------------------------------------------------------------
# The publication panels in the notebook. Each panel is drawn on its own
# figure by the same functions as the composite above, from the notebook's
# own fit, so the two cannot drift apart.
# ---------------------------------------------------------------------------
def _notebook_style(family="Arial"):
    return {"font.family": family, "font.size": 8, "text.color": INK,
            "figure.facecolor": "white", "axes.facecolor": "white"}


#: Panel b's part of the composite (x0, y0, x1, y1, figure fractions from the
#: bottom left), so that the panel keeps the composite's proportions.
PANEL_B_REGION = (0.53, 0.405, 1.0, 1.0)


def _in_panel_b(x, y):
    """A composite position in figure fractions, on the panel-b figure."""
    x0, y0, x1, y1 = PANEL_B_REGION
    return (x - x0) / (x1 - x0), (y - y0) / (y1 - y0)


def panel_b(idata, df, *, family="Arial"):
    """Panel b from a fit: the posterior of the population mean direction in
    each condition and each beetle's observed mean bearing on the ring."""
    arrays = posterior_arrays(idata.posterior)
    x0, y0, x1, y1 = PANEL_B_REGION
    with mpl.rc_context(_notebook_style(family)):
        fig = plt.figure(figsize=(FIG_WIDTH * (x1 - x0), FIG_HEIGHT * (y1 - y0)))
        scale = TOP_LAYOUT_HEIGHT / FIG_HEIGHT
        left, bottom = _in_panel_b(0.66, _top(0.54 + 0.375) - 0.375 * scale)
        rect = [left, bottom, 0.32 / (x1 - x0), 0.375 * scale / (y1 - y0)]
        lamp = draw_polar(fig, arrays, df, rect=rect)
        # The composite puts the lamp's artwork between the sector and this
        # label; without it the label sits beside the lamp bearing, clear of S.
        fig.text(lamp[0], lamp[1], "Floodlight", ha="right", va="top",
                 fontsize=8.5, color=INK)
        draw_polar_legends(fig, _in_panel_b(0.82, _top(0.918)), _in_panel_b(0.535, _top(0.82)))
    return fig


#: Height (inches) of the summary row drawn on its own, and the row's
#: axes bottom, axes height and heading baseline in inches from its bottom.
SUMMARY_HEIGHT = 1.75
SUMMARY_LAYOUT = (0.6, 0.66, 1.44)


def summary_panels(idata, *, loio_results=None, family="Arial"):
    """Panels c-f (c-g with ``loio_results``) from a fit: concentration
    within and between beetles, the probability of an exit within ±45° of
    the lamp and its change, and the leave-one-beetle-out comparison.
    Population posterior means with 90% HDIs; the small points are the
    beetles' posterior means."""
    arrays = posterior_arrays(idata.posterior)
    loio = None if loio_results is None else loio_summary_from_results(loio_results)
    panels = (
        ("c", "Within individuals", "Mean resultant length", "within"),
        ("d", "Between individuals", "Mean resultant length", "between"),
        ("e", "Floodlight attraction", "Exit probability (±45°)", "mass"),
    )
    bottom, height, title_y = (v / SUMMARY_HEIGHT for v in SUMMARY_LAYOUT)
    with mpl.rc_context(_notebook_style(family)):
        fig = plt.figure(figsize=(FIG_WIDTH, SUMMARY_HEIGHT))
        draw_five_panel_row(fig, arrays, panels, loio, bottom=bottom, height=height,
                            title_y=title_y)
    return fig


def density_figure(idata, *, family="Arial"):
    """The floodlight-density supplement from a fit."""
    with mpl.rc_context(_notebook_style(family)):
        return draw_density_figure(posterior_arrays(idata.posterior))


#: Panel a's part of the composite (x0, y0, x1, y1 as fractions of its width
#: and height, measured from the top left).
SCHEMATIC_REGION = (0.0, 0.0, 0.53, 0.595)


def crop_svg(svg, region):
    """Show only ``region`` of an SVG figure, by narrowing its view box; the
    drawing itself is unchanged."""
    ET.register_namespace("", SVG)
    root = ET.fromstring(svg)
    x, y, width, height = (float(v) for v in root.get("viewBox").split())
    x0, y0, x1, y1 = region
    box = (x + x0 * width, y + y0 * height, (x1 - x0) * width, (y1 - y0) * height)
    root.set("viewBox", " ".join(f"{v:.3f}" for v in box))
    for key, fraction in (("width", x1 - x0), ("height", y1 - y0)):
        value = root.get(key)
        number = float(value.rstrip("ptx"))
        root.set(key, f"{number * fraction:.3f}{value[len(value.rstrip('ptx')):]}")
    return ET.tostring(root, encoding="unicode")


def schematic(*, family="Arial"):
    """Panel a, the experiment schematic (artwork, no data)."""
    from IPython.display import SVG as DisplaySVG

    return DisplaySVG(crop_svg(build_svg(None, None, family=family), SCHEMATIC_REGION))


def loio_summary_from_results(results):
    """:func:`loio_summary` from the notebook's ``posthoc.loio_comparison``
    results (the treatment model first, the baseline last, and the
    additive-offsets model between them when it was scored) instead of the
    pinned per-beetle tables."""
    values = list(results.values())
    elpd = {"light": np.asarray(values[0].elpd_i, float)}
    if len(values) > 2:
        elpd["additive"] = np.asarray(values[1].elpd_i, float)
    elpd["baseline"] = np.asarray(values[-1].elpd_i, float)
    best = max(elpd, key=lambda m: elpd[m].sum())
    n = elpd["light"].size
    out = {}
    for m, values in elpd.items():
        diff = values - elpd[best]
        out[m] = {"elpd": float(values.sum()),
                  "se": float(np.sqrt(n * np.var(values, ddof=1))),
                  "delta_elpd": float(diff.sum()),
                  "se_delta_elpd": 0.0 if m == best else float(np.sqrt(n * np.var(diff, ddof=1)))}
    return out


def paper_figure(idata, df, *, loio_results=None, family="Arial"):
    """The complete publication figure (panels a-g) from the fits, with the
    vector artwork of the schematics and the floodlight."""
    from IPython.display import SVG as DisplaySVG

    loio = None if loio_results is None else loio_summary_from_results(loio_results)
    return DisplaySVG(build_svg(posterior_arrays(idata.posterior), df, family=family, loio=loio))


def write_outputs(output, arrays, df, metadata, *, family="Arial", loio=None):
    import cairosvg
    from stable_pdf import stabilize_pdf

    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    stem = output / "beetles_publication"
    svg = build_svg(arrays, df, family=family, loio=loio)
    stem.with_suffix(".svg").write_text(svg, encoding="utf-8")
    cairosvg.svg2pdf(bytestring=svg.encode(), write_to=str(stem.with_suffix(".pdf")))
    stabilize_pdf(stem.with_suffix(".pdf"))
    cairosvg.svg2png(bytestring=svg.encode(), write_to=str(stem.with_suffix(".png")), output_width=1800)
    # A self-contained review page; the scientific figure remains pure vector.
    html = f'''<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Beetle orientation figure</title>
<style>body{{margin:0;background:#f5f5f4;color:#262626;font:15px/1.65 Arial,sans-serif}}
main{{max-width:1100px;margin:40px auto;padding:0 24px}}figure{{margin:0}}
.figure{{background:white;padding:20px;border:1px solid #e6e6e6}}svg{{display:block;width:100%;height:auto}}
figcaption{{max-width:94ch;margin:24px auto}}a{{color:#665017}}nav{{margin-bottom:18px}}</style>
<main><nav><a href="beetles_publication.svg">SVG</a> · <a href="beetles_publication.pdf">PDF</a></nav>
<figure><div class="figure">{svg}</div><figcaption>{CAPTION}</figcaption></figure></main></html>'''
    stem.with_suffix(".html").write_text(html, encoding="utf-8")
    supplement = output / "beetles_density_supplement"
    supplement_svg = build_density_svg(arrays, family=family)
    supplement.with_suffix(".svg").write_text(supplement_svg, encoding="utf-8")
    cairosvg.svg2pdf(bytestring=supplement_svg.encode(), write_to=str(supplement.with_suffix(".pdf")))
    stabilize_pdf(supplement.with_suffix(".pdf"))
    cairosvg.svg2png(bytestring=supplement_svg.encode(), write_to=str(supplement.with_suffix(".png")),
                     output_width=1200)
    summary = {}
    for key in ("within", "between", "mass", "difference"):
        draws = arrays[key][None, :] if key == "difference" else arrays[key]
        labels = ("on_minus_off",) if key == "difference" else ("off", "on")
        summary[key] = {
            label: dict(zip(("mean", "hdi_low", "hdi_high"), _mean_hdi(values, HDI_PROB)))
            for label, values in zip(labels, draws)
        }
    for key in ("density", "density_difference"):
        draws = arrays[key][None, :] if key == "density_difference" else arrays[key]
        labels = ("on_minus_off",) if key == "density_difference" else ("off", "on")
        summary[key] = {
            label: dict(zip(("mean", "hdi_low", "hdi_high"), _mean_hdi(values, HDI_PROB)))
            for label, values in zip(labels, draws)
        }
    for key in ("mass_individual", "density_individual"):
        summary[key] = {label: [float(v) for v in values.mean(axis=0)]
                        for label, values in zip(("off", "on"), arrays[key])}
    metadata["summaries"] = summary
    metadata["supplement_caption"] = SUPPLEMENT_CAPTION
    metadata["outputs_sha256"] = {suffix: sha256(stem.with_suffix(suffix)) for suffix in (".svg", ".pdf", ".png", ".html")}
    metadata["supplement_outputs_sha256"] = {
        suffix: sha256(supplement.with_suffix(suffix)) for suffix in (".svg", ".pdf", ".png")}
    stem.with_suffix(".json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    return stem


def _fits_revision():
    from beetle_light_pollution import fit

    return fit.FITS_PIN_REVISION


def main_composite(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--data-root", type=Path,
                        default=REPO / ".cache" / "beetle-figure" / f"{DATA_REVISION}-{_fits_revision()[:8]}")
    parser.add_argument("--download", action="store_true", help="Fetch missing pinned beetle inputs (about 4 MB).")
    parser.add_argument("--output-dir", type=Path, default=REPO / "figures" / "beetles")
    parser.add_argument("--font-dir", type=Path, help="Directory containing licensed Arial regular/bold fonts.")
    parser.add_argument("--font-family", default="Arial", help="Explicit font override; default: Arial.")
    args = parser.parse_args(argv)
    fonts = resolve_fonts(args.font_dir, args.font_family)
    data_root = prepare_inputs(args.data_root, download=args.download)
    df = load_beetle_model_table(data_root=data_root)
    fit_path = data_root / "fit_cache" / f"{FIT_NAME}.nc"
    with xr.open_dataset(fit_path, group="posterior", engine="h5netcdf") as dataset:
        post = dataset.load()
    with xr.open_dataset(fit_path, group="sample_stats", engine="h5netcdf") as stats:
        divergences = int(stats.diverging.sum())
    if divergences:
        raise ValueError(f"Saved fit has {divergences} divergent transitions; review before plotting.")
    arrays = posterior_arrays(post)
    loio = loio_summary(data_root)
    observed_ids = {str(value) for value in df.Individual.unique()}
    fitted_ids = set(post["Individual__factor_dim"].values.astype(str))
    if observed_ids != fitted_ids or df.groupby("Light").size().to_dict() != {0: 100, 1: 96}:
        raise ValueError("The pinned dataset does not match the ten-beetle figure design.")
    try:
        code_revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip()
    except (OSError, subprocess.CalledProcessError):
        code_revision = None
    metadata = {
        "data_repository": "jgraving/unwrap-data", "data_revision": DATA_REVISION,
        "fits_repository": pinned.FITS_REPO, "fits_revision": _fits_revision(),
        "inputs_sha256": {**INPUT_HASHES, **FITS_HASHES},
        "loio": loio, "code_revision": code_revision,
        "source_sha256": {p.relative_to(REPO).as_posix(): sha256(p) for p in
                          (Path(__file__), ASSET, FLOODLIGHT_ASSET, STUDY_PATH, HERE / "plots.py",
                           HERE / "data.py",
                           REPO / "unwrap" / "circular.py", REPO / "unwrap" / "bessel.py",
                           REPO / "unwrap" / "link" / "numpy.py")},
        "python": platform.python_version(),
        "packages": {name: importlib.metadata.version(name) for name in
                     ("numpy", "scipy", "pandas", "matplotlib", "arviz", "xarray", "h5netcdf", "h5py", "cairosvg")},
        "font_family": args.font_family, "fonts": fonts,
        "posterior_chains": post.sizes["chain"], "posterior_draws_per_chain": post.sizes["draw"],
        "divergences": divergences, "observations": {"off": 100, "on": 96},
        "hdi_probability": HDI_PROB, "kde_kappa": KDE_KAPPA,
        **STUDY,
        "caption": CAPTION,
    }
    stem = write_outputs(args.output_dir, arrays, df, metadata, family=args.font_family, loio=loio)
    print(f"Wrote SVG, PDF, PNG, HTML and provenance JSON: {stem}")


# ---------------------------------------------------------------------------
# Supplements
# ---------------------------------------------------------------------------
SUPPLEMENTS_DOC = """Render the beetle supplementary figure from a pinned, stored fit.

Nothing is refitted: the model is read from a stored posterior whose SHA-256
is pinned below, and every other input file (observations, fonts) is pinned
the same way. The command stops before any work if a pinned file is missing
or differs.

* ``beetle_ppc_OFF_ON.pdf`` (file name as in the paper repository,
  ``figures/``): ``plots.plot_ppc(idata_treat, model_treat, df)``, called as
  in ``beetle_light_pollution.ipynb``. The Bambi model is
  ``models.treatment_model`` (built, never fitted) and the posterior is the
  notebook's ``beetles_light_fit`` fit cache. The log-likelihood that ``plot_ppc``
  cross-checks against is attached with
  ``unwrap.inference.graph_log_likelihood`` (Bambi's own
  ``compute_log_likelihood``), not by evaluating the PyMC graph directly.

``plot_ppc`` writes through ``plots._save``; this command replaces that hook
(for the duration of the call) with one that writes to ``--output-dir`` with
fixed PDF metadata, so two runs give identical bytes. A provenance file
``beetle_light_pollution_supplements.json`` records the input hashes, seeds,
code revision and output hashes.
"""

#: jgraving/unwrap-data revision every supplement input comes from.
SUPP_DATA_REVISION = "e1fb83f9ea854da8a16e40d826c28ee4bd782f61"
SUPP_STEM = "beetle_light_pollution_supplements"
SUPP_FIGURES = ("beetle_ppc_OFF_ON.pdf",)
#: Seed of the notebook (the fit's seed; ``plot_ppc``'s bootstraps use their
#: own fixed seeds 123, 1000 + j and 2000 + j).
SUPP_SEED = 42
#: Files under --data-root: the observations from unwrap-data at
#: SUPP_DATA_REVISION and the treatment fit from unwrap-fits at
#: fit.FITS_PIN_REVISION, at their repository paths.
SUPP_INPUTS = {
    "beetle_security_light/SecurityLightBergsig.txt":
        "5a3acd579c166c4357204566fbf9eca1233d220af0faf48cffd87ccf2155f78f",
    "fit_cache/beetles_light_fit.nc":
        "f3efe31f9af4bf16b76e3a85df815736ff89166a4bb59f4776d7f7638397bd1d",
    "fit_cache/beetles_light_fit.meta.json":
        "d24580d174c82383c3342d2cf7be2ebd468422dc146368f66614b2039d53f895",
}
#: Files under --font-dir.
FONT_INPUTS = {
    "arial.ttf": "35c0f3559d8db569e36c31095b8a60d441643d95f59139de40e23fada819b833",
    "arialbd.ttf": "4044aa6b5bebbc36980206b45b0aaaaa5681552a48bcadb41746d5d1d71fd7b4",
    "arialbi.ttf": "2f371cd9d96b3ac544519d85c16dc43ceacdfcea35090ee8ddf3ec5857c50328",
    "ariali.ttf": "70ade233175a6a6675e4501461af9326e6f78b1ffdf787ca0da5ab0fc8c9cfd6",
}
SUPP_SOURCES = ("notebooks/beetle_light_pollution/figures.py",
                "notebooks/beetle_light_pollution/models.py",
                "notebooks/beetle_light_pollution/plots.py",
                "notebooks/beetle_light_pollution/posthoc.py",
                "notebooks/beetle_light_pollution/data.py",
                "notebooks/beetle_light_pollution/study.json",
                "unwrap/inference.py", "unwrap/circular.py", "unwrap/plots.py")


def check_inputs(root, pinned_files, label):
    """Hash every pinned file under ``root``; raise on a missing or changed file."""
    root = Path(root)
    bad = []
    for rel, expected in pinned_files.items():
        path = root / rel
        if not path.is_file():
            bad.append(f"missing {path}")
        elif sha256(path) != expected:
            bad.append(f"checksum mismatch {path}")
    if bad:
        raise SystemExit(f"{label}: pinned inputs failed ({len(bad)}):\n  " + "\n  ".join(bad))
    return {rel: pinned_files[rel] for rel in sorted(pinned_files)}


def register_fonts(font_dir):
    """Register the pinned Arial files and require that Arial resolves to them."""
    from matplotlib import font_manager

    font_dir = Path(font_dir)
    pinned_fonts = check_inputs(font_dir, FONT_INPUTS, "fonts")
    for name in FONT_INPUTS:
        font_manager.fontManager.addfont(str(font_dir / name))
    resolved = {}
    for weight in ("normal", "bold"):
        path = Path(font_manager.findfont(
            font_manager.FontProperties(family="Arial", weight=weight),
            fallback_to_default=False))
        # matplotlib may pick an installed copy over the registered one; it
        # must be byte-identical to a pinned file.
        digest = sha256(path)
        if digest not in FONT_INPUTS.values():
            raise SystemExit(f"Arial ({weight}) resolved to {path}, which is not a pinned file")
        resolved[weight] = {"file": path.name, "sha256": digest}
    return {"font_family": "Arial", "files_sha256": pinned_fonts, "resolved": resolved}


def save_pdf(fig, path):
    """``unwrap.plots.save_figure``'s PDF call without the creation date
    (matplotlib's default Creator and Producer are kept), so the bytes
    depend only on the content and the matplotlib version."""
    fig.savefig(path, dpi=300, bbox_inches="tight", pad_inches=0.01, transparent=False,
                metadata={"CreationDate": None})


class redirect_save:
    """Temporarily route a plots module's ``_save`` to ``path``."""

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


def render_ppc(data_root, out_dir):
    """``beetle_ppc_OFF_ON.pdf`` from the pinned treatment fit."""
    import arviz as az

    from beetle_light_pollution import models, plots
    from unwrap.inference import graph_log_likelihood

    df = load_beetle_model_table(data_root=data_root)
    model_treat = models.treatment_model(df)
    model_treat.build()  # the PyMC graph, without sampling
    idata_treat = az.from_netcdf(Path(data_root) / "fit_cache" / f"{FIT_NAME}.nc")
    divergences = int(idata_treat.sample_stats.diverging.sum())
    # The pointwise log-likelihood plot_ppc cross-checks the response
    # parameters against (Bambi's compute_log_likelihood, by chunks of draws).
    idata_treat = graph_log_likelihood(idata_treat, model_treat)
    plots.set_style()
    path = Path(out_dir) / "beetle_ppc_OFF_ON.pdf"
    with redirect_save(plots, path):
        fig = plots.plot_ppc(idata_treat, model_treat, df,
                             save_path="figures/beetles/beetle_posterior_predictive_check.pdf")
    plt.close(fig)
    return {"path": path, "divergences": divergences,
            "posterior": {"chains": int(idata_treat.posterior.sizes["chain"]),
                          "draws": int(idata_treat.posterior.sizes["draw"])},
            "fit_meta": json.loads((Path(data_root) / "fit_cache" / f"{FIT_NAME}.meta.json")
                                   .read_text())["extra"]}


def supp_code_revision():
    """HEAD and whether the supplement's own sources differ from it (other
    files are ignored, so unrelated work in the checkout does not change the
    record)."""
    try:
        rev = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO, text=True).strip()
        dirty = subprocess.check_output(["git", "status", "--porcelain", "--", *SUPP_SOURCES],
                                        cwd=REPO, text=True).strip()
    except (OSError, subprocess.CalledProcessError):
        return {"commit": None, "sources_differ_from_commit": None}
    return {"commit": rev, "sources_differ_from_commit": bool(dirty)}


def main_supplements(argv=None):
    parser = argparse.ArgumentParser(description=SUPPLEMENTS_DOC.split("\n\n")[0])
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--data-root", type=Path, required=True,
                        help="directory with the unwrap-data and unwrap-fits inputs "
                             "(SUPP_INPUTS) at their repository paths")
    parser.add_argument("--font-dir", type=Path, required=True,
                        help="directory with arial.ttf, arialbd.ttf, ariali.ttf, arialbi.ttf")
    args = parser.parse_args(argv)

    # Every pinned input is checked before any work.
    fonts = register_fonts(args.font_dir)
    inputs = {"fonts": fonts["files_sha256"],
              "data_root": check_inputs(args.data_root, SUPP_INPUTS, "beetle inputs")}
    out_dir = args.output_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    record = {"script": "notebooks/beetle_light_pollution/figures.py supplements",
              "data_repository": "jgraving/unwrap-data",
              "data_revision": SUPP_DATA_REVISION, "code_revision": supp_code_revision(),
              "figures": list(SUPP_FIGURES), "inputs_sha256": inputs, "fonts": fonts}
    t = time.perf_counter()
    info = render_ppc(args.data_root, out_dir)
    seconds = time.perf_counter() - t
    record["seeds"] = {"notebook_seed": SUPP_SEED, "group_bootstrap": 123,
                       "individual_bootstraps": "1000 + j (off), 2000 + j (on)"}
    record["details"] = {"beetle_ppc_OFF_ON.pdf": {
        "divergences": info["divergences"], "posterior": info["posterior"],
        "fit_meta": info["fit_meta"], "pdf_fonts": pdffonts(info["path"])}}
    record["outputs_sha256"] = {f: sha256(out_dir / f) for f in SUPP_FIGURES}
    record["source_sha256"] = {rel: sha256(REPO / rel) for rel in SUPP_SOURCES}
    record["python"] = platform.python_version()
    record["packages"] = {name: importlib.metadata.version(name) for name in (
        "numpy", "scipy", "pandas", "matplotlib", "arviz", "xarray", "bambi", "pymc",
        "pytensor")}
    (out_dir / f"{SUPP_STEM}.json").write_text(json.dumps(record, indent=2) + "\n",
                                               encoding="utf-8")
    print(f"beetle_ppc_OFF_ON.pdf: {seconds:.1f} s")
    print(f"wrote {out_dir / 'beetle_ppc_OFF_ON.pdf'}")
    return 0


SUBCOMMANDS = ("composite", "supplements")


def main(argv=None):
    """``figures.py [composite|supplements] ...``; without a subcommand the
    composite is drawn (the former ``beetles_figure.py``)."""
    argv = list(sys.argv[1:] if argv is None else argv)
    command = argv.pop(0) if argv and argv[0] in SUBCOMMANDS else "composite"
    return (main_supplements if command == "supplements" else main_composite)(argv)


if __name__ == "__main__":
    raise SystemExit(main())
