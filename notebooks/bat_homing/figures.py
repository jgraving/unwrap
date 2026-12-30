"""Render the bat composite from the pinned tracks and model fits.

The flight maps (panels a and d) sit on a vector basemap drawn from the
pinned OpenStreetMap extract in the figure materials (water, roads,
buildings as true vectors — sharp at any zoom; attribution and
provenance in the asset README and the render JSON; see
:func:`draw_trajectory_map` for the live CartoDB raster and plain-face
fallbacks); every other input — tracks, fits, the lake outline, the
artwork — is the pinned material :mod:`layout_data` validates.

    python notebooks/bat_homing/figures.py --download --font-dir /path/to/arial-fonts
"""
from __future__ import annotations

import argparse
from functools import lru_cache
import gzip
import json
from pathlib import Path
import sys

NB = Path(__file__).resolve().parents[1]
if str(NB) not in sys.path:
    sys.path.insert(0, str(NB))  # the study package

from bat_homing import figure_core as source  # noqa: E402
import matplotlib as mpl  # noqa: E402
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, ConnectionPatch, Patch, PathPatch
from matplotlib.path import Path as MplPath
from matplotlib.textpath import TextToPath
from matplotlib.ticker import MultipleLocator, StrMethodFormatter
from matplotlib.transforms import Affine2D, ScaledTranslation
import numpy as np
import xarray as xr
from PIL import Image
from shapely.geometry.polygon import orient

from unwrap.intervals import linear_hdi  # noqa: E402
from unwrap.link.numpy import inverse_logit  # noqa: E402
from unwrap.mixture import directed_log_ratio, directed_probability  # noqa: E402
from unwrap.plots import Page  # noqa: E402
from unwrap.targets import direction_to_area, direction_to_point  # noqa: E402
from bat_homing.directedness import (  # noqa: E402
    align_to_onset, cumulative_probability, mean_over_bats, null_directedness, null_log_ratios,
    onset_peaks, onset_probability, sample_onsets)
from bat_homing.fit import TREATMENT_FITS  # noqa: E402
from bat_homing.numerics import step_parameter  # noqa: E402
from bat_homing.plot_common import INK, PALETTE  # noqa: E402
from bat_homing.predictions import TREATMENTS  # noqa: E402
from bat_homing.layout_data import (  # noqa: E402
    PANEL_C_CLOSE_HALF_WIDTH_DEG, PANEL_C_HDI_PROB, population_parameters, read_context,
    assemble_layout_data, pooled_model_predictions,
)


MAP_FACE = "#f5f6f5"
HEATMAP_NORM = mpl.colors.TwoSlopeNorm(vmin=0, vcenter=.5, vmax=1)
LABELS = TREATMENTS
PAGE_W, PAGE_H = 532, 850
#: Side of the polar diagrams in panel b and of the population curves in panel c.
MODEL_POLAR_SIZE = 45
POPULATION_POLAR_SIZE = 70
#: Tile zoom for the live CartoDB raster fallback (used only when the
#: vector extract below is absent): pinned rather than left to
#: contextily's auto-zoom, which matches screen-pixel sizes and on a
#: print page undershoots into visibly blocky tiles.
TILE_ZOOM = 16

#: Pinned OpenStreetMap extract (water/roads/buildings clipped to the map
#: extents) drawn as the vector basemap; © OpenStreetMap contributors
#: (ODbL), Geofabrik israel-and-palestine extract, clipped by
#: notebooks/bat_homing/build_basemap.py.
OSM_BASEMAP_PATH = source.ASSET_DIR / "basemap_osm.geojson.gz"
OSM_ATTRIBUTION = ("Basemap features © OpenStreetMap contributors (ODbL), "
                   "Geofabrik israel-and-palestine extract")
OSM_WATER_FILL, OSM_WATER_EDGE = "#d9e9ed", "#a3bcc3"
OSM_BUILDING_FILL = "#dcdcdc"
OSM_ROAD_COLOR = "#cfcdca"
OSM_ROAD_WIDTHS = {"primary": .6, "secondary": .55, "secondary_link": .5,
                   "tertiary": .5, "tertiary_link": .45,
                   "unclassified": .32, "residential": .32, "road": .32}
OUTPUT_DIR = source.ROOT / "assets" / "bat_homing"
STEM = "bat_composite"
#: The curves that supplement panel d (:func:`draw_curves_supplement`).
SUPPLEMENT_STEM = "bat_directedness_curves"
ONSET_INK = "#262626"
#: The directed and undirected nulls of the curves aligned to the onset.
NULL_COLOR = "#8a8a8a"
NULL_STYLES = {"directed": "-", "undirected": (0, (2.2, 1.6))}
DIRECTED_FILL = "#87a1af"
UNDIRECTED_FILL = "#d4d5d5"
#: Green for undirected and purple for directed evidence, dark at both ends and
#: grey where the evidence is evenly split, so the clearest steps stand out.
#: The middle stays darker than the map face and the white unavailable cells.
DIRECTEDNESS_CMAP = mpl.colors.LinearSegmentedColormap.from_list(
    "directedness", ("#1b6e2b", "#5fa458", "#a6bca0", "#bebabe", "#bd92bd", "#994799", "#5e0f63")
).with_extremes(bad="white")
MAP_DROPOUT_COLOR = "#959b9c"
MAP_DROPOUT_STYLE = (0, (2, 2))
CONTROL_OUTLINE_STYLE = (0, (2.6, 1.6))
ONSET_MARKERS = {
    "change_point": (ONSET_INK, "white", 2.9, "Onset of directed flight and 90% HDI"),
    "flight_start": ("white", ONSET_INK, 2.6, "Directed from the first usable step"),
}


def panel_title(page, y, letter, title):
    """A panel's letter and title at the left margin of the page."""
    page.text(18, y, f"{letter}.", fontsize=16, weight="bold")
    page.text(39, y, title, weight="bold", fontsize=11)


def map_frame(map_data, tracks, levels):
    """The data and layout used by every route map (:func:`draw_trajectory_map`).

    Returns a dict with the arguments (``map_data`` holds the lake, release
    sites and roost), one color per treatment (``colors``), the limits that
    contain all of them (``xlim``, ``ylim``) and the width of such a map
    divided by its height (``map_ratio``)."""
    features = np.vstack([tracks[["x_m", "y_m"]].to_numpy(), map_data["sites"], map_data["roost"],
                          np.reshape(map_data["lake"].bounds, (2, 2))])
    xlim = features[:, 0].min() - 225, features[:, 0].max() + 225
    ylim = features[:, 1].min() - 300, features[:, 1].max() + 300
    return {"map_data": map_data, "tracks": tracks, "levels": levels,
            "colors": dict(zip(levels, PALETTE, strict=True)), "xlim": xlim, "ylim": ylim,
            "map_ratio": np.ptp(xlim) / np.ptp(ylim)}


#: The population curves over distance remaining (a supplement of panel d) average the
#: step scores in bins of this many metres of path, counted back from the end of each flight.
#: The curves over the distance from the destination use bins of the same width.
POPULATION_BIN_M = 200.0
#: The curves of panel d, aligned to the onset: the bin width and the distances
#: before and after the onset (m).
ONSET_BIN_M = 100.0
ONSET_BEFORE_M, ONSET_AFTER_M = 1000.0, 3000.0
#: The distance on each side of the onset for the cumulative directedness (m).
CUMULATIVE_RANGE_M = 1000.0
#: Posterior draws, evenly spaced, for the curves aligned to the onset.
ONSET_CURVE_DRAWS = 4000
ONSET_SAMPLE_SEED = 20261228
# Population curves are drawn only where at least this many bats contribute,
# so the ends of the distance axis are not set by two or three long flights.
POPULATION_MIN_TAGS = 5
# Seed of the Bayesian bootstrap over bats in :func:`population_directedness`.
POPULATION_BOOTSTRAP_SEED = 20261219


def control_heading_evidence(posterior, levels, posthoc, bearing_edges):
    """Average baseline-adjusted evidence over the control population draws."""
    mu, kappa = population_parameters(posterior, levels)
    centers = ((bearing_edges[:-1] + bearing_edges[1:]) / 2)[:, None]
    return directed_probability(centers, mu[:, 0], kappa[:, 0]).mean(axis=1)


def population_directedness(sums, counts, bin_width_m):
    """The mean directedness of a treatment's bats over path distance, from
    each bat's summed step scores ``sums`` (bats, bins, draws) and number of
    steps ``counts`` (bats, bins), with bin 0 at the end of the flight or at the
    destination.

    The scores are averaged within each bin, so the curve is not dominated by step-to-step changes in which
    bats contribute. The band adds bat-to-bat variation to the posterior
    uncertainty: each posterior draw is paired with Bayesian bootstrap weights
    over the treatment's bats, so it shows where the mean of a new set of
    similar bats would fall, not only the uncertainty for these bats.
    """
    n_individuals, n_bins, n_draws = sums.shape
    individuals_in_bin = (counts > 0).sum(axis=0)
    supported = individuals_in_bin >= POPULATION_MIN_TAGS
    average = np.full((n_bins, n_draws), np.nan)
    average[supported] = (sums.sum(axis=0)[supported]
                          / counts.sum(axis=0)[supported, None])
    weights = np.random.default_rng(POPULATION_BOOTSTRAP_SEED).dirichlet(np.ones(n_individuals), size=n_draws)
    boot = np.full_like(average, np.nan)
    boot[supported] = (np.einsum("sb,bks->ks", weights, sums[:, supported])
                       / np.einsum("sb,bk->ks", weights, counts[:, supported]))
    lo, hi = linear_hdi(boot, .90, axis=1, skipna=True)
    x_mid = -(np.arange(n_bins) + .5) * bin_width_m
    order = np.argsort(x_mid)
    return {"x_mid": x_mid[order], "mean": average.mean(axis=1)[order],
            "lo": lo[order], "hi": hi[order], "n_tags_by_x": individuals_in_bin[order]}


def flight_directedness(ctx, posthoc, levels):
    """Compute everything that :func:`draw_directedness_panel` draws from the
    posterior directedness of each recorded step.

    Returns the mean directedness of every step, and per treatment a heatmap
    (one row per bat, the longest flight first, aligned at the end of the
    flight), the onsets of directed flight
    ``(row, onset, start, end, probability, kind)``, one per peak of the onset
    posterior (:func:`bat_homing.directedness.onset_peaks`), in km before the end,
    and the population curves: ``"onset"``, aligned to the onset
    (:func:`onset_directedness`), and ``"remaining"``, by treatment, over the distance
    to the end of the flight (:func:`population_directedness`). ``"destination"`` has the
    same over the straight-line distance from the destination, where each bat counts
    equally in a bin, however long it stayed at that distance. ``"cumulative"`` has the
    cumulative directedness on both sides of the onset (:func:`cumulative_directedness`)."""
    observed = ctx["df_track"]
    tracks = ctx["track_w_treat"]
    posterior = ctx["idata_vmu"].posterior
    # The observation-level deterministics are constant within each tag.
    tags, first = np.unique(observed["tag"], return_index=True)
    tag_columns = {tag: i for i, tag in enumerate(tags)}
    mu = posthoc.stack_draws(step_parameter(posterior, "mu").isel(step=first))
    kappa = posthoc.stack_draws(step_parameter(posterior, "kappa").isel(step=first))
    headings = observed["HeadingRadians"].reindex(tracks.index)
    route_scores = headings.rename("directedness")
    lengths = observed.groupby("tag", observed=True).size()
    n_steps = int(lengths.max())
    # The population bin of each heatmap column, counted back from the end.
    steps_per_bin = max(1, round(POPULATION_BIN_M / source.STEP_LENGTH_M))
    column_bin = (n_steps - 1 - np.arange(n_steps)) // steps_per_bin

    # The straight-line distance to the roost or to the shore of the lake.
    destination_bin = (observed["dist_to_dest_m"] // POPULATION_BIN_M).astype(int).reindex(
        tracks.index, fill_value=0)
    n_destination_bins = int(destination_bin.max()) + 1

    # Around the onset, in a subset of the draws.
    thin = slice(None, None, max(1, mu.shape[0] // ONSET_CURVE_DRAWS))
    onset_steps = [round(distance / source.STEP_LENGTH_M)
                   for distance in (ONSET_BEFORE_M, ONSET_AFTER_M, ONSET_BIN_M)]
    rng = np.random.default_rng(ONSET_SAMPLE_SEED)
    around_onset, cumulative = {}, {}
    side = round(CUMULATIVE_RANGE_M / source.STEP_LENGTH_M)

    heatmaps, onsets, population, by_destination = {}, {}, {}, {}
    for level in levels:
        flights = tracks.loc[tracks["treatment"].eq(level)].groupby("tag", observed=True)
        rows = sorted(flights, key=lambda item: (-lengths.loc[item[0]], str(item[0])))
        heatmaps[level] = np.full((len(rows), n_steps), np.nan)
        onsets[level] = []
        individual_counts = np.zeros((len(rows), column_bin.max() + 1))
        individual_sums = np.zeros((*individual_counts.shape, mu.shape[0]))
        destination_counts = np.zeros((len(rows), n_destination_bins))
        destination_sums = np.zeros((*destination_counts.shape, mu.shape[0]))
        for row, (tag, flight) in enumerate(rows):
            theta = headings.loc[flight.index].to_numpy()
            valid = np.isfinite(theta)
            gaps = flight["gap_before"].to_numpy() == 1
            usable = valid & ~gaps
            individual = tag_columns[tag]
            # The log odds of the directedness.
            log_ratio = directed_log_ratio(theta[:, None], mu[:, individual], kappa[:, individual])
            scores = inverse_logit(log_ratio)
            means = np.full(len(theta), np.nan)
            means[usable] = scores[usable].mean(axis=1)
            route_scores.loc[flight.index] = means

            positions = np.flatnonzero(valid)
            offset = n_steps - len(positions)
            heatmaps[level][row, offset:] = means[positions]
            bins = column_bin[offset + np.flatnonzero(usable[positions])]
            np.add.at(individual_sums[row], bins, scores[usable])
            np.add.at(individual_counts[row], bins, 1)
            bins = destination_bin.loc[flight.index].to_numpy()[usable]
            np.add.at(destination_sums[row], bins, scores[usable])
            np.add.at(destination_counts[row], bins, 1)

            # Steps without a heading count as distance, but not in the averages.
            flown = np.nan_to_num(log_ratio[:, thin])
            sampled = sample_onsets(flown, usable, rng)
            aligned = align_to_onset(scores[:, thin], usable, sampled, *onset_steps[:2])
            nulls = null_log_ratios(kappa[thin, individual], len(theta), rng)
            cumulative[tag] = [cumulative_probability(
                align_to_onset(values, usable, sampled, side, side), side).astype("f4")
                for values in (flown, *nulls)]
            around_onset[tag] = (level, kappa[thin, individual], *(
                part.reshape(-1, onset_steps[2], part.shape[1]).sum(axis=1, dtype="f4")
                for part in (np.nan_to_num(aligned), np.isfinite(aligned))))

            last_position = len(positions) - 1
            for step, start, end, probability in onset_peaks(onset_probability(log_ratio, usable)):
                # Half a step on each side, so that a peak of one step has a length.
                steps_left = (last_position - np.searchsorted(positions, [step, start, end])
                              + [0, .5, -.5])
                onsets[level].append((
                    row, *(steps_left * (source.STEP_LENGTH_M / 1000)), probability,
                    "flight_start" if step == np.argmax(usable) else "change_point"))
        population[level] = population_directedness(
            individual_sums, individual_counts, steps_per_bin * source.STEP_LENGTH_M)
        by_destination[level] = population_directedness(
            destination_sums / np.maximum(destination_counts, 1)[..., None],
            (destination_counts > 0).astype(float), POPULATION_BIN_M)
    return (route_scores, heatmaps, onsets,
            {"onset": onset_directedness(list(around_onset.values()), levels),
             "cumulative": cumulative_directedness(
                 [bat[0] for bat in around_onset.values()], list(cumulative.values()), levels),
             "remaining": population, "destination": by_destination})


def onset_directedness(bats, levels):
    """The mean directedness around the onset of directed flight.

    ``bats`` has one tuple per bat: its treatment, its concentration in each draw, and
    the sum of the directedness and the number of its steps (bins, draws). Returns the
    distance ``x`` of each bin from the onset (km) and the curves
    (:func:`bat_homing.directedness.mean_over_bats`) of each treatment, of ``"all"`` bats,
    and of the ``"directed"`` and ``"undirected"`` nulls. The nulls keep the onset, the
    length of the flight and the concentration of each bat, and replace the directedness
    of its steps by its expected value (:func:`bat_homing.directedness.null_directedness`).
    """
    treatment = np.array([bat[0] for bat in bats])
    kappa, sums, counts = (np.stack([bat[i] for bat in bats]) for i in (1, 2, 3))
    options = {"min_bats": POPULATION_MIN_TAGS, "seed": POPULATION_BOOTSTRAP_SEED}
    curves = {level: mean_over_bats(sums[treatment == level], counts[treatment == level], **options)
              for level in levels}
    curves["all"] = mean_over_bats(sums, counts, **options)
    for name, expected in zip(("undirected", "directed"), null_directedness(kappa)):
        curves[name] = mean_over_bats(expected[:, None] * counts, counts, **options)
    x = (np.arange(sums.shape[1]) + .5) * ONSET_BIN_M - ONSET_BEFORE_M
    return {"x": x / 1000, **curves}


def route_shades(color, n_routes):
    """Alternate dark and light tones within one treatment's color."""
    rgb = np.asarray(mpl.colors.to_rgb(color))
    ramp = mpl.colors.LinearSegmentedColormap.from_list(
        'route_shades', (rgb * .48, rgb, rgb + .35 * (1 - rgb))
    )
    order = np.empty(n_routes, dtype=int)
    order[::2] = np.arange((n_routes + 1) // 2)
    order[1::2] = np.arange(n_routes - 1, (n_routes - 1) // 2, -1)
    return ramp(np.linspace(0, 1, n_routes)[order])


def draw_flight_heatmap(ax, scores):
    """Plot one row per individual with fine white row separators."""
    n_individuals, n_steps = scores.shape
    step_km = source.STEP_LENGTH_M / 1000
    far, end = (n_steps - .5) * step_km, -.5 * step_km
    ax.imshow(scores, extent=(far, end, n_individuals, 0), aspect='auto',
              interpolation='nearest', cmap=DIRECTEDNESS_CMAP, norm=HEATMAP_NORM)
    ax.hlines(np.arange(1, n_individuals), end, far, colors='white', linewidth=.42)
    ax.set_xlim(far, end)


def draw_flight_colorbar(fig, cax):
    """Draw the color key of the directedness scale, labelled undirected (0),
    equal evidence (0.5) and directed (1)."""
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=HEATMAP_NORM, cmap=DIRECTEDNESS_CMAP),
                      cax=cax, orientation='horizontal')
    cb.solids.set_rasterized(False)
    cb.solids.set_edgecolor('face')
    cb.outline.set_linewidth(.5)
    cb.set_ticks((0, .5, 1), labels=('0\nUndirected', '0.5\nEqual evidence', '1\nDirected'))
    cb.ax.tick_params(labelsize=7.3, length=2.25, pad=2)
    cb.ax.set_title('Posterior directedness', fontsize=9, pad=3)


def draw_treatment_icons(ax, drawings, row_ys, colors, *, active_alpha=.54):
    """Draw one row of sense icons per treatment, with the senses that the
    treatment takes away faded. ``drawings`` are the vector paths of the original
    artwork; its control row supplies the icons."""
    # Control-row paths for vision, magnetoreception, olfaction and echolocation.
    glyphs = [drawings[index] for index in (60, 65, 51, 56)]
    faded_columns = ((), (0,), (0, 1), (0, 1, 2))
    for row_y, color, faded in zip(row_ys, colors, faded_columns, strict=True):
        transform = Affine2D().translate(0, row_ys[0] - row_y) + ax.transData
        for column, glyph in enumerate(glyphs):
            x0, _, x1, _ = glyph['rect']
            center = ((x0 + x1) / 2, source.PAGE_H - row_y)
            muted = column in faded
            ax.add_patch(Circle(center, 12, facecolor=color, edgecolor='none',
                                alpha=.15 if muted else active_alpha, clip_on=False, zorder=10))
            patch = source.draw_drawing(ax, glyph, zorder=11)
            patch.set_transform(transform)
            patch.set_alpha(.30 if muted else 1)


def draw_polar_density(ax, bearings, profile, color, radius_max, half_width_deg, *,
                       close_half_width_deg=None, zero_radius=1.0, line_scale=1.0,
                       control=None):
    """Draw the von Mises component around a common zero-density reference ring.

    ``control`` is a ``(mean, color)`` pair: the control group's mean density,
    drawn as a dashed outline over a treatment's curve for comparison."""
    ax.set_theta_zero_location('N')
    ax.set_theta_direction(-1)
    ax.set(ylim=(0, radius_max), xticks=[], yticks=[])
    ax.spines['polar'].set_visible(False)
    absolute_bearings = np.abs(bearings)
    mean_radius = zero_radius + profile['mean']
    ax.fill_between(bearings, 0, mean_radius, where=absolute_bearings <= np.deg2rad(half_width_deg),
                    color=color, alpha=.12, linewidth=0)
    if close_half_width_deg is not None:
        ax.fill_between(bearings, 0, mean_radius,
                        where=absolute_bearings <= np.deg2rad(close_half_width_deg),
                        color=color, alpha=.19, linewidth=0)
    ax.plot(bearings, np.full_like(bearings, zero_radius), color='#aaaaaa', lw=.55 * line_scale)
    upper_at_goal = profile['hi'][np.argmin(np.abs(bearings))]
    ax.plot([0, 0], [zero_radius, zero_radius + 1.08 * upper_at_goal], color='#9a9a9a', lw=.6 * line_scale)
    ax.fill_between(bearings, zero_radius + profile['lo'], zero_radius + profile['hi'],
                    color=color, alpha=.26, linewidth=0)
    ax.plot(bearings, mean_radius, color=color, lw=1.05 * line_scale)
    if control is not None:
        control_mean, control_color = control
        ax.plot(bearings, zero_radius + control_mean, color=control_color,
                lw=.9 * line_scale, ls=CONTROL_OUTLINE_STYLE)


#: Left edge of panel c's columns and the width of each: one per treatment and one
#: for the pooled model, which end at the right edge of the other panels.
PANEL_C_LEFT, PANEL_C_COLUMN = 148, 73.5
#: Label and color of the last column, for the model with one effect of
#: covered eyes. The color is that of the same model in panel b.
POOLED_LABEL, POOLED_COLOR = "Eye cover (pooled)", "#6e6e6e"


def panel_c_center(column):
    """The x position on the page, in points, of the center of a column of panel c."""
    return PANEL_C_LEFT + (column + .5) * PANEL_C_COLUMN


def style_probability_axis(ax):
    """Show only the left axis, with plain numbers (``0.5``) as small tick labels."""
    ax.spines[["top", "right", "bottom"]].set_visible(False)
    ax.yaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
    ax.tick_params(axis="y", labelsize=7.8, length=2.1, pad=2.6)


def draw_predictive_panel(data, colors, page):
    """Compare goal-sector probabilities between groups and within each bat’s assigned group."""
    draw_population_densities(data, colors, page)
    draw_goalward_contrasts(data, colors, page)
    individual, dots = draw_individual_probabilities(data, colors, page)
    draw_individual_densities(data, colors, page, individual, dots)


def draw_population_densities(data, colors, page):
    """One polar density per treatment, and one of the pooled model, with the control
    of the same model repeated as a dashed outline."""
    levels, profiles = data["levels"], data["density_profiles"]
    pooled = data["pooled_model"]["density_profiles"]
    columns = [(label, colors[level], profiles[level], profiles[levels[0]] if i else None)
               for i, (level, label) in enumerate(zip(levels, LABELS, strict=True))]
    columns.append((POOLED_LABEL, POOLED_COLOR, pooled["covered"], pooled["control"]))
    radius_max = 1 + 1.08 * max(profile["hi"].max() for _, _, profile, _ in columns)
    size = POPULATION_POLAR_SIZE
    for i, (label, color, profile, control) in enumerate(columns):
        center = panel_c_center(i)
        page.text(center, 273, label, ha="center", color=color, fontsize=8.5)
        polar = page.axes(center - size / 2, 280, size, size, projection="polar", facecolor="none")
        draw_polar_density(polar, data["density_bearings"], profile, color, radius_max,
                           data["goal_window_half_width_degrees"],
                           close_half_width_deg=PANEL_C_CLOSE_HALF_WIDTH_DEG, line_scale=.9,
                           control=(control["mean"], colors[levels[0]]) if control else None)

    page.text(18, 309, "Population heading density", fontsize=8.8, weight="bold")
    page.legend(18, 322, [Line2D([], [], color=colors[levels[0]], lw=.9, ls=CONTROL_OUTLINE_STYLE,
                                 label="Control, for comparison")],
                loc="center left", fontsize=8.2, handlelength=1.6, handletextpad=.5, borderaxespad=0)


def draw_goalward_contrasts(data, colors, page):
    """Each treatment's goalward probability minus the control's, within the
    narrow (open markers) and the wide (filled markers) goal sector.

    The last column shows the same difference in the model with one effect of
    covered eyes, with the marker and color of that model in panel b."""
    levels = data["levels"]
    page.text(18, 361, "Treatment − control", fontsize=8.8, weight="bold")
    page.text(18, 373, "Goalward probability difference", fontsize=7.7)
    ax = page.axes(PANEL_C_LEFT, 348, PANEL_C_COLUMN * (len(levels) + 1), 43)
    ax.axhline(0, color="#777777", lw=.40, ls=(0, (3, 2)), zorder=0)
    intervals, markers = [], []

    def draw_contrast(x, estimate, color, marker, filled, *, interval=True):
        mean, lower, upper = estimate
        ax.errorbar(x, mean, yerr=[[mean - lower], [upper - mean]] if interval else None,
                    fmt=marker, color=color, markerfacecolor=color if filled else "white",
                    markeredgewidth=.75, ms=3.8, elinewidth=.78, capsize=1.8, capthick=.70,
                    clip_on=False)

    for half_width, offset, filled in ((PANEL_C_CLOSE_HALF_WIDTH_DEG, -.09, False),
                                       (data["goal_window_half_width_degrees"], .09, True)):
        estimates = data["goal_window_summaries_by_half_width_degrees"][half_width]["goal_window_contrasts"]
        pooled = data["pooled_model"]["goal_window_contrasts"][half_width]
        intervals.extend([*estimates.values(), pooled])
        for i, level in enumerate(levels):
            draw_contrast(i + offset, estimates.get(level, (0, 0, 0)), colors[level], "o", filled,
                          interval=i > 0)
        draw_contrast(len(levels) + offset, pooled, POOLED_COLOR, GROUP_LOO_MARKERS["pooled"], filled)
        markers.append(Line2D([], [], linestyle="none", marker="o", ms=3.8, markeredgecolor=INK,
                              markerfacecolor=INK if filled else "white", markeredgewidth=.75,
                              label=f"±{half_width:g}°"))
    page.legend(18, 386, markers, ncols=2, loc="center left", fontsize=8.2,
                handlelength=.8, handletextpad=.4, columnspacing=1.1, borderaxespad=0)
    lowest = min(-.2, *(lower for _, lower, _ in intervals))
    highest = max(0, *(upper for _, _, upper in intervals))
    ax.set(xlim=(-.5, len(levels) + .5), ylim=(lowest - .006, highest + .012), xticks=[])
    ax.yaxis.set_major_locator(MultipleLocator(.1))
    style_probability_axis(ax)
    return ax


def draw_individual_probabilities(data, colors, page):
    """Each bat's goalward probability, ranked within its own treatment, so
    the horizontal position is a rank. Returns the axes and each bat's dot."""
    half_width = data["goal_window_half_width_degrees"]
    uniform = 2 * half_width / 360
    ax = page.axes(PANEL_C_LEFT, 402, PANEL_C_COLUMN * (len(data["levels"]) + 1), 33)
    ax.set(xlim=(-.5, len(data["levels"]) + .5), ylim=(0, 1), xticks=[], yticks=(0, .5, 1))
    style_probability_axis(ax)
    ax.axhline(uniform, color="#494949", lw=.65, ls=(0, (3, 2)), zorder=1)
    ax.annotate("Uniform", (1, uniform), xycoords=ax.get_yaxis_transform(),
                xytext=(0, 2.5), textcoords="offset points", ha="right", va="bottom", fontsize=7.1, color="#595959")
    page.text(18, 413, "Individuals", fontsize=8.8, weight="bold")
    page.text(18, 425, f"Goalward probability (±{half_width:g}°)", fontsize=8.2)
    dots = {}
    for i, level in enumerate(data["levels"]):
        individuals = sorted((r for r in data["goal_window_by_bat"] if r["treatment"] == level),
                      key=lambda r: (r["mean"], r["tag"]))
        step = min(.055, .83 / max(len(individuals) - 1, 1))
        x = i + (np.arange(len(individuals)) - (len(individuals) - 1) / 2) * step
        ax.vlines(x, [r["lo"] for r in individuals], [r["hi"] for r in individuals],
                  color=colors[level], alpha=.78, lw=.60, zorder=2)
        ax.scatter(x, [r["mean"] for r in individuals], color=colors[level], s=4.8,
                   edgecolors="none", zorder=3)
        dots.update({r["tag"]: (position, r["mean"]) for r, position in zip(individuals, x, strict=True)})
    return ax, dots


def draw_individual_densities(data, colors, page, individual, dots):
    """Small polar densities of example bats under the low, middle and high
    ranks of each treatment, joined to the bats' ``dots`` above.

    They share a radial scale. The zero-density ring is smaller than in the
    population row, to leave room for the lobes at this print size."""
    levels, examples = data["levels"], data["individual_density_profiles"]
    bearings = data["density_bearings"]
    center_y = 457
    page.text(18, center_y - 1.5, "Individual heading density", fontsize=8.8, weight="bold")
    zero_radius = .60
    radius_max = zero_radius + 1.08 * max(p["hi"].max() for group in examples.values()
                                          for p in group.values())
    points_per_unit = 11
    size = 2 * points_per_unit * radius_max
    goal_index = np.argmin(np.abs(bearings))
    for i, level in enumerate(levels):
        group = examples[level]
        for offset, (tag, profile) in zip(np.linspace(-.30, .30, len(group)), group.items(), strict=True):
            center = panel_c_center(i + offset)
            polar = page.axes(center - size / 2, center_y - size / 2, size, size,
                              projection="polar", facecolor="none")
            draw_polar_density(polar, bearings, profile, colors[level], radius_max,
                               data["goal_window_half_width_degrees"],
                               zero_radius=zero_radius, line_scale=.53)
            # End one print point above the thumbnail's goal-bearing guide.
            guide_tip = zero_radius + 1.08 * profile["hi"][goal_index]
            individual.add_artist(ConnectionPatch(
                dots[tag], (0, guide_tip + 1 / points_per_unit),
                coordsA=individual.transData, coordsB=polar.transData,
                arrowstyle="-", shrinkA=0, shrinkB=0, color="#d5d5d5", linewidth=.4,
                capstyle="round", clip_on=False, zorder=.8,
            ))


def draw_likelihood_diagrams(ax_vm, ax_vmu):
    """Illustrate two normalized likelihoods with similar goalward shapes."""
    bearings = np.linspace(-np.pi, np.pi, 361)
    cosine = np.cos(bearings)
    vm = np.exp(1.1 * cosine) / (2 * np.pi * np.i0(1.1))
    vmu_directed = .55 * np.exp(2.0 * cosine) / (2 * np.pi * np.i0(2.0))
    vmu_uniform = .45 / (2 * np.pi)
    reference = .24
    radius_max = reference + 1.06 * max(vm.max(), (vmu_directed + vmu_uniform).max())
    for ax, directed, flat in ((ax_vm, vm, 0), (ax_vmu, vmu_directed, vmu_uniform)):
        baseline = reference + flat
        top = baseline + directed
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        ax.set(ylim=(0, radius_max), xticks=[], yticks=[])
        ax.spines["polar"].set_visible(False)
        ax.fill_between(bearings, reference, baseline, color=UNDIRECTED_FILL, linewidth=0)
        ax.fill_between(bearings, baseline, top, color=DIRECTED_FILL, linewidth=0)
        ax.plot(bearings, top, color=INK, lw=.75)
        ax.plot(bearings, np.full_like(bearings, reference), color="#a0a0a0", lw=.45)


def center_zero_digit(label):
    """Align the zero in a centered degree label to its bearing tick."""
    measure = TextToPath().get_text_width_height_descent
    font = label.get_fontproperties()
    extra_width = measure("0°", font, ismath=False)[0] - measure("0", font, ismath=False)[0]
    shift = ScaledTranslation(extra_width / (2 * 72), 0, label.figure.dpi_scale_trans)
    label.set_transform(label.get_transform() + shift)


def draw_heading_evidence(ax, bearings, scores):
    """Use a fixed-width colored ring to map evidence around the circle."""
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_ylim(0, 1)
    ax.set_axis_off()
    ring = ax.pcolormesh(bearings, (.70, .96), scores[None, :], shading="flat",
                         cmap=DIRECTEDNESS_CMAP, norm=HEATMAP_NORM,
                         antialiased=False, linewidth=.18)
    ring.set_edgecolor("face")
    ticks = ((0, .48, "0°"), (90, .37, "90°"), (180, .43, "±180°"), (-90, .37, "−90°"))
    for angle, radius, label in ticks:
        tick = ax.text(np.deg2rad(angle), radius, label, ha="center", va="center", fontsize=6)
        if angle == 0:
            center_zero_digit(tick)


def draw_elpd_difference(plots, delta, ax, colors):
    """Draw the ELPD differences between the vMU mixture and the von Mises model
    with :func:`bat_homing.treatment_plots.plot_delta_total_and_by_treatment`,
    restyled for panel b."""
    labels = dict(zip(colors, LABELS, strict=True))
    delta_labels = delta["treatment"].map(labels).fillna("Total")
    plots.plot_delta_total_and_by_treatment(
        delta.assign(label=delta_labels), treatment_order=list(colors),
        xlabel="ELPD difference (vMU − vM)",
        save=False, ax=ax, treatment_colors=colors,
    )
    for tick, color in zip(ax.get_yticklabels()[1:], colors.values(), strict=True):
        tick.set_color(color)
    ax.xaxis.set_major_locator(MultipleLocator(50))
    ax.xaxis.set_major_formatter(StrMethodFormatter("{x:.0f}"))
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=5)
    ax.tick_params(axis="x", length=3, width=.65, labelsize=8.5, pad=2)


#: Leave-one-individual-out (LOIO) treatment codings, top to bottom, with their axis
#: labels. Drawn in neutral inks so they don't read as treatment groups.
GROUP_LOO_CODINGS = (("full", "All treatments"), ("pooled", "Control vs eye cover"), ("null", "No treatment"))
GROUP_LOO_INKS = {"full": INK, "pooled": POOLED_COLOR, "null": "#a8a8a8"}
GROUP_LOO_MARKERS = {"full": "o", "pooled": "s", "null": "D"}  # as in the standalone LOIO figure


def group_loo_treatment_summary(loio_dir):
    """Total leave-one-individual-out (LOIO) ELPD of each treatment coding, and its paired
    difference from the best coding with the standard error across individuals."""
    import pandas as pd
    from unwrap.loo import compare_elpd

    scores = {c: pd.read_csv(Path(loio_dir) / f"loio_{c}.csv", dtype={"tag": str}, index_col="tag")
              .rename(columns={"elpd": "elpd_i"}) for c, _ in GROUP_LOO_CODINGS}
    table = compare_elpd(scores).set_index("model")
    return {c: {"elpd": float(row["elpd"]), "se": float(row["se"]),
                "delta_elpd": float(row["delta_elpd"]),
                "se_delta_elpd": float(row["se_delta"]),
                "max_pareto_k": float(row["pareto_k_max"]),
                "n_pareto_k_above_0.7": int(row["n_k_over_threshold"])}
            for c, row in ((c, table.loc[c]) for c, _ in GROUP_LOO_CODINGS)}


def draw_group_loo_treatment(ax, summary):
    """Leave-one-individual-out (LOIO) ELPD of each treatment coding, relative to the best,
    in the row layout of the neighbouring vMU − vM panel, best first as in the
    other ELPD rankings."""
    labels = dict(GROUP_LOO_CODINGS)
    order = sorted(labels, key=lambda c: -summary[c]["delta_elpd"])
    for y, coding in enumerate(order):
        row = summary[coding]
        ax.errorbar(row["delta_elpd"], y, xerr=row["se_delta_elpd"] or None,
                    fmt=GROUP_LOO_MARKERS[coding], color=GROUP_LOO_INKS[coding], ms=4.2,
                    elinewidth=1, capsize=2.2, capthick=.8)
    ax.axvline(0, ls="--", lw=1, color="k", zorder=0)
    ax.set_ylim(len(GROUP_LOO_CODINGS) - .4, -.6)
    ax.set_yticks(range(len(order)), [labels[c] for c in order])
    ax.xaxis.set_major_locator(MultipleLocator(5))
    ax.xaxis.set_major_formatter(StrMethodFormatter("{x:.0f}"))
    ax.set_xlabel("ELPD difference", fontsize=8.2)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=5, labelsize=8.2)
    ax.tick_params(axis="x", length=3, width=.65, labelsize=8.5, pad=2)


def draw_population_directedness(plots, ax, population, colors, distance_limits,
                                 xlabel="Path distance remaining (km)"):
    """Plot the treatment means against path distance remaining, or against the
    distance that ``xlabel`` names, over the distances where the curves are drawn (bins with POPULATION_MIN_TAGS bats)."""
    levels = list(colors)
    curves = {}
    for level, label in zip(levels, LABELS, strict=True):
        series = population[level]
        curves[level] = {**series, "x_mid": -np.asarray(series["x_mid"]) / 1000, "label": label}
    # The axis ends half a kilometre past the farthest drawn bin's outer edge.
    half_bin = POPULATION_BIN_M / 2000
    reach = max(float(np.max(c["x_mid"][np.isfinite(c["mean"])])) for c in curves.values())
    far = np.ceil((reach + half_bin) * 2) / 2
    plots.plot_population_curve_smooth_compact(
        curves, levels, xlabel=xlabel, ylabel="",
        xlim=(far, distance_limits[1]), axis_label_fs=8.7, tick_label_fs=7.8, y_labelpad=3,
        x_labelpad=3, save=False, ax=ax, treatment_colors=colors,
    )
    ax.set(xticks=np.arange(int(far), -1, -1), yticks=(0, .5, 1), yticklabels=("0", "0.5", "1"))
    ax.legend(loc="lower right", bbox_to_anchor=(.99, .04), frameon=False,
              ncols=2, fontsize=7.5, labelcolor="linecolor", handlelength=1.55, handletextpad=.42,
              columnspacing=1.0, borderaxespad=0, labelspacing=.25)


def onset_window_means(curves, name):
    """The mean directedness of one curve of :func:`onset_directedness` in the last km
    before the onset and the first km after it, averaged over the bins where it is drawn.
    ``None`` if it covers less than the whole km."""
    x, mean = curves["x"], curves[name]["mean"]
    windows = {"last_km_before": mean[(x > -1) & (x < 0)], "first_km_after": mean[(x > 0) & (x < 1)]}
    return {key: float(values.mean()) if np.isfinite(values).all() else None
            for key, values in windows.items()}


def cumulative_directedness(treatment, probabilities, levels):
    """The mean over bats of :func:`bat_homing.directedness.cumulative_probability`.

    ``probabilities`` has, for each bat, the arrays (steps, draws) of its headings and of
    the undirected and directed nulls. Returns the distance ``x`` from the onset (km) and
    the same curves as :func:`onset_directedness`, with the value 0.5 at the onset, where
    no step has been summed."""
    treatment = np.asarray(treatment)
    options = {"min_bats": POPULATION_MIN_TAGS, "seed": POPULATION_BOOTSTRAP_SEED}
    side = len(probabilities[0][0]) // 2

    def curve(kind, chosen):
        values = np.stack([bat[kind] for bat, keep in zip(probabilities, chosen) if keep])
        result = mean_over_bats(np.nan_to_num(values), np.isfinite(values).astype("f4"), **options)
        return {name: np.insert(part, side, .5) for name, part in result.items()}

    everyone = np.ones(len(treatment), bool)
    return {"x": np.arange(-side, side + 1) * source.STEP_LENGTH_M / 1000,
            **{level: curve(0, treatment == level) for level in levels},
            "all": curve(0, everyone), "undirected": curve(1, everyone), "directed": curve(2, everyone)}


def draw_onset_curve(ax, curves, name, color, *, zorder=3, band=True, **line):
    """One curve of :func:`onset_directedness` with its HDI. Returns its line."""
    x, curve = curves["x"], curves[name]
    if band:
        ax.fill_between(x, curve["lo"], curve["hi"], color=color, alpha=.18, lw=0, zorder=zorder)
    return ax.plot(x, curve["mean"], color=color, zorder=zorder + .5, **line)[0]


def draw_onset_nulls(ax, curves, *, band):
    """The directed and undirected nulls of :func:`onset_directedness`. Returns their lines."""
    return [draw_onset_curve(ax, curves, name, NULL_COLOR, zorder=1, band=band, lw=1.3, ls=style,
                             label=name.capitalize()) for name, style in NULL_STYLES.items()]


def style_onset_axis(ax, curves, ylabel):
    """The axes of a plot of :func:`onset_directedness` or :func:`cumulative_directedness`."""
    x = curves["x"]
    ax.axvline(0, color="0.75", lw=.6, zorder=0)
    ax.set(xlim=np.round((x[0], x[-1])), ylim=(0, 1), yticks=(0, .5, 1), yticklabels=("0", "0.5", "1"))
    ax.xaxis.set_major_locator(MultipleLocator(1 if x[-1] > 1.5 else .5))
    ax.xaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
    ax.set_ylabel(ylabel, fontsize=8.7, labelpad=3)
    ax.tick_params(labelsize=7.8, length=2.5, pad=1)
    ax.spines[["top", "right"]].set_visible(False)


def draw_onset_directedness(ax, curves, colors, ylabel="Mean posterior\ndirectedness"):
    """Plot :func:`onset_directedness` or :func:`cumulative_directedness`: each treatment
    and all bats with their HDIs, and the means of the two nulls. The curve of all bats
    covers the distances where at least one treatment has a curve. Returns the lines."""
    nulls = draw_onset_nulls(ax, curves, band=False)
    lines = [draw_onset_curve(ax, curves, level, color, lw=1.1, label=label)
             for (level, color), label in zip(colors.items(), LABELS, strict=True)]
    covered = np.any([np.isfinite(curves[level]["mean"]) for level in colors], axis=0)
    everyone = {name: np.where(covered, part, np.nan) for name, part in curves["all"].items()}
    lines.append(draw_onset_curve(ax, {"x": curves["x"], "all": everyone}, "all", INK, zorder=5,
                                  lw=1.3, label="All"))
    style_onset_axis(ax, curves, ylabel)
    ax.set_xlabel("Path distance from the onset of directed flight (km)", fontsize=8.7, labelpad=3)
    return lines + nulls


@lru_cache(maxsize=1)
def vector_basemap():
    """The features of the pinned OpenStreetMap extract (``OSM_BASEMAP_PATH``) as
    a GeoDataFrame in the projection of the tracks. Read once and cached."""
    import geopandas as gpd
    features = json.load(gzip.open(OSM_BASEMAP_PATH, "rt"))["features"]
    return gpd.GeoDataFrame.from_features(
        features, crs="EPSG:4326").to_crs(f"EPSG:{source.METRIC_EPSG}")


def ring_path(ring):
    """A closed matplotlib path along a shapely ring."""
    xy = np.asarray(ring.xy).T
    codes = [MplPath.MOVETO] + [MplPath.LINETO] * (len(xy) - 2) + [MplPath.CLOSEPOLY]
    return MplPath(xy, codes)


def polygon_path(polygon):
    """One matplotlib path over all rings of a shapely Polygon or MultiPolygon.
    Holes run in the opposite direction, so they are left unfilled."""
    geoms = polygon.geoms if polygon.geom_type == "MultiPolygon" else [polygon]
    rings = []
    for geom in geoms:
        geom = orient(geom)
        rings.extend([geom.exterior, *geom.interiors])
    return MplPath.make_compound_path(*(ring_path(ring) for ring in rings))


def draw_vector_basemap(ax, xlim, ylim):
    """Draw the pinned OpenStreetMap extract (water, roads, buildings) as a
    vector basemap — sharp at any zoom, no network.  Returns False when the
    extract is missing, leaving the caller to try raster tiles."""
    if not OSM_BASEMAP_PATH.exists():
        return False
    from shapely.geometry import box

    osm = vector_basemap()
    extent = box(*xlim, *ylim)
    sel = osm[osm.intersects(extent)].clip(extent)

    for row in sel.itertuples():
        geom = row.geometry
        if geom is None or geom.is_empty:
            continue
        if row.kind == "water":
            ax.add_patch(PathPatch(polygon_path(geom), facecolor=OSM_WATER_FILL,
                                   edgecolor=OSM_WATER_EDGE, lw=.35, zorder=1.0))

    road_segments = {}
    for row in sel.itertuples():
        if row.kind != "road":
            continue
        geom = row.geometry
        if geom is None or geom.is_empty:
            continue
        width = OSM_ROAD_WIDTHS.get(getattr(row, "fclass", None), .3)
        parts = geom.geoms if geom.geom_type == "MultiLineString" else [geom]
        for part in parts:
            if part.geom_type == "LineString" and len(part.coords) > 1:
                road_segments.setdefault(width, []).append(np.asarray(part.xy).T)
    for width, segments in road_segments.items():
        ax.add_collection(LineCollection(segments, colors=OSM_ROAD_COLOR,
                                         linewidths=width, zorder=1.4))

    rings = []
    for row in sel.itertuples():
        if row.kind != "building" or row.geometry is None or row.geometry.is_empty:
            continue
        geoms = (row.geometry.geoms
                 if row.geometry.geom_type == "MultiPolygon" else [row.geometry])
        for geom in geoms:
            geom = orient(geom)
            rings.extend([geom.exterior, *geom.interiors])
    if rings:
        ax.add_patch(PathPatch(MplPath.make_compound_path(*(ring_path(r) for r in rings)),
                               facecolor=OSM_BUILDING_FILL, edgecolor="none", zorder=1.6))
    return True


def draw_trajectory_map(ax, data, tracks, color, xlim, ylim, *, scores=None, show_scale=False,
                   basemap=True, zoom="auto"):
    """Show routes in individual treatment shades or on the directedness scale.

    ``basemap`` draws the landscape underneath.  The default source is the
    pinned OpenStreetMap extract (water/roads/buildings as true vectors,
    :func:`draw_vector_basemap` — sharp at any zoom, works offline).  When
    that extract is absent it falls back to live CartoDB "Positron" raster
    tiles (tiles fetched and reprojected onto the map's metric CRS; a
    ``CARTO_API_KEY`` in the environment, see
    :func:`bat_homing.plots.carto_auth`, gets clean tiles rather than
    the watermarked anonymous pool); without either, the plain ``MAP_FACE``
    remains and the renderer says so.  ``zoom`` selects the fallback tile
    zoom (default: contextily's pick from the axis size, which overshoots
    for small panels and floods the tile service with requests)."""
    ax.set(xlim=xlim, ylim=ylim, xticks=[], yticks=[], facecolor=MAP_FACE, aspect="equal")
    for spine in ax.spines.values():
        spine.set_color(color)
        spine.set_linewidth(.65)
    if basemap and not draw_vector_basemap(ax, xlim, ylim):
        try:
            import contextily as cx
            from bat_homing.plots import carto_auth, cartodb_quiet
            with cartodb_quiet():
                cx.add_basemap(
                    ax, crs=f"EPSG:{source.METRIC_EPSG}", zorder=1, zoom=zoom,
                    source=carto_auth(cx.providers.CartoDB.PositronNoLabels),
                    attribution=False)
        except Exception:  # offline renderer: keep the flat face
            # Never echo the exception text: tile failures quote the request
            # URL, which carries the CARTO key when one is configured.
            print("basemap tiles unavailable; drawing without tiles")
    draw_lake(ax, data["lake"])
    draw_routes(ax, tracks, color, scores)
    marker_style = ({"mec": "black", "mfc": "white"} if scores is None
                    else {"mec": "white", "mfc": INK})
    for site in data["sites"]:
        ax.plot(*site, marker="X", ms=3.8, mew=.65, zorder=5, **marker_style)
    ax.plot(*data["roost"], marker="*", ms=5.2, mew=.65, zorder=5, **marker_style)
    if show_scale:
        draw_scale_and_north(ax, xlim, ylim)


def draw_lake(ax, lake):
    """The lake, with its islands cut out."""
    from bat_homing.plots import LAKE_EDGE, LAKE_FILL  # data-root-safe local import
    for polygon in [lake] if lake.geom_type == "Polygon" else lake.geoms:
        # Rings that run in opposite directions make the fill rule cut the
        # islands out instead of painting over them.
        polygon = orient(polygon)
        path = MplPath.make_compound_path(
            *(MplPath(np.asarray(ring.xy).T) for ring in (polygon.exterior, *polygon.interiors)))
        ax.add_patch(PathPatch(path, facecolor=LAKE_FILL, edgecolor=LAKE_EDGE, lw=.45, zorder=2))


def draw_routes(ax, tracks, color, scores):
    """The flights in shades of ``color`` or, with ``scores``, on the
    directedness scale. Gaps in the tracking are dashed."""
    missing, gaps, route, values, route_colors = [], [], [], [], []
    flights = tracks.groupby("tag", sort=False, observed=True)
    shades = (route_shades(color, flights.ngroups) if scores is None
              else [None] * flights.ngroups)
    for (_, flight), shade in zip(flights, shades, strict=True):
        xy = flight[["x_m", "y_m"]].to_numpy()
        segments = np.stack((xy[:-1], xy[1:]), axis=1)
        crossed = flight["gap_before"].to_numpy()[1:] == 1
        gaps.extend(segments[crossed])
        if shade is not None:
            connected = segments[~crossed]
            route.extend(connected)
            route_colors.extend([shade] * len(connected))
            continue
        # The heading at each sample describes the segment that ends there.
        means = scores.loc[flight.index].to_numpy()[1:]
        has_score = np.isfinite(means) & ~crossed
        missing.extend(segments[~has_score & ~crossed])
        route.extend(segments[has_score])
        values.extend(means[has_score])

    ax.add_collection(LineCollection(missing, colors="#a7aeae", lw=.47, zorder=3))
    ax.add_collection(LineCollection(gaps, colors=MAP_DROPOUT_COLOR, lw=.45,
                                     linestyles=MAP_DROPOUT_STYLE, zorder=3))
    if scores is None:
        colored = LineCollection(route, colors=route_colors, lw=.67, capstyle="round", zorder=4)
    else:
        colored = LineCollection(route, cmap=DIRECTEDNESS_CMAP, norm=HEATMAP_NORM,
                                 lw=.88, capstyle="round", zorder=4)
        colored.set_array(np.asarray(values))
    ax.add_collection(colored)


def draw_scale_and_north(ax, xlim, ylim):
    """A 1 km scale bar and a north arrow."""
    x, y = xlim[1] - 460, ylim[0] + 590
    ax.plot([x - 1000, x], [y, y], color=INK, lw=1.1, zorder=6)
    ax.annotate("1 km", (x - 500, y), textcoords="offset points", xytext=(0, 3),
                ha="center", fontsize=7)
    north_tip = (.90, .90)
    ax.annotate("", north_tip, (.90, .83), xycoords="axes fraction", zorder=6,
                arrowprops={"arrowstyle": "-|>", "lw": .8, "color": INK,
                            "shrinkA": 0, "shrinkB": 0})
    ax.annotate("N", north_tip, xycoords="axes fraction", textcoords="offset points",
                xytext=(0, 2), ha="center", fontsize=7, zorder=6)


def route_maps(data, tracks, xlim, ylim, levels, plots, *, map_height=150.0, gap=16.0):
    """Panel a's homing routes on their own: one map per treatment in a row,
    as in the composite (there 109 pt tall), drawn by :func:`draw_trajectory_map`
    at ``map_height`` points, with the map key below. ``data`` holds the
    lake, release sites and roost, ``tracks`` the projected fixes with
    their treatment, and ``levels`` the treatment codes in panel order."""
    map_width = map_height * np.ptp(xlim) / np.ptp(ylim)
    top, bottom = 16.0, 26.0
    width = len(levels) * map_width + (len(levels) - 1) * gap + 4
    height = top + map_height + bottom
    fig = plt.figure(figsize=(width / 72, height / 72))
    colors = dict(zip(levels, PALETTE, strict=True))
    for i, (level, label) in enumerate(zip(levels, LABELS, strict=True)):
        left = 2 + i * (map_width + gap)
        ax = fig.add_axes((left / width, bottom / height, map_width / width,
                           map_height / height))
        fig.text((left + map_width / 2) / width, 1 - 8 / height, label, ha="center",
                 va="center", color=colors[level], fontsize=9.1, weight="bold")
        draw_trajectory_map(ax, data, tracks.loc[tracks["treatment"].eq(level)], colors[level],
                       xlim, ylim, show_scale=level == levels[-1], zoom=TILE_ZOOM)
    map_key = plots.compact_destination_legend(
        show_dropout=tracks["gap_before"].eq(1).any(), gap_linestyle=MAP_DROPOUT_STYLE,
        gap_color=MAP_DROPOUT_COLOR)
    fig.legend(handles=map_key, frameon=False, loc="center", ncols=len(map_key),
               bbox_to_anchor=(.5, 10 / height), fontsize=8, handlelength=1.45,
               handletextpad=.45, columnspacing=1.25, markerscale=.85)
    return fig


def goal_direction_field(data, tracks, xlim, ylim, spacing_m=550.0, *,
                         lake_field="harmonic", lake_smooth_sigma_pix=3.0):
    """Unit goal directions on a regular grid, as the analysis defines them.

    The roost direction points straight at the roost.  The lake direction
    is the ``lake_field`` of :func:`bat_homing.data.add_dist_and_angle_to_destination`
    ("harmonic" or "smoothed_distance"; pass the value the analysis uses),
    solved on the same domain: the grid is restricted to the tracks'
    bounding box and its corners are passed along, so the domain bounds
    (tracks plus lake) match the fit's.  Returns the grid ``x, y`` and the
    roost and lake unit vectors; lake arrows inside the lake are NaN."""
    from shapely import contains_xy

    from bat_homing.data import lake_direction_field

    tx, ty = tracks["x_m"].to_numpy(), tracks["y_m"].to_numpy()
    x0, x1, y0, y1 = tx.min(), tx.max(), ty.min(), ty.max()
    gx = np.arange(max(xlim[0], x0) + spacing_m / 2, min(xlim[1], x1), spacing_m)
    gy = np.arange(max(ylim[0], y0) + spacing_m / 2, min(ylim[1], y1), spacing_m)
    x, y = (a.ravel() for a in np.meshgrid(gx, gy))
    corners_x, corners_y = np.array([x0, x1, x0, x1]), np.array([y0, y0, y1, y1])
    lake = direction_to_area(x, y, lake_direction_field(
        data["lake"], np.concatenate([x, corners_x]), np.concatenate([y, corners_y]), lake_field,
        smooth_sigma_pix=lake_smooth_sigma_pix), distance=False)
    lake_u, lake_v = lake["dx"].to_numpy(copy=True), lake["dy"].to_numpy(copy=True)
    from shapely.geometry import Polygon
    from shapely.ops import unary_union

    parts = [data["lake"]] if data["lake"].geom_type == "Polygon" else data["lake"].geoms
    filled = unary_union([Polygon(part.exterior) for part in parts]).buffer(spacing_m * .2)
    inside = contains_xy(filled, x, y)
    lake_u[inside] = lake_v[inside] = np.nan
    roost = direction_to_point(x, y, data["roost"])
    return x, y, (roost["dx"].to_numpy(), roost["dy"].to_numpy()), (lake_u, lake_v)


def draw_goal_direction_fields(axes, data, tracks, xlim, ylim, *, spacing_m=550.0,
                               lake_field="harmonic", lake_smooth_sigma_pix=3.0):
    """Two maps of the local goal direction (roost, lake) on the pinned
    vector basemap, in the style of the route maps (panel a)."""
    from bat_homing.plots import LAKE_EDGE, LAKE_FILL

    x, y, roost, lake = goal_direction_field(
        data, tracks, xlim, ylim, spacing_m, lake_field=lake_field,
        lake_smooth_sigma_pix=lake_smooth_sigma_pix)
    for ax, (u, v), title in zip(axes, (roost, lake), ("Roost", "Agamon Hula Lake"),
                                 strict=True):
        ax.set(xlim=xlim, ylim=ylim, xticks=[], yticks=[], facecolor=MAP_FACE, aspect="equal")
        for spine in ax.spines.values():
            spine.set_color(INK)
            spine.set_linewidth(.65)
        draw_vector_basemap(ax, xlim, ylim)
        for polygon in ([data["lake"]] if data["lake"].geom_type == "Polygon"
                        else data["lake"].geoms):
            ax.add_patch(PathPatch(polygon_path(polygon), facecolor=LAKE_FILL,
                                   edgecolor=LAKE_EDGE, lw=.45, zorder=2))
        ax.quiver(x, y, u, v, color="#4a4a4a", angles="xy", scale_units="xy",
                  scale=1 / (.5 * spacing_m), width=.0045, headwidth=4.2,
                  headlength=4.4, headaxislength=4.0, pivot="middle", zorder=4)
        for site in data["sites"]:
            ax.plot(*site, marker="X", ms=6, mew=.7, mec="black", mfc="white", zorder=5)
        ax.plot(*data["roost"], marker="*", ms=9, mew=.65, mec="black", mfc="white", zorder=5)
        ax.set_title(title, fontsize=9.1, weight="bold", pad=3)


def draw_probability_dot(ax, x, y, probability, *, size, fill, outline, line=.4, **options):
    """A dot with an area in proportion to ``probability`` (``size`` is its diameter in
    points for a probability of 1), on a slightly larger dot in the color ``outline``."""
    diameter = size * np.sqrt(probability)
    for color, width in ((outline, diameter + 2 * line), (fill, diameter)):
        ax.plot(x, y, marker="o", ls="none", ms=width, mfc=color, mec="none", **options)


def draw_onsets(ax, onsets):
    """Mark each peak of the onset posteriors: a dot, with an area in proportion to the
    peak's probability, and a bar for its part of the 90% highest density region."""
    for row, _, start, end, _, _ in onsets:
        for color, width, zorder in (("white", 1.15, 4), (ONSET_INK, .58, 5)):
            ax.hlines(row + .5, end, start, colors=color, linewidth=width, zorder=zorder)
    for row, onset, _, _, probability, kind in onsets:
        fill, outline, size, _ = ONSET_MARKERS[kind]
        draw_probability_dot(ax, onset, row + .5, probability, size=size, fill=fill, outline=outline,
                             zorder=6)


def draw_curves_supplement(curves, colors, plots):
    """The supplement of panel d: the mean directedness of each treatment over the path
    distance to the end of the flight (a) and over the straight-line distance from the
    destination (b), and the cumulative directedness on both sides of the onset, for the
    two nulls (c) and for the bats (d). ``curves`` is the last result of
    :func:`flight_directedness`."""
    page = Page(532, 304, facecolor="white")
    half_step_km = source.STEP_LENGTH_M / 2000
    width, height, tops = 208, 92, (22, 154)
    for name, top, xlabel in (("remaining", tops[0], "Path distance remaining (km)"),
                              ("destination", tops[1], "Distance from the destination (km)")):
        ax = page.axes(44, top, width, height)
        draw_population_directedness(plots, ax, curves[name], colors,
                                     (np.inf, -half_step_km), xlabel=xlabel)
        ax.set_ylabel("Mean posterior\ndirectedness", fontsize=8.7, labelpad=3)
        ax.get_legend().remove()
    label = "Cumulative directedness\nprobability"
    nulls = page.axes(314, tops[0], width, height)
    draw_onset_nulls(nulls, curves["cumulative"], band=True)
    style_onset_axis(nulls, curves["cumulative"], label)
    lines = draw_onset_directedness(page.axes(314, tops[1], width, height),
                                    curves["cumulative"], colors, label)
    page.legend(266, 293, lines, loc="center", ncols=7, fontsize=8, handlelength=1.8,
                handletextpad=.4, columnspacing=1.1, borderaxespad=0)
    for x, y, letter in ((8, tops[0], "a"), (8, tops[1], "b"),
                         (280, tops[0], "c"), (280, tops[1], "d")):
        page.text(x, y - 11, letter, fontsize=11, weight="bold")
    return page.fig


def draw_directedness_panel(page, plots, flights, heading_evidence, bearings, maps, *, left, top,
                            map_height, curve_height, row_gap, label_weight="normal"):
    """Route maps coloured by posterior directedness on the left; on the
    right each bat's flight as a heatmap row with its onset of directed flight and, below
    them, the mean curves aligned to the onset. The keys fill the empty parts of the
    heatmap grid.

    ``flights`` is :func:`flight_directedness`'s result and ``maps`` is
    :func:`map_frame`'s. ``left`` and ``top`` place the upper left map on
    ``page``, in points; ``row_gap`` separates the two rows of heatmaps.
    """
    route_scores, heatmaps, onsets, curves = flights
    levels, colors, tracks = maps["levels"], maps["colors"], maps["tracks"]
    n_individuals = {level: len(heatmaps[level]) for level in levels}
    row_height = 4
    upper_rows = max(n_individuals[level] for level in levels[:2])
    lower_rows = max(n_individuals[level] for level in levels[2:])
    map_width = map_height * maps["map_ratio"]
    map_lefts, map_tops = (left, left + map_width + 14), (top, top + map_height + 16)
    tile_x, tile_width, tile_gap = left + 169, 159, 11
    tile_lefts = (tile_x, tile_x + tile_width + tile_gap)
    tiles_width = 2 * tile_width + tile_gap
    tile_tops = (top, top + upper_rows * row_height + row_gap)
    step_km = source.STEP_LENGTH_M / 1000
    # Keep the half-step padding so the cells at both ends are fully visible.
    distance_limits = ((source.LAST_N_STEPS + .5) * step_km, -.5 * step_km)

    for i, (level, label) in enumerate(zip(levels, LABELS, strict=True)):
        row, col = divmod(i, 2)
        color = colors[level]
        page.text(map_lefts[col] + map_width / 2, map_tops[row] - 8, label, ha="center",
                  color=color, fontsize=9.1, weight=label_weight)
        draw_trajectory_map(page.axes(map_lefts[col], map_tops[row], map_width, map_height),
                            maps["map_data"], tracks.loc[tracks["treatment"].eq(level)], color,
                            maps["xlim"], maps["ylim"], scores=route_scores,
                            show_scale=level == levels[-1], zoom=TILE_ZOOM)

        page.text(tile_lefts[col] + tile_width / 2, tile_tops[row] - 8, label, ha="center",
                  color=color, fontsize=9.3, weight=label_weight)
        tile = page.axes(tile_lefts[col], tile_tops[row], tile_width, n_individuals[level] * row_height)
        draw_flight_heatmap(tile, heatmaps[level])
        draw_onsets(tile, onsets[level])
        tile.set(xlim=distance_limits, ylim=(n_individuals[level], 0), yticks=[], xticks=(6, 3, 0))
        tile.spines[["left", "top", "right"]].set_visible(False)
        tile.spines["bottom"].set_visible(True)
        if row == 1:
            tile.spines["bottom"].set_position(("outward", (lower_rows - n_individuals[level]) * row_height))
        tile.tick_params(axis="x", labelsize=8, width=.6, length=2, pad=2,
                         bottom=True, labelbottom=True)

    draw_heading_evidence(page.axes(tile_lefts[0] + 10, top + 60, 45, 45, projection="polar"),
                          bearings, heading_evidence)
    key_center, key_width = tile_lefts[1] + tile_width / 2, 110
    key_top = top + n_individuals[levels[1]] * row_height + 23
    draw_flight_colorbar(page.fig, page.axes(key_center - key_width / 2, key_top, key_width, 5.5))
    page.legend(key_center, key_top + 32,
                [Line2D([], [], color=ONSET_INK, linewidth=1.1,
                        linestyle="-" if fill == ONSET_INK else "none",
                        marker="o", markersize=size + .8, markerfacecolor=fill,
                        markeredgecolor=edge, markeredgewidth=.5, label=label)
                 for fill, edge, size, label in ONSET_MARKERS.values()],
                loc="upper center", fontsize=7.6, handletextpad=.5, handlelength=1.65,
                borderaxespad=0)
    page.text(tile_x + tiles_width / 2, tile_tops[1] + lower_rows * row_height + 18,
              "Path distance remaining (km)", ha="center", fontsize=8.7)

    curve_x = left + 203
    curve_top = tile_tops[1] + lower_rows * row_height + 44
    curve_width = tile_x + tiles_width - curve_x
    lines = draw_onset_directedness(
        page.axes(curve_x, curve_top, curve_width, curve_height), curves["onset"], colors)
    page.legend(curve_x + curve_width / 2, curve_top - 9, lines, loc="center", ncols=7, fontsize=6.6,
                handlelength=1.4, handletextpad=.3, columnspacing=.55, borderaxespad=0)


def draw_experiment_panel(page, plots, maps, photo_path):
    """Panel a: a tagged bat, the senses each treatment takes away, and the
    homing routes of each treatment."""
    levels, colors, tracks = maps["levels"], maps["colors"], maps["tracks"]
    map_top, map_height = 31, 109
    photo_height = 102
    photo_top = map_top + map_height / 2 - photo_height / 2
    photo = page.axes(18, photo_top, 108, photo_height)
    with Image.open(photo_path or source.TAGGED_BAT_PHOTO) as image:
        photo.imshow(image.convert("RGB"))
    photo.axis("off")
    panel_title(page, map_top - 9, "a", "Homing experiment")

    page.text(139, photo_top + 4, "Treatment groups", fontsize=10.7)
    # The part of the original artwork with the icons, in its own points.
    x0, y0, x1, y1 = 202.9, 114.76, 304.79, 234.88
    icon_rows = (126.58, 158.73, 190.90, 223.05)
    icon_top, icon_scale = photo_top + 14, .74
    icons = page.axes(139, icon_top, (x1 - x0) * icon_scale, (y1 - y0) * icon_scale)
    icons.set(xlim=(x0, x1), ylim=(source.PAGE_H - y1, source.PAGE_H - y0))
    icons.axis("off")
    drawings = source.panel_b_drawings(source.load_artwork())
    draw_treatment_icons(icons, drawings, icon_rows, list(colors.values()), active_alpha=.76)
    for level, label, y in zip(levels, LABELS, icon_rows, strict=True):
        label_y = icon_top + (y - y0) * icon_scale
        if label.startswith("+ "):
            page.text(223, label_y, "+", ha="right", color=colors[level], fontsize=9.2)
        page.text(226, label_y, label.removeprefix("+ "), color=colors[level], fontsize=9.2)

    map_width = map_height * maps["map_ratio"]
    for center, level, label in zip((296, 358, 420, 482), levels, LABELS, strict=True):
        page.text(center, map_top - 9, label, ha="center", color=colors[level], fontsize=8.7)
        draw_trajectory_map(page.axes(center - map_width / 2, map_top, map_width, map_height),
                            maps["map_data"], tracks.loc[tracks["treatment"].eq(level)], colors[level],
                            maps["xlim"], maps["ylim"], show_scale=level == levels[-1], zoom=TILE_ZOOM)
    map_key = plots.compact_destination_legend(
        show_dropout=tracks["gap_before"].eq(1).any(), gap_linestyle=MAP_DROPOUT_STYLE,
        gap_color=MAP_DROPOUT_COLOR)
    page.legend(389, 150, map_key, loc="center", ncols=len(map_key), fontsize=8,
                handlelength=1.45, handletextpad=.45, columnspacing=1.25, markerscale=.85)


def draw_model_selection_panel(page, plots, delta, group_loo, colors):
    """Panel b: the two likelihoods, and beside them two comparisons of
    predictions: the likelihood (LOO, one heading held out) and the treatment
    predictor (LOIO, one individual held out). The caption explains why the
    held-out units differ."""
    panel_title(page, 170, "b", "Model selection")
    vm_center, vmu_center, top, size = 44, 118, 197, MODEL_POLAR_SIZE
    page.text(vm_center, 190, "von Mises (vM)", fontsize=8.7, ha="center")
    page.text(vmu_center, 190, "vM–Uniform mixture", fontsize=8.7, ha="center")
    draw_likelihood_diagrams(
        page.axes(vm_center - size / 2, top, size, size, projection="polar"),
        page.axes(vmu_center - size / 2, top, size, size, projection="polar"),
    )
    page.legend((vm_center + vmu_center) / 2, top + size + 9,
                [Patch(facecolor=DIRECTED_FILL, label="Directed"),
                 Patch(facecolor=UNDIRECTED_FILL, label="Undirected")],
                loc="center", ncols=2, fontsize=8.2, handlelength=1.2, handletextpad=.4,
                columnspacing=1.2, borderaxespad=0)

    likelihood = page.axes(222, 188, 122, 43)
    draw_elpd_difference(plots, delta, likelihood, colors)
    likelihood.xaxis.label.set_size(8.2)
    page.text(222 + 122 / 2, 177, "Likelihood", ha="center", fontsize=8.4)
    draw_group_loo_treatment(page.axes(440, 188, 72, 43), group_loo)
    page.text(440 + 72 / 2, 177, "Treatment", ha="center", fontsize=8.4)


def draw_composite(data, delta, flights, plots, *, group_loo, photo_path=None):
    """Draw the four panels of the published figure on one page: the experiment
    (a), model selection (b), goal-relative headings (c) and directedness along
    the flights (d)."""
    page = Page(PAGE_W, PAGE_H, facecolor="white")
    maps = map_frame({name: data[name] for name in ("lake", "sites", "roost")},
                     data["tracks"], data["levels"])
    draw_experiment_panel(page, plots, maps, photo_path)
    draw_model_selection_panel(page, plots, delta, group_loo, maps["colors"])
    panel_title(page, 268, "c", "Goal-relative headings")
    draw_predictive_panel(data, maps["colors"], page)
    panel_title(page, 483, "d", "Directedness along homing routes")
    draw_directedness_panel(page, plots, flights, data["heading_evidence"], data["density_bearings"],
                            maps, left=18, top=510, map_height=152, curve_height=60, row_gap=32)
    return page.fig


def save_figure(fig, output, stem):
    """Save a vector PDF and rasterize it for the review preview."""
    pdf = output / f"{stem}.pdf"
    fig.savefig(pdf, dpi=200, metadata={"Title": stem.replace("_", " "),
                                        "CreationDate": None, "ModDate": None})
    # Imported here so the notebook (which never exports) runs without PyMuPDF.
    import pymupdf

    with pymupdf.open(pdf) as document:
        document[0].get_pixmap(matrix=pymupdf.Matrix(2.7, 2.7), alpha=False).save(
            str(output / f"{stem}.png"))
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path,
                        default=source.ROOT / ".cache/goldshtein-bats-figure" / source.pinned.FITS_REVISION)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--font-dir", type=Path)
    parser.add_argument("--font-family", default="Arial")
    parser.add_argument("--photo", type=Path)
    parser.add_argument("--group-loo-dir", type=Path,
                        help="folder with loio_{full,pooled,null}.csv (leave-one-individual-out (LOIO) "
                             "per bat); default: the pinned data root's loio/bat_treatment/")
    args = parser.parse_args(argv)
    root = source.prepare_inputs(args.data_root, download=args.download)
    fonts = source.resolve_fonts(args.font_dir, args.font_family)
    ctx, posthoc, plots, lake_path = read_context(root)
    data = assemble_layout_data(ctx, posthoc, plots, lake_path)
    data["heading_evidence"] = control_heading_evidence(
        ctx["idata_vmu"].posterior, data["levels"], posthoc, data["density_bearings"]
    )
    pooled_files = TREATMENT_FITS["bats_vmu_h2_pooled"][1]
    source.pinned.fetch(root, pooled_files, source.pinned.FITS_REVISION, download=args.download)
    with xr.open_dataset(root / "fit_cache/bats_vmu_h2_pooled.nc") as pooled_posterior:
        data["pooled_model"] = pooled_model_predictions(pooled_posterior, data["density_bearings"])
    flights = flight_directedness(ctx, posthoc, data["levels"])
    args.output_dir.mkdir(parents=True, exist_ok=True)
    style = {"font.family": args.font_family, "font.size": 9, "pdf.fonttype": 42,
             "text.color": INK, "axes.labelcolor": INK,
             "axes.edgecolor": INK, "axes.linewidth": .65}
    with mpl.rc_context(style):
        loio_dir = args.group_loo_dir or root / "loio" / "bat_treatment"
        group_loo = group_loo_treatment_summary(loio_dir)
        fig = draw_composite(data, ctx["delta_df"], flights, plots, photo_path=args.photo,
                             group_loo=group_loo)
        save_figure(fig, args.output_dir, STEM)
        colors = dict(zip(data["levels"], PALETTE, strict=True))
        save_figure(draw_curves_supplement(flights[3], colors, plots),
                    args.output_dir, SUPPLEMENT_STEM)
    summary = {
        "inputs_sha256": {**source.INPUT_HASHES, **pooled_files},
        "data_revision": source.DATA_REVISION,
        "basemap": {
            "vector_extract": "notebooks/bat_homing/assets/basemap_osm.geojson.gz",
            "vector_extract_sha256": (source.sha256(OSM_BASEMAP_PATH)
                                      if OSM_BASEMAP_PATH.exists() else None),
            "attribution": OSM_ATTRIBUTION,
            "raster_fallback": ("live CartoDB Positron tiles via contextily when the "
                                "vector extract is absent (CARTO_API_KEY for clean tiles)"),
            "raster_tile_zoom": TILE_ZOOM,
        },
        "fonts": fonts,
        "n_bats_by_treatment": data["counts"],
        "n_model_steps": len(data["evidence"]),
        "elpd": data["scores"],
        "elpd_difference_vmu_minus_vm": {
            ("total" if row.row_type == "total" else str(int(row.treatment))): {
                "delta_elpd": float(row.delta_elpd), "se": float(row.se_delta_elpd)
            }
            for row in ctx["delta_df"].itertuples()
        },
        "loio_treatment_codings": group_loo,
        "directedness_around_onset": {
            str(name): onset_window_means(flights[3]["onset"], name)
            for name in (*data["levels"], "all", "directed", "undirected")},
        "panel_c_hdi_probability": PANEL_C_HDI_PROB,
        "goal_window_by_bat": data["goal_window_by_bat"],
        "individual_density_tags_by_treatment": {
            level: list(profiles) for level, profiles in data["individual_density_profiles"].items()
        },
        "density_at_zero_by_treatment": data["density_at_zero_by_treatment"],
        "density_at_zero_treatment_contrasts": data["full_contrasts"],
        "goal_window_half_width_degrees": data["goal_window_half_width_degrees"],
        "goal_window_rates": data["goal_window_groups"],
        "goal_window_treatment_contrasts": data["goal_window_contrasts"],
        "goal_window_pooled_contrast": data["pooled_goal_window_contrast"],
        "goal_window_pooled_model_contrasts_by_half_width_degrees": data["pooled_model"]["goal_window_contrasts"],
        "goal_window_summaries_by_half_width_degrees": data["goal_window_summaries_by_half_width_degrees"],
    }
    (args.output_dir / "bat_layout_review.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
