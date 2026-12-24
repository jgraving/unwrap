"""The notebook's panel figures, drawn with the composite's own helpers.

Each function draws one notebook figure in the format of a panel of the
published composite (:mod:`bat_homing.figures`), so the notebook view and
the paper panel share one implementation. They take the notebook's
results and return the figure; the notebook saves and shows it.
"""
from __future__ import annotations

import os
import pathlib

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from bat_homing import figures as review
from unwrap.plots import despine

#: Typography and ink of the published composite (see its main()).
REVIEW_RC = {"font.family": "Arial", "font.size": 9, "pdf.fonttype": 42,
             "text.color": review.INK, "axes.labelcolor": review.INK,
             "axes.edgecolor": review.INK, "axes.linewidth": .65}


def load_carto_key():
    """Export ``CARTO_API_KEY`` from ``~/.config/unwrap/carto_key`` if it exists.

    Live CartoDB basemaps need a CARTO key for clean tiles; anonymous
    requests get watermarked tiles. The key is never kept in the
    repository; elsewhere export ``CARTO_API_KEY`` yourself, or let the
    renderer fall back and say so.
    """
    key_file = pathlib.Path.home() / ".config" / "unwrap" / "carto_key"
    if key_file.exists():
        os.environ.setdefault("CARTO_API_KEY", key_file.read_text().strip())


def map_inputs(track_w_treat, lake_path, plots):
    """The map furniture and extent shared by the route maps.

    Returns a dict with the projected lake outline, release sites and
    roost (``map_data``), the tracks to draw, the treatment levels and
    their colours, and the axis limits and aspect ratio.
    """
    import geopandas as gpd
    from pyproj import Transformer

    metric = review.source.METRIC_EPSG
    transform = Transformer.from_crs(4326, metric, always_xy=True)
    map_data = {
        "lake": gpd.read_file(lake_path).to_crs(metric).union_all(),
        "sites": [transform.transform(lon, lat) for lat, lon in plots.TRANS_POINTS],
        "roost": transform.transform(review.source.ROOST_LON, review.source.ROOST_LAT),
    }
    levels = sorted(int(code) for code in track_w_treat["treatment"].dropna().unique())
    tracks = track_w_treat[track_w_treat["treatment"].notna()][
        ["tag", "treatment", "x_m", "y_m", "gap_before"]]
    features = np.vstack([tracks[["x_m", "y_m"]].to_numpy(), map_data["sites"],
                          map_data["roost"], np.reshape(map_data["lake"].bounds, (2, 2))])
    xlim = features[:, 0].min() - 225, features[:, 0].max() + 225
    ylim = features[:, 1].min() - 300, features[:, 1].max() + 300
    return {"map_data": map_data, "tracks": tracks, "levels": levels,
            "colors": dict(zip(levels, review.PALETTE)), "xlim": xlim, "ylim": ylim,
            "map_ratio": np.ptp(xlim) / np.ptp(ylim)}


def model_selection_figure(delta_df, colors, plots):
    """Panel b: the two likelihoods as directed and undirected components,
    and below them the vMU-minus-vM ELPD difference, total then per
    treatment (whiskers: SE)."""
    fig = plt.figure(figsize=(3.8, 3.5))
    ax_vm = fig.add_axes((.03, .55, .26, .36), projection="polar")
    ax_vmu = fig.add_axes((.35, .55, .26, .36), projection="polar")
    review.draw_likelihood_diagrams(ax_vm, ax_vmu)
    fig.text(.16, .93, "von Mises (vM)", fontsize=8, ha="center")
    fig.text(.48, .93, "von Mises–Uniform\nMixture (vMU)", fontsize=7.6, ha="center")
    fig.legend(handles=[Patch(facecolor=review.DIRECTED_FILL, label="Directed"),
                        Patch(facecolor=review.UNDIRECTED_FILL, label="Undirected")],
               loc="center right", bbox_to_anchor=(.99, .73), frameon=False,
               fontsize=7.2, handlelength=1.2, handletextpad=.45)
    delta_ax = fig.add_axes((.22, .10, .72, .30))
    review.draw_elpd_difference(plots, delta_df, delta_ax, colors)
    return fig


def predictive_density(idata_mix_full, df_track, posthoc):
    """The population-level vMU heading densities by treatment and their
    paired differences from control at the goal, and the treatment levels."""
    from bat_homing.layout_data import mixture_predictions

    levels = [int(code) for code in (df_track["treatment"].cat.categories
                                     if hasattr(df_track["treatment"], "cat")
                                     else sorted(df_track["treatment"].dropna().unique()))]
    counts = {level: int(n) for level, n in
              df_track.groupby("treatment", observed=True)["tag"].nunique().items()}
    density_data = mixture_predictions(idata_mix_full.posterior, levels, counts, posthoc)
    density_data["levels"] = levels
    return density_data, levels


def predictive_density_figure(density_data, levels, colors):
    """Panel c: one polar density per treatment (posterior mean, pointwise
    95% band, around the zero-density ring; the dashed outline repeats the
    control mean), and below them the paired
    treatment-minus-control differences in density at 0 deg."""
    radius_max = 1 + 1.08 * max(profile["hi"].max()
                                for profile in density_data["density_profiles"].values())
    fig = plt.figure(figsize=(7.4, 3.7))
    gs = GridSpec(2, 4, height_ratios=(1.55, 1.0), hspace=.42, wspace=.08,
                  left=.04, right=.98, top=.90, bottom=.11)
    for i, level in enumerate(levels):
        polar = fig.add_subplot(gs[0, i], projection="polar")
        review.draw_polar_density(polar, density_data["density_bearings"],
                                  density_data["density_profiles"][level],
                                  colors[level], radius_max,
                                  density_data["goal_window_half_width_degrees"],
                                  control=(density_data["density_profiles"][levels[0]]["mean"],
                                           colors[levels[0]]) if i else None)
        polar.set_title(review.LABELS[i], color=colors[level], fontsize=8.7, pad=10)
    contrast = fig.add_subplot(gs[1, :])
    contrast.axhline(0, color="#888888", lw=.65, ls=(0, (2, 2)), zorder=0)
    contrast.plot(0, 0, "o", color=colors[levels[0]], ms=4.1, zorder=3)
    for index, level in enumerate(levels[1:], start=1):
        mean, lo, hi = density_data["full_contrasts"][level]
        contrast.errorbar(index, mean, yerr=[[mean - lo], [hi - mean]], color=colors[level],
                          fmt="o", ms=4.1, elinewidth=1, capsize=2.2, capthick=1)
    contrast.set(xlim=(-.5, len(levels) - .5), xticks=range(len(levels)),
                 xticklabels=review.LABELS)
    contrast.tick_params(length=3, width=.65, pad=3)
    contrast.tick_params(axis="x", length=0, pad=5)
    despine(contrast)
    for tick, level in zip(contrast.get_xticklabels(), levels, strict=True):
        tick.set_color(colors[level])
    contrast.set_ylabel("Density difference\nvs. control (rad$^{-1}$)", fontsize=8)
    return fig


def population_summary_figure(res_full, dens_xlim, colors, plots):
    """The population-level vMU summaries by treatment (dot: posterior
    mean, whisker: 95% HDI): mixture weight, concentration, density at the
    goal, the goalward probabilities within ±30 and ±90 deg, and alignment."""
    specs = [
        ("p_mean", "p_lo", "p_hi", "Mixture weight", (0, 1), 0.5),
        ("kappa_mean", "kappa_lo", "kappa_hi", "Concentration (κ)", None, None),
        ("dens0_dir_mean", "dens0_dir_lo", "dens0_dir_hi",
         "Predictive density (directed component)", dens_xlim, 1.0 / (2.0 * np.pi)),
        ("goal30_mean", "goal30_lo", "goal30_hi", "Goalward probability (±30°)", (0, 1), 30 / 180),
        ("goal90_mean", "goal90_lo", "goal90_hi", "Goalward probability (±90°)", (0, 1), 90 / 180),
        ("align0_mean", "align0_lo", "align0_hi", "Alignment", (0, 1), None),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 3.8))
    axes = axes.ravel()
    for i, (value_col, lo_col, hi_col, xlabel, x_limit, vline_x) in enumerate(specs):
        plots.plot_mean_hdi_horizontal_on_ax(
            axes[i], res_full, value_col=value_col, lo_col=lo_col, hi_col=hi_col,
            xlabel=xlabel, xlim=x_limit, vline_x=vline_x, show_y=(i % 3 == 0))
        if i % 3 == 0:
            axes[i].set_yticklabels(res_full["label"].tolist(), fontsize=8)
            for tick, level in zip(axes[i].get_yticklabels(), res_full["treatment"], strict=True):
                tick.set_color(colors[int(level)])
    fig.tight_layout(pad=.6)
    return fig


def directedness_figure(flights, heading_evidence, density_data, maps, plots):
    """Panel d: route maps coloured by posterior directedness, the
    treatment-mean curves, the per-bat heatmaps by path distance remaining
    with the onset markers, the heading-evidence ring and the colour key.

    ``flights`` is :func:`bat_homing.figures.flight_directedness`'s result
    and ``maps`` is :func:`map_inputs`'s.
    """
    route_scores, heatmaps, onsets, population = flights
    levels, colors = maps["levels"], maps["colors"]
    map_data, tracks, xlim, ylim = maps["map_data"], maps["tracks"], maps["xlim"], maps["ylim"]

    row_height = 4
    counts = {level: heatmaps[level].shape[0] for level in levels}
    step_km = review.source.STEP_LENGTH_M / 1000
    distance_limits = ((review.source.LAST_N_STEPS + .5) * step_km, -.5 * step_km)
    upper_rows = max(counts[level] for level in levels[:2])
    lower_rows = max(counts[level] for level in levels[2:])

    # panel-d geometry in points, normalised onto the figure (the
    # composite's panel-d footprint, left margin dropped)
    pw = 547.0
    ph = 138 + upper_rows * row_height + 40 + lower_rows * row_height + 22
    fig = plt.figure(figsize=(pw / 72, ph / 72))

    def page_ax(x, y, w, h, **kwargs):
        return fig.add_axes((x / pw, 1 - (y + h) / ph, w / pw, h / ph), **kwargs)

    def page_text(x, y, text, **kwargs):
        return fig.text(x / pw, 1 - y / ph, text, va="center", **kwargs)

    map_h = 160
    map_w = map_h * maps["map_ratio"]
    map_lefts = (0, map_w + 14)
    grid_top = 27
    map_tops = (grid_top, grid_top + map_h + 16)
    heatmap_top = grid_top + 111
    heatmap_tops = (heatmap_top, heatmap_top + upper_rows * row_height + 40)
    tile_x, tile_w, tile_gap = 169, 159, 11
    tile_lefts = (tile_x, tile_x + tile_w + tile_gap)
    right_width = 2 * tile_w + tile_gap

    review.draw_population_directedness(
        plots, page_ax(203, grid_top, tile_x + right_width - 203, 69),
        population, colors, distance_limits)

    for i, (level, label) in enumerate(zip(levels, review.LABELS, strict=True)):
        row, col = divmod(i, 2)
        map_top, left = map_tops[row], map_lefts[col]
        color = colors[level]
        page_text(left + map_w / 2, map_top - 8, label, ha="center", color=color,
                  fontsize=9.1, weight="bold")
        review.draw_trajectory_map(
            page_ax(left, map_top, map_w, map_h), map_data,
            tracks.loc[tracks["treatment"].eq(level)], color, xlim, ylim,
            scores=route_scores, show_scale=level == levels[-1], zoom=16)

        tile_top = heatmap_tops[row]
        page_text(tile_lefts[col] + tile_w / 2, tile_top - 8, label, ha="center",
                  color=color, fontsize=9.3, weight="bold")
        tile = page_ax(tile_lefts[col], tile_top, tile_w, counts[level] * row_height)
        review.draw_flight_heatmap(tile, heatmaps[level])
        review.draw_onsets(tile, onsets[level])
        tile.set(xlim=distance_limits, ylim=(counts[level], 0), yticks=[],
                 xticks=(6, 3, 0))
        tile.spines[["left", "top", "right"]].set_visible(False)
        tile.spines["bottom"].set_visible(True)
        if row == 1:
            tile.spines["bottom"].set_position(
                ("outward", (lower_rows - counts[level]) * row_height))
        tile.tick_params(axis="x", labelsize=8, width=.6, length=2, pad=2,
                         bottom=True, labelbottom=True)

    evidence_polar = page_ax(tile_lefts[0] + 10, heatmap_top + 60, 45, 45,
                             projection="polar")
    review.draw_heading_evidence(evidence_polar, density_data["density_bearings"],
                                 heading_evidence)
    key_center, key_w = tile_lefts[1] + tile_w / 2, 110
    key_top = heatmap_top + counts[levels[1]] * row_height + 26
    review.draw_flight_colorbar(fig, page_ax(key_center - key_w / 2, key_top, key_w, 5.5))

    onset_key = [Line2D([], [], color=review.ONSET_INK, linewidth=1.1,
                        linestyle="-" if fill == review.ONSET_INK else "none",
                        marker="o", markersize=size + .8, markerfacecolor=fill,
                        markeredgecolor=edge, markeredgewidth=.5, label=label)
                 for fill, edge, size, label in review.ONSET_MARKERS.values()]
    fig.legend(handles=onset_key, frameon=False, loc="upper center",
               bbox_to_anchor=(key_center / pw, 1 - (key_top + 32) / ph),
               fontsize=7.6, handletextpad=.5, handlelength=1.65, borderaxespad=0)

    heatmap_bottom = heatmap_tops[1] + lower_rows * row_height
    page_text(tile_x + right_width / 2, heatmap_bottom + 18,
              "Path distance remaining (km)", ha="center", fontsize=8.7)
    return fig


def layout_summary(layout, delta_df):
    """The composite's numerical summary, in the structure of the committed
    provenance file ``assets/goldshtein-bats-layout-review/bat_layout_review.json``
    (without its ``fonts`` field)."""
    return {
        "inputs_sha256": review.source.INPUT_HASHES,
        "data_revision": review.source.DATA_REVISION,
        "n_bats_by_treatment": layout["counts"],
        "n_model_steps": len(layout["evidence"]),
        "elpd": layout["scores"],
        "elpd_difference_vmu_minus_vm": {
            ("total" if row.row_type == "total" else str(int(row.treatment))): {
                "delta_elpd": float(row.delta_elpd), "se": float(row.se_delta_elpd)
            }
            for row in delta_df.itertuples()
        },
        "density_at_zero_by_treatment": layout["density_at_zero_by_treatment"],
        "density_at_zero_treatment_contrasts": layout["full_contrasts"],
        "goal_window_half_width_degrees": layout["goal_window_half_width_degrees"],
        "goal_window_rates": layout["goal_window_groups"],
        "goal_window_treatment_contrasts": layout["goal_window_contrasts"],
        "goal_window_pooled_contrast": layout["pooled_goal_window_contrast"],
    }
