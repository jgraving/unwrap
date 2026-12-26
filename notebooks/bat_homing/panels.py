"""The bat homing notebook's versions of the panels of the published figure.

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
from matplotlib.patches import Patch

from bat_homing import figures as review
from unwrap.plots import despine, plot_interval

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
    return review.map_frame(map_data, tracks, levels)


def model_selection_figure(delta_df, colors, plots):
    """Panel b: the two likelihoods as von Mises and uniform components,
    and below them the vMU-minus-vM ELPD difference, total then per
    treatment (whiskers: SE)."""
    fig = plt.figure(figsize=(3.8, 3.5))
    ax_vm = fig.add_axes((.03, .55, .26, .36), projection="polar")
    ax_vmu = fig.add_axes((.35, .55, .26, .36), projection="polar")
    review.draw_likelihood_diagrams(ax_vm, ax_vmu)
    fig.text(.16, .93, "von Mises (vM)", fontsize=8, ha="center")
    fig.text(.48, .93, "von Mises–Uniform\nMixture (vMU)", fontsize=7.6, ha="center")
    fig.legend(handles=[Patch(facecolor=review.DIRECTED_FILL, label="von Mises\n(directed)"),
                        Patch(facecolor=review.UNDIRECTED_FILL, label="Uniform\n(undirected)")],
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
    90% HDI, around the zero-density ring; the dashed outline repeats the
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
        plot_interval(contrast, index, mean, lo, hi, vertical=True, color=colors[level],
                      ms=4.1, capsize=2.2)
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
    mean, whisker: HDI): mixture weight, concentration, density at the
    goal, the goalward probabilities within ±30 and ±90 deg, and the mean cosine to the goal."""
    specs = [
        ("p_mean", "p_lo", "p_hi", "Mixture weight, p(directed)", (0, 1), 0.5),
        ("kappa_mean", "kappa_lo", "kappa_hi", "Concentration (κ)", None, None),
        ("dens0_dir_mean", "dens0_dir_lo", "dens0_dir_hi",
         "Density at the goal (von Mises)", dens_xlim, 1.0 / (2.0 * np.pi)),
        ("goal30_mean", "goal30_lo", "goal30_hi", "Goalward probability (±30°)", (0, 1), 30 / 180),
        ("goal90_mean", "goal90_lo", "goal90_hi", "Goalward probability (±90°)", (0, 1), 90 / 180),
        ("align0_mean", "align0_lo", "align0_hi", "Mean cosine to the goal", (0, 1), None),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 3.8))
    axes = axes.ravel()
    for i, (value_col, lo_col, hi_col, xlabel, x_limit, vline_x) in enumerate(specs):
        plots.plot_mean_hdi_horizontal_on_ax(
            axes[i], res_full, value_col=value_col, lo_col=lo_col, hi_col=hi_col,
            xlabel=xlabel, xlim=x_limit, vline_x=vline_x, show_y=(i % 3 == 0))
        if x_limit == (0, 1):
            axes[i].set_xticks([0, 0.5, 1])
        if i % 3 == 0:
            axes[i].set_yticklabels(res_full["label"].tolist(), fontsize=8)
            for tick, level in zip(axes[i].get_yticklabels(), res_full["treatment"], strict=True):
                tick.set_color(colors[int(level)])
    fig.tight_layout(pad=.6)
    return fig


def directedness_figure(flights, heading_evidence, density_data, maps, plots):
    """Panel d on its own, larger (:func:`bat_homing.figures.draw_directedness_panel`).

    ``flights`` is :func:`bat_homing.figures.flight_directedness`'s result
    and ``maps`` is :func:`map_inputs`'s.
    """
    n_individuals = [len(flights[1][level]) for level in maps["levels"]]
    page = review.Page(547.0, 138 + 4 * max(n_individuals[:2]) + 40 + 4 * max(n_individuals[2:]) + 22)
    review.draw_directedness_panel(
        page, plots, flights, heading_evidence, density_data["density_bearings"], maps,
        left=0, top=27, map_height=160, curve_height=69, row_gap=40, label_weight="bold")
    return page.fig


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
