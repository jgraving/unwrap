"""The population density figures and the posterior predictive check figures."""
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np

from unwrap.circular import vonmises_logpdf
from unwrap import plots as _plots
from unwrap.bessel import bessel_ratio

from . import posthoc
from .plot_common import (
    BIMODAL, UNIMODAL, MODEL_RED, DEGREE_TICKS, _save, _density_legend_handler,
)


# ---------------------------------------------------------------------------
# Population-level directional validation figures (cartesian + polar).
#
# Both plot the same three estimates of the *population* directional density
# (posterior predictive model, histogram with bootstrap CI, Von-Mises KDE)
# computed in ``posthoc.population_validation_stats``: the cartesian
# two-panel figure and the polar figure differ only in projection.
# ---------------------------------------------------------------------------
def plot_directional_validation_cartesian(trace_bimodal, df, *, save=True,
                                          save_path="figures/locust/population_directional_validation_cartesian.pdf"):
    """Two stacked panels: (top) model density band + histogram bootstrap
    error bars; (bottom) adds the Von-Mises KDE. X-axis in radians with
    pi-fraction ticks."""
    stats = posthoc.population_validation_stats(trace_bimodal, df)
    angles = stats["angles"]
    density_median, density_lower, density_upper = (
        stats["density_median"], stats["density_lower"], stats["density_upper"])
    kde_angles, kde_median = stats["kde_angles"], stats["kde_median"]
    kde_lower_bounds, kde_upper_bounds = (
        stats["kde_lower_bounds"], stats["kde_upper_bounds"])
    hist_bin_centers, hist_median = stats["hist_bin_centers"], stats["hist_median"]
    hist_errors = stats["hist_errors"]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(1.1 * 2, 1.1 * 2),
                                   sharex=True,
                                   dpi=_plots.DEFAULT_DISPLAY_DPI)

    for ax in (ax1, ax2):
        line_plot, = ax.plot(angles, density_median, MODEL_RED,
                             label="Posterior Density")
        ax.fill_between(angles, density_lower, density_upper, color=MODEL_RED,
                        alpha=0.25)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    line_plot_kde, = ax2.plot(kde_angles, kde_median, "black", linestyle="--",
                              label="Median KDE")
    ax2.fill_between(kde_angles, kde_lower_bounds, kde_upper_bounds,
                     color="black", alpha=0.25)

    errorbar_plot = ax1.errorbar(
        hist_bin_centers, hist_median, yerr=hist_errors, fmt="o", ecolor="black",
        markeredgecolor="black", markerfacecolor="black", linewidth=1, capsize=2,
        markersize=2, label="Bootstrap Density\n(Median ± 90% C.I.)")

    ax2.set_xlabel("Heading")
    ax2.set_xticks([-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi], DEGREE_TICKS)
    plt.xlim(-np.pi, np.pi)
    fig.text(-0.1, 0.5, "Density (rad$^{-1}$)", va="center", rotation="vertical")

    plt.legend(
        [line_plot, errorbar_plot, line_plot_kde],
        ["Model", "Histogram", "Kernel"],
        handler_map={line_plot_kde: _density_legend_handler("black", "--"),
                     line_plot: _density_legend_handler(MODEL_RED)},
        bbox_to_anchor=(1, 1), frameon=False, loc="center left",
    )

    _save(fig, save, save_path)


def plot_directional_validation_polar(trace_bimodal, df, *, save=True,
                                      save_path="figures/locust/population_directional_validation.pdf"):
    """Polar view of the population directional density: model band, KDE
    band and histogram bootstrap dots stacked on a radius offset, with an
    outer reference circle and a custom patch+line legend for the two
    density bands."""
    stats = posthoc.population_validation_stats(trace_bimodal, df)
    angles = stats["angles"]
    density_median, density_lower, density_upper = (
        stats["density_median"], stats["density_lower"], stats["density_upper"])
    kde_angles, kde_median = stats["kde_angles"], stats["kde_median"]
    kde_lower_bounds, kde_upper_bounds = (
        stats["kde_lower_bounds"], stats["kde_upper_bounds"])
    hist_bin_centers, hist_median = (stats["hist_bin_centers"], stats["hist_median"])
    hist_lower_bounds, hist_upper_bounds = (
        stats["hist_lower_bounds"], stats["hist_upper_bounds"])

    edge_radius = 0.5

    fig, ax = plt.subplots(subplot_kw={"projection": "polar"},
                           figsize=(3, 3), dpi=_plots.DEFAULT_DISPLAY_DPI)

    line_plot, = ax.plot(angles, edge_radius + density_median, color=MODEL_RED,
                         linewidth=1.5, label="Model")
    ax.fill_between(angles, edge_radius + density_lower,
                    edge_radius + density_upper,
                    color=MODEL_RED, alpha=0.25, edgecolor="none")

    line_plot_kde, = ax.plot(kde_angles, edge_radius + kde_median, color="black",
                             linestyle="--", linewidth=1.5, label="Kernel")
    ax.fill_between(kde_angles, edge_radius + kde_lower_bounds,
                    edge_radius + kde_upper_bounds, color="black", alpha=0.25,
                    edgecolor="none")

    errorbar_plot = ax.errorbar(
        hist_bin_centers, edge_radius + hist_median,
        yerr=[(hist_median + edge_radius) - (hist_lower_bounds + edge_radius),
              (hist_upper_bounds + edge_radius) - (hist_median + edge_radius)],
        fmt="o", ecolor="black", markeredgecolor="black", markerfacecolor="black",
        linewidth=1, capsize=2, markersize=2, label="Histogram")

    outer_circle = Circle((0, 0), edge_radius, transform=ax.transData._b,
                          color="black", fill=False, linewidth=0.5)
    ax.add_artist(outer_circle)

    ax.spines["polar"].set_visible(False)
    ax.set_ylim(0, edge_radius + np.max(density_upper) * 1.2)
    ax.set_xlim(-np.pi, np.pi)
    ax.set_yticks([edge_radius, edge_radius + 0.5])
    ax.set_yticklabels(["", ""])
    ax.set_xticks([-np.pi / 2, 0, np.pi / 2, np.pi])
    ax.set_xticklabels(["−90°", "0°", " 90°", "±180°     "])
    ax.tick_params(axis="x", pad=-4)

    ax.legend(
        [line_plot, errorbar_plot, line_plot_kde],
        ["Model", "Histogram", "Kernel"],
        handler_map={
            line_plot: _density_legend_handler(MODEL_RED, "-", 0.25, 1.5),
            line_plot_kde: _density_legend_handler("black", "--", 0.25, 1.5),
        },
        bbox_to_anchor=(1, 1), loc="center left", frameon=False,
    )

    plt.tight_layout()
    _save(fig, save, save_path)


# ---------------------------------------------------------------------------
# 52-panel individual-level PPC polar grid.
#
# Draws, per individual, the model posterior 90% density band + mean (red),
# the bootstrap Von-Mises KDE band + median (gray), observed directions as
# outward ticks, "residual" inward ticks (inverse mean predictive density)
# and the two mixture-component mean vectors as red arrows, on a polar
# projection with density=0 / density=1 reference circles. The array
# computations stay in posthoc.individual_ppc_stats.
# ---------------------------------------------------------------------------
def plot_individual_ppc_grid(trace_bimodal, df, *, save=True,
                             save_path="figures/locust/locust_directional_individual_ppc.pdf"):
    stats = posthoc.individual_ppc_stats(trace_bimodal, df)

    num_individuals = stats["n_individuals"]
    per_ind_data = stats["per_ind_data"]
    angles = stats["angles"]
    pdf_lower, pdf_upper, pdf_mean_vals = (
        stats["pdf_lower"], stats["pdf_upper"], stats["pdf_mean_vals"])
    kde_med, kde_lo, kde_hi = stats["kde_med"], stats["kde_lo"], stats["kde_hi"]
    mu_mean, kappa_mean, weights_mean = (
        stats["mu_mean"], stats["kappa_mean"], stats["weights_mean"])
    max_pdf_global = stats["max_pdf_global"]

    ncols = 7
    nrows = int(np.ceil(num_individuals / ncols))
    edge_radius = 1.0

    ref_line_color = "gray"
    kde_band_color = "0.5"
    kde_line_color = "0.1"
    model_band_color = "tab:red"
    model_line_color = "tab:red"
    data_tick_color = "black"
    residual_color = "tab:cyan"

    EPS_local = 1e-12

    fig, axs = plt.subplots(
        nrows=nrows, ncols=ncols,
        subplot_kw={"projection": "polar"},
        figsize=(2.0 * ncols, 2.0 * nrows), dpi=_plots.DEFAULT_DISPLAY_DPI,
    )
    axs = np.array(axs).reshape(-1)

    rmax = edge_radius + max_pdf_global * 1.15

    for idx in range(num_individuals):
        ax = axs[idx]

        for a in (0, np.pi, np.pi / 2, -np.pi / 2):
            ax.plot([a, a], [0, rmax], color=ref_line_color,
                    linestyle="--", linewidth=0.8, alpha=0.8)

        individual_data = per_ind_data[idx]

        if np.isfinite(kde_med[idx]).any():
            ax.fill_between(angles, edge_radius + kde_lo[idx],
                            edge_radius + kde_hi[idx], color=kde_band_color,
                            alpha=0.25, linewidth=0, zorder=1)
            ax.plot(angles, edge_radius + kde_med[idx], color=kde_line_color,
                    linestyle="--", linewidth=1.2,
                    label="Kernel (bootstrap 90%)" if idx == 0 else None, zorder=2)

        bottom = pdf_lower[idx]
        top = pdf_upper[idx]
        mean_pdf = pdf_mean_vals[idx]
        ax.fill_between(angles, edge_radius + bottom, edge_radius + top,
                        color=model_band_color, alpha=0.35, linewidth=0, zorder=3)
        ax.plot(angles, edge_radius + mean_pdf, color=model_line_color,
                linewidth=1.6, label="Model (posterior 90%)" if idx == 0 else None,
                zorder=4)

        line_length = 0.10
        for ang in individual_data:
            ax.plot([ang, ang], [edge_radius, edge_radius + line_length],
                    color=data_tick_color, alpha=0.9, linewidth=1.0, zorder=5)

        if individual_data.size > 0:
            mu_ind = mu_mean[idx]
            kappa_ind = kappa_mean[idx]
            weights_ind = np.clip(weights_mean[idx], EPS_local, 1.0)
            weights_ind = weights_ind / weights_ind.sum()

            log_c1_mean = np.log(weights_ind[0]) + vonmises_logpdf(angles, mu_ind[0], kappa_ind[0])
            log_c2_mean = np.log(weights_ind[1]) + vonmises_logpdf(angles, mu_ind[1], kappa_ind[1])
            log_pdf_mean_grid = np.logaddexp(log_c1_mean, log_c2_mean)
            inv_pdf_grid = np.exp(-log_pdf_mean_grid)
            norm = (np.trapezoid if hasattr(np, "trapezoid") else np.trapz)(inv_pdf_grid, angles)

            for ang in individual_data:
                log_pdf_c1 = np.log(weights_ind[0]) + vonmises_logpdf(ang, mu_ind[0], kappa_ind[0])
                log_pdf_c2 = np.log(weights_ind[1]) + vonmises_logpdf(ang, mu_ind[1], kappa_ind[1])
                log_pdf_val = np.logaddexp(log_pdf_c1, log_pdf_c2)
                inv_val = np.exp(-log_pdf_val)
                residual = -(inv_val / (norm + EPS_local))
                ax.plot([ang, ang], [edge_radius, edge_radius + residual],
                        color=residual_color, alpha=0.9, linewidth=1.0, zorder=6)

        mu_ind = mu_mean[idx]
        kappa_ind = kappa_mean[idx]
        weights_ind = np.clip(weights_mean[idx], EPS_local, 1.0)
        weights_ind = weights_ind / weights_ind.sum()
        # Each arrow's length is the component's weight times its mean
        # resultant length A(kappa) = I1/I0 (the unscaled Bessel ratio).
        R1 = bessel_ratio(float(kappa_ind[0]))
        R2 = bessel_ratio(float(kappa_ind[1]))
        arrow_length_1 = edge_radius * float(R1) * float(weights_ind[0])
        arrow_length_2 = edge_radius * float(R2) * float(weights_ind[1])

        ax.annotate("", xy=(mu_ind[0], arrow_length_1), xytext=(0, 0),
                    arrowprops=dict(facecolor=model_line_color, edgecolor=model_line_color,
                                    arrowstyle="->", lw=1.2, shrinkA=0, shrinkB=0),
                    zorder=7)
        ax.annotate("", xy=(mu_ind[1], arrow_length_2), xytext=(0, 0),
                    arrowprops=dict(facecolor=model_line_color, edgecolor=model_line_color,
                                    arrowstyle="->", lw=1.2, shrinkA=0, shrinkB=0),
                    zorder=7)

        ax.add_artist(Circle((0, 0), edge_radius, transform=ax.transData._b,
                             color="black", fill=False, linewidth=0.5, zorder=10))
        ax.add_artist(Circle((0, 0), edge_radius + 1.0, transform=ax.transData._b,
                             color="black", fill=False, linewidth=0.5, zorder=10))

        ax.set_ylim(0, rmax)
        ax.set_title(f"Individual {idx + 1}", fontsize=8)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.spines["polar"].set_visible(False)

    for ax in axs[num_individuals:]:
        ax.set_visible(False)

    handles, labels = axs[0].get_legend_handles_labels()
    if len(handles) > 0:
        fig.legend(handles, labels, loc="upper right", bbox_to_anchor=(1.02, 1.02), frameon=True)

    plt.tight_layout()
    _save(fig, save, save_path)


# ---------------------------------------------------------------------------
# Replicated-heading checks under both models (the Python twin of the R
# notebook's replicated-PPC section): population check in cartesian form
# and a 52-disk polar grid, both overlaying the observed bootstrap
# estimates in black.
# ---------------------------------------------------------------------------
def plot_predictive_both_models_population(trace_bimodal, trace_unimodal, df,
                                           *, save=True,
                                           save_path="figures/locust/population_predictive_both_models.pdf"):
    """Cartesian 2x2 population check. Rows: the estimate (top: 16-bin
    bootstrap histogram, bottom: von Mises KDE); columns: the model.
    Each cell shows the model's replicated predictive density (median +
    90% HDI band across the shared draws) in the model colour. The
    black observed-bootstrap overlay is split by row, as in the R twin:
    the histogram row carries the histogram error bars and the KDE row
    carries the dashed KDE line with a light band."""
    stats = posthoc.both_models_ppc_stats(trace_bimodal, trace_unimodal, df)
    angles = stats["population_angles"]
    bin_centers = stats["bin_centers"]
    hist_stats = posthoc.bootstrap_histogram_stats(df)
    kde_stats = posthoc.bootstrap_von_mises_kde_stats(df)

    fig, axes = plt.subplots(2, 2, figsize=(2.2 * 2, 1.7 * 2),
                             dpi=_plots.DEFAULT_DISPLAY_DPI)
    for row, (x, mkey) in enumerate(((bin_centers, "hist"), (angles, "kde"))):
        for col, (model, color) in enumerate(
                (("Bimodal", BIMODAL), ("Unimodal", UNIMODAL))):
            ax = axes[row, col]
            s = stats[model]
            ax.plot(x, s[f"{mkey}_median"], color, linewidth=1.2, zorder=3)
            ax.fill_between(x, s[f"{mkey}_lower"], s[f"{mkey}_upper"],
                            color=color, alpha=0.2, zorder=2)
            # Black observed-bootstrap overlay, split by row as in the R
            # twin: histogram error bars on the histogram row, the dashed
            # KDE line + light band on the KDE row.
            if mkey == "hist":
                ax.errorbar(
                    hist_stats["hist_bin_centers"], hist_stats["hist_median"],
                    yerr=hist_stats["hist_errors"], fmt="o", ecolor="black",
                    markeredgecolor="black", markerfacecolor="black",
                    linewidth=1, capsize=2, markersize=2, zorder=4)
            elif mkey == "kde":
                ax.plot(kde_stats["kde_angles"], kde_stats["kde_median"],
                        "black", linestyle="--", linewidth=1.2, zorder=4)
                ax.fill_between(kde_stats["kde_angles"],
                                kde_stats["kde_lower_bounds"],
                                kde_stats["kde_upper_bounds"],
                                color="black", alpha=0.12, zorder=1)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.set_xticks([-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi], DEGREE_TICKS)
            if row == 1:
                ax.set_xlabel("Heading")

    # Column headers (the models) and row labels (the estimates).
    axes[0, 0].set_title("Bimodal", fontsize=8)
    axes[0, 1].set_title("Unimodal", fontsize=8)
    fig.text(0.015, 0.72, "Histogram", rotation="vertical", va="center",
             ha="center", fontsize=7)
    fig.text(0.015, 0.28, "Von Mises KDE", rotation="vertical", va="center",
             ha="center", fontsize=7)
    fig.text(-0.06, 0.5, "Density (rad$^{-1}$)", rotation="vertical", va="center",
             fontsize=7)
    fig.text(0.5, 0.01,
             "Black: observed bootstrap. Color: posterior predictive "
             "replicates.", ha="center", fontsize=6)
    # No legend: the R twin carries none either (the black overlays are
    # named in the caption).
    plt.tight_layout(rect=(0.03, 0.03, 1.0, 0.97))
    _save(fig, save, save_path)


def plot_predictive_models_polar(trace_bimodal, trace_unimodal, df, *,
                                 save=True,
                                 save_path="figures/locust/population_predictive_models_polar_pair.pdf"):
    """Population predictive check as a pair of polar plots, one per model:
    each polar carries one model's replicated population heading density
    (median + 90% HDI band across the shared replicates, in the model
    colour) against the observed bootstrap von Mises KDE, on the radius
    convention of ``plot_directional_validation_polar`` - density zero sits
    on the reference circle at ``r = 0.5``.

    One model per polar because on a shared axis the two bands lie so close
    together that the only reading is which is nearer the data; split, each
    polar answers "does this model reproduce the shape of the data".  The
    observed KDE is drawn *solid* rather than the dashed line of the other
    house polars: on the publication page (panel c of
    ``locust_circ_stats_figure``) dashed is the uniform reference, and the
    figure and the notebook should read the same.  The histogram estimate of
    ``plot_predictive_both_models_population`` is left out, as before."""
    stats = posthoc.both_models_ppc_stats(trace_bimodal, trace_unimodal, df)
    obs = posthoc.bootstrap_von_mises_kde_stats(df)
    angles = stats["population_angles"]

    edge_radius = 0.5
    ymax = max(np.nanmax(stats["Bimodal"]["kde_upper"]),
               np.nanmax(stats["Unimodal"]["kde_upper"]),
               np.nanmax(obs["kde_upper_bounds"]))

    fig, axes = plt.subplots(1, 2, subplot_kw={"projection": "polar"},
                             figsize=(3, 3), dpi=_plots.DEFAULT_DISPLAY_DPI)

    for ax, (model, color) in zip(axes, (("Bimodal", BIMODAL),
                                         ("Unimodal", UNIMODAL))):
        s = stats[model]
        # the data first, the model over it - the model's reproduction of the
        # data's shape is the subject, the data the standard (as in panel c)
        ax.plot(obs["kde_angles"], edge_radius + obs["kde_median"],
                color="black", linewidth=1.5, zorder=2)
        ax.fill_between(obs["kde_angles"], edge_radius + obs["kde_lower_bounds"],
                        edge_radius + obs["kde_upper_bounds"], color="black",
                        alpha=0.12, edgecolor="none", zorder=1)
        ax.plot(angles, edge_radius + s["kde_median"], color=color,
                linewidth=1.5, zorder=4)
        ax.fill_between(angles, edge_radius + s["kde_lower"],
                        edge_radius + s["kde_upper"], color=color, alpha=0.2,
                        edgecolor="none", zorder=3)

        ax.add_artist(Circle((0, 0), edge_radius, transform=ax.transData._b,
                             color="black", fill=False, linewidth=0.5))
        ax.spines["polar"].set_visible(False)
        ax.set_ylim(0, edge_radius + ymax * 1.2)
        ax.set_xlim(-np.pi, np.pi)
        ax.set_yticks([edge_radius, edge_radius + 0.5])
        ax.set_yticklabels(["", ""])
        ax.set_xticks([-np.pi / 2, 0, np.pi / 2, np.pi])
        ax.set_xticklabels(["−90°", "0°", " 90°", "±180°     "])
        ax.tick_params(axis="x", pad=-4)

        # the model name sits where the density is zero, i.e. the middle;
        # r = 0 is below the axis limit, hence clip_on=False
        ax.text(0.0, 0.0, model, color=color, fontsize=8, ha="center",
                va="center", zorder=7, clip_on=False,
                bbox=dict(facecolor="white", edgecolor="none", pad=1.0))

    fig.text(0.5, 0.01,
             "Black: observed bootstrap (solid). Color: one model's "
             "replicates, median + 90% HDI band.", ha="center", fontsize=6)
    plt.tight_layout(rect=(0, 0.03, 1, 1))
    _save(fig, save, save_path)


def plot_predictive_both_models_individual(trace_bimodal, trace_unimodal, df,
                                           *, save=True,
                                           save_path="figures/locust/individual_predictive_both_models.pdf"):
    """52-disk polar grid, one disk per animal: both models' replicated
    densities (median + 90% HDI band) on the shared radius convention -
    density zero sits on the ring at r = 1 and the shared peak (largest
    model median over all animals and both models) on the ring at
    r = 2, so the two models' peaks are directly comparable; the
    observed bootstrap von Mises KDE rides the same radius as a dashed
    black line. Mathematical orientation (0 at 3 o'clock,
    counter-clockwise), no tick labels; rings and a 0-degree spoke are
    drawn explicitly."""
    stats = posthoc.both_models_ppc_stats(trace_bimodal, trace_unimodal, df)
    obs = posthoc.individual_ppc_stats(trace_bimodal, df)
    angles = stats["individual_angles"]
    n_ind = stats["n_individuals"]

    peak_max = max(stats["Bimodal"]["median"].max(),
                   stats["Unimodal"]["median"].max())

    def r_of(d):
        return 1.0 + d / peak_max

    rmax = max(2.0, 1.0 + 1.15 * max(
        stats["Bimodal"]["upper"].max(), stats["Unimodal"]["upper"].max(),
        np.nanmax(obs["kde_med"])) / peak_max)

    ncols = 7
    nrows = int(np.ceil(n_ind / ncols))
    fig, axs = plt.subplots(
        nrows=nrows, ncols=ncols,
        subplot_kw={"projection": "polar"},
        figsize=(2.0 * ncols, 2.0 * nrows), dpi=_plots.DEFAULT_DISPLAY_DPI,
    )
    axs = np.array(axs).reshape(-1)

    for idx in range(n_ind):
        ax = axs[idx]
        s_b, s_u = stats["Bimodal"], stats["Unimodal"]
        ax.fill_between(angles, r_of(s_b["lower"][idx]), r_of(s_b["upper"][idx]),
                        color=BIMODAL, alpha=0.14, linewidth=0, zorder=1)
        ax.plot(angles, r_of(s_b["median"][idx]), color=BIMODAL,
                linewidth=1.0, label="Bimodal" if idx == 0 else None,
                zorder=3)
        ax.fill_between(angles, r_of(s_u["lower"][idx]), r_of(s_u["upper"][idx]),
                        color=UNIMODAL, alpha=0.14, linewidth=0, zorder=1)
        ax.plot(angles, r_of(s_u["median"][idx]), color=UNIMODAL,
                linewidth=1.0, label="Unimodal" if idx == 0 else None,
                zorder=3)
        if np.isfinite(obs["kde_med"][idx]).any():
            ax.plot(angles, r_of(obs["kde_med"][idx]), color="black",
                    linestyle="--", linewidth=1.0,
                    label="Observed bootstrap KDE" if idx == 0 else None,
                    zorder=2)
        ax.add_artist(Circle((0, 0), 1.0, transform=ax.transData._b,
                             color="0.4", fill=False, linewidth=0.5,
                             zorder=10))
        ax.add_artist(Circle((0, 0), 2.0, transform=ax.transData._b,
                             color="0.4", fill=False, linewidth=0.5,
                             zorder=10))
        ax.plot([0, 0], [1.0, rmax], color="0.2", linewidth=0.6, zorder=0)
        ax.set_ylim(0, rmax)
        ax.set_title(f"Individual {idx + 1}", fontsize=8)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.spines["polar"].set_visible(False)

    for ax in axs[n_ind:]:
        ax.set_visible(False)

    handles, labels = axs[0].get_legend_handles_labels()
    if len(handles) > 0:
        # Bottom legend like the R twin (Bimodal/Unimodal); the dashed
        # observed overlay is named in the caption instead.
        fig.legend(handles[:2], labels[:2], loc="lower center", ncol=2,
                   frameon=False, bbox_to_anchor=(0.5, 0.012), fontsize=8)
        fig.text(0.99, 0.002, "Dashed: observed bootstrap KDE.",
                 ha="right", fontsize=6)
    plt.tight_layout(rect=(0.0, 0.045, 1.0, 1.0))
    _save(fig, save, save_path)
