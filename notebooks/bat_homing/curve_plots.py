"""Directedness curves over distance to destination (population and per
tag), the alignment panel and the per-individual summaries. Re-exported by
:mod:`bat_homing.plots`.
"""

import os

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import seaborn as sns

from unwrap import plots as _plots

from .posthoc import (
    _format_treatment_name,
)

from .plot_common import DPI, _save

def plot_population_curve_smooth(
    out_dict,
    treat_levels,
    *,
    xlabel,
    ylabel="Population mean p(goal | step)",
    band_alpha=0.20,
    line_lw=1.4,
    fig_w=4.4,
    fig_h=2.6,
    legend_fontsize=7,
    invert_x=False,
    xlim=None,
    x_tick_abs=False,
    ax=None,
    legend=True,
    save=True,
    save_path=None,
    palette_name="colorblind",
):
    # seaborn colorblind palette (stable treatment order)
    colors = sns.color_palette(palette_name, n_colors=len(treat_levels))
    treat_to_color = {t: colors[i] for i, t in enumerate(treat_levels)}

    own_fig = ax is None
    if own_fig:
        fig = plt.figure(figsize=(fig_w, fig_h), dpi=DPI)
        ax = plt.gca()
    else:
        fig = ax.figure
    ax.axhline(0.5, color="0.90", lw=0.9, ls="--", zorder=0)

    for t in treat_levels:
        if t not in out_dict:
            continue
        s = out_dict[t]
        x = np.asarray(s["x_mid"], float)
        m = np.asarray(s["mean"], float)
        lo = np.asarray(s["lo"], float)
        hi = np.asarray(s["hi"], float)

        order = np.argsort(x)
        x, m, lo, hi = x[order], m[order], lo[order], hi[order]

        c = treat_to_color[t]
        ax.fill_between(x, lo, hi, color=c, alpha=band_alpha, linewidth=0)
        ax.plot(x, m, color=c, lw=line_lw, label=s.get("label", str(t)))

    ax.set_ylim(0, 1)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)

    if xlim is not None:
        ax.set_xlim(*xlim)
    if invert_x:
        ax.invert_xaxis()

    if x_tick_abs:
        def _abs_tick_formatter(val, pos):
            aval = abs(val)
            if np.isfinite(aval) and np.isclose(aval, np.round(aval), atol=1e-9):
                return f"{int(np.round(aval)):,}"
            if np.isfinite(aval):
                return f"{aval:.2f}"
            return ""
        ax.xaxis.set_major_formatter(FuncFormatter(_abs_tick_formatter))

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)

    if legend:
        ax.legend(
            frameon=True,
            fontsize=legend_fontsize,
            ncol=1,
            handlelength=1.4,
            loc="center left",
            bbox_to_anchor=(1.02, 0.5),
            borderaxespad=0.0,
        )
        if own_fig:
            fig.subplots_adjust(right=0.78)

    if own_fig:
        _save(fig, save, save_path)
    return fig

def plot_population_curve_smooth_compact(
    out_dict,
    treat_levels,
    *,
    xlabel,
    ylabel="Population mean p(goal | step)",
    band_alpha=0.18,
    line_lw=1.2,
    fig_w=3.40,
    fig_h=1.20,
    invert_x=False,
    xlim=None,
    x_tick_abs=False,
    save=True,
    save_path=None,
    palette_name="colorblind",

    # tiny-height friendly text
    axis_label_fs=7,
    tick_label_fs=6,
    y_labelpad=1,
    x_labelpad=1,
    ax=None,
    treatment_colors=None,
):
    if treatment_colors is None:
        colors = sns.color_palette(palette_name, n_colors=len(treat_levels))
        treatment_colors = dict(zip(treat_levels, colors))

    standalone = ax is None
    if standalone:
        fig, ax = plt.subplots(figsize=(fig_w, fig_h), dpi=DPI)
    else:
        fig = ax.figure

    ax.axhline(0.5, color="0.88", lw=0.8, ls="--", zorder=0)

    for t in treat_levels:
        if t not in out_dict:
            continue
        s = out_dict[t]
        x = np.asarray(s["x_mid"], float)
        m = np.asarray(s["mean"], float)
        lo = np.asarray(s["lo"], float)
        hi = np.asarray(s["hi"], float)

        order = np.argsort(x)
        x, m, lo, hi = x[order], m[order], lo[order], hi[order]

        c = treatment_colors[t]
        ax.fill_between(x, lo, hi, color=c, alpha=band_alpha, linewidth=0)
        ax.plot(x, m, color=c, lw=line_lw, label=s.get("label", str(t)))

    ax.set_ylim(0, 1)
    ax.set_xlabel(xlabel, fontsize=axis_label_fs, labelpad=x_labelpad)
    ax.set_ylabel(ylabel, fontsize=axis_label_fs, labelpad=y_labelpad)

    if xlim is not None:
        ax.set_xlim(*xlim)
    if invert_x:
        ax.invert_xaxis()

    if x_tick_abs:
        def _abs_tick_formatter(val, pos):
            aval = abs(val)
            if np.isfinite(aval) and np.isclose(aval, np.round(aval), atol=1e-9):
                return f"{int(np.round(aval)):,}"
            if np.isfinite(aval):
                return f"{aval:.2f}"
            return ""
        ax.xaxis.set_major_formatter(FuncFormatter(_abs_tick_formatter))

    ax.tick_params(axis="both", which="major", labelsize=tick_label_fs, length=2.5, pad=1)
    ax.tick_params(axis="both", which="minor", labelsize=tick_label_fs, length=2.0, pad=1)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)

    if standalone:
        fig.subplots_adjust(left=0.13, right=0.995, bottom=0.30, top=0.98)

    _save(fig, save, save_path)
    return fig

def plot_tag_curves_faceted_4panel(
    out_by_treat,
    treat_levels,
    *,
    xlabel,
    ylabel="p(goal | step)",
    invert_x=False,
    xlim=None,
    x_tick_abs=False,
    band_alpha=0.10,
    line_alpha=0.75,
    line_lw=0.9,
    max_tags_per_panel=None,  # None = all tags; else randomly sample
    seed=123,
    save=True,
    save_path=None,
    fig_w=10.5,
    fig_h=7.6,
    palette_name="colorblind",
):
    rng = np.random.default_rng(seed)

    # seaborn colorblind palette (stable treatment order)
    colors = sns.color_palette(palette_name, n_colors=len(treat_levels))
    treat_to_color = {t: colors[i] for i, t in enumerate(treat_levels)}

    tl = [t for t in treat_levels if t in out_by_treat]
    pages = [tl[i:i+4] for i in range(0, len(tl), 4)]
    figs = []

    for p_i, page in enumerate(pages, start=1):
        fig, axes = plt.subplots(2, 2, figsize=(fig_w, fig_h), dpi=DPI, sharey=True)
        axes = axes.ravel()

        for ax_i, ax in enumerate(axes):
            if ax_i >= len(page):
                ax.axis("off")
                continue

            t = page[ax_i]
            block = out_by_treat[t]
            x = np.asarray(block["x_mid"], float)
            order = np.argsort(x)
            x = x[order]

            ax.axhline(0.5, color="0.90", lw=0.9, ls="--", zorder=0)

            c = treat_to_color[t]
            tags = list(block["tags"].items())
            tags.sort(key=lambda kv: kv[1].get("n_obs", 0), reverse=True)

            if (max_tags_per_panel is not None) and (len(tags) > int(max_tags_per_panel)):
                idx = rng.choice(len(tags), size=int(max_tags_per_panel), replace=False)
                idx = np.sort(idx)
                tags = [tags[i] for i in idx]

            for tg, s in tags:
                m = np.asarray(s["mean"], float)[order]
                lo = np.asarray(s["lo"], float)[order]
                hi = np.asarray(s["hi"], float)[order]

                # NaNs (from truncation) naturally break lines and bands
                ax.fill_between(x, lo, hi, color=c, alpha=band_alpha, linewidth=0)
                ax.plot(x, m, color=c, alpha=line_alpha, lw=line_lw)

            ax.set_ylim(0, 1)

            if xlim is not None:
                ax.set_xlim(*xlim)
            if invert_x:
                ax.invert_xaxis()

            if x_tick_abs:
                def _abs_tick_formatter(val, pos):
                    aval = abs(val)
                    if np.isfinite(aval) and np.isclose(aval, np.round(aval), atol=1e-9):
                        return f"{int(np.round(aval)):,}"
                    if np.isfinite(aval):
                        return f"{aval:,.2f}"
                    return ""
                ax.xaxis.set_major_formatter(FuncFormatter(_abs_tick_formatter))

            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.grid(False)

            # --- font sizes ---
            AXIS_LABEL_FS = 8
            TICK_LABEL_FS = 6
            TITLE_FS      = 11

            ax.set_title(block.get("label", str(t)), fontsize=TITLE_FS)
            ax.set_xlabel(xlabel, fontsize=AXIS_LABEL_FS)
            if ax_i % 2 == 0:
                ax.set_ylabel(ylabel, fontsize=AXIS_LABEL_FS)

            ax.tick_params(axis="both", which="major", labelsize=TICK_LABEL_FS)
            ax.tick_params(axis="both", which="minor", labelsize=TICK_LABEL_FS)

        fig.tight_layout()

        if save:
            root, ext = os.path.splitext(save_path)
            save_page = f"{root}_p{p_i}{ext}" if len(pages) > 1 else save_path
            _save(fig, save, save_page)

        figs.append(fig)

    return figs

def _treatment_plot_df(dfp, value_col):
    """Clean ``dfp`` to finite ``value_col`` values and derive a stable
    treatment order, tab10 colors, and pretty labels."""
    dfp = dfp.copy()
    dfp = dfp.dropna(subset=[value_col, "treatment"])
    dfp[value_col] = pd.to_numeric(dfp[value_col], errors="coerce")
    dfp = dfp[np.isfinite(dfp[value_col])]

    if pd.api.types.is_categorical_dtype(dfp["treatment"]):
        treatments = list(dfp["treatment"].cat.categories)
    else:
        treatments = sorted(dfp["treatment"].unique())

    cmap = mpl.colormaps.get_cmap("tab10")
    treat_to_color = {t: cmap(i % 10) for i, t in enumerate(treatments)}

    if "treatmentName" in dfp.columns:
        name_map = dfp.groupby("treatment")["treatmentName"].first().to_dict()
        treat_label = {t: _format_treatment_name(name_map.get(t, t)) for t in treatments}
    else:
        treat_label = {t: str(t) for t in treatments}

    return dfp, treatments, treat_to_color, treat_label


def _dots_median_interval(ax, dfp, value_col, treatments, treat_to_color,
                          treat_label, lo_q=25, hi_q=75):
    """Dots (individuals) + median and percentile interval per treatment."""
    med_q = 50
    xpos = np.arange(len(treatments))
    jitter = 0.10
    rng = np.random.default_rng(0)

    for i, t in enumerate(treatments):
        sub = dfp[dfp["treatment"] == t]
        y = sub[value_col].to_numpy(dtype=float)
        y = y[np.isfinite(y)]
        if y.size == 0:
            continue

        # dots (individuals)
        x = np.full(y.size, xpos[i], dtype=float) + rng.uniform(-jitter, jitter, size=y.size)
        ax.plot(
            x, y, "o",
            markersize=3.5,
            color=treat_to_color[t],
            markeredgecolor="none",
            markeredgewidth=0.4,
            alpha=0.9,
            zorder=3
        )

        # median + percentile interval
        qlo, qmed, qhi = np.percentile(y, [lo_q, med_q, hi_q])

        ax.errorbar(
            xpos[i], qmed,
            yerr=[[qmed - qlo], [qhi - qmed]],
            fmt="o",
            markersize=5.0,
            color=treat_to_color[t],
            ecolor="black",
            elinewidth=1.0,
            capsize=3,
            markeredgecolor="black",
            markeredgewidth=0.6,
            zorder=4
        )

    ax.set_xticks(xpos)
    ax.set_xticklabels([treat_label[t] for t in treatments], rotation=25, ha="right")


def plot_alignment(align_df, *, save=True, save_path=None):
    r"""Alignment $\mathbb{E}[\cos(y)]$ of individual mean bearings to
    $0^\circ$ by treatment, dots + median + 25--75 percentile band."""
    value_col = "alignment0"
    dfp, treatments, treat_to_color, treat_label = _treatment_plot_df(align_df, value_col)
    lo_q, hi_q = 25, 75   # change to (5, 95) if you prefer

    fig, ax = plt.subplots(figsize=(2.6, 2.2), dpi=_plots.DEFAULT_DISPLAY_DPI)
    _dots_median_interval(ax, dfp, value_col, treatments, treat_to_color,
                          treat_label, lo_q, hi_q)
    ax.set_ylabel("Alignment\n$\\mathbb{E}[\\cos(y)]$")

    # alignment is in [-1, 1]
    ax.set_ylim(0, 1.02)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    plt.tight_layout()
    _save(fig, save, save_path)
    return fig


def plot_individual_summaries(res_ind, treat_df, treatment_order, colors, *,
                              dens_xmax, save=True,
                              save_path="figures/bats/bats_individual_mixture_summaries_by_treatment.pdf"):
    """Per-bat vMU summaries, one row per quantity (mixture weight,
    concentration, predictive density at the goal, alignment): each bat's
    posterior mean as a small dot in its treatment's row (light jitter), and
    the treatment's expected value for a new bat
    (``posthoc.treatment_new_bat_average``) as the large point with its
    HDI as a capped bar. Dashed lines mark an even mixture (0.5) and the
    uniform density 1/(2*pi). ``colors`` maps each treatment to its colour."""
    rng = np.random.default_rng(0)
    rows = [
        ("p", "Mixture weight", (0, 1), 0.5),
        ("kappa", "Concentration (κ)", None, None),
        ("dens0", "Predictive density (rad$^{-1}$)", (0.0, dens_xmax), 1.0 / (2.0 * np.pi)),
        ("align0", "Alignment", (0, 1), None),
    ]
    labels = (treat_df.set_index("treatment")["treatment_label"]
              .reindex(treatment_order).tolist())
    fig, axes = plt.subplots(len(rows), 1, figsize=(5.2, 5.0))
    for ax, (q, xlabel, x_limit, ref) in zip(axes, rows):
        if ref is not None:
            ax.axvline(ref, ls=(0, (4, 3)), lw=.8, color="#9e9e9e", zorder=0)
        for i, t in enumerate(treatment_order):
            color = colors[t]
            sub = res_ind[res_ind["treatment"] == t]
            y = i + .18 + rng.uniform(-.1, .1, len(sub))
            ax.plot(sub[f"{q}_mean"], y, "o", ms=2.6, color=color, alpha=.75,
                    mec="none", zorder=2)
            row = treat_df[treat_df["treatment"] == t]
            if len(row):
                mean = float(row[f"{q}_mean"].iloc[0])
                lo, hi = float(row[f"{q}_lo"].iloc[0]), float(row[f"{q}_hi"].iloc[0])
                ax.errorbar(mean, i - .14, xerr=[[mean - lo], [hi - mean]], fmt="o",
                            ms=5, color=color, mec="white", mew=.5, capsize=2.5,
                            elinewidth=1.1, capthick=1.1, zorder=3)
        ax.set_yticks(range(len(treatment_order)), labels, fontsize=8)
        for tick, t in zip(ax.get_yticklabels(), treatment_order, strict=True):
            tick.set_color(colors[t])
        ax.set_ylim(len(treatment_order) - .5, -.5)
        if x_limit:
            ax.set_xlim(*x_limit)
        ax.set_xlabel(xlabel)
        ax.tick_params(axis="y", length=0)
        ax.spines[["top", "right", "left"]].set_visible(False)
    fig.tight_layout(pad=.6, h_pad=.8)
    _save(fig, save, save_path)
    return fig
