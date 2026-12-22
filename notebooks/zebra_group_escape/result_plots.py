"""The model comparison, response and decomposition figures."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from unwrap import plots as _plots

from .posthoc import (
    alignment_response,
    group_summary_stats,
    observed_alignment_bins,
)
from .plot_common import (
    ESTIMATE_COLOR, FONT_SZ, LEGEND_MS, MODEL_LABELS, OBS_COLOR, POST_COLOR,
    POST_MARK, PRE_COLOR, PRE_MARK, S_EMP_POLAR, S_GROUP_POLAR, _CB, _despine,
    _restore_ticks, _save, _shades, _tight_layout,
)


def plot_loo_comparison(table, *, save=True,
                        save_path="figures/zebra/zebra_group_loo.pdf"):
    """Delta-ELPD forest of the models, in the layout of the locust
    density-order model-selection figure (``locust_marching.plots.
    plot_model_selection``) with the zebra palette.

    Models with the neighbor direction in the mean are purple circles and
    the approach-only model an orange square (dark grey circles and no key
    when every model has the neighbor direction); error bars are +/- 1 per-zebra
    SE (``se_delta_track``); the best model sits at zero, at the top.
    ``table`` is ``posthoc.loio_comparison``'s or ``loo_comparison``'s
    output (best first).
    """
    import textwrap

    res = table.sort_values("delta_elpd", ascending=False).reset_index(drop=True)
    y = np.arange(len(res))
    labels = [textwrap.fill(MODEL_LABELS.get(str(n), str(n)), width=40)
              for n in res["model"]]
    rel = res["mu"].str.contains("GroupHeading")
    g_rel, g_abs = res[rel].copy(), res[~rel].copy()
    g_rel["y"], g_abs["y"] = g_rel.index.to_numpy(), g_abs.index.to_numpy()

    fig = plt.figure(figsize=(1.8, 0.33 * len(res) + 0.4),
                     dpi=_plots.DEFAULT_DISPLAY_DPI)
    ax = fig.gca()
    if len(g_abs):
        groups = ((g_rel, "o", POST_COLOR, "With group"),
                  (g_abs, "s", PRE_COLOR, "Approach only"))
    else:
        # Every model has the neighbor direction in the mean: one colour, no key.
        groups = ((g_rel, "o", OBS_COLOR, None),)
    for g, marker, color, label in groups:
        ax.errorbar(g["delta_elpd"], g["y"], xerr=g["se_delta_track"].fillna(0),
                    fmt=marker, color=color, ecolor=color, capsize=3,
                    elinewidth=1, markersize=5, label=label)
    ax.axvline(0.0, linestyle="--", linewidth=1, color="k", zorder=0)
    ax.set_yticks(y, labels)
    ax.invert_yaxis()
    ax.set_xlabel("ELPD difference")
    if len(g_abs):
        ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.02), frameon=False,
                  borderaxespad=0.0, handletextpad=0.4)
    _despine(ax)
    _save(fig, save, save_path)
    return fig


def plot_alignment_response(idata, df, *, save=True,
                            save_path="figures/zebra/zebra_group_alignment.pdf"):
    """How closely zebras move with the group, against neighbor alignment.

    Lines and 90% HDI bands: the population-level mean resultant length of
    the heading relative to the group, ``A(kappa)``, before (orange) and after
    (purple) the approach. Points: the observed resultant length of
    ``RelHeading`` in eight alignment bins before and after the approach
    (area ~ steps).
    """
    curves = alignment_response(idata, df)
    obs = observed_alignment_bins(df)
    fig, ax = plt.subplots(figsize=(3.2, 2.6))
    for label, color, mark in (("pre-approach", PRE_COLOR, PRE_MARK),
                               ("post-approach", POST_COLOR, POST_MARK)):
        c = curves[label]
        ax.fill_between(curves["grid"], c["low"], c["high"], color=color,
                        alpha=0.25, lw=0)
        ax.plot(curves["grid"], c["mean"], color=color, lw=1.2,
                label=label.replace("-", " ").capitalize())
        o = obs[obs["Condition"] == label]
        ax.scatter(o["alignment"], o["R"], s=4 + o["n"] / o["n"].max() * 16,
                   marker=mark, facecolor="none", edgecolor=color, lw=0.7)
    ax.set_xlabel("Neighbor alignment")
    ax.set_ylabel("Heading concentration\n(resultant length)")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.legend(frameon=False, loc="lower right")
    _despine(ax)
    _tight_layout(fig)
    _save(fig, save, save_path)
    return fig


def plot_group_summary(idata, df, loo_table=None, *, save=True,
                       save_path="figures/zebra/zebra_group_summary.pdf"):
    """Main summary of the group model, in the style of the published zebra
    figure (panels c-f of the former published style of ``figures.py``), updated for the
    step-level models.

    * **a. Model selection** (if ``loo_table`` is given): ELPD difference
      from the best model, +/- 1 by-zebra SE.
    * **Group level** (top row): the population mean direction (posterior
      density ring, radius 1 + density / peak, with its posterior mean on
      the rim) as compass bearings, and the population mean resultant
      length against neighbor alignment (posterior mean, 90% HDI band).
    * **Individual level** (bottom row): one density ring per zebra with
      its observed circular mean of travel direction on the rim, and one
      posterior-mean alignment curve per zebra over the alignment range it
      experienced.

    Orange is before the approach and purple after. Directions are compass
    bearings (0° = north, clockwise), the neighbor direction over each zebra's
    steps plus the fitted shift and the zebra's own offset, so they can be
    read against the map.
    """
    prep = group_summary_stats(idata, df)
    theta = prep["theta"]
    r_dot, rmax = 2.25, 2.5
    has_loo = loo_table is not None
    fig = plt.figure(figsize=(3.6, 5.7 if has_loo else 4.3))
    if has_loo:
        gs = fig.add_gridspec(3, 2, height_ratios=[0.55, 1, 1], wspace=0.65,
                              hspace=1.15, left=0.14, right=0.97, top=0.95,
                              bottom=0.11)
        ax_loo = fig.add_subplot(gs[0, :])
        rows = (1, 2)
    else:
        gs = fig.add_gridspec(2, 2, wspace=0.65, hspace=0.75, left=0.14,
                              right=0.97, top=0.88, bottom=0.14)
        rows = (0, 1)
    ax_mu_group = fig.add_subplot(gs[rows[0], 0], projection="polar")
    ax_R_group = fig.add_subplot(gs[rows[0], 1])
    ax_mu_ind = fig.add_subplot(gs[rows[1], 0], projection="polar")
    ax_R_ind = fig.add_subplot(gs[rows[1], 1])

    def style_polar(ax):
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        ax.set_rlim(0, rmax)
        ax.set_rticks([1.0, 2.0])
        ax.set_yticklabels(["0", "1.0"], color="black")
        ax.set_rlabel_position(22.5)
        ax.grid(True, color="0.25", linewidth=0.55, alpha=0.65)
        ax.spines["polar"].set_visible(False)
        ax.tick_params(axis="x", which="major", labelsize=6.5, pad=-1, colors="black")
        ax.tick_params(axis="y", which="major", labelsize=5.5, pad=0, colors="black")

    marks = (("pre", PRE_COLOR, PRE_MARK), ("post", POST_COLOR, POST_MARK))
    for ax in (ax_mu_group, ax_mu_ind):
        style_polar(ax)
    for k, color, mark in marks:
        ax_mu_group.plot(theta, prep[f"r_group_{k}"], color=color, lw=1.4)
        ax_mu_group.scatter(prep[f"mu_group_{k}"][0], r_dot, s=S_GROUP_POLAR,
                            color=color, marker=mark, zorder=5, clip_on=False)
        for r in prep[f"r_ind_{k}"]:
            ax_mu_ind.plot(theta, r, color=color, lw=0.6, alpha=0.5)
        ax_mu_ind.scatter(prep[f"emp_ind_{k}"], np.full(prep[f"emp_ind_{k}"].size, r_dot),
                          s=S_EMP_POLAR, color=color, marker=mark, zorder=5,
                          clip_on=False)

    for k, color, _ in marks:
        g = prep[f"R_group_{k}"]
        ax_R_group.fill_between(g["grid"], g["low"], g["high"], color=color,
                                alpha=0.25, linewidth=0)
        ax_R_group.plot(g["grid"], g["mean"], color=color, lw=1.4)
        for gj, rj in prep[f"R_ind_{k}"]:
            ax_R_ind.plot(gj, rj, color=color, lw=0.6, alpha=0.6)
    for ax in (ax_R_group, ax_R_ind):
        ax.set_xlim(0, 1)
        ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1.0"])
        ax.set_ylim(0, 1)
        ax.set_yticks([0, 0.5, 1], ["0", "0.5", "1.0"])
        ax.set_xlabel("Neighbor alignment")
        ax.set_ylabel("Heading concentration\n(resultant length)")
        _despine(ax)
        _restore_ticks(ax)

    # Column titles once (top row), row headings centred above each row.
    ax_mu_group.set_title("Mean direction", pad=20)
    ax_R_group.set_title("Alignment effect", pad=20)
    fig.canvas.draw()
    for label, ax in (("Group level", ax_mu_group), ("Individual level", ax_mu_ind)):
        top = ax.get_position().y1
        pad = 0.075 if ax is ax_mu_group else 0.045
        fig.text(0.5, top + pad, label, ha="center", va="bottom",
                 fontsize=FONT_SZ + 1, fontweight="bold")

    letters = []
    if has_loo:
        res = loo_table.sort_values("delta_elpd", ascending=False).reset_index(drop=True)
        group = res["mu"].str.contains("GroupHeading").to_numpy()
        y = np.arange(len(res))
        for sel, color, marker in ((group, "#3a3a3a", "o"), (~group, "#9e9e9e", "s")):
            ax_loo.errorbar(res.loc[sel, "delta_elpd"], y[sel],
                            xerr=res.loc[sel, "se_delta_track"].fillna(0),
                            fmt=marker, color=color, ecolor=color, capsize=2.5,
                            elinewidth=1, markersize=4)
        ax_loo.axvline(0.0, linestyle="--", linewidth=0.8, color="k", zorder=0)
        ax_loo.set_yticks(y, [MODEL_LABELS.get(str(n), str(n)) for n in res["model"]])
        ax_loo.set_ylim(len(res) - 0.5, -0.5)
        ax_loo.set_xlabel("ELPD difference")
        ax_loo.set_title("Model selection", fontsize=FONT_SZ + 1,
                         fontweight="bold", pad=6)
        _despine(ax_loo)
        _restore_ticks(ax_loo)
        # Narrow the forest so its model labels sit inside the figure.
        pos = ax_loo.get_position()
        ax_loo.set_position([0.42, pos.y0, 0.50, pos.height])
        letters.append(ax_loo)
    letters += [ax_mu_group, ax_R_group, ax_mu_ind, ax_R_ind]
    for letter, ax in zip("abcde", letters):
        pos = ax.get_position()
        x = 0.02 if ax in (ax_loo if has_loo else None, ax_mu_group, ax_mu_ind) else pos.x0 - 0.12
        fig.text(x, pos.y1 + 0.01, f"{letter}.", fontsize=10,
                 fontweight="bold", ha="left", va="bottom")

    handles = [
        Line2D([0], [0], color=PRE_COLOR, lw=1.6, marker=PRE_MARK,
               markersize=LEGEND_MS, label="Pre"),
        Line2D([0], [0], color=POST_COLOR, lw=1.6, marker=POST_MARK,
               markersize=LEGEND_MS, label="Post"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=True,
               bbox_to_anchor=(0.5, 0.0), columnspacing=1.2, handletextpad=0.6)
    _save(fig, save, save_path)
    return fig


def plot_group_summary_by_flight(idata, df, *, save=True,
                                 save_path="figures/zebra/zebra_group_summary_by_flight.pdf"):
    """Supplement to :func:`plot_group_summary`: one row per flight.

    Columns: the flight's mean direction (posterior density ring of the
    equally weighted zebra mean, posterior mean on the rim), one ring per
    zebra with its observed circular-mean travel direction on the rim, the
    flight's mean resultant length against neighbor alignment (the population
    curve plus the flight's ``kappa_1|Observation`` offset; posterior mean
    and 90% HDI band), and one posterior-mean curve per zebra. Directions
    are compass bearings (0° = north, clockwise) of that flight, so they
    are comparable within a row only. Orange is before the approach and
    purple after.
    """
    flights = [str(o) for o in df["Observation"].astype("category").cat.categories
               if (df["Observation"].astype(str) == str(o)).any()]
    n = len(flights)
    fig = plt.figure(figsize=(7.2, 1.75 * n + 0.6))
    gs = fig.add_gridspec(n, 4, wspace=0.55, hspace=0.75, left=0.11,
                          right=0.98, top=1 - 0.35 / (1.75 * n + 0.6),
                          bottom=0.8 / (1.75 * n + 0.6))
    r_dot, rmax = 2.25, 2.5
    marks = (("pre", PRE_COLOR, PRE_MARK), ("post", POST_COLOR, POST_MARK))

    def style_polar(ax):
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        ax.set_rlim(0, rmax)
        ax.set_rticks([1.0, 2.0])
        ax.set_yticklabels(["0", "1.0"], color="black")
        ax.set_rlabel_position(22.5)
        ax.grid(True, color="0.25", linewidth=0.55, alpha=0.65)
        ax.spines["polar"].set_visible(False)
        ax.tick_params(axis="x", which="major", labelsize=6, pad=-1, colors="black")
        ax.tick_params(axis="y", which="major", labelsize=5, pad=0, colors="black")

    for i, obs in enumerate(flights):
        sub = df[df["Observation"].astype(str) == obs]
        prep = group_summary_stats(idata, sub, flight=obs)
        theta = prep["theta"]
        ax_g = fig.add_subplot(gs[i, 0], projection="polar")
        ax_i = fig.add_subplot(gs[i, 1], projection="polar")
        ax_rg = fig.add_subplot(gs[i, 2])
        ax_ri = fig.add_subplot(gs[i, 3])
        style_polar(ax_g)
        style_polar(ax_i)
        for k, color, mark in marks:
            if f"r_group_{k}" not in prep or not np.isfinite(prep[f"r_group_{k}"]).all():
                continue
            ax_g.plot(theta, prep[f"r_group_{k}"], color=color, lw=1.2)
            ax_g.scatter(prep[f"mu_group_{k}"][0], r_dot, s=S_GROUP_POLAR,
                         color=color, marker=mark, zorder=5, clip_on=False)
            for r in prep[f"r_ind_{k}"]:
                ax_i.plot(theta, r, color=color, lw=0.5, alpha=0.5)
            ax_i.scatter(prep[f"emp_ind_{k}"], np.full(prep[f"emp_ind_{k}"].size, r_dot),
                         s=S_EMP_POLAR, color=color, marker=mark, zorder=5,
                         clip_on=False)
            g = prep[f"R_group_{k}"]
            ax_rg.fill_between(g["grid"], g["low"], g["high"], color=color,
                               alpha=0.25, linewidth=0)
            ax_rg.plot(g["grid"], g["mean"], color=color, lw=1.2)
            for gj, rj in prep[f"R_ind_{k}"]:
                ax_ri.plot(gj, rj, color=color, lw=0.5, alpha=0.6)
        for ax in (ax_rg, ax_ri):
            ax.set_xlim(0, 1)
            ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1.0"])
            ax.set_ylim(0, 1)
            ax.set_yticks([0, 0.5, 1], ["0", "0.5", "1.0"])
            ax.set_ylabel("Heading concentration\n(resultant length)")
            if i == n - 1:
                ax.set_xlabel("Neighbor alignment")
            _despine(ax)
            _restore_ticks(ax)
        n_zebras = int(sub["Track"].nunique())
        p = ax_g.get_position()
        fig.text(0.012, (p.y0 + p.y1) / 2,
                 f"{chr(ord('a') + i)}. Flight {obs.removeprefix('observation')}\n"
                 f"({n_zebras} zebras)",
                 fontsize=FONT_SZ + 1, fontweight="bold", ha="left", va="center",
                 rotation=90, linespacing=1.3)
        if i == 0:
            for ax, title in ((ax_g, "Flight mean direction"),
                              (ax_i, "Individual directions"),
                              (ax_rg, "Flight alignment effect"),
                              (ax_ri, "Individual alignment effects")):
                ax.set_title(title, pad=16 if ax in (ax_g, ax_i) else 6)

    handles = [
        Line2D([0], [0], color=PRE_COLOR, lw=1.6, marker=PRE_MARK,
               markersize=LEGEND_MS, label="Pre-approach"),
        Line2D([0], [0], color=POST_COLOR, lw=1.6, marker=POST_MARK,
               markersize=LEGEND_MS, label="Post-approach"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False,
               bbox_to_anchor=(0.5, 0.0), columnspacing=1.2, handletextpad=0.6)
    _save(fig, save, save_path)
    return fig


def plot_speed_alignment(resp, *, save=True,
                         save_path="figures/zebra/zebra_speed_alignment.pdf"):
    """Alignment and speed together, in the layout of the locust density x
    order summary (``locust_marching.plots``).

    ``resp`` is :func:`posthoc.speed_alignment_response`. Rows are
    before and after the approach. Left: mean resultant length against
    neighbor alignment, one curve per speed. Right: against speed (log axis),
    one curve per alignment. Darker shades are faster or more aligned;
    bands are 90% HDIs. Each period's curves span its own observed range.
    """
    fig, axes = plt.subplots(2, 2, figsize=(6.4, 4.6), sharey=True,
                             gridspec_kw={"hspace": 0.6, "wspace": 0.55})
    for row, (label, color) in enumerate((("pre-approach", PRE_COLOR),
                                          ("post-approach", POST_COLOR))):
        r = resp[label]
        for col, (key, fmt, title) in enumerate((
                ("by_speed", lambda v: f"{v:g} m/s", "Speed"),
                ("by_alignment", lambda v: f"{v:g}", "Alignment"))):
            ax = axes[row, col]
            curves = r[key]
            for (lev, grid, mean, low, high), c in zip(curves, _shades(color, len(curves))):
                ax.fill_between(grid, low, high, color=c, alpha=0.25, lw=0)
                ax.plot(grid, mean, color=c, lw=1.6, label=fmt(lev))
            if col == 1:
                ax.set_xscale("log")
                ax.set_xlim(0.02, 10)
                ax.set_xticks([0.03, 0.1, 0.3, 1, 3, 10], ["0.03", "0.1", "0.3", "1", "3", "10"])
                ax.minorticks_off()
            else:
                ax.set_xlim(0, 1)
                ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1.0"])
            ax.set_ylim(0, 1)
            ax.set_yticks([0, 0.5, 1], ["0", "0.5", "1.0"])
            # Darkest level first in the key, as in the locust figure.
            h, l = ax.get_legend_handles_labels()
            ax.legend(h[::-1], l[::-1], title=title, loc="upper left",
                      bbox_to_anchor=(1.0, 1.02), frameon=False, handlelength=1.4,
                      borderaxespad=0.2, labelspacing=0.25)
            _despine(ax)
            _restore_ticks(ax)
        axes[row, 0].set_ylabel("Heading concentration\n(resultant length)")
        axes[row, 0].text(-0.32, 1.12, label.capitalize(), transform=axes[row, 0].transAxes,
                          fontweight="bold", ha="left", va="bottom", color=color)
    for row in range(2):
        axes[row, 0].set_xlabel("Neighbor alignment")
        axes[row, 1].set_xlabel("Speed (m/s)")
    _save(fig, save, save_path)
    return fig


#: Row labels of the decomposition waterfall, top to bottom. The three
#: mediator rows sit under "Mediators" (their joint, indirect effect).
DECOMPOSITION_ROWS = ("Pre-approach", "Direct effect", "Mediators",
                      "Speed (focal & neighbors)", "Neighbor distance",
                      "Neighbor alignment", "Post-approach", "Total effect")
#: Bars that lower the predictive density (a negative contribution).
NEGATIVE_COLOR = _CB[3]
#: Opacity of the single-mediator bars, which sit under "Mediators".
MEDIATOR_ALPHA = 0.6
#: Row labels that differ from the factor names of the decomposition: speed
#: is the zebra's own and its neighbors' speed, moved together.
DECOMPOSITION_LABELS = {"Speed": "Speed (focal & neighbors)"}


def draw_decomposition(ax, dec, *, ms=6.0, lw=1.0, bar_height=0.55, xlabel=True,
                       summary="full", summary_fontsize=None, label_fontsize=None):
    """Horizontal waterfall of :func:`posthoc.approach_decomposition`.

    Top to bottom: the pre-approach level (orange point, 90% HDI); the
    direct effect; the mediators together (the indirect effect), then each
    mediator's share of it as a lighter bar under it; the post-approach
    level (purple point); and the total effect, a bar from the pre- to the
    post-approach level. Bars start where the previous one ended, carry
    their 90% HDI at the bar's end, and are blue when they raise the
    density and red when they lower it; each row's label has the colour of
    its bar or point. Thin grey connectors join the steps; direct plus
    mediators is the total, set off by a rule across the
    bars, like the total of an invoice. ``summary`` writes the
    total, direct and joint indirect effects in the panel's top right:
    ``"full"`` with 90% HDIs, ``"short"`` means only, ``False`` none.
    """
    c = dec["contrib"].set_index("factor")
    pre, post = dec["R"]["pre"], dec["R"]["post"]
    factors = [f for f in c.index if f not in ("Total", "Indirect", "Direct")]
    mediators = [DECOMPOSITION_LABELS.get(f, f) for f in factors]
    labels = (["Pre-approach", "Direct effect", "Mediators"] + mediators
              + ["Post-approach", "Total effect"])
    y = dict(zip(labels, np.arange(len(labels))[::-1]))
    hdi = dict(lw=lw, capsize=0)
    label_colors = {"Pre-approach": PRE_COLOR, "Post-approach": POST_COLOR}

    def bar(row, key, left, *, light=False):
        m, lo, hi = c.loc[key, ["mean", "lo", "hi"]]
        color = np.array(ESTIMATE_COLOR if m >= 0 else NEGATIVE_COLOR)
        if light:       # the colour over white, so that bar and label match
            color = 1.0 - MEDIATOR_ALPHA * (1.0 - color)
        label_colors[row] = tuple(color)
        ax.barh(y[row], m, left=left, height=bar_height * (0.8 if light else 1.0),
                color=label_colors[row], edgecolor="none", zorder=2)
        ax.plot([left + lo, left + hi], [y[row], y[row]], color="k", lw=lw, zorder=3)
        return left + m

    def link(x, row_a, row_b):
        ax.plot([x, x], [y[row_a] - (0 if row_a.endswith("approach") else bar_height / 2),
                         y[row_b] + bar_height / 2], color="0.65", lw=0.6, zorder=1)

    ax.errorbar(pre[0], y["Pre-approach"], xerr=[[pre[0] - pre[1]], [pre[2] - pre[0]]],
                color=PRE_COLOR, marker="o", ms=ms, mew=0, **hdi)
    link(pre[0], "Pre-approach", "Direct effect")
    level = bar("Direct effect", "Direct", pre[0])
    link(level, "Direct effect", "Mediators")
    bar("Mediators", "Indirect", level)
    prev = "Mediators"
    for f, row in zip(factors, mediators):
        link(level, prev, row)
        level = bar(row, f, level, light=True)
        prev = row
    ax.plot([level, level], [y[prev] - bar_height / 2, y["Post-approach"]],
            color="0.65", lw=0.6, zorder=1)
    ax.errorbar(post[0], y["Post-approach"], xerr=[[post[0] - post[1]], [post[2] - post[0]]],
                color=POST_COLOR, marker="o", ms=ms, mew=0, **hdi)
    bar("Total effect", "Total", pre[0])
    ax.set_yticks(list(y.values()), list(y), fontsize=label_fontsize)
    for lab in ax.get_yticklabels():
        lab.set_color(label_colors[lab.get_text()])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    top, bottom = y["Pre-approach"], y["Total effect"]
    # Headroom above the top row so the summary text clears the HDI bars.
    ax.set_ylim(bottom - 0.6, top + (2.3 if summary == "short" else 0.6))
    # The rule above the total, like the total line of an invoice: across
    # the bars only, not the labels.
    ax.plot([0.0, 1.0], [y["Total effect"] + 0.5] * 2,
            transform=ax.get_yaxis_transform(), color="0.25", lw=0.7,
            clip_on=False, zorder=1)
    if summary:
        # Total, direct and the joint indirect effect (all mediators).
        def fmt(k):
            m, lo, hi = c.loc[k, ["mean", "lo", "hi"]]
            txt = f"{m:+.2f}" + ("" if summary == "short" else f" [{lo:.2f}, {hi:.2f}]")
            return txt.replace("-", "\u2212")
        names = {"Direct": "Direct effect", "Indirect": "Mediators", "Total": "Total effect"}
        lines = [f"{names.get(k, k)} {fmt(k)}" for k in ("Total", "Direct", "Indirect")
                 if k in c.index]
        x0, y0, ha, va = 1.0, 1.0, "right", "top"
        ax.text(x0, y0, "\n".join(lines), transform=ax.transAxes, ha=ha, va=va,
                fontsize=summary_fontsize or plt.rcParams["font.size"], linespacing=1.3)
    if xlabel:
        ax.set_xlabel("Predictive density at\nneighbor direction (rad$^{-1}$)"
                      if dec.get("stat", "density") == "density"
                      else "Heading concentration\n(resultant length)")


def draw_relative_density_ring(ax, theta, curves, *, ring=0.6, lw=1.4):
    """Densities over the group-relative heading as a ring plot.

    ``curves`` is a list of ``(density, color, linestyle, label)``. Zero at
    the top (the other zebras' direction), clockwise, density outward from
    a grey ring, a grey tick at 0 and no degree labels.
    """
    top = max(float(d.max()) for d, *_ in curves)
    th = np.append(theta, theta[0])
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.plot(th, np.full_like(th, ring), color="#aaaaaa", lw=0.8)
    peak = max(float(d[np.argmin(np.abs(theta))]) for d, *_ in curves) / top
    ax.plot([0.0, 0.0], [ring, ring + 1.08 * peak], color="#9a9a9a", lw=0.9)
    for d, color, ls, label in curves:
        ax.plot(th, ring + np.append(d, d[0]) / top, color=color, lw=lw, ls=ls, label=label)
    ax.set_ylim(0.0, ring + 1.1)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    ax.spines["polar"].set_visible(False)


def plot_approach_decomposition(dec, *, save=True,
                                save_path="figures/zebra/zebra_approach_decomposition.pdf"):
    """What drives the approach response: :func:`posthoc.approach_decomposition`.

    a. Predicted group-relative headings of a new zebra (0 = the other
    zebras' direction, clockwise; density outward from the grey ring):
    before the approach (orange), with the approach switched on but speed,
    neighbor distance and alignment kept at their pre-approach values (the
    direct effect; purple, dashed), and after the approach (purple).
    b. The predictive density at the neighbor direction from before to after
    the approach (points, 90% HDI), with the change split into the direct
    effect and the three mediators (causal Shapley contributions, Heskes et al.
    2020; posterior mean and 90% HDI; they add up to the total).
    """
    fig = plt.figure(figsize=(7.2, 2.7))
    ax_p = fig.add_axes([0.0, 0.22, 0.3, 0.68], projection="polar")
    ax_w = fig.add_axes([0.52, 0.25, 0.44, 0.65])
    dens = dec["density"]
    draw_relative_density_ring(ax_p, dec["theta"], [
        (dens["pre"], PRE_COLOR, "-", "Pre-approach"),
        (dens["direct"], POST_COLOR, (0, (3, 2)), "Approach only (direct)"),
        (dens["post"], POST_COLOR, "-", "Post-approach")])
    ax_p.legend(loc="upper center", bbox_to_anchor=(0.5, 0.02), frameon=False,
                fontsize=plt.rcParams["font.size"] * 0.85, handlelength=1.8)
    draw_decomposition(ax_w, dec)
    _despine(ax_w)
    ax_w.spines["left"].set_visible(False)
    ax_w.tick_params(axis="y", length=0)
    for ax, x0 in ((ax_p, 0.02), (ax_w, 0.33)):
        fig.text(x0, 0.93, "a." if ax is ax_p else "b.", fontsize=10,
                 fontweight="bold", ha="left", va="bottom")
    _save(fig, save, save_path)
    return fig


def plot_kappa_effects(effects, *, save=True,
                       save_path="figures/zebra/zebra_kappa_effects.pdf"):
    """Standardized log-kappa coefficients (``approach_effects()["effects"]``).

    Posterior mean (point) and 90% HDI (line) per SD of each predictor;
    the dashed line is zero.
    """
    fig, ax = plt.subplots(figsize=(3.4, 2.2))
    short = {}
    rows = [(short.get(r[0], r[0]), *r[1:]) for r in effects]
    ys = np.arange(len(rows))[::-1]
    for y, (label, m, lo, hi) in zip(ys, rows):
        ax.plot([lo, hi], [y, y], color=ESTIMATE_COLOR, lw=2.0, solid_capstyle="butt")
        ax.plot([m], [y], "o", color=ESTIMATE_COLOR, ms=5.5, mew=0)
    ax.axvline(0.0, color="0.3", lw=0.8, ls=(0, (3, 2)))
    ax.set_yticks(ys, [r[0] for r in rows])
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_xlabel("Effect on log \u03ba (per SD)")
    _despine(ax)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    _save(fig, save, save_path)
    return fig


def plot_density_curves_supplement(effects, individuals, speed_curves, distance_curves, *,
                                   save=True,
                                   save_path="figures/zebra/zebra_density_curves.pdf"):
    """Predictive density at the neighbor direction against each predictor.

    The supplement to panels g-i of the main figure. Top row: a reference zebra
    (every zebra-level term at zero; posterior mean and 90% HDI band), before (orange) and after
    (purple) the approach, against neighbor alignment
    (:func:`posthoc.approach_effects`), speed (the zebra's and its
    neighbors' together) and neighbor distance
    (:func:`posthoc.predictor_density_curves`); speed and distance on log
    axes. Bottom row: each zebra's posterior-mean curve over its own range
    (:func:`posthoc.individual_density_curves` and the ``ind`` curves),
    with the population mean on top. The dashed line is the uniform density.
    """
    colors = {"pre": PRE_COLOR, "post": POST_COLOR}
    pops = [effects["density"], speed_curves["pop"], distance_curves["pop"]]
    inds = [[(k, *r[k]) for r in individuals for k in ("pre", "post") if k in r],
            [(k, gx, m) for _, k, gx, m in speed_curves["ind"]],
            [(k, gx, m) for _, k, gx, m in distance_curves["ind"]]]
    xlabels = ["Neighbor alignment", "Speed (m/s)", "Neighbor distance (m)"]
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.4), sharey=True, sharex="col")
    top = 0.0
    for j, (pop, ind) in enumerate(zip(pops, inds)):
        ax_p, ax_i = axes[0, j], axes[1, j]
        for k, (gx, m, lo, hi) in pop.items():
            ax_p.fill_between(gx, lo, hi, color=colors[k], alpha=0.25, linewidth=0)
            ax_p.plot(gx, m, color=colors[k], lw=1.8)
            ax_i.plot(gx, m, color=colors[k], lw=1.8, zorder=3)
            top = max(top, hi.max())
        for k, gx, m in ind:
            ax_i.plot(gx, m, color=colors[k], lw=0.6, alpha=0.4)
            top = max(top, m.max())
        for ax in (ax_p, ax_i):
            ax.axhline(1 / (2 * np.pi), color="0.4", lw=0.6, ls=(0, (3, 2)), zorder=0)
            if j:
                ax.set_xscale("log")
                ax.xaxis.set_major_locator(plt.FixedLocator([0.03, 0.1, 0.3, 1, 3, 10, 30, 100]))
                ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))
                ax.xaxis.set_minor_locator(plt.NullLocator())
            _despine(ax)
        ax_p.tick_params(labelbottom=False)
        ax_i.set_xlabel(xlabels[j])
    for ax, title in zip(axes[:, 0], ("Population", "Individuals")):
        ax.set_ylabel(f"{title}\npredictive density at\nneighbor direction (rad$^{{-1}}$)")
    axes[0, 0].set_ylim(0.0, top * 1.05)
    axes[0, 0].set_xlim(0.0, 1.0)
    axes[1, 0].set_xlim(0.0, 1.0)
    for j in range(3):
        axes[0, j].text(-0.12 if j else -0.3, 1.04, "abc"[j] + ".", transform=axes[0, j].transAxes,
                        fontsize=10, fontweight="bold", ha="left", va="bottom")
        axes[1, j].text(-0.12 if j else -0.3, 1.04, "def"[j] + ".", transform=axes[1, j].transAxes,
                        fontsize=10, fontweight="bold", ha="left", va="bottom")
    _tight_layout(fig)
    _save(fig, save, save_path)
    return fig


#: The predictors of :func:`plot_joint_density_curves`: axis label, level
#: format and whether the axis is logarithmic.
JOINT_PREDICTORS = {"alignment": ("Neighbor alignment", "{:.2f}", False),
                    "speed": ("Speed (m/s)", "{:.2g} m/s", True),
                    "distance": ("Neighbor distance (m)", "{:.2g} m", True)}


def plot_joint_density_curves(joint, *, save=True,
                              save_path="figures/zebra/zebra_joint_density.pdf"):
    """Two predictors together, in the layout of the locust density x order
    summary.

    ``joint`` maps ``(x, by)`` to :func:`posthoc.joint_density_curves`.
    Columns are the pairs; rows are before (orange) and after (purple) the
    approach. Each panel is the predictive density at the neighbor direction
    of a reference zebra (zebra terms at zero) against ``x``, one curve per level of ``by`` (darker is
    higher), with 90% HDI bands; the dashed line is the uniform density.
    """
    pairs = list(joint)
    fig, axes = plt.subplots(2, len(pairs), figsize=(3.0 * len(pairs), 4.8),
                             sharey=True, squeeze=False,
                             gridspec_kw={"hspace": 0.75, "wspace": 0.95})
    top = max(c[4].max() for v in joint.values() for rows in v.values() for c in rows)
    for j, (x, by) in enumerate(pairs):
        xlabel, _, logx = JOINT_PREDICTORS[x]
        blabel, fmt, _ = JOINT_PREDICTORS[by]
        for row, (k, color) in enumerate((("pre", PRE_COLOR), ("post", POST_COLOR))):
            ax = axes[row, j]
            rows = joint[(x, by)][k]
            for (lev, grid, mean, low, high), c in zip(rows, _shades(color, len(rows))):
                ax.fill_between(grid, low, high, color=c, alpha=0.2, lw=0)
                ax.plot(grid, mean, color=c, lw=1.5, label=fmt.format(lev))
            ax.axhline(1 / (2 * np.pi), color="0.45", lw=0.6, ls=(0, (3, 2)), zorder=0)
            if logx:
                ax.set_xscale("log")
                ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))
                ax.xaxis.set_minor_formatter(plt.NullFormatter())
            else:
                ax.set_xlim(0, 1)
            ax.set_ylim(0, top * 1.05)
            ax.set_xlabel(xlabel)
            h, l = ax.get_legend_handles_labels()
            ax.legend(h[::-1], l[::-1], title=blabel.split(" (")[0], loc="upper left",
                      bbox_to_anchor=(1.0, 1.02), frameon=False, handlelength=1.2, borderaxespad=0.1,
                      labelspacing=0.2, fontsize=plt.rcParams["font.size"] * 0.8,
                      title_fontsize=plt.rcParams["font.size"] * 0.8)
            _despine(ax)
            _restore_ticks(ax)
        for row, label in enumerate(("Pre-approach", "Post-approach")):
            if j == 0:
                axes[row, 0].set_ylabel("Predictive density at\nneighbor direction (rad$^{-1}$)")
                axes[row, 0].text(-0.3, 1.1, label, transform=axes[row, 0].transAxes,
                                  fontweight="bold", ha="left", va="bottom",
                                  color=(PRE_COLOR, POST_COLOR)[row])
    _save(fig, save, save_path)
    return fig
