"""The posterior predictive check figure."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from .plot_common import (
    LEGEND_MS, POST_COLOR, POST_MARK, PRE_COLOR, PRE_MARK, _despine, _restore_ticks,
    _save,
)


def _track_flight(track):
    """Flight number of a track label: ``"observation088-1"`` -> ``"088"``."""
    return str(track).removeprefix("observation").rsplit("-", 1)[0]


def _track_sort_key(track):
    f, _, i = str(track).removeprefix("observation").rpartition("-")
    return (f, int(i) if i.isdigit() else i)


def zebra_label(track):
    """Short zebra label, flight and track id: ``"observation088-1"`` -> ``"088-1"``."""
    return str(track).removeprefix("observation")


def plot_ppc(pop, indiv, ind_align=None, stats=None, dir_pop=None,
             dir_ind=None, dir_pop_group=None, *, save=True,
             save_path="figures/zebra/zebra_group_ppc.pdf"):
    """Posterior predictive check of the "Approach × group" model.

    Summaries of the heading measured from the neighbor direction, orange
    before and purple after the approach. Data are open markers (bootstrap
    mean and 90% interval), the posterior predictive filled markers (mean
    and 90% HDI of 400 replicated data sets).

    * **a. Population concentration:** mean resultant length in eight
      group-alignment bins (hierarchical bootstrap: zebras, then steps),
      with the population curve (posterior mean, 90% HDI band) when
      ``stats`` is given.
    * **b. Mean direction by neighbor direction** (with ``dir_pop_group``
      from :func:`posthoc.ppc_direction_stats` ``by="group_direction"``):
      the circular mean heading relative to the neighbor direction in bins of
      the group's compass heading, the predictor of the mean.
    * **c. Mean direction by alignment** (with ``dir_pop``, the default
      ``by="alignment"``): the same summary in the alignment bins of a.
      Alignment is not in the mean model, so the model predicts a flat
      offset here; this checks for an effect it leaves out.
    * **d, e. Individuals:** each zebra's mean resultant length and mean
      direction before and after (bootstrap of its steps), labelled by
      flight and track id (``088-1``) and grouped by flight.
    * **f. Each zebra's alignment effect** (with ``ind_align`` from
      :func:`posthoc.ppc_individual_alignment` and ``stats``): one
      panel per zebra, its posterior-mean curve with 90% HDI band, and the
      data and posterior predictive in thirds of its own alignment range.

    With only ``pop`` and ``indiv`` the two concentration panels are drawn.
    """
    conds = (("pre-approach", "pre", PRE_COLOR, PRE_MARK),
             ("post-approach", "post", POST_COLOR, POST_MARK))
    full = all(v is not None for v in (ind_align, stats, dir_pop, dir_ind,
                                       dir_pop_group))
    # Zebras are labelled by flight and track id ("088-1"), grouped by
    # flight with a gap between flights.
    order = sorted(indiv["Track"].unique(), key=_track_sort_key)
    label = {t: zebra_label(t) for t in order}
    xpos, x, prev = {}, 0, None
    for t in order:
        f = _track_flight(t)
        if prev is not None and f != prev:
            x += 1
        xpos[t], prev, x = x, f, x + 1

    if full:
        n_col = 8
        n_row = int(np.ceil(len(order) / n_col))
        h_top, h_ind = 2.0, 1.9
        fig = plt.figure(figsize=(7.2, h_top + 2 * h_ind + 1.05 * n_row + 1.6))
        outer = fig.add_gridspec(4, 1, height_ratios=[h_top, h_ind, h_ind, 1.05 * n_row],
                                 hspace=0.42, left=0.08, right=0.985,
                                 top=0.975, bottom=0.055)
        row1 = outer[0].subgridspec(1, 3, wspace=0.42)
        ax_pop = fig.add_subplot(row1[0])
        ax_gdir = fig.add_subplot(row1[1])
        ax_dpop = fig.add_subplot(row1[2])
        ax_ind = fig.add_subplot(outer[1])
        ax_dind = fig.add_subplot(outer[2])
        grid = outer[3].subgridspec(n_row, n_col, hspace=0.6, wspace=0.3)
    else:
        fig = plt.figure(figsize=(3.6, 3.9))
        gs = fig.add_gridspec(2, 1, height_ratios=[1, 1], hspace=0.75, left=0.17,
                              right=0.97, top=0.92, bottom=0.17)
        ax_pop = fig.add_subplot(gs[0])
        ax_ind = fig.add_subplot(gs[1])

    def pair(ax, xpos, row, color, mark, dx, ms=3.2):
        ax.errorbar(xpos - dx, row["boot_mean"],
                    yerr=[[row["boot_mean"] - row["boot_low"]], [row["boot_high"] - row["boot_mean"]]],
                    fmt=mark, mfc="white", mec=color, ecolor=color, ms=ms,
                    mew=0.8, elinewidth=0.8, capsize=0, zorder=4)
        ax.errorbar(xpos + dx, row["ppc_mean"],
                    yerr=[[row["ppc_mean"] - row["ppc_low"]], [row["ppc_high"] - row["ppc_mean"]]],
                    fmt=mark, color=color, ecolor=color, ms=ms,
                    elinewidth=0.8, capsize=0, zorder=4)

    def unit_x(ax, labels=True, short=False):
        ax.set_xlim(0, 1)
        ax.set_xticks([0, 0.5, 1], (["0", "0.5", "1"] if short else
                                    ["0", "0.5", "1.0"]) if labels else [])

    def unit_y(ax, labels=True):
        ax.set_ylim(0, 1)
        ax.set_yticks([0, 0.5, 1], ["0", "0.5", "1.0"] if labels else [])

    def direction_y(ax, tables):
        ext = max(float(np.nanmax(np.abs(t[c]))) for t in tables
                  for c in ("boot_low", "boot_high", "ppc_low", "ppc_high"))
        lim = 15.0 * np.ceil(ext * 1.05 / 15.0)
        step = 15.0 if lim <= 45 else (30.0 if lim <= 90 else 60.0)
        half = np.arange(step, lim + 1e-9, step)
        ticks = np.concatenate([-half[::-1], [0.0], half])
        ax.set_ylim(-lim, lim)
        ax.set_yticks(ticks, [f"{t:+.0f}°".replace("+0°", "0°").replace("-", "−")
                              for t in ticks])
        ax.axhline(0.0, color="0.6", lw=0.6, ls="--", zorder=0)
        ax.set_ylabel("Mean direction from group")

    def finish(ax):
        _despine(ax)
        _restore_ticks(ax)

    def by_zebra(ax, table, ylabel):
        for (cond, _, color, mark), off in zip(conds, (-0.2, 0.2)):
            for _, row in table[table["Condition"] == cond].iterrows():
                pair(ax, xpos[row["Track"]] + off, row, color, mark, 0.09)
        ax.set_xlim(-0.8, max(xpos.values()) + 0.8)
        ax.set_xticks([xpos[t] for t in order], [label[t] for t in order],
                      rotation=90)
        ax.tick_params(axis="x", labelsize=5.5, pad=1.5, length=2)
        ax.set_xlabel("Zebra (flight-track)")
        if ylabel:
            ax.set_ylabel(ylabel)

    # a. population concentration
    for cond, k, color, mark in conds:
        if full:
            band = stats[f"R_group_{k}"]
            ax_pop.fill_between(band["grid"], band["low"], band["high"],
                                color=color, alpha=0.2, lw=0, zorder=1)
            ax_pop.plot(band["grid"], band["mean"], color=color, lw=1.4, zorder=2)
        for _, row in pop[pop["Condition"] == cond].iterrows():
            pair(ax_pop, row["alignment"], row, color, mark, 0.008)
    unit_x(ax_pop)
    unit_y(ax_pop)
    ax_pop.set_xlabel("Neighbor alignment")
    ax_pop.set_ylabel("Heading concentration\n(resultant length)")
    finish(ax_pop)

    # c. individuals' concentration
    by_zebra(ax_ind, indiv, "Heading concentration\n(resultant length)")
    unit_y(ax_ind)
    finish(ax_ind)

    if not full:
        ax_pop.set_title("Population", fontweight="bold", pad=6)
        ax_ind.set_title("Individuals", fontweight="bold", pad=6)
        letters = [(ax_pop, "a."), (ax_ind, "b.")]
    else:
        # b. population mean direction by the group's compass heading
        for cond, _, color, mark in conds:
            sub = dir_pop_group[dir_pop_group["Condition"] == cond]
            for _, row in sub.iterrows():
                pair(ax_gdir, row["group_direction"], row, color, mark, 2.5)
        ax_gdir.set_xlim(0, 360)
        ax_gdir.set_xticks([0, 90, 180, 270, 360], ["N", "E", "S", "W", "N"])
        ax_gdir.set_xlabel("Neighbor direction")
        # c. population mean direction by alignment
        for cond, _, color, mark in conds:
            for _, row in dir_pop[dir_pop["Condition"] == cond].iterrows():
                pair(ax_dpop, row["alignment"], row, color, mark, 0.008)
        unit_x(ax_dpop)
        ax_dpop.set_xlabel("Neighbor alignment")
        for ax in (ax_gdir, ax_dpop):
            direction_y(ax, [dir_pop, dir_pop_group])
            finish(ax)
        ax_dpop.set_ylabel("")
        # d. individuals' mean direction
        by_zebra(ax_dind, dir_ind, None)
        direction_y(ax_dind, [dir_ind])
        finish(ax_dind)
        for ax, title in ((ax_pop, "Concentration"),
                          (ax_gdir, "Direction"),
                          (ax_dpop, "Direction"),
                          (ax_ind, "Individuals: concentration"),
                          (ax_dind, "Individuals: mean direction")):
            ax.set_title(title, fontweight="bold", pad=6)

        # e. one panel per zebra
        axes = []
        for i, t in enumerate(order):
            r, c = divmod(i, n_col)
            ax = fig.add_subplot(grid[r, c])
            axes.append(ax)
            for cond, k, color, mark in conds:
                tr = stats[f"R_ind_tracks_{k}"]
                if t in tr:
                    j = tr.index(t)
                    gj, mj = stats[f"R_ind_{k}"][j]
                    lo, hi = stats[f"R_ind_hdi_{k}"][j]
                    ax.fill_between(gj, lo, hi, color=color, alpha=0.2, lw=0, zorder=1)
                    ax.plot(gj, mj, color=color, lw=1.1, zorder=2)
                sub = ind_align[(ind_align["Track"] == t) & (ind_align["Condition"] == cond)]
                for _, row in sub.iterrows():
                    pair(ax, row["alignment"], row, color, mark, 0.012, ms=2.6)
            unit_x(ax, labels=r == n_row - 1, short=True)
            unit_y(ax, labels=c == 0)
            finish(ax)
            ax.set_title(label[t], fontsize=7, pad=2)
        x_mid = 0.5 * (axes[0].get_position().x0 + axes[n_col - 1].get_position().x1)
        fig.text(x_mid, axes[-1].get_position().y0 - 0.03, "Neighbor alignment",
                 ha="center", va="top")
        fig.text(0.015, 0.5 * (axes[0].get_position().y1 + axes[-1].get_position().y0),
                 "Heading concentration\n(resultant length)", rotation=90, ha="left", va="center")
        fig.text(x_mid, axes[0].get_position().y1 + 0.022,
                 "Each zebra: concentration against neighbor alignment",
                 ha="center", va="bottom", fontweight="bold")
        letters = [(ax_pop, "a."), (ax_gdir, "b."), (ax_dpop, "c."),
                   (ax_ind, "d."), (ax_dind, "e."), (axes[0], "f.")]

    for ax, letter in letters:
        p = ax.get_position()
        x = (p.x0 - (0.065 if p.x1 - p.x0 > 0.3 else 0.06)) if full else 0.02
        dy = 0.012 if full else 0.02
        if full and ax is letters[-1][0]:
            dy = 0.022
        fig.text(max(x, 0.004), p.y1 + dy, letter, fontsize=10, fontweight="bold",
                 ha="left", va="bottom")

    handles = [
        Line2D([0], [0], color=PRE_COLOR, lw=0, marker=PRE_MARK, ms=LEGEND_MS, label="Pre"),
        Line2D([0], [0], color=POST_COLOR, lw=0, marker=POST_MARK, ms=LEGEND_MS, label="Post"),
        Line2D([0], [0], color="0.3", lw=0, marker="o", mfc="white", ms=LEGEND_MS, label="Data"),
        Line2D([0], [0], color="0.3", lw=0, marker="o", ms=LEGEND_MS, label="Posterior predictive"),
    ]
    if full:
        handles.append(Line2D([0], [0], color="0.3", lw=1.4, label="Model (90% HDI band)"))
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False,
               bbox_to_anchor=(0.5, 0.0), columnspacing=0.9, handletextpad=0.3)
    _save(fig, save, save_path)
    return fig
