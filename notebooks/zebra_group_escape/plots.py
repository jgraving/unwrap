"""Figure helpers for the zebra group-escape notebook.

The notebook keeps the statistical work (loading the block-averaged data and
fitting the hierarchical von Mises GLM); the post-hoc computations live in
``posthoc`` and the matplotlib "how" (palette, marker scheme, gridspecs,
panels, legends, export) lives here. Each ``plot_*`` function takes the fit
result (and, for the PPC figure, the model) and the modelling table, calls
into ``posthoc`` for the quantities it draws, and is a single call from
the notebook.

Style and saving follow the shared house convention from ``unwrap.plots``:
figures render at display resolution (100 dpi) in the notebook cell and are
saved as 300 dpi vector files under ``<repo>/figures/zebra/``. Every public
figure function accepts a ``save`` flag (on by default) and an explicit
repo-relative ``save_path`` (the notebook always passes it); the written
files are gitignored.

Palette: pre-stimulus is orange, post-stimulus is purple (colorblind-safe).
"""
from pathlib import Path

import warnings

import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import ArrowStyle, FancyArrowPatch
from matplotlib.transforms import offset_copy

from unwrap import plots as _plots
from unwrap.circular import circ_xerr_from_interval as _circ_xerr

from .posthoc import (
    alignment_response,
    group_summary_stats,
    observed_alignment_bins,
    ppc_bootstrap_stats,
    summary_stats,
)

#: Publication figures for this study live in
#: <repo>/figures/zebra/, anchored on this file's location so the output does
#: not depend on the kernel cwd (the notebook may run from notebooks/ or from
#: the repository root).
FIG_DIR = Path(__file__).resolve().parents[2] / "figures" / "zebra"

TICK_LEN = 3
TICK_W = 0.6
AX_LW = 0.6
FONT_SZ = 7

_EXTRA_RC = {
    # Math text (e.g. rad$^{-1}$) in the figure font, not DejaVu.
    "mathtext.fontset": "custom", "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic", "mathtext.default": "regular",
    # Name a calligraphic font too: its default ("cursive") is looked up
    # when the custom fontset loads, and logs a findfont message when no
    # cursive font is installed. No figure uses \mathcal.
    "mathtext.cal": "Arial:italic",
    "font.size": FONT_SZ,
    "axes.labelsize": FONT_SZ,
    "axes.titlesize": FONT_SZ,
    "legend.fontsize": FONT_SZ,
    "xtick.labelsize": FONT_SZ,
    "ytick.labelsize": FONT_SZ,
    "axes.linewidth": AX_LW,
    "xtick.major.width": TICK_W,
    "ytick.major.width": TICK_W,
    "xtick.major.size": TICK_LEN,
    "ytick.major.size": TICK_LEN,
}


def set_style():
    """Consistent figure style across the notebook (the shared house
    convention from ``unwrap.plots`` plus the study's small type additions;
    figures under ``FIG_DIR``)."""
    _plots.set_style(FIG_DIR, _EXTRA_RC)


_CB = sns.color_palette("colorblind")
PRE_COLOR = _CB[1]  # orange
POST_COLOR = _CB[4]  # purple

# Marker scheme.
PRE_MARK = "s"  # square
POST_MARK = "o"  # circle

MARKER_SHRINK = 0.70
SCALE_S = MARKER_SHRINK**2

S_GROUP_POLAR = 18 * SCALE_S
S_GROUP_ALIGN = 22 * SCALE_S
S_EMP_POLAR = 8 * SCALE_S
S_INDIV_POINTS = 8 * SCALE_S

LEGEND_MS = 5 * MARKER_SHRINK


def _save(fig, save, save_path):
    """Write ``fig`` to ``save_path`` (a repo-relative path such as
    ``figures/zebra/x.pdf``) through the house two-res saver. The file
    format follows the path's suffix."""
    if not save:
        return
    _plots.save_by_path(fig, FIG_DIR, save_path)


def _tight_layout(fig):
    """``fig.tight_layout()`` without the benign 'Axes are not compatible'
    UserWarning: this grid carries inset/twin axes that tight_layout skips
    around, so the layout is correct and the warning is noise the published
    notebook should not surface."""
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message="This figure includes Axes that are not compatible with "
                    "tight_layout",
            category=UserWarning)
        fig.tight_layout()



def _restore_ticks(ax):
    _plots.tick_style(ax, width=TICK_W, length=TICK_LEN)


def _despine(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(AX_LW)
    _restore_ticks(ax)


# ---------------------------------------------------------------------------
# Figure 1: 2x2 posterior summary (group/individual, direction/concentration)
# ---------------------------------------------------------------------------
def plot_summary(idata, df_blocks, *, save=True,
                 save_path="figures/zebra/zebra_main_summary.pdf"):
    """Two-by-two posterior summary: group-level mean direction (polar KDE),
    group-level alignment (mean R with 90% HDI), individual-level mean
    directions (polar KDE per track plus empirical dots), and individual-level
    concentration (paired means with 90% HDIs). Pre is orange, post is
    purple.

    The per-draw per-track quantities, KDE radii, alignment, concentration
    means and HDIs are all computed here from the fit result via
    :func:`posthoc.summary_stats`, so the notebook cell is a single
    call.
    """
    prep = summary_stats(idata, df_blocks)
    nT = prep["nT"]
    theta = prep["theta"]
    r_dot = 2.25
    rmax = 2.5
    FIG_W, FIG_H = 3.2, 4.1
    fig = plt.figure(figsize=(FIG_W, FIG_H))
    gs = fig.add_gridspec(2, 2, wspace=0.7, hspace=0.70)

    ax_mu_group = fig.add_subplot(gs[0, 0], projection="polar")
    ax_R_group = fig.add_subplot(gs[0, 1])
    ax_mu_ind = fig.add_subplot(gs[1, 0], projection="polar")
    ax_R_ind = fig.add_subplot(gs[1, 1])

    # --- polar formatting ---
    def style_polar(ax):
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        ax.set_rlim(0, rmax)
        ax.set_rticks([1.0, 2.0])
        ax.set_yticklabels(["0", "1.0"], color="black")
        ax.grid(True, color="0.25", linewidth=0.55, alpha=0.65)
        ax.spines["polar"].set_visible(False)
        ax.tick_params(axis="x", which="major", labelsize=7, pad=0, colors="black")
        ax.tick_params(axis="y", which="major", labelsize=6, pad=0, colors="black")

    style_polar(ax_mu_group)
    style_polar(ax_mu_ind)

    # (1) Group-level mean direction (polar)
    ax_mu_group.plot(theta, prep["r_group_pre"], color=PRE_COLOR, lw=1.6)
    ax_mu_group.plot(theta, prep["r_group_post"], color=POST_COLOR, lw=1.6)
    ax_mu_group.scatter(prep["mu_group_pre_mean"], r_dot, s=S_GROUP_POLAR,
                        color=PRE_COLOR, marker=PRE_MARK, zorder=5)
    ax_mu_group.scatter(prep["mu_group_post_mean"], r_dot, s=S_GROUP_POLAR,
                        color=POST_COLOR, marker=POST_MARK, zorder=5)
    ax_mu_group.set_title("Group-level\nmean direction", pad=10)

    # (2) Group alignment (vertical)
    x_pre, x_post = 0, 1
    m_pre = prep["R_group_pre_mean"]
    lo_pre, hi_pre = prep["R_group_pre_lo"], prep["R_group_pre_hi"]
    m_post = prep["R_group_post_mean"]
    lo_post, hi_post = prep["R_group_post_lo"], prep["R_group_post_hi"]

    ax_R_group.vlines(x_pre, lo_pre, hi_pre, color=PRE_COLOR, lw=1.4, alpha=0.95, zorder=2)
    ax_R_group.vlines(x_post, lo_post, hi_post, color=POST_COLOR, lw=1.4, alpha=0.95, zorder=2)
    ax_R_group.scatter([x_pre], [m_pre], s=S_GROUP_ALIGN, color=PRE_COLOR, marker=PRE_MARK, zorder=3)
    ax_R_group.scatter([x_post], [m_post], s=S_GROUP_ALIGN, color=POST_COLOR, marker=POST_MARK, zorder=3)

    ax_R_group.set_xlim(-0.5, 1.5)
    ax_R_group.set_xticks([x_pre, x_post])
    ax_R_group.set_xticklabels(["Pre", "Post"])
    ax_R_group.set_ylim(0, 1.0)
    ax_R_group.set_yticks([0.0, 0.5, 1.0])
    ax_R_group.set_ylabel("Mean resultant length")
    ax_R_group.set_title("Group-level alignment", pad=20)
    _despine(ax_R_group)
    _restore_ticks(ax_R_group)

    # (3) Individual-level mean directions (polar)
    for j in range(nT):
        ax_mu_ind.plot(theta, prep["r_ind_pre"][j], color=PRE_COLOR, lw=0.8, alpha=0.5)
        ax_mu_ind.plot(theta, prep["r_ind_post"][j], color=POST_COLOR, lw=0.8, alpha=0.5)
    for m_pre, m_post in zip(prep["emp_mu_pre"], prep["emp_mu_post"]):
        if not np.isnan(m_pre):
            ax_mu_ind.scatter(m_pre, r_dot, s=S_EMP_POLAR, color=PRE_COLOR,
                              marker=PRE_MARK, alpha=1.0, zorder=5)
        if not np.isnan(m_post):
            ax_mu_ind.scatter(m_post, r_dot, s=S_EMP_POLAR, color=POST_COLOR,
                              marker=POST_MARK, alpha=1.0, zorder=5)
    ax_mu_ind.set_title("Individual-level\nmean direction", pad=10)

    # (4) Individual concentration (paired means + 90% HDIs)
    rng = np.random.default_rng(123)
    delta = rng.normal(0.0, 0.15, size=nT)
    x_pre = 0.0 + delta
    x_post = 1.0 + delta
    for j in range(nT):
        ax_R_ind.plot([x_pre[j], x_post[j]], [prep["R_ind_pre_mean"][j], prep["R_ind_post_mean"][j]],
                      color="k", lw=0.8, alpha=1.0, zorder=0)
    for j in range(nT):
        lo, hi = prep["R_ind_pre_hdi"][j]
        ax_R_ind.vlines(x_pre[j], lo, hi, color=PRE_COLOR, lw=0.8, alpha=1.0, zorder=1)
        ax_R_ind.scatter(x_pre[j], prep["R_ind_pre_mean"][j], s=S_INDIV_POINTS,
                         color=PRE_COLOR, marker=PRE_MARK, zorder=2)
    for j in range(nT):
        lo, hi = prep["R_ind_post_hdi"][j]
        ax_R_ind.vlines(x_post[j], lo, hi, color=POST_COLOR, lw=0.8, alpha=1.0, zorder=1)
        ax_R_ind.scatter(x_post[j], prep["R_ind_post_mean"][j], s=S_INDIV_POINTS,
                         color=POST_COLOR, marker=POST_MARK, zorder=2)

    ax_R_ind.set_xlim(-0.5, 1.5)
    ax_R_ind.set_xticks([0, 1])
    ax_R_ind.set_xticklabels(["Pre", "Post"])
    ax_R_ind.set_ylim(0, 1.0)
    ax_R_ind.set_yticks([0.0, 0.5, 1.0])
    ax_R_ind.set_ylabel("Mean resultant length")
    ax_R_ind.set_title("Individual level:\nalignment", pad=12)
    _despine(ax_R_ind)

    _restore_ticks(ax_R_group)
    _restore_ticks(ax_R_ind)

    # Legend (compact, no overlap)
    handles = [
        Line2D([0], [0], color=PRE_COLOR, lw=1.6, marker=PRE_MARK,
               markersize=LEGEND_MS, label="Pre"),
        Line2D([0], [0], color=POST_COLOR, lw=1.6, marker=POST_MARK,
               markersize=LEGEND_MS, label="Post"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=True,
               bbox_to_anchor=(0.5, 0.01), columnspacing=1.2, handletextpad=0.6)

    _tight_layout(fig)
    _save(fig, save, save_path)
    return fig


# ---------------------------------------------------------------------------
# Figure 2: supplemental PPC - bootstrap (data) vs posterior (model).
# ---------------------------------------------------------------------------


def plot_ppc(idata, model, df_blocks, *, save=True,
             save_path="figures/zebra/zebra_ppc_bootstrap_vs_posterior.pdf"):
    """Supplemental PPC figure comparing a nonparametric bootstrap of the data
    against the model posterior, for group mean direction, group alignment,
    and per-track mean direction and concentration, pre vs post.

    The bootstrap resampling, the per-observation response parameters (read
    from the PyMC graph, see :func:`posthoc.ppc_bootstrap_stats`) and
    every 90% HDI summary are computed here, so the notebook cell is a
    single call.
    """
    prep = ppc_bootstrap_stats(idata, model, df_blocks)
    tracks = prep["tracks"]
    nT = prep["nT"]
    mu_tbl = prep["mu_tbl"]
    R_tbl = prep["R_tbl"]

    fig_w = 8.8
    fig_h = max(3.4, 0.28 * nT + 2.2)
    bottom_ratio = max(1.2, 0.55 + 0.05 * nT)

    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = fig.add_gridspec(2, 4, height_ratios=[0.55, bottom_ratio],
                          wspace=0.45, hspace=0.38)

    ax_g_mu = fig.add_subplot(gs[0, 0:2])
    ax_g_R = fig.add_subplot(gs[0, 2:4])
    ax_mu_pre = fig.add_subplot(gs[1, 0])
    ax_mu_post = fig.add_subplot(gs[1, 1])
    ax_R_pre = fig.add_subplot(gs[1, 2])
    ax_R_post = fig.add_subplot(gs[1, 3])

    # panel labels (a-f): bold Arial, readable size
    PANEL_FS = 11

    def _panel_label(ax, lab, xoff=0.05):
        ax.text(xoff, 1.0, lab, transform=ax.transAxes, ha="left", va="top",
                fontsize=PANEL_FS, fontweight="bold", fontfamily="Arial",
                clip_on=False, zorder=10)

    _panel_label(ax_g_mu, "a.", 0.02)
    _panel_label(ax_g_R, "b.", 0.02)
    _panel_label(ax_mu_pre, "c.")
    _panel_label(ax_mu_post, "d.")
    _panel_label(ax_R_pre, "e.")
    _panel_label(ax_R_post, "f.")

    y_track = np.arange(nT, dtype=float)
    dy_src = 0.14

    def add_row_boxes(ax):
        ax.set_axisbelow(True)
        for y in np.arange(-0.5, nT, 1.0):
            ax.axhline(y, color="0.90", lw=0.5, zorder=0)

    for ax in (ax_mu_pre, ax_mu_post, ax_R_pre, ax_R_post):
        add_row_boxes(ax)

    # (1) group mean direction (deg)
    y_base = np.array([0.0, 1.0])  # Pre, Post
    y_boot = y_base - 0.12
    y_post = y_base + 0.12

    def _plot_group_mu_point(ax, m, lo, hi, y, color, marker, filled):
        wlo, whi = _circ_xerr(m, lo, hi)
        ax.errorbar(np.degrees(m), y, xerr=np.array([[wlo], [whi]]), fmt=marker,
                    color=color, ecolor=color, capsize=2, ms=3.2,
                    mfc=(color if filled else "white"), mec=color, mew=0.9,
                    lw=(1.2 if filled else 1.0), zorder=3)

    _plot_group_mu_point(ax_g_mu, prep["muG_pre_m_b"], prep["muG_pre_lo_b"], prep["muG_pre_hi_b"], y_boot[0], PRE_COLOR, PRE_MARK, filled=False)
    _plot_group_mu_point(ax_g_mu, prep["muG_pre_m_p"], prep["muG_pre_lo_p"], prep["muG_pre_hi_p"], y_post[0], PRE_COLOR, PRE_MARK, filled=True)
    _plot_group_mu_point(ax_g_mu, prep["muG_post_m_b"], prep["muG_post_lo_b"], prep["muG_post_hi_b"], y_boot[1], POST_COLOR, POST_MARK, filled=False)
    _plot_group_mu_point(ax_g_mu, prep["muG_post_m_p"], prep["muG_post_lo_p"], prep["muG_post_hi_p"], y_post[1], POST_COLOR, POST_MARK, filled=True)

    ax_g_mu.set_yticks(y_base)
    ax_g_mu.set_yticklabels(["Pre", "Post"])
    ax_g_mu.set_xlim(-180, 180)
    ax_g_mu.set_xticks([-180, -90, 0, 90, 180])
    ax_g_mu.set_xlabel("Group mean direction (deg)")
    ax_g_mu.set_title("Group mean direction")
    ax_g_mu.spines["top"].set_visible(False)
    ax_g_mu.spines["right"].set_visible(False)
    _restore_ticks(ax_g_mu)

    # (2) group alignment (R): Pre/Post
    rows = [
        ("Pre", PRE_COLOR, PRE_MARK, prep["R_pre_m_b"], prep["R_pre_lo_b"], prep["R_pre_hi_b"], prep["R_pre_m_p"], prep["R_pre_lo_p"], prep["R_pre_hi_p"]),
        ("Post", POST_COLOR, POST_MARK, prep["R_post_m_b"], prep["R_post_lo_b"], prep["R_post_hi_b"], prep["R_post_m_p"], prep["R_post_lo_p"], prep["R_post_hi_p"]),
    ]
    y_base2 = np.arange(len(rows), dtype=float)
    y_boot2 = y_base2 - 0.12
    y_post2 = y_base2 + 0.12

    for i, (lab, col, mark, mb, lob, hib, mp, lop, hip) in enumerate(rows):
        if np.isfinite(mb):
            ax_g_R.errorbar(mb, y_boot2[i], xerr=np.array([[mb - lob], [hib - mb]]),
                            fmt=mark, color=col, ecolor=col, capsize=2, ms=3.2,
                            mfc="white", mec=col, mew=0.9, lw=1.0, zorder=3)
        if np.isfinite(mp):
            ax_g_R.errorbar(mp, y_post2[i], xerr=np.array([[mp - lop], [hip - mp]]),
                            fmt=mark, color=col, ecolor=col, capsize=2, ms=3.2,
                            mfc=col, mec=col, mew=0.9, lw=1.2, zorder=3)

    ax_g_R.set_yticks(y_base2)
    ax_g_R.set_yticklabels([r[0] for r in rows])
    ax_g_R.set_xlim(0, 1.0)
    ax_g_R.set_xticks([0.0, 0.5, 1.0])
    ax_g_R.set_xlabel("Mean resultant length")
    ax_g_R.set_title("Group alignment")
    ax_g_R.spines["top"].set_visible(False)
    ax_g_R.spines["right"].set_visible(False)
    _restore_ticks(ax_g_R)

    # bottom panels: one condition per axis
    def _plot_mu_condition(ax, cond, cond_color, cond_marker):
        sub_b = mu_tbl[(mu_tbl["Condition"] == cond) & (mu_tbl["Source"] == "bootstrap")].set_index("Track")
        sub_p = mu_tbl[(mu_tbl["Condition"] == cond) & (mu_tbl["Source"] == "posterior")].set_index("Track")
        for j, t in enumerate(tracks):
            if t in sub_b.index:
                m = float(sub_b.loc[t, "mean"])
                lo = float(sub_b.loc[t, "low"])
                hi = float(sub_b.loc[t, "high"])
                wlo, whi = _circ_xerr(m, lo, hi)
                ax.errorbar(np.degrees(m), y_track[j] - dy_src, xerr=np.array([[wlo], [whi]]),
                            fmt=cond_marker, color=cond_color, ecolor=cond_color,
                            capsize=2, ms=2.7, mfc="white", mec=cond_color, mew=0.8, lw=0.9, zorder=3)
            if t in sub_p.index:
                m = float(sub_p.loc[t, "mean"])
                lo = float(sub_p.loc[t, "low"])
                hi = float(sub_p.loc[t, "high"])
                wlo, whi = _circ_xerr(m, lo, hi)
                ax.errorbar(np.degrees(m), y_track[j] + dy_src, xerr=np.array([[wlo], [whi]]),
                            fmt=cond_marker, color=cond_color, ecolor=cond_color,
                            capsize=2, ms=2.7, mfc=cond_color, mec=cond_color, mew=0.8, lw=1.0, zorder=3)

    def _plot_R_condition(ax, cond, cond_color, cond_marker):
        sub_b = R_tbl[(R_tbl["Condition"] == cond) & (R_tbl["Source"] == "bootstrap")].set_index("Track")
        sub_p = R_tbl[(R_tbl["Condition"] == cond) & (R_tbl["Source"] == "posterior")].set_index("Track")
        for j, t in enumerate(tracks):
            if t in sub_b.index:
                m = float(sub_b.loc[t, "mean"])
                lo = float(sub_b.loc[t, "low"])
                hi = float(sub_b.loc[t, "high"])
                ax.errorbar(m, y_track[j] - dy_src, xerr=np.array([[m - lo], [hi - m]]),
                            fmt=cond_marker, color=cond_color, ecolor=cond_color,
                            capsize=2, ms=2.7, mfc="white", mec=cond_color, mew=0.8, lw=0.9, zorder=3)
            if t in sub_p.index:
                m = float(sub_p.loc[t, "mean"])
                lo = float(sub_p.loc[t, "low"])
                hi = float(sub_p.loc[t, "high"])
                ax.errorbar(m, y_track[j] + dy_src, xerr=np.array([[m - lo], [hi - m]]),
                            fmt=cond_marker, color=cond_color, ecolor=cond_color,
                            capsize=2, ms=2.7, mfc=cond_color, mec=cond_color, mew=0.8, lw=1.0, zorder=3)

    _plot_mu_condition(ax_mu_pre, "Pre", PRE_COLOR, PRE_MARK)
    _plot_mu_condition(ax_mu_post, "Post", POST_COLOR, POST_MARK)
    _plot_R_condition(ax_R_pre, "Pre", PRE_COLOR, PRE_MARK)
    _plot_R_condition(ax_R_post, "Post", POST_COLOR, POST_MARK)

    for ax in (ax_mu_pre, ax_mu_post, ax_R_pre, ax_R_post):
        ax.set_yticks(y_track)
        ax.invert_yaxis()
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        _restore_ticks(ax)

    ax_mu_pre.set_yticklabels(tracks)
    ax_mu_post.set_yticklabels([""] * nT)
    ax_R_pre.set_yticklabels([""] * nT)
    ax_R_post.set_yticklabels([""] * nT)

    ax_mu_pre.set_xlim(-220, 220)
    ax_mu_post.set_xlim(-220, 220)
    ax_mu_pre.set_xticks([-180, -90, 0, 90, 180])
    ax_mu_post.set_xticks([-180, -90, 0, 90, 180])

    ax_R_pre.set_xlim(0, 1.0)
    ax_R_post.set_xlim(0, 1.0)
    ax_R_pre.set_xticks([0.0, 0.5, 1.0])
    ax_R_post.set_xticks([0.0, 0.5, 1.0])

    def _pair_xlabel(fig, ax_left, ax_right, text, y_pad=0.045):
        pL = ax_left.get_position()
        pR = ax_right.get_position()
        x = 0.5 * (pL.x0 + pR.x1)
        y = min(pL.y0, pR.y0) - y_pad
        fig.text(x, y, text, ha="center", va="top")

    ax_mu_pre.set_xlabel("")
    ax_mu_post.set_xlabel("")
    ax_R_pre.set_xlabel("")
    ax_R_post.set_xlabel("")

    _pair_xlabel(fig, ax_mu_pre, ax_mu_post, "Mean direction (deg)", y_pad=0.045)
    _pair_xlabel(fig, ax_R_pre, ax_R_post, "Mean resultant length", y_pad=0.045)

    def _pair_label(ax_left, ax_right, text, y_pad=0.006):
        pL = ax_left.get_position()
        pR = ax_right.get_position()
        x = 0.5 * (pL.x0 + pR.x1)
        y = max(pL.y1, pR.y1) + y_pad
        fig.text(x, y, text, ha="center", va="bottom")

    _pair_label(ax_mu_pre, ax_mu_post, "Individual mean direction")
    _pair_label(ax_R_pre, ax_R_post, "Individual concentration")

    legend_handles = [
        Line2D([0], [0], marker="o", linestyle="none", color="k",
               markerfacecolor="white", markeredgecolor="k", markeredgewidth=0.9,
               markersize=4.2, label="Bootstrap (data)"),
        Line2D([0], [0], marker="o", linestyle="none", color="k",
               markerfacecolor="k", markeredgecolor="k", markeredgewidth=0.9,
               markersize=4.2, label="Posterior (model)"),
        Line2D([0], [0], color=PRE_COLOR, lw=1.5, marker=PRE_MARK, markersize=5, label="Pre"),
        Line2D([0], [0], color=POST_COLOR, lw=1.5, marker=POST_MARK, markersize=5, label="Post"),
    ]
    fig.legend(handles=legend_handles, loc="lower center", ncol=4, frameon=True,
               bbox_to_anchor=(0.5, -0.01), columnspacing=1.2, handletextpad=0.6)

    _save(fig, save, save_path)
    return fig


# ---------------------------------------------------------------------------
# Escape-response map figure (the map section of zebra_group_escape.ipynb).
#
# Group trajectories plus the focal animal's body-orientation arrows drawn
# on the aerial orthomosaic crop. Data comes from the loaders in
# ``unwrap.datasets`` (``load_zebra_group_escape_mosaic`` for the backdrop,
# ``load_zebra_group_escape_postures`` for positions, ``load_zebra_group_escape_raw`` for
# the per-frame bearings); everything is plotted as recorded -- no
# smoothing anywhere. Arrow fills follow the house pre/post palette
# (orange pre-stimulus, purple post-stimulus).
# ---------------------------------------------------------------------------


def _save_map(fig, save, save_path, verbose=True):
    """Write ``fig`` under ``figures/zebra/`` (house two-res saver)."""
    if not save:
        return
    _plots.save_by_path(fig, FIG_DIR, save_path, verbose=verbose)


def frames_every_distance_greedy(x, y, spacing_m, *, start_offset_m=0.0):
    """Pick frame indices at ~fixed straight-line spacing (greedy walk).

    Start at the first valid (non-NaN) sample; walk forward and place a
    point whenever the straight-line distance from the last anchor exceeds
    the threshold -- ``start_offset_m`` for the first placement,
    ``spacing_m`` thereafter. A NaN gap re-anchors at the next valid frame.
    Returns indices into ``x``/``y``.
    """
    x = np.asarray(x)
    y = np.asarray(y)
    assert x.ndim == y.ndim == 1 and x.shape == y.shape
    spacing_m = float(spacing_m)
    start_offset_m = float(start_offset_m)
    if spacing_m <= 0:
        raise ValueError("spacing_m must be > 0")

    n = x.size
    valid = np.isfinite(x) & np.isfinite(y)
    out = []

    i = 0
    while i < n and not valid[i]:
        i += 1
    if i >= n:
        return np.array([], dtype=int)

    anchor = i
    threshold = start_offset_m
    placed_any = False

    i += 1
    while i < n:
        if not valid[i]:
            i += 1
            while i < n and not valid[i]:
                i += 1
            if i >= n:
                break
            anchor = i
            threshold = start_offset_m if not placed_any else spacing_m
            i += 1
            continue

        dx = x[i] - x[anchor]
        dy = y[i] - y[anchor]
        dist = (dx * dx + dy * dy) ** 0.5
        if dist >= threshold:
            out.append(i)
            anchor = i
            placed_any = True
            threshold = spacing_m
            i += 1
        else:
            i += 1

    return np.array(out, dtype=int)


def _decimate_points(x, y, spacing_m):
    """Greedy distance decimation of trajectory vertices.

    Keeps the first and last valid position and walks forward placing a
    vertex whenever the straight-line distance from the last kept vertex
    reaches ``spacing_m``. The composite figure's export needs only
    panel-scale vertices (one meter is ~2.3 points in the published
    350-point map panel), and this matplotlib's SVG backend emits one
    element per collection segment. NaN runs never select vertices; the
    segment builder downstream joins across them exactly as with the
    strided frames.
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    valid = np.isfinite(x) & np.isfinite(y)
    idx = np.flatnonzero(valid)
    if idx.size < 2:
        return idx
    out = [int(idx[0])]
    ax_, ay_ = x[idx[0]], y[idx[0]]
    s2 = float(spacing_m) ** 2
    for i in idx[1:-1]:
        dx, dy = x[i] - ax_, y[i] - ay_
        if dx * dx + dy * dy >= s2:
            out.append(int(i))
            ax_, ay_ = x[i], y[i]
    out.append(int(idx[-1]))
    return np.asarray(out, dtype=int)


def add_scale_bar_dual(
    ax,
    total_length_m=20.0,
    n_segments=2,
    segment_colors=("white", "black"),
    segment_height_pt=8,
    edgecolor="black",
    edgewidth=0.8,
    label=True,
    label_above=False,
    label_kwargs=None,
    ax_xy=(0.95, 0.08),
    offset_pt=(0, -41),
    align="right",
    direction="left",
    pad_text_pt=4,
):
    """Two-tone horizontal scale bar with a length in METERS (data units).

    Placement uses axes coords plus a point offset; the bar is drawn as
    rectangles in data coordinates.
    """
    if label_kwargs is None:
        label_kwargs = dict(color="black", fontsize=10, ha="center", va="top")

    base = offset_copy(ax.transAxes, fig=ax.figure, x=offset_pt[0],
                       y=offset_pt[1], units="points")
    x_disp, y_disp = base.transform(ax_xy)
    x_anchor, y_anchor = ax.transData.inverted().transform((x_disp, y_disp))

    seg_len = total_length_m / float(max(n_segments, 1))
    if direction == "left":
        x0 = x_anchor if align == "left" else x_anchor - total_length_m
    elif direction == "right":
        if align == "right":
            x0 = x_anchor - total_length_m
        else:
            x0 = x_anchor
    else:
        raise ValueError("direction must be 'left' or 'right'")
    xdir = +1

    # height in points -> data units
    fig_dpi = ax.figure.dpi
    _, axpix_h = ax.figure.get_size_inches() * fig_dpi
    y_min, y_max = ax.get_ylim()
    pt_to_data_y = (y_max - y_min) / axpix_h
    half_h = 0.5 * segment_height_pt * pt_to_data_y
    yb, yt = y_anchor - half_h, y_anchor + half_h

    colors = (segment_colors *
              ((n_segments + len(segment_colors) - 1) // len(segment_colors))
              )[:n_segments]
    for i in range(n_segments):
        xa = x0 + xdir * (i * seg_len)
        xb = x0 + xdir * ((i + 1) * seg_len)
        ax.add_patch(plt.Rectangle(
            (min(xa, xb), yb), abs(xb - xa), yt - yb,
            facecolor=colors[i], edgecolor=edgecolor, linewidth=edgewidth,
            zorder=5))

    if label:
        x_center = x0 + xdir * (total_length_m / 2.0)
        txt = ax.text(x_center, y_anchor, f"{int(total_length_m)} m",
                      **label_kwargs)
        dy = pad_text_pt if label_above else -pad_text_pt
        txt.set_transform(offset_copy(ax.transData, fig=ax.figure, x=0,
                                      y=dy, units="points"))


def add_compass(
    ax,
    ax_xy=(0.92, 0.18),
    offset_pt=(0, -95),
    arrow_len_pt=42,
    head_width_pt=12,
    head_length_pt=14,
    tail_width_pt=2.5,
    color="black",
    edgecolor="black",
    edgewidth=1.0,
    alpha=1.0,
    draw_N=True,
    N_fontsize=12,
    N_offset_pt=(0, 4),
):
    """North arrow drawn in AXES coordinates (stays upright, fixed size)."""
    base = offset_copy(ax.transAxes, fig=ax.figure, x=offset_pt[0],
                       y=offset_pt[1], units="points")
    fig_dpi = ax.figure.dpi
    _, axpix_h = ax.figure.get_size_inches() * fig_dpi
    dy_axes = arrow_len_pt / axpix_h

    x_axes, y_axes = ax_xy
    style = ArrowStyle.Simple(head_length=head_length_pt,
                              head_width=head_width_pt,
                              tail_width=tail_width_pt)
    patch = FancyArrowPatch((x_axes, y_axes), (x_axes, y_axes + dy_axes),
                            arrowstyle=style, mutation_scale=1.0,
                            linewidth=edgewidth, edgecolor=edgecolor,
                            facecolor=color, alpha=alpha, joinstyle="miter",
                            capstyle="butt", zorder=6)
    patch.set_transform(base)
    ax.add_patch(patch)

    if draw_N:
        tx = ax.text(x_axes, y_axes + dy_axes, "N", transform=ax.transAxes,
                     ha="center", va="bottom", fontsize=N_fontsize,
                     color=color, zorder=6)
        tx.set_transform(offset_copy(
            ax.transAxes, fig=ax.figure,
            x=N_offset_pt[0] + offset_pt[0], y=N_offset_pt[1] + offset_pt[1],
            units="points"))


def draw_escape_map(
    ax,
    img,
    extent,
    pos,
    bearings,
    focal_track,
    *,
    other_color="white", other_alpha=0.7, other_lw=0.8, other_stride=1,
    focal_line_color="black", focal_lw=2.2, focal_stride=1,
    arrow_mode="distance",
    decimate_m=None,
    fps=30.0,
    arrow_every_s=20.0,
    arrows_every_m=5.0,
    arrows_start_offset_m=0.0,
    arrow_length=12.0,
    tail_width_pt=1.2, head_width_pt=6.0, head_length_pt=7.5,
    arrow_shrink_pt=2.0,
    arrow_pre_color=None, arrow_post_color=None, arrow_alpha=0.85,
    arrow_edge_color="black", arrow_edge_width=0.7, arrow_edge_alpha=0.95,
    arrow_zorder=4.0,
    frame_max=None,
):
    """Draw one escape-response map panel onto an existing axes.

    The aerial mosaic backdrop, the group's non-focal trajectories, the
    focal animal's trajectory, and its orientation arrows are drawn onto
    ``ax``. The standalone wrapper :func:`plot_escape_map` creates the
    axes, adds the legend, scale bar and compass
    (:func:`_finish_escape_map`) and exports; callers that embed the map
    panel in a larger composite figure call this directly instead.

    Parameters
    ----------
    ax
        The axes to draw on (the mosaic fills it via ``imshow``).
    img, extent
        RGBA mosaic crop (``H, W, 4`` uint8) and its ``(left, right,
        bottom, top)`` extent in UTM 37N meters, from
        :func:`unwrap.datasets.load_zebra_group_escape_mosaic`.
    pos
        Posture positions from :func:`unwrap.datasets.load_zebra_group_escape_postures`
        (columns ``frame``, ``track_number``, ``kp0_x``, ``kp0_y``, ...);
        keypoint 0 (the animal centre) is drawn as the trajectory.
    bearings
        Per-frame bearings from :func:`unwrap.datasets.load_zebra_group_escape_raw`
        (columns ``track_number``, ``frame``, ``compass_bearing``,
        ``pre_scare``).
    focal_track
        ``track_number`` to draw black with orientation arrows; all other
        tracks in the mosaic window become the faint background group.
    arrow_mode
        ``"distance"`` places arrows every ``arrows_every_m`` meters of
        straight-line travel; ``"time"`` every ``arrow_every_s`` seconds at
        ``fps`` video frames per second.
    frame_max
        Optional inclusive frame cap (recorded footage extends slightly
        past the usable tracking, e.g. the published panels use 90698).
    decimate_m
        Optional vertex spacing in meters. When set, both trajectory
        layers are drawn from the greedy distance-decimated vertices
        of :func:`_decimate_points` (it overrides the strided-frame
        decimation); the composite figure's vector export only needs
        panel-scale vertices, since the SVG backend emits one element
        per collection segment.

    Arrow fills are the house pre/post colors unless overridden.
    """
    if arrow_pre_color is None:
        arrow_pre_color = PRE_COLOR
    if arrow_post_color is None:
        arrow_post_color = POST_COLOR

    def _line_segments(x, y, piece=None):
        # ``piece`` (the ``segment`` column of data.mask_glitches)
        # keeps lines from bridging a tracking jump.
        x = np.asarray(x)
        y = np.asarray(y)
        keep = np.isfinite(x) & np.isfinite(y)
        x, y = x[keep], y[keep]
        if x.size < 2:
            return np.zeros((0, 2, 2))
        pts = np.column_stack([x, y])
        out = np.stack([pts[:-1], pts[1:]], axis=1)
        if piece is not None:
            piece = np.asarray(piece)[keep]
            out = out[piece[:-1] == piece[1:]]
        return out

    has_piece = "segment" in pos.columns

    left, right, bottom, top = extent

    # ---- focal positions, indexed by frame ----
    focal = pos.loc[pos["track_number"] == focal_track].sort_values("frame")
    focal_x = focal["kp0_x"].to_numpy(float)
    focal_y = focal["kp0_y"].to_numpy(float)
    focal_frame = focal["frame"].to_numpy(int)
    focal_piece = focal["segment"].to_numpy(int) if has_piece else np.zeros(len(focal), int)
    if frame_max is not None:
        clip = focal_frame <= int(frame_max)
        focal_x, focal_y, focal_frame = focal_x[clip], focal_y[clip], focal_frame[clip]
        focal_piece = focal_piece[clip]

    ax.imshow(img, extent=(left, right, bottom, top), origin="upper")

    # ---- non-focal trajectories (faint context) ----
    other_stride = max(int(other_stride), 1)
    segs = []
    for tg, g in pos.groupby("track_number", sort=False):
        if tg == focal_track:
            continue
        g = g.sort_values("frame")
        if frame_max is not None:
            g = g[g["frame"] <= int(frame_max)]
        gx = g["kp0_x"].to_numpy(float)
        gy = g["kp0_y"].to_numpy(float)
        gp = g["segment"].to_numpy(int) if has_piece else np.zeros(len(g), int)
        if decimate_m is None:
            gx, gy, gp = gx[::other_stride], gy[::other_stride], gp[::other_stride]
        else:
            sel = _decimate_points(gx, gy, decimate_m)
            gx, gy, gp = gx[sel], gy[sel], gp[sel]
        s = _line_segments(gx, gy, gp)
        if s.size:
            segs.append(s)
    if segs:
        ax.add_collection(LineCollection(
            np.concatenate(segs, axis=0), colors=other_color,
            linewidths=other_lw, alpha=other_alpha, zorder=2))

    # ---- focal trajectory ----
    focal_stride = max(int(focal_stride), 1)
    fx = focal_x[::focal_stride]
    fy = focal_y[::focal_stride]
    fp = focal_piece[::focal_stride]
    if decimate_m is not None:
        sel = _decimate_points(focal_x, focal_y, decimate_m)
        fx, fy, fp = focal_x[sel], focal_y[sel], focal_piece[sel]
    seg_focal = _line_segments(fx, fy, fp)
    if seg_focal.size:
        ax.add_collection(LineCollection(
            seg_focal, colors=focal_line_color, linewidths=focal_lw, zorder=3))

    # ---- focal bearings ----
    b = bearings.loc[bearings["track_number"] == focal_track]
    b = b[["frame", "compass_bearing", "pre_scare"]].dropna(subset=["compass_bearing"])
    if frame_max is not None:
        b = b[b["frame"] <= int(frame_max)]
    b = b.sort_values("frame").set_index("frame")

    # positions per frame for arrow anchors (frame -> row lookup)
    frame_to_row = {int(fr): r for r, fr in enumerate(focal_frame)}

    if str(arrow_mode).lower() == "time":
        step = max(int(round(arrow_every_s * fps)), 1)
        arrow_frames = b.index.to_numpy()[::step]
    elif str(arrow_mode).lower() == "distance":
        cand = frames_every_distance_greedy(
            focal_x, focal_y, spacing_m=float(arrows_every_m),
            start_offset_m=float(arrows_start_offset_m))
        arrow_frames = b.index.intersection(focal_frame[cand]).to_numpy()
    else:
        raise ValueError("arrow_mode must be 'time' or 'distance'")

    if arrow_frames.size:
        bearings_deg = b.loc[arrow_frames, "compass_bearing"].to_numpy(float)
        pre_at = b.loc[arrow_frames, "pre_scare"].to_numpy().astype(bool)
        theta = np.deg2rad((90.0 - bearings_deg) % 360.0)
        ux, vy = np.cos(theta), np.sin(theta)
        n = np.hypot(ux, vy)
        n[n == 0] = 1.0
        ux, vy = ux / n, vy / n

        arrow_style = ArrowStyle.Simple(head_length=head_length_pt,
                                        head_width=head_width_pt,
                                        tail_width=tail_width_pt)
        from matplotlib.colors import to_rgba

        for fr, u, v, is_pre in zip(arrow_frames, ux, vy, pre_at):
            r = frame_to_row.get(int(fr))
            if r is None:
                continue
            x0, y0 = focal_x[r], focal_y[r]
            patch = FancyArrowPatch(
                (x0, y0), (x0 + u * arrow_length, y0 + v * arrow_length),
                arrowstyle=arrow_style, mutation_scale=1.0,
                shrinkA=arrow_shrink_pt, shrinkB=arrow_shrink_pt,
                linewidth=arrow_edge_width, edgecolor=arrow_edge_color,
                facecolor=arrow_pre_color if is_pre else arrow_post_color,
                alpha=arrow_alpha, zorder=arrow_zorder, joinstyle="miter",
                capstyle="butt")
            if arrow_edge_alpha is not None and arrow_edge_alpha != arrow_alpha:
                patch.set_edgecolor(to_rgba(arrow_edge_color, arrow_edge_alpha))
            ax.add_patch(patch)


def plot_escape_map(
    img,
    extent,
    pos,
    bearings,
    focal_track,
    *,
    other_color="white", other_alpha=0.7, other_lw=0.8, other_stride=1,
    focal_line_color="black", focal_lw=2.2, focal_stride=1,
    arrow_mode="distance",
    fps=30.0,
    arrow_every_s=20.0,
    arrows_every_m=5.0,
    arrows_start_offset_m=0.0,
    arrow_length=12.0,
    tail_width_pt=1.2, head_width_pt=6.0, head_length_pt=7.5,
    arrow_pre_color=None, arrow_post_color=None, arrow_alpha=0.85,
    arrow_edge_color="black", arrow_edge_width=0.7, arrow_edge_alpha=0.95,
    arrow_zorder=4.0,
    frame_max=None,
    xlim=None, ylim=None, title=None,
    figsize=(10, 10),
    save=True,
    save_path="figures/zebra/escape_map.pdf",
    verbose=True,
):
    """Standalone escape-response map panel.

    Creates the figure and axes, draws via :func:`draw_escape_map`, adds
    the legend, scale bar and compass (:func:`_finish_escape_map`) and
    exports through the house two-res saver under ``FIG_DIR``
    (``verbose=False`` saves without printing the path). See
    :func:`draw_escape_map` for the panel parameters.
    """
    if arrow_pre_color is None:
        arrow_pre_color = PRE_COLOR
    if arrow_post_color is None:
        arrow_post_color = POST_COLOR
    fig, ax = plt.subplots(figsize=figsize)
    # An aerial photograph under thousands of track segments: an inline SVG
    # would be about 100 MB, so the notebook shows a 2x JPEG instead (about
    # 0.6 MB, smaller than the old 1x PNG). The saved PDF is unchanged.
    fig.unwrap_raster = "jpeg"
    draw_escape_map(
        ax, img, extent, pos, bearings, focal_track,
        other_color=other_color, other_alpha=other_alpha, other_lw=other_lw,
        other_stride=other_stride, focal_line_color=focal_line_color,
        focal_lw=focal_lw, focal_stride=focal_stride, arrow_mode=arrow_mode,
        fps=fps, arrow_every_s=arrow_every_s, arrows_every_m=arrows_every_m,
        arrows_start_offset_m=arrows_start_offset_m, arrow_length=arrow_length,
        tail_width_pt=tail_width_pt, head_width_pt=head_width_pt,
        head_length_pt=head_length_pt, arrow_pre_color=arrow_pre_color,
        arrow_post_color=arrow_post_color, arrow_alpha=arrow_alpha,
        arrow_edge_color=arrow_edge_color,
        arrow_edge_width=arrow_edge_width, arrow_edge_alpha=arrow_edge_alpha,
        arrow_zorder=arrow_zorder, frame_max=frame_max,
    )
    _finish_escape_map(ax, extent, xlim, ylim, title, focal_line_color,
                       focal_lw, other_color, arrow_pre_color, arrow_post_color)
    _save_map(fig, save, save_path, verbose=verbose)
    return fig


def _finish_escape_map(ax, extent, xlim, ylim, title, focal_line_color,
                       focal_lw, other_color, arrow_pre_color, arrow_post_color,
                       *, tight_layout=True,
                       legend_anchor=(0.02, 0.5), fancybox=False,
                       framealpha=0.9, scale_bar=True, compass=True,
                       legend_loc="center left", legend_arrow_size=8,
                       legend_arrow_edge_width=None,
                       period_labels=("Pre-stimulus", "Post-stimulus")):
    """Equal aspect, panel limits, legend, scale bar and compass.

    ``tight_layout`` runs ``plt.tight_layout()`` on the current figure at
    the end (keep it on for the standalone panel; turn it off when the
    map is one panel of a composite figure). ``legend_anchor`` /
    ``fancybox`` / ``framealpha`` tune the legend box (the defaults are
    the standalone panel's); ``scale_bar`` and ``compass`` turn the house
    scale bar and north arrow on and off (composite figures may draw
    their own).
    """
    ax.set_aspect("equal", adjustable="box")
    if title:
        ax.set_title(title)
    ax.set_xlim(sorted(xlim) if xlim is not None else (extent[0], extent[1]))
    ax.set_ylim(sorted(ylim) if ylim is not None else (extent[2], extent[3]))

    handles = [
        Line2D([], [], color=focal_line_color, lw=focal_lw, label="Focal"),
        Line2D([], [], color=str(other_color), lw=2.4, alpha=1.0,
               label="Neighbors"),
        Line2D([], [], color=arrow_pre_color, marker=">", lw=0,
               ms=legend_arrow_size, mew=legend_arrow_edge_width,
               label=period_labels[0]),
        Line2D([], [], color=arrow_post_color, marker=">", lw=0,
               ms=legend_arrow_size, mew=legend_arrow_edge_width,
               label=period_labels[1]),
    ]
    ax.legend(handles=handles, loc=legend_loc, bbox_to_anchor=legend_anchor,
              frameon=True, framealpha=framealpha, facecolor="lightgrey",
              fancybox=fancybox)

    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.set_xticks([])
    ax.set_yticks([])

    if scale_bar:
        add_scale_bar_dual(ax, total_length_m=20, n_segments=2,
                           segment_colors=("white", "black"), segment_height_pt=8,
                           edgewidth=0.8, ax_xy=(0.97, 0.10), align="right",
                           direction="left", label=True, label_above=False)
    if compass:
        add_compass(ax, ax_xy=(0.92, 0.18), arrow_len_pt=42, head_width_pt=12,
                    head_length_pt=14, tail_width_pt=2.5, color="black",
                    edgecolor="black", edgewidth=1.0, draw_N=True, N_fontsize=12,
                    N_offset_pt=(0, 4))
    if tight_layout:
        plt.tight_layout()


# ---------------------------------------------------------------------------
# Group-response models: model comparison and the alignment effect
# ---------------------------------------------------------------------------
ESTIMATE_COLOR = _CB[0]       # posterior estimates (blue of the same palette)
OBS_COLOR = "#3a3a3a"        # observations (house dark grey)


#: Display names of the models (``posthoc.MODELS`` keys, which also
#: name the fit caches, stay as they are).
MODEL_LABELS = {"Approach only": "Approach only", "Self": "+ Focal speed",
                "+ neighbor speed": "+ Neighbor speed",
                "+ others' motion": "+ Neighbor distance",
                "+ neighbor alignment": "+ Neighbor alignment"}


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


def _dag_icon(ax, key, color):
    """A small vector glyph for one DAG node, drawn in ``[-1, 1]^2`` on ``ax``."""
    from matplotlib.patches import Circle, FancyArrowPatch, Polygon

    lw = 0.9

    def arrow(p, q, *, both=False, scale=5.0):
        ax.add_patch(FancyArrowPatch(p, q, arrowstyle="<|-|>" if both else "-|>",
                                     mutation_scale=scale, color=color, lw=lw,
                                     shrinkA=0, shrinkB=0))

    if key == "approach":        # something closing in on a group
        arrow((-0.95, 0.0), (0.05, 0.0), scale=6.0)
        for x, y in ((0.55, 0.45), (0.8, -0.05), (0.45, -0.45)):
            ax.add_patch(Circle((x, y), 0.17, color=color, lw=0))
    elif key in ("speed", "nspeed"):   # an arrowhead with motion lines behind it
        # (neighbor speed: three small ones, the group on the move)
        for cx, cy, k in (((0.0, 0.0, 1.0),) if key == "speed" else
                          ((-0.42, 0.5, 0.56), (0.42, 0.0, 0.56), (-0.42, -0.5, 0.56))):
            ax.add_patch(Polygon([(cx + k * x, cy + k * y) for x, y in
                                  ((0.95, 0.0), (0.15, 0.55), (0.15, -0.55))],
                                 closed=True, color=color, lw=0))
            for y, x0 in ((0.4, -0.55), (0.0, -0.95), (-0.4, -0.55)):
                ax.plot([cx + k * x0, cx], [cy + k * y] * 2, color=color,
                        lw=lw * (1.0 if k == 1.0 else 0.7), solid_capstyle="round")
    elif key == "spacing":       # two animals and the gap between them
        # The animals above, the double-headed gap across the full width
        # below, so the glyph fills its box like the other icons.
        for x in (-0.72, 0.72):
            ax.add_patch(Circle((x, 0.42), 0.24, color=color, lw=0))
        ax.plot([-0.6, 0.6], [-0.38, -0.38], color=color, lw=lw * 1.3)
        for sgn in (-1, 1):      # arrowheads at both ends of the gap
            ax.add_patch(Polygon([(sgn * 0.95, -0.38), (sgn * 0.5, -0.06),
                                  (sgn * 0.5, -0.70)],
                                 closed=True, color=color, lw=0))
    elif key == "align":         # three headings pointing the same way
        for dx, dy in ((-0.55, 0.15), (0.0, -0.15), (0.55, 0.15)):
            arrow((dx - 0.22, dy - 0.7), (dx + 0.22, dy + 0.7), scale=7.0)
    elif key == "kappa":         # a peaked von Mises density on a ring
        th = np.linspace(0.0, 2 * np.pi, 361)
        c, r0 = -0.25, 0.42
        r = r0 + 0.62 * np.exp(6.0 * (np.cos(th) - 1.0))
        # zero (the neighbour direction) at the top, density outward
        ax.fill(r * np.sin(th), r * np.cos(th) + c, color=color, alpha=0.2, lw=0)
        ax.add_patch(Circle((0.0, c), r0, fill=False, ec="0.55", lw=0.6))
        ax.plot(r * np.sin(th), r * np.cos(th) + c, color=color, lw=lw)
    ax.set_xlim(-1, 1)
    ax.set_ylim(-1, 1)
    ax.set_aspect("equal")
    ax.axis("off")


def draw_dag(ax, *, fontsize=7.5, target_color="k", icons=False, icon_pt=18.0,
             response_color=None, stack_speeds=False):
    """Causal diagram of the alignment question on ``ax``.

    The approach can change speed (the zebra's own and its neighbors'),
    neighbor distance, neighbor alignment and how closely a zebra follows the group (its
    concentration ``kappa`` around the neighbor direction). The two speeds
    are joined by a dashed, double-headed edge (shared causes, no claim that
    either drives the other) inside a shaded box, which takes their common
    arrows: the data cannot separate them, so the analysis moves them as one
    mediator. The zebra's own
    speed and its neighbors' speed are common causes of alignment and
    ``kappa`` (moving animals travel straighter, and moving groups are
    aligned), and so is neighbor distance (the geometric-mean distance to the
    group mates: tighter groups align, and crowding constrains a heading),
    so the model adjusts for all three. All arrows are drawn alike. If
    alignment instead drives speed or neighbor distance (an aligned group gets moving, or
    tightens up), they are partly mediators, and adjusting for them
    understates the total effect of alignment.

    With ``icons`` each node gets a small vector glyph (``icon_pt`` points
    square) to the left of its label, inside its box. ``response_color``
    colours the heading-concentration node (box, label and glyph).
    With ``stack_speeds`` the two speeds are stacked in a column at the left
    (focal above, neighbors below, joined vertically) instead of side by side.
    """
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

    # The mediators in a row around the direct approach -> kappa arrow, with
    # alignment below it, so no arrow crosses a node.
    nodes = {"approach": (0.5, 0.94, "Approach"),
             "speed": (0.08, 0.6, "Focal\nspeed"),
             "nspeed": (0.335, 0.6, "Neighbor\nspeed"),
             "spacing": (0.915, 0.6, "Neighbor\ndistance"),
             "align": (0.67, 0.42, "Neighbor\nalignment"),
             "kappa": (0.5, 0.05, "Heading\nconcentration (κ)")}
    if stack_speeds:
        nodes["speed"] = (0.14, 0.74, "Focal\nspeed")
        nodes["nspeed"] = (0.14, 0.38, "Neighbor\nspeed")
        nodes["align"] = (0.64, 0.40, "Neighbor\nalignment")
        nodes["spacing"] = (0.915, 0.73, "Neighbor\ndistance")
    boxes = {}
    if icons:
        fig = ax.figure
        renderer = fig.canvas.get_renderer()
        bb = ax.get_window_extent(renderer)
        pt = fig.dpi / 72.0
        gap = 3.0                                 # icon-to-label gap (pt)
        pad = 0.35 * fontsize                     # box padding (pt), as round,pad=0.35
        to_ax = ax.transAxes.inverted()
    for key, (x, y, text) in nodes.items():
        color = response_color if (key == "kappa" and response_color) else "k"
        edge = response_color if (key == "kappa" and response_color) else "0.3"
        if not icons:
            t = ax.text(x, y, text, ha="center", va="center", fontsize=fontsize,
                        color=color,
                        bbox=dict(boxstyle="round,pad=0.35", fc="white",
                                  ec=edge, lw=0.8), zorder=3)
            boxes[key] = t.get_bbox_patch()
            continue
        # Label shifted right by half the icon, icon to its left, one box
        # around both (sizes in points, converted to axes fractions).
        w_icon = (icon_pt + gap) / (bb.width / pt)
        t = ax.text(x + w_icon / 2, y, text, ha="center", va="center",
                    fontsize=fontsize, color=color, zorder=3)
        tb = t.get_window_extent(renderer)
        (x0, y0), (x1, y1) = to_ax.transform([(tb.x0, tb.y0), (tb.x1, tb.y1)])
        px, py = pad / (bb.width / pt), pad / (bb.height / pt)
        ih, iw = icon_pt / (bb.height / pt), icon_pt / (bb.width / pt)
        left = x0 - w_icon
        box = FancyBboxPatch((left - px, min(y0, y - ih / 2) - py),
                             (x1 - left) + 2 * px, max(y1 - y0, ih) + 2 * py,
                             boxstyle="round,pad=0,rounding_size=%g" % (pad / (bb.width / pt)),
                             transform=ax.transAxes, fc="white", ec=edge, lw=0.8,
                             zorder=2.5, mutation_aspect=bb.width / bb.height,
                             clip_on=False)
        ax.add_patch(box)
        boxes[key] = box
        _dag_icon(ax.inset_axes([left, y - ih / 2, iw, ih], zorder=3.5, clip_on=False),
                  key, ESTIMATE_COLOR if key == "kappa" and not response_color
                  else (response_color if key == "kappa" else OBS_COLOR))

    # The shaded box around the two speeds, a node of its own for the arrows.
    ax_pt = ax.get_position().size * ax.figure.get_size_inches() * 72.0
    renderer = ax.figure.canvas.get_renderer()
    if not icons:
        ax.figure.canvas.draw()       # lays out the text boxes
    corners = np.array([ax.transAxes.inverted().transform(
        boxes[k].get_window_extent(renderer).get_points()) for k in ("speed", "nspeed")])
    (x0, y0), (x1, y1) = corners.min(axis=(0, 1)), corners.max(axis=(0, 1))
    px, py = 0.5 * fontsize / ax_pt
    nodes["speeds"] = ((x0 + x1) / 2, (y0 + y1) / 2, "")
    boxes["speeds"] = FancyBboxPatch(
        (x0 - px, y0 - py), x1 - x0 + 2 * px, y1 - y0 + 2 * py,
        boxstyle=f"round,pad=0,rounding_size={px * 1.2:g}", transform=ax.transAxes,
        fc="0.93", ec="0.7", lw=0.6, zorder=2, mutation_aspect=ax_pt[0] / ax_pt[1],
        clip_on=False)
    ax.add_patch(boxes["speeds"])

    def arrow(a, b, *, color="k", lw=0.9, ls="-", rad=0.0):
        # Clip each arrow at the two node boxes so heads land on the edges
        # (drawn above the boxes, after their outlines are laid out).
        (x0, y0, _), (x1, y1, _) = nodes[a], nodes[b]
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>",
                                     mutation_scale=fontsize * 1.3, color=color,
                                     lw=lw, ls=ls, patchA=boxes[a], patchB=boxes[b],
                                     shrinkA=2, shrinkB=2,
                                     connectionstyle=f"arc3,rad={rad}", zorder=4))

    for a, b in (("approach", "speeds"), ("approach", "spacing"), ("approach", "align"),
                 ("approach", "kappa"), ("speeds", "kappa"), ("speeds", "align"),
                 ("spacing", "align")):
        arrow(a, b)
    arrow("align", "kappa", color=target_color)
    arrow("spacing", "kappa", rad=-0.25)      # around the right of alignment
    # The two speeds: a straight dashed line, with solid heads drawn separately (a
    # dashed arrow patch dashes its heads too).
    arc = FancyArrowPatch(nodes["speed"][:2], nodes["nspeed"][:2], arrowstyle="-",
                          lw=0.9, ls=(0, (2.5, 1.5)), capstyle="butt",
                          patchA=boxes["speed"], patchB=boxes["nspeed"],
                          shrinkA=2, shrinkB=2, connectionstyle="arc3,rad=0.0", zorder=4)
    ax.add_patch(arc)
    p0, p1, p2 = arc.get_path().vertices[:3]
    for tip, ctrl in ((p0, p1), (p2, p1)):
        ax.add_patch(FancyArrowPatch(tip + 0.3 * (ctrl - tip), tip, arrowstyle="-|>",
                                     mutation_scale=fontsize * 0.9, color="k", lw=0.0,
                                     shrinkA=0, shrinkB=0, zorder=4))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")


def draw_time_series(ax_s, ax_a, speeds, group, *, ax_d=None, ax_f=None, lw_zebra=0.4,
                     lw_median=1.6, xlabel=True, approach_label=False, following=True):
    """Draw the speed (``ax_s``), neighbor distance (``ax_d``, optional) and
    neighbor alignment (``ax_a``) time series.

    With ``ax_f`` the heading alignment (following) gets its own axes,
    and ``ax_a`` also shows each zebra's neighbor alignment (thin lines);
    without it, following is drawn on ``ax_a``.
    """
    med = speeds.groupby("time_s")["speed"].median()
    axes = [ax for ax in (ax_s, ax_d, ax_a, ax_f) if ax is not None]
    for ax in axes:
        ax.axvline(0.0, color="k", lw=0.8, ls="--", zorder=0)
    if ax_d is not None:
        med_d = speeds.groupby("time_s")["distance"].median()
    for k, sel, color in (("pre", lambda t: t < 0, PRE_COLOR),
                          ("post", lambda t: t >= 0, POST_COLOR)):
        for _, g in speeds.groupby("Track"):
            g = g[sel(g["time_s"].to_numpy())]
            ax_s.plot(g["time_s"] / 60, g["speed"], color=color, lw=lw_zebra, alpha=0.35)
        m = med[sel(med.index.to_numpy())]
        ax_s.plot(m.index / 60, m.to_numpy(), color=color, lw=lw_median)
        if ax_d is not None:
            for _, g in speeds.groupby("Track"):
                g = g[sel(g["time_s"].to_numpy())]
                ax_d.plot(g["time_s"] / 60, g["distance"], color=color,
                          lw=lw_zebra, alpha=0.35)
            m = med_d[sel(med_d.index.to_numpy())]
            ax_d.plot(m.index / 60, m.to_numpy(), color=color, lw=lw_median)
        if ax_f is not None and "alignment" in speeds:
            for _, g in speeds.groupby("Track"):
                g = g[sel(g["time_s"].to_numpy())]
                ax_a.plot(g["time_s"] / 60, g["alignment"], color=color,
                          lw=lw_zebra, alpha=0.35)
        a = group[sel(group["time_s"].to_numpy())]
        ax_a.plot(a["time_s"] / 60, a["alignment"], color=color, lw=lw_median * 0.9,
                  zorder=4)
    if following and "following" in group:
        # Following: mean cosine of relative headings (spatial steps taken
        # at regular times), each zebra (thin) and pooled (thick).
        ax_fol = ax_a if ax_f is None else ax_f
        for _, g in speeds.groupby("Track"):
            ax_fol.plot(g["time_s"] / 60, g["following"], color=ESTIMATE_COLOR,
                        lw=lw_zebra * 0.8, alpha=0.15 if ax_f is None else 0.35, zorder=1)
        ax_fol.plot(group["time_s"] / 60, group["following"], color=ESTIMATE_COLOR,
                    lw=lw_median * 0.8, zorder=5)
    # Show the whole median curve; single zebras may run off the top.
    top = max(float(np.nanquantile(speeds["speed"], 0.995)), 1.08 * float(med.max()), 0.5)
    ax_s.set_ylim(0, top)
    ax_s.set_ylabel("Speed (m/s)")
    if ax_d is not None:
        ax_d.set_ylim(0, max(float(np.nanquantile(speeds["distance"], 0.995)),
                             1.08 * float(med_d.max())))
        ax_d.set_ylabel("Neighbor\ndistance (m)")
        ax_d.tick_params(labelbottom=False)
    ax_a.set_ylim(0, 1)
    ax_a.set_yticks([0, 0.5, 1], ["0", "0.5", "1.0"])
    ax_a.set_ylabel("Resultant length" if following and "following" in group
                    and ax_f is None else "Neighbor alignment")
    if ax_f is not None:
        ax_f.set_ylim(-0.5, 1)
        ax_f.axhline(0.0, color="0.6", lw=0.6, ls=(0, (3, 2)), zorder=0)
        ax_f.set_yticks([-0.5, 0, 0.5, 1], ["\u22120.5", "0", "0.5", "1.0"])
        ax_f.set_ylabel("Heading\nalignment")
    if xlabel:
        (ax_a if ax_f is None else ax_f).set_xlabel("Time from approach (min)")
    if approach_label:
        ax_s.text(0.0, 1.0, " approach", transform=ax_s.get_xaxis_transform(),
                  ha="left", va="top", fontsize=plt.rcParams["font.size"] * 0.9)
    for ax in axes:
        _despine(ax)
        _restore_ticks(ax)
    for ax in axes[:-1]:
        ax.tick_params(labelbottom=False)


def plot_time_series(speeds, group, *, observation="observation088", save=True,
                     save_path="figures/zebra/zebra_time_series.pdf"):
    """Speed, neighbor distance, neighbor alignment and heading alignment over one flight.

    The same four rows as panel d of the publication figure
    (``figures.py``). ``speeds`` and ``group`` come from
    :func:`data.flight_time_series`; with ``neighbor_k=data.NEIGHBOR_K``, as
    in the notebook, the neighbor quantities come from each zebra's 3
    nearest neighbors, as the models' predictors do. Thin lines are single
    zebras and thick lines the median (speed, distance, neighbor alignment)
    or the pooled heading alignment, the mean cosine of headings measured
    from the neighbor direction. Time is in minutes from the approach
    (dashed line); orange before and purple after.
    """
    fig, (ax_s, ax_d, ax_a, ax_f) = plt.subplots(
        4, 1, figsize=(7.2, 5.4), sharex=True, gridspec_kw={"hspace": 0.25})
    draw_time_series(ax_s, ax_a, speeds, group, ax_d=ax_d, ax_f=ax_f)
    for ax, label in ((ax_s, "Speed\n(m/s)"), (ax_d, "Neighbor\ndistance (m)"),
                      (ax_a, "Neighbor\nalignment"), (ax_f, "Heading\nalignment")):
        ax.set_ylabel(label)
    for x, text, color in ((-20.0, "Pre-approach", PRE_COLOR), (5.0, "Post-approach", POST_COLOR)):
        ax_s.text(x, 1.04, text, color=color, ha="center", va="bottom", weight="bold",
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
    handles = [Line2D([0], [0], color=PRE_COLOR, lw=1.6, label="Pre-approach"),
               Line2D([0], [0], color=POST_COLOR, lw=1.6, label="Post-approach"),
               Line2D([0], [0], color="0.4", lw=0.5, label="Each zebra"),
               Line2D([0], [0], color="0.4", lw=1.6, label="Median or pooled")]
    fig.legend(handles=handles, loc="lower center", frameon=False, ncol=len(handles),
               bbox_to_anchor=(0.5, -0.01), handlelength=1.6, columnspacing=1.2)
    fig.subplots_adjust(left=0.12, right=0.98, top=0.94, bottom=0.15)
    fig.align_ylabels([ax_s, ax_d, ax_a, ax_f])
    for ax, letter in ((ax_s, "a."), (ax_d, "b."), (ax_a, "c."), (ax_f, "d.")):
        p = ax.get_position()
        fig.text(0.015, p.y1 + 0.005, letter, fontsize=10, fontweight="bold",
                 ha="left", va="bottom")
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


def _shades(color, n, lo=0.45, hi=1.0):
    """``n`` shades of ``color`` from light (mixed with white) to full."""
    from matplotlib.colors import to_rgb
    c = np.array(to_rgb(color))
    return [tuple(1 - t * (1 - c)) for t in np.linspace(lo, hi, n)]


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


def save_escape_map_family(img, extent, pos, bearings, *, observation="observation088",
                           n_tracks=18, **kwargs):
    """The published family of map panels: one per focal animal in the flight.

    Draws :func:`plot_escape_map` with each of the flight's ``n_tracks``
    animals as the focal track (``<observation>-<t>``), with an arrow every
    5 m of straight-line travel, saves each panel to
    ``figures/zebra/zebra_map_<obs>_track<t>_distance.pdf`` and closes it.
    ``kwargs`` go to :func:`plot_escape_map` (the window, ``frame_max``).
    """
    obs = observation.replace("observation", "obs")
    pattern = f"figures/zebra/zebra_map_{obs}_track{{t:02d}}_distance.pdf"
    for t in range(n_tracks):
        plot_escape_map(
            img, extent, pos, bearings, focal_track=f"{observation}-{t}",
            arrow_mode="distance", arrows_every_m=5.0, arrow_length=12.0,
            other_stride=3, focal_stride=2,
            save_path=pattern.format(t=t), verbose=False, **kwargs,
        )
        plt.close()
    print(f"Saved {n_tracks} map panels to: "
          + pattern.replace("{t:02d}", "*"))
