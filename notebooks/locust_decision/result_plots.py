"""The locusts' paths, the model comparison and the hypothesis tests."""
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np

from unwrap import plots as _plots

from . import posthoc
from .plot_common import FONT_SZ, BIMODAL, UNIMODAL, OBSERVED, _save, _despine

# Per-individual two-panel figures: ROW_GAP / Y_OFF keep the rows spaced and
# the two markers offset per row.
ROW_GAP = 1.2
Y_OFF = 0.23


def _asym_xerr(center, hdi):
    return np.vstack([center - hdi[:, 0], hdi[:, 1] - center])


def _indiv_figure(n_rows, row_gap=ROW_GAP):
    fig_h = max(2.8, 0.22 * n_rows)
    fig, (axA, axB) = plt.subplots(
        1, 2, figsize=(8.2, fig_h), dpi=_plots.DEFAULT_DISPLAY_DPI,
        sharey=True, gridspec_kw={"width_ratios": [1.35, 1.0]},
    )
    y_base = np.arange(n_rows) * row_gap
    y_sep = y_base[:-1] + row_gap / 2.0
    for ax in (axA, axB):
        for ys in y_sep:
            ax.axhline(ys, color="0.90", lw=0.8, zorder=0)
    return fig, axA, axB, y_base


def _panel_a_frame(axA, y_base, ytick_labels, xlabel, y_of, y_ve):
    axA.set_yticks(y_base)
    axA.set_yticklabels(ytick_labels)
    axA.invert_yaxis()
    axA.set_ylabel("Individual")
    axA.set_xlabel(xlabel)
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)
    ymin = y_of.min() - 0.35
    ymax = y_ve.max() + 0.35
    axA.set_ylim(ymax, ymin)
    axA.text(-0.12, 1.02, "a.", transform=axA.transAxes, fontweight="bold",
             fontfamily="Arial", fontsize=16, va="bottom", ha="left")


def _panel_b_p_gt(axB, p_gt_all, y_base, xlabel):
    axB.plot(p_gt_all, y_base, "o", color="k", markersize=3.5, zorder=3)
    axB.axvline(0.5, ls="--", c="k", lw=1, zorder=1)
    axB.axvline(1.0, ls="-", c="k", lw=1, zorder=1)
    axB.set_xlim(0, 1.02)
    axB.set_xlabel(xlabel)
    axB.tick_params(axis="y", left=False, labelleft=False)
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)
    axB.text(-0.12, 1.02, "b.", transform=axB.transAxes, fontweight="bold",
             fontfamily="Arial", fontsize=16, va="bottom", ha="left")


def _horizontal_dots(vals, xerr, xlabel, uniform=None, invert=False,
                     xlim=None, uniform_label="Uniform", uniform_text_off=0.01):
    """Small horizontal-dot figure (3.0 x 1.25 in) shared by the population
    hypothesis / alignment figures:
      row 0 = "Optic flow" (forward, blue, circle)
      row 1 = "Vec. encoding" (perpendicular, orange, square)
    ``uniform`` is an optional vertical reference line."""
    labels = ["Optic flow", "Vec. encoding"]
    colors = [UNIMODAL, BIMODAL]
    markers = ["o", "s"]
    y = np.arange(2)
    vals = np.asarray(vals, dtype=float)
    xerr = np.asarray(xerr, dtype=float)
    symmetric = xerr.ndim == 1  # (2,) mean+-, or (2,2) [left, right]

    fig, ax = plt.subplots(figsize=(3.0, 1.25), dpi=_plots.DEFAULT_DISPLAY_DPI)
    for yi, m, xe, col, mk in zip(y, vals, xerr, colors, markers):
        xerr_arg = xe if symmetric else np.array([[xe[0]], [xe[1]]])
        ax.errorbar(
            m, yi, xerr=xerr_arg, fmt=mk,
            color=col, ecolor=col,
            elinewidth=1, capsize=3, capthick=1,
            markersize=6, markeredgecolor=col, markeredgewidth=1, zorder=3,
        )

    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    for lab, col in zip(ax.get_yticklabels(), colors):
        lab.set_color(col)

    if invert:
        ax.invert_yaxis()
    ax.margins(y=0.35)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("")
    ax.set_title("")
    _despine(ax)

    if uniform is not None:
        ax.axvline(uniform, ls="--", c="k", lw=1, zorder=1)
        if uniform_label:
            ax.text(
                uniform + uniform_text_off, 0.8, uniform_label,
                rotation=90, va="top", ha="center", fontsize=FONT_SZ, color="k",
                transform=ax.get_xaxis_transform(), clip_on=False,
            )
    if xlim is not None:
        ax.set_xlim(*xlim)

    plt.tight_layout()
    return fig, ax


def plot_trajectories(df, *, save=True,
                      save_path="figures/locust/locust_directional_trajectories.pdf"):
    """Every locust's path in the virtual arena, in two side-by-side XY
    panels: zoomed out (-30..30 m) and zoomed in on the start (-5..5 m,
    with the rediscretized steps as dots). Paths are dark grey, the
    observation colour of the paper figures; one line per animal."""
    fig, axs = plt.subplots(1, 2, figsize=(6.4, 3.2), constrained_layout=True)
    for (_, individual_df) in df.groupby("animal_id", sort=True):
        x, y = individual_df["X"].to_numpy(), individual_df["Y"].to_numpy()
        axs[0].plot(x, y, color=OBSERVED, linewidth=0.5, alpha=0.6)
        axs[1].plot(x, y, color=OBSERVED, linewidth=0.5, alpha=0.6,
                    marker="o", markersize=1.2, markeredgewidth=0)
    for ax, lim, title in ((axs[0], 30, "All paths"), (axs[1], 5, "Start of each path")):
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_aspect(1)
        ax.set_xlabel("x (m)")
        ax.set_ylabel("y (m)")
        ax.set_title(title, fontsize=FONT_SZ, fontweight="bold")
        _despine(ax)
    _save(fig, save, save_path)


def plot_loo_elpd(models, *, save=True,
                  save_path="figures/locust/locust_bimodal_unimodal_elpd.pdf"):
    """LOO expected log predictive density for the two models. ``models`` is
    the name->fit dictionary in [Bimodal, Unimodal] order (the ELPD + SE are
    computed in ``posthoc``); the labels, colours (orange = Bimodal,
    blue = Unimodal) and markers (square, circle) are fixed. Horizontal
    dot+errorbar, 3.0 x 1.25 in."""
    rows = posthoc.loo_elpd_rows(models)

    # Fixed order: Bimodal (orange, square) then Unimodal (blue, circle).
    labels = ["Bimodal\n(Vec. encoding)", "Unimodal\n(Optic flow)"]
    colors = [BIMODAL, UNIMODAL]
    markers = ["s", "o"]

    x = np.array([r[1] for r in rows], dtype=float)
    xerr = np.array([r[2] for r in rows], dtype=float)
    y = np.arange(len(rows))

    fig, ax = plt.subplots(figsize=(3.0, 1.25), dpi=_plots.DEFAULT_DISPLAY_DPI)
    for yi, xi, sei, col, mk in zip(y, x, xerr, colors, markers):
        ax.errorbar(
            xi, yi, xerr=sei,
            fmt=mk,
            color=col, ecolor=col,
            elinewidth=1, capsize=3, capthick=1,
            markersize=6,
            markeredgecolor=col,
            markeredgewidth=1,
        )

    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    for lab, col in zip(ax.get_yticklabels(), colors):
        lab.set_color(col)

    ax.margins(y=0.35)
    ax.set_xlabel("ELPD")
    ax.set_ylabel("")
    ax.set_title("")
    _despine(ax)

    plt.tight_layout()
    _save(fig, save, save_path)


def plot_elpd_by_individual(models, df, *, save=True,
                            save_path="figures/locust/locust_elpd_by_individual_ab.pdf"):
    """Panel a: per-individual stratified ELPD (orange square = Bimodal,
    blue circle = Unimodal, offset per individual). Panel b: dELPD
    (Bimodal - Unimodal) per individual, black dots, zero dashed
    reference. The pointwise LOO arithmetic lives in
    ``posthoc.elpd_by_individual``."""
    stats = posthoc.elpd_by_individual(models, df)
    elpd_bi, elpd_uni = stats["elpd_bi"], stats["elpd_uni"]
    se_bi, se_uni = stats["se_bi"], stats["se_uni"]
    delta, se_delta = stats["delta"], stats["se_delta"]

    n_ind = len(elpd_bi)
    y = np.arange(n_ind)
    fig_h = max(2.8, 0.18 * n_ind)
    fig, (axA, axB) = plt.subplots(
        1, 2, figsize=(8.2, fig_h), dpi=_plots.DEFAULT_DISPLAY_DPI,
        sharey=True, gridspec_kw={"width_ratios": [1.35, 1.0]},
    )
    for ax in (axA, axB):
        for ys in y[:-1] + 0.5:
            ax.axhline(ys, color="0.90", lw=0.8, zorder=0)

    axA.errorbar(elpd_bi, y + 0.15, xerr=se_bi, fmt="s", color=BIMODAL,
                 ecolor=BIMODAL, elinewidth=1, capsize=2, capthick=1,
                 markersize=4.5, markeredgewidth=1, zorder=3,
                 label="Bimodal (Vec. encoding)")
    axA.errorbar(elpd_uni, y - 0.15, xerr=se_uni, fmt="o", color=UNIMODAL,
                 ecolor=UNIMODAL, elinewidth=1, capsize=2, capthick=1,
                 markersize=4.5, markeredgewidth=1, zorder=3,
                 label="Unimodal (Optic flow)")
    axA.set_yticks(y)
    axA.set_yticklabels([str(i + 1) for i in range(n_ind)])
    axA.invert_yaxis()
    axA.set_xlabel("ELPD contribution (summed within individual)")
    axA.set_ylabel("Individual")
    axA.spines["top"].set_visible(False)
    axA.spines["right"].set_visible(False)
    leg = axA.legend(frameon=True, loc="lower right")
    leg.get_frame().set_facecolor("white")
    leg.get_frame().set_alpha(1.0)
    axA.text(-0.12, 1.02, "a.", transform=axA.transAxes, fontweight="bold",
             fontfamily="Arial", fontsize=16, va="bottom", ha="left")

    axB.errorbar(delta, y, xerr=se_delta, fmt="o", color="k", ecolor="k",
                 elinewidth=1, capsize=2, capthick=1, markersize=4.5, zorder=3)
    axB.axvline(0.0, ls="--", c="k", lw=1, zorder=1)
    axB.set_xlabel(r"ELPD difference (Bimodal $-$ Unimodal)")
    axB.tick_params(axis="y", left=False, labelleft=False)
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)
    axB.text(-0.12, 1.02, "b.", transform=axB.transAxes, fontweight="bold",
             fontfamily="Arial", fontsize=16, va="bottom", ha="left")

    plt.tight_layout()
    _save(fig, save, save_path)


def plot_hypothesis_density(trace_bimodal, *, save=True,
                            save_path="figures/locust/locust_directional_hypothesis_horizontal.pdf",
                            uniform_text_off=0.01):
    """Posterior predictive density at the hypothesized directions (forward
    vs perpendicular, computed in
    ``posthoc.hypothesis_density_stats``): densities with asymmetric
    HDI error bars and the uniform 1/(2*pi) reference (dashed).
    ``uniform_text_off`` is the distance from the dashed line to the rotated
    "Uniform" label, in density units - sized for the house axis width; a
    page drawing it wider needs a bigger offset to keep the same visual
    gap."""
    stats = posthoc.hypothesis_density_stats(trace_bimodal)
    fig, _ = _horizontal_dots(stats["centers"], stats["xerr"],
                              "Predictive density",
                              uniform=stats["p_uniform"], invert=True,
                              uniform_text_off=uniform_text_off)
    _save(fig, save, save_path)


def plot_hypothesis_density_polar(trace_bimodal, df, *, save=True,
                                  save_path="figures/locust/locust_directional_hypothesis_polar.pdf"):
    """Polar view of the same test as ``plot_hypothesis_density``: the
    bimodal model's posterior predictive direction density (median + 90%
    band, the same estimate as ``plot_directional_validation_polar``) with
    the two hypothesized directions marked where they score on that scale -
    optic flow (forward) as a blue circle at 0 degrees, vectorial encoding
    (perpendicular) as orange squares at both +/-90 degrees - against the
    uniform 1/(2*pi) reference, drawn as a dashed circle. Density zero sits
    on the ``r = 0.5`` circle, as on the validation polar. The twin of panel
    d of the composite figure (``locust_circ_stats_figure``)."""
    stats = posthoc.population_validation_stats(trace_bimodal, df)
    hyp = posthoc.hypothesis_density_stats(trace_bimodal)
    angles = stats["angles"]

    edge_radius = 0.5
    fig, ax = plt.subplots(subplot_kw={"projection": "polar"},
                           figsize=(3, 3), dpi=_plots.DEFAULT_DISPLAY_DPI)

    ax.fill_between(angles, edge_radius + stats["density_lower"],
                    edge_radius + stats["density_upper"],
                    color=BIMODAL, alpha=0.25, edgecolor="none")
    ax.plot(angles, edge_radius + stats["density_median"], color=BIMODAL,
            linewidth=1.5, zorder=3)

    # the hypothesis densities; the perpendicular hypothesis is symmetric,
    # so it marks both sideways axes (point estimates - the HDIs are too
    # short to read at this scale)
    centers = np.asarray(hyp["centers"], dtype=float)
    handles = []
    for thetas, i, color, marker, label in (
            ((0.0,), 0, UNIMODAL, "o", "Optic flow"),
            ((-np.pi / 2, np.pi / 2), 1, BIMODAL, "s", "Vec. encoding")):
        handle, = ax.plot(thetas, np.full(len(thetas), edge_radius + centers[i]),
                          marker=marker, linestyle="", color=color, markersize=6,
                          markeredgecolor=color, zorder=4)
        handles.append((handle, label))

    uniform, = ax.plot([], [], color="black", linestyle="--", linewidth=1)
    ax.add_artist(Circle((0, 0), edge_radius + float(hyp["p_uniform"]),
                         transform=ax.transData._b, fill=False, color="black",
                         linestyle="--", linewidth=1))
    ax.add_artist(Circle((0, 0), edge_radius, transform=ax.transData._b,
                         color="black", fill=False, linewidth=0.5))

    ax.spines["polar"].set_visible(False)
    ax.set_ylim(0, edge_radius + np.max(stats["density_upper"]) * 1.2)
    ax.set_xlim(-np.pi, np.pi)
    ax.set_yticks([edge_radius, edge_radius + 0.5])
    ax.set_yticklabels(["", ""])
    ax.set_xticks([-np.pi / 2, 0, np.pi / 2, np.pi])
    ax.set_xticklabels(["−90°", "0°", " 90°", "±180°     "])
    ax.tick_params(axis="x", pad=-4)

    handles.append((uniform, "Uniform"))
    ax.legend([h for h, _ in handles], [label for _, label in handles],
              bbox_to_anchor=(1, 1), loc="center left", frameon=True)

    plt.tight_layout()
    _save(fig, save, save_path)


def plot_hypothesis_elpd(trace_bimodal, *, save=True,
                         save_path="figures/locust/locust_directional_hypothesis_horizontal_elpd.pdf"):
    """ELPD at the hypothesized directions (mean +/- 1.96*SE, computed in
    ``posthoc.hypothesis_elpd_stats``) with the log-uniform
    reference."""
    stats = posthoc.hypothesis_elpd_stats(trace_bimodal)
    fig, _ = _horizontal_dots(stats["elpds"], stats["xerr"], "ELPD",
                              uniform=stats["logp_uniform"], invert=True,
                              uniform_text_off=0.05)
    _save(fig, save, save_path)


def plot_alignment(trace_bimodal, *, save=True,
                   save_path="figures/locust/locust_directional_alignment_horizontal.pdf"):
    """Posterior mean alignment (computed in
    ``posthoc.population_alignment_stats``): forward cosine
    similarity (OF) vs axial alignment (VE), asymmetric HDI error bars,
    zero baseline; scale kept at -0.05..1.0."""
    stats = posthoc.population_alignment_stats(trace_bimodal)
    fig, _ = _horizontal_dots(stats["means"], stats["xerr"],
                              "Posterior mean alignment",
                              uniform=0.0, uniform_label="",
                              xlim=(-0.05, 1.0))
    _save(fig, save, save_path)


def plot_hypothesis_individual(trace_bimodal, *, save=True,
                               save_path="figures/locust/locust_directional_hypothesis_individual_ab.pdf"):
    """Panel a: per-individual HDI of posterior predictive density (blue
    circle = Optic flow, orange square = Vec. encoding), uniform reference,
    plus a Pooled row. Panel b: P(VE > OF) per individual + pooled. Arrays
    computed in ``posthoc.hypothesis_individual_stats``."""
    stats = posthoc.hypothesis_individual_stats(trace_bimodal)
    n_ind = stats["n_ind"]
    center_f_all, center_p_all = stats["center_f_all"], stats["center_p_all"]
    hdi_f_all, hdi_p_all = stats["hdi_f_all"], stats["hdi_p_all"]
    p_gt_all = stats["p_VE_gt_OF_all"]

    n_rows = n_ind + 1
    fig, axA, axB, y_base = _indiv_figure(n_rows)
    y_of = y_base - Y_OFF
    y_ve = y_base + Y_OFF

    axA.errorbar(center_f_all, y_of, xerr=_asym_xerr(center_f_all, hdi_f_all),
                 fmt="o", color=UNIMODAL, ecolor=UNIMODAL, elinewidth=1,
                 capsize=2, markersize=3.5, alpha=0.95, label="Optic flow", zorder=3)
    axA.errorbar(center_p_all, y_ve, xerr=_asym_xerr(center_p_all, hdi_p_all),
                 fmt="s", color=BIMODAL, ecolor=BIMODAL, elinewidth=1,
                 capsize=2, markersize=3.5, alpha=0.95, label="Vec. encoding", zorder=3)
    axA.axvline(stats["p_uniform"], ls="--", c="k", lw=1, zorder=1)
    _panel_a_frame(axA, y_base, [str(i + 1) for i in range(n_ind)] + ["Pooled"],
                   "Predictive density", y_of, y_ve)
    leg = axA.legend(frameon=True, loc="upper right")
    leg.get_frame().set_facecolor("white")
    leg.get_frame().set_alpha(1.0)

    _panel_b_p_gt(axB, p_gt_all, y_base, "P(Vec. encoding > Optic flow)")

    fig.tight_layout()
    _save(fig, save, save_path)


def plot_hypothesis_elpd_individual(trace_bimodal, *, save=True,
                                    save_path="figures/locust/locust_directional_hypothesis_individual_elpd_ab.pdf"):
    """Panel a: per-individual ELPD at the two hypotheses, mean +/- 1.96*SE
    (blue circle = OF, orange square = VE), log-uniform reference, plus a
    Pooled row. Panel b: P(VE > OF) per individual + pooled. Arrays
    computed in ``posthoc.hypothesis_elpd_individual_stats``."""
    stats = posthoc.hypothesis_elpd_individual_stats(trace_bimodal)
    n_ind = stats["n_ind"]
    elpd_f_all, elpd_p_all = stats["elpd_f_all"], stats["elpd_p_all"]
    se_f_all, se_p_all = stats["se_f_all"], stats["se_p_all"]
    p_gt_all = stats["p_gt_all"]

    n_rows = n_ind + 1
    fig, axA, axB, y_base = _indiv_figure(n_rows)
    y_of = y_base - Y_OFF
    y_ve = y_base + Y_OFF

    axA.errorbar(elpd_f_all, y_of, xerr=posthoc.Z * se_f_all, fmt="o",
                 color=UNIMODAL, ecolor=UNIMODAL, elinewidth=1, capsize=2,
                 markersize=3.5, alpha=0.95, label="Optic flow", zorder=3)
    axA.errorbar(elpd_p_all, y_ve, xerr=posthoc.Z * se_p_all, fmt="s",
                 color=BIMODAL, ecolor=BIMODAL, elinewidth=1, capsize=2,
                 markersize=3.5, alpha=0.95, label="Vec. encoding", zorder=3)
    axA.axvline(stats["logp_uniform"], ls="--", c="k", lw=1, zorder=1)
    _panel_a_frame(axA, y_base, [str(i + 1) for i in range(n_ind)] + ["Pooled"],
                   "ELPD", y_of, y_ve)
    leg = axA.legend(frameon=True, loc="upper left")
    leg.get_frame().set_facecolor("white")
    leg.get_frame().set_alpha(1.0)

    _panel_b_p_gt(axB, p_gt_all, y_base, "P(Vec. encoding > Optic flow)")

    fig.tight_layout()
    _save(fig, save, save_path)


def _swarm_offsets(values, dot_pt, pt_per_unit):
    """Vertical offsets in points that pack dots of ``dot_pt`` diameter along
    the value axis without overlap - the arrangement seaborn's ``swarmplot``
    draws, computed here so the packing radius is the radius the dots are
    actually drawn at (a library layout packs against its own nominal marker
    size, which is a different size once the dots are scaled up).

    ``values`` sit on the value axis; ``pt_per_unit`` turns a unit of them
    into points on the page, so the collision test happens in points. Values
    are visited in ascending order and each dot takes the first free slot
    ``0, +d, -d, +2d, -2d, ...`` (``d`` the dot diameter), where free means no
    placed dot lies within ``d`` in both x and y."""
    values = np.asarray(values, dtype=float) * float(pt_per_unit)
    order = np.argsort(values, kind="stable")
    offsets = np.zeros(values.size, dtype=float)
    placed = []
    d = float(dot_pt)
    for idx in order:
        x = float(values[idx])
        step = 0
        while True:
            for y in ([0.0] if step == 0 else [step * d, -step * d]):
                if all(abs(x - px) >= d or abs(y - py) >= d for px, py in placed):
                    offsets[idx] = y
                    placed.append((x, y))
                    break
            else:
                step += 1
                continue
            break
    return offsets


def plot_hypothesis_density_swarm(trace_bimodal, *, save=True,
                                  save_path="figures/locust/locust_directional_hypothesis_density_swarm.pdf",
                                  dot_pt=3.5, pack_gap=1.2, xlim=None, xticks=None,
                                  uniform_label=True, uniform_text_off=0.05):
    """Individual-level version of ``plot_hypothesis_density``: each animal's
    mean predictive density at the two hypothesised directions - the
    exponentiated ELPD from ``posthoc
    .hypothesis_elpd_individual_stats``, the geometric mean of its per-draw
    predictive density - as a swarm, one dot per animal, on the rows, labels,
    colours and markers of the population panel (Optic flow, blue circle,
    above Vec. encoding, orange square) and the same uniform reference, on a
    plain linear density axis labelled "Predictive density" like the
    population panel. The pooled mean predictive density from the same stats
    sits on each row as an open marker.

    ``dot_pt`` is the drawn dot diameter in points; ``pack_gap`` is that
    packing distance as a multiple of it, so the dots are separated rather
    than merely touching (touching squares merge into a solid block, which is
    what the densely-populated hypothesis rows do at publication size).

    The packing is done in points, which is why the vertical axis is measured
    in points (the row spacing and the stack depths are the only things on it,
    and both are set here): a library layout packs against its own nominal
    marker size, which is a different size once the dots are scaled up.
    ``xlim`` / ``xticks`` fix the value axis; the packing needs the limit, so
    pass them rather than setting them afterwards.  ``uniform_label`` turns
    the rotated "Uniform" text off - the composite page leaves it to the
    population panel, which labels the same reference."""
    stats = posthoc.hypothesis_elpd_individual_stats(trace_bimodal)
    n_ind = int(stats["n_ind"])
    # ELPD is the natural log of the predictive density; the axis draws the
    # density itself, so exp(ELPD) - the geometric mean density - goes on it
    # directly.
    uniform = float(np.exp(stats["logp_uniform"]))
    rows = [
        ("Optic flow", UNIMODAL, "o",
         np.exp(np.asarray(stats["elpd_f_all"])[:n_ind]),
         float(np.exp(stats["elpd_f_all"][n_ind]))),
        ("Vec. encoding", BIMODAL, "s",
         np.exp(np.asarray(stats["elpd_p_all"])[:n_ind]),
         float(np.exp(stats["elpd_p_all"][n_ind]))),
    ]

    fig, ax = plt.subplots(figsize=(3.0, 1.6), dpi=_plots.DEFAULT_DISPLAY_DPI)

    if xlim is None:
        lo = min(float(np.min(r[3])) for r in rows)
        hi = max(float(np.max(r[3])) for r in rows)
        lo, hi = min(lo, uniform), max(hi, uniform)
        pad = 0.04 * (hi - lo)
        xlim = (lo - pad, hi + pad)
    ax.set_xlim(*xlim)

    # Row 0 = Optic flow, row 1 = Vec. encoding, top to bottom as in the
    # population panel (the vertical axis is inverted to do that). The ticks
    # are put at 0 / 1 here only so tight_layout sizes the label column; they
    # move to their row positions below, where the same two strings keep the
    # layout that was just measured.
    ax.set_yticks(np.arange(len(rows), dtype=float))
    ax.set_yticklabels([label for label, *_ in rows])
    for label, row in zip(ax.get_yticklabels(), rows):
        label.set_color(row[1])
    if xticks is None:
        xticks = [0.1 * k for k in range(1, 6)]   # 0.1 up to 0.5, inside xlim
    ax.set_xticks([t for t in xticks if xlim[0] < t < xlim[1]])
    ax.set_ylabel("")
    ax.set_title("")
    ax.set_xlabel("Predictive density")
    _despine(ax)

    # The packing needs the axes box, and the box is only settled once
    # tight_layout has sized the labels - which it can do now, because the
    # ticks and labels that consume the margins are already in place.
    plt.tight_layout()
    size_pt = fig.get_size_inches() * 72.0
    width_pt = ax.get_position().width * size_pt[0]
    pack_pt = dot_pt * pack_gap           # the centre-to-centre clearance to keep
    offsets = [_swarm_offsets(vals, pack_pt, width_pt / (xlim[1] - xlim[0]))
               for _, _, _, vals, _ in rows]

    reach = float(max(np.max(np.abs(off)) if off.size else 0.0 for off in offsets))
    spacing = 2 * reach + 2.5 * pack_pt              # row centre to centre, points
    half = 0.5 * spacing + reach + 0.75 * pack_pt    # band edge, points
    ax.set_ylim(half, -half)                         # inverted: Optic flow on top

    #: the vertical axis is in points, so the stack offsets go on straight
    y_rows = [(i - 0.5 * (len(rows) - 1)) * spacing for i in range(len(rows))]
    for (label, color, marker, vals, pooled), off, y0 in zip(rows, offsets, y_rows):
        ax.plot(vals, y0 + off, marker=marker, linestyle="", color=color,
                markersize=dot_pt, markeredgecolor=color, markeredgewidth=0.3,
                alpha=0.95, zorder=3)
        ax.plot([pooled], [y0], marker=marker, linestyle="", color=color,
                markersize=1.9 * dot_pt, markerfacecolor="white",
                markeredgecolor=color, markeredgewidth=0.6, zorder=4)

    ax.set_yticks(y_rows)
    ax.set_yticklabels([label for label, *_ in rows])
    for label, row in zip(ax.get_yticklabels(), rows):
        label.set_color(row[1])

    ax.axvline(uniform, ls="--", c="k", lw=1, zorder=1)
    if uniform_label:
        ax.text(uniform + uniform_text_off, 0.8, "Uniform", rotation=90,
                va="top", ha="center", fontsize=FONT_SZ, color="k",
                transform=ax.get_xaxis_transform(), clip_on=False)

    _save(fig, save, save_path)


def plot_alignment_individual(trace_bimodal, *, save=True,
                              save_path="figures/locust/locust_directional_alignment_individual_ab.pdf"):
    """Panel a: per-individual posterior mean alignment HDI (blue circle =
    OF, orange square = VE axial), zero baseline, scale -1..1. Panel b:
    P(VE > OF) per individual. Arrays computed in
    ``posthoc.individual_alignment_stats``."""
    stats = posthoc.individual_alignment_stats(trace_bimodal)
    n_ind = stats["n_ind"]
    mean_f, mean_p = stats["mean_f"], stats["mean_p"]
    hdi_f, hdi_p = stats["hdi_f"], stats["hdi_p"]
    p_gt = stats["p_VE_gt_OF"]

    fig, axA, axB, y_base = _indiv_figure(n_ind)
    y_of = y_base - Y_OFF
    y_ve = y_base + Y_OFF

    axA.errorbar(mean_f, y_of, xerr=_asym_xerr(mean_f, hdi_f),
                 fmt="o", color=UNIMODAL, ecolor=UNIMODAL, elinewidth=1,
                 capsize=2, markersize=3.5, alpha=0.95, label="Optic flow", zorder=3)
    axA.errorbar(mean_p, y_ve, xerr=_asym_xerr(mean_p, hdi_p),
                 fmt="s", color=BIMODAL, ecolor=BIMODAL, elinewidth=1,
                 capsize=2, markersize=3.5, alpha=0.95, label="Vec. encoding", zorder=3)
    axA.axvline(0.0, ls="--", c="k", lw=1, zorder=1)
    _panel_a_frame(axA, y_base, [str(i + 1) for i in range(n_ind)],
                   "Posterior mean alignment", y_of, y_ve)
    axA.set_xlim(-1, 1)
    leg = axA.legend(frameon=True, loc="upper left")
    leg.get_frame().set_facecolor("white")
    leg.get_frame().set_alpha(1.0)

    _panel_b_p_gt(axB, p_gt, y_base, "P(Vec. encoding > Optic flow)")

    fig.tight_layout()
    _save(fig, save, save_path)
