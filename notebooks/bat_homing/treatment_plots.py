"""Per-treatment figures of the bat homing fits: the PSIS-LOO differences and
the mean/HDI rows.
Re-exported by :mod:`bat_homing.plots`.
"""


import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import seaborn as sns

from unwrap import plots

from .plot_common import DPI, _save


def treatment_palette(levels, palette="colorblind"):
    """Map each treatment level to a color of the seaborn ``palette``."""
    return dict(zip(levels, sns.color_palette(palette, n_colors=len(levels))))


def total_then_treatments(delta_df, treatment_order=None):
    """The rows of an ELPD difference table with the total first, then the
    treatments in ``treatment_order`` (default: the order of their categories,
    or sorted). Returns the rows and that order."""
    treatments = delta_df[delta_df["row_type"] == "treatment"]
    if treatment_order is None:
        labels = treatments["treatment"]
        treatment_order = (labels.cat.categories if hasattr(labels, "cat")
                           else sorted(labels.dropna().unique()))
    treatment_order = list(treatment_order)
    treatments = treatments.assign(treatment=pd.Categorical(
        treatments["treatment"], categories=treatment_order, ordered=True))
    rows = pd.concat([delta_df[delta_df["row_type"] == "total"],
                      treatments.sort_values("treatment")], ignore_index=True)
    return rows, treatment_order


def plot_delta_total_and_by_treatment(
    delta_df,
    *,
    treatment_order=None,
    save=True,
    save_path=None,
    xlabel="ELPD difference (vMU - vM)",
    ax=None,
    treatment_colors=None,
):
    """Paired ELPD differences with their standard errors, the total (black)
    above one row per treatment, on a new or supplied axis."""
    rows, treatment_order = total_then_treatments(delta_df, treatment_order)
    if treatment_colors is None:
        treatment_colors = {t: mpl.colormaps["tab10"](i % 10)
                            for i, t in enumerate(treatment_order)}
    row_height = 1.35
    y = np.arange(len(rows), dtype=float) * row_height

    standalone = ax is None
    if standalone:
        _, ax = plt.subplots(figsize=(3.0, max(1.35, 0.20 * row_height * len(rows) + 0.20)), dpi=DPI)

    ax.axvline(0.0, linestyle="--", linewidth=1.0, color="k", zorder=0)
    for yy, row in zip(y, rows.to_dict("records")):
        color = ("black" if row["row_type"] == "total"
                 else treatment_colors.get(row["treatment"], "black"))
        if np.isfinite(row["se_delta_elpd"]):
            ax.errorbar(row["delta_elpd"], yy, xerr=row["se_delta_elpd"], fmt="none",
                        ecolor=color, capsize=3, capthick=1, elinewidth=1, zorder=2)
        ax.plot(row["delta_elpd"], yy, "o", color=color, markersize=6,
                markeredgecolor="none", markeredgewidth=0, zorder=3)

    ax.set_yticks(y)
    ax.set_yticklabels(rows["label"], fontsize=8)
    ax.margins(y=0.10)
    ax.invert_yaxis()
    ax.set_xlabel(xlabel)
    plots.despine(ax)
    ax.grid(False)

    if standalone:
        ax.figure.tight_layout()
    _save(ax.figure, save, save_path)
    return ax.figure, ax


def shared_xlim(center, error, pad=0.06):
    """x-limits that contain every ``center`` ± ``error``, plus a margin on each
    side of ``pad`` times the width."""
    error = np.where(np.isfinite(error), error, 0.0)
    left, right = np.min(center - error), np.max(center + error)
    margin = pad * (right - left if right > left else 1.0)
    return left - margin, right + margin


def plot_delta_subplots_by_treatment(res_ind, treatment_order, *, save=True, save_path=None):
    """ELPD differences of the individuals, one panel per treatment, with the
    individuals of each panel sorted from the largest difference down."""
    res = res_ind[res_ind["treatment"].isin(list(treatment_order))]
    panels = {t: res[res["treatment"] == t].sort_values("delta_elpd", ascending=False)
              for t in treatment_order}
    n_rows = max(len(individuals) for individuals in panels.values())
    xlim = shared_xlim(res["delta_elpd"].to_numpy(), res["se_delta_elpd"].to_numpy())
    colors = treatment_palette(treatment_order)

    fig, axes = plt.subplots(
        1, len(panels), figsize=(max(5.5, 1.6 * len(panels)), max(2.0, 0.18 * n_rows + 0.8)),
        dpi=DPI, sharex=True, squeeze=False)

    for column, (ax, (t, individuals)) in enumerate(zip(axes[0], panels.items())):
        ax.set_title(individuals["treatment_label"].iloc[0] if len(individuals) else str(t),
                     fontsize=9)
        ax.axvline(0.0, linestyle="--", linewidth=0.9, color="k", alpha=0.8, zorder=0)
        point = dict(color=colors[t], markersize=3, markeredgecolor=colors[t],
                     markeredgewidth=0.5, zorder=3)
        for y, row in enumerate(individuals.to_dict("records")):
            if np.isfinite(row["se_delta_elpd"]):
                ax.errorbar(row["delta_elpd"], y, xerr=row["se_delta_elpd"], fmt="o",
                            capsize=2, elinewidth=0.8, **point)
            else:
                ax.plot(row["delta_elpd"], y, "o", **point)
        ax.set_yticks(np.arange(len(individuals)))
        ax.set_yticklabels(individuals["individual"].astype(str), fontsize=7)
        if len(individuals):
            ax.invert_yaxis()

        ax.set_xlim(*xlim)
        ax.tick_params(axis="x", labelsize=8)
        ax.grid(False)
        plots.despine(ax)
        if column:
            ax.tick_params(axis="y", length=0)

    fig.supxlabel("ELPD difference (vMU - vM)", fontsize=9)
    fig.tight_layout()
    _save(fig, save, save_path)
    return fig


def plot_mean_hdi_horizontal_on_ax(
    ax,
    res,
    *,
    value_col,
    lo_col,
    hi_col,
    xlabel,
    xlim=None,
    vline_x=None,
    palette_name="colorblind",
    show_y=False,
    cap=0.18,
    lw=1.2,
    ms=5,
):
    """One row per treatment of ``res``: a dot at the mean and a capped bar over
    the interval. ``show_y`` labels the rows."""
    colors = sns.color_palette(palette_name, n_colors=len(res))
    y = np.arange(len(res), dtype=float)

    for yy, (_, r), c in zip(y, res.iterrows(), colors):
        x  = float(r[value_col])
        lo = float(r[lo_col])
        hi = float(r[hi_col])

        ax.hlines(yy, lo, hi, color=c, linewidth=lw, zorder=2)
        ax.vlines([lo, hi], yy - cap, yy + cap, color=c, linewidth=lw, zorder=2)
        ax.plot(x, yy, "o", color=c, markersize=ms, markeredgewidth=0.0, zorder=3)

    if vline_x is not None:
        ax.axvline(float(vline_x), color="black", linestyle="--", linewidth=1.0, zorder=1)

    ax.set_yticks(y)
    if show_y:
        ax.set_yticklabels(res["label"].tolist(), fontsize=8)
        ax.tick_params(axis="y", left=True, labelleft=True, length=3)
    else:
        ax.set_yticklabels([""] * len(y))
        ax.tick_params(axis="y", left=False, labelleft=False, length=0)

    ax.invert_yaxis()
    ax.margins(y=0.12)

    ax.set_xlabel(xlabel)
    if xlim is not None:
        ax.set_xlim(*xlim)

    plots.despine(ax)
    ax.grid(False)
