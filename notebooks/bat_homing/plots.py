"""Figure helpers for the echolocating-bat homing notebook.

The notebook keeps the statistics (the model fits, the PSIS-LOO
comparisons, the population/tag-level summaries, the posterior
predictive checks and the per-step goal-component responsibilities, in
``posthoc.py``); each ``plot_*`` function takes the fit
results and the modeling table, computes any remaining curve
quantities through ``posthoc`` where needed, and is a
single call from the notebook, followed by ``plt.show()``.

Style and saving follow the shared house convention from
``unwrap.plots``: figures render at display resolution (100 dpi) in the
notebook cell and are saved as 300 dpi vector files under
``<repo>/figures/bats/``. Every public figure function accepts a
``save`` flag (on by default) and an explicit repo-relative
``save_path`` (the notebook always passes it); the written files are
gitignored.
"""
from pathlib import Path

import os
import warnings
from contextlib import contextmanager

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from shapely.geometry import Polygon, MultiPolygon
from matplotlib.lines import Line2D
from matplotlib.transforms import offset_copy
from matplotlib.patches import (
    ArrowStyle,
    Circle,
    FancyArrowPatch,
    Patch,
    Rectangle,
)
from matplotlib.ticker import FuncFormatter
import seaborn as sns
import arviz as az

from unwrap import plots as _plots
from unwrap.datasets import bat_homing_lake_outline_path

from .posthoc import (
    KAPPA_UNIFORM,
    circular_modulo,
    sigmoid,
    softplus,
    _stack_samples_first,
    hdi_1d,
    hdi_along_samples,
    _format_treatment_name,
    _title_first_alpha,
    log_i0_stable,
    log_vonmises_pdf,
    build_res_treat_from_vonmises_idata,
    summarize_band,
    format_polar,
    format_treatment_title,
)

#: Publication figures for this study live in
#: <repo>/figures/bats/, anchored on this file's location so the output
#: does not depend on the kernel cwd (the notebook may run from notebooks/
#: or from the repository root).
FIG_DIR = Path(__file__).resolve().parents[2] / "figures" / "bats"

# Mathtext (tick labels with a Unicode minus, $...$ labels) defaults to
# DejaVu; set it in Arial so every glyph in the figures is Arial.
_EXTRA_RC = {
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
}


def set_style():
    """One figure style for every figure in this notebook (the shared
    house convention; figures are saved under ``FIG_DIR`` while
    rendering 100 dpi inline)."""
    _plots.set_style(FIG_DIR, _EXTRA_RC)


def _save(fig, save, save_path, transparent=False, dpi=300):
    """Write ``fig`` to ``save_path`` (a repo-relative path such as
    ``figures/bats/x.pdf``) through the house two-res saver. The file
    format follows the path's suffix."""
    if not save:
        return
    _plots.save_by_path(fig, FIG_DIR, save_path,
                        transparent=transparent, dpi=dpi)


@contextmanager
def _cartodb_quiet():
    """Silence contextily's 'CartoDB tiles now require an API key' notice
    while tiles are fetched or their URLs built. The tiles still render
    fine (the key is not enforced for these figures), so the notice is
    noise the published notebook should not surface."""
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message="CartoDB tiles now require an API key.*",
            category=UserWarning)
        yield


def _carto_auth(source):
    """Attach a CARTO basemap API key to a basemap source when one is
    configured. The key is read from the ``CARTO_API_KEY`` environment
    variable (it is never stored in the repository); requests made with
    it are served against the key instead of the anonymous pool, which
    is being throttled with watermarked 'API key required' block tiles.
    xyzservices CartoDB providers carry the key through a ``{apikey}``
    template variable, so this sets it on a copy of the provider; with
    the variable unset the source is returned unchanged and public
    readers keep the anonymous fallback."""
    key = os.environ.get("CARTO_API_KEY", "")
    if not key:
        return source
    if isinstance(source, dict):
        existing = str(source.get("apikey") or "")
        if existing and "<insert your" not in existing:
            return source
        url = str(source.get("url", ""))
        if "cartocdn.com" not in url:
            return source
        provider = source.copy()
        provider["apikey"] = key
        return provider
    url = str(getattr(source, "url", source))
    if "cartocdn.com" not in url:
        return source
    if "{apikey}" in url:
        return url.replace("{apikey}", key)
    if "?key=" in url:
        return source
    # CARTO's documented parameter name for plain URL templates.
    return f"{url}?key={key}"


# ------------------------------------------------------------------
#: colorbar/axis name of the posterior-directedness view (per step, the
#: directed component's share of the combined directed + undirected
#: component densities, baseline weight removed; 0.5 = equal)
EVIDENCE_LABEL = "Posterior directedness"


# ------------------------------------------------------------------ anchors
#: map anchors and the Web Mercator EPSG for every basemap figure
LAKE_GEOJSON = bat_homing_lake_outline_path()
#: the lake is the homing destination, so it reads as water against the
#: pale basemap: cyan fill with a deeper shore line, shared by the map
#: cells and the composite's flight maps (and its legend key)
LAKE_FILL, LAKE_EDGE = "#7fd3e0", "#3f97a5"
LAKE_LEGEND_LABEL = "Lake"
ROOST_LAT, ROOST_LON = 33.112373, 35.584135
TRANS_POINTS = [(33.135136, 35.592712), (33.081932, 35.604462)]

# radial scaling of the polar figure families (the annotated notebook
# used slightly different constants per cell; the values below are the
# cell-local ones of the figure they belong to, set in that function)
DPI = _plots.DEFAULT_DISPLAY_DPI
LINE_LW = 0.8


N_COLS = 8  # grid columns of the individual PPC polar grid

#: radial constants of the 2x2 mixture-polar family (plot_mixture_polar_pdfs and its _polar_format_mix helper)
EDGE_RADIUS = 1.0
AMP = 1.0
OUTER_LW = 0.8

def add_scale_bar_dual(
    ax,
    total_length_m=20.0,
    n_segments=2,
    segment_colors=("#f2f2f2", "#222222"),
    segment_height_pt=8,
    edgecolor="#f2f2f2",
    edgewidth=0.9,
    label=True,
    label_above=False,
    label_kwargs=None,
    ax_xy=(0.95, 0.08),
    offset_pt=(0, -41),
    align="right",
    direction="left",
    pad_text_pt=4,
    return_info=False
):
    """
    Two-tone horizontal scale bar (meters, data units).
    Placement uses axes coords + point offset. Drawn as rectangles in data coords.
    """
    if label_kwargs is None:
        label_kwargs = dict(
            color="#f2f2f2",
            fontsize=9.5,
            ha="center",
            va="top",
            fontname="Arial",
            fontstretch="normal",
        )

    fig = ax.figure
    if fig.canvas is not None:
        fig.canvas.draw()

    base = offset_copy(ax.transAxes, fig=fig, x=offset_pt[0], y=offset_pt[1], units="points")
    x_disp, y_disp = base.transform(ax_xy)
    x_anchor, y_anchor = ax.transData.inverted().transform((x_disp, y_disp))

    seg_len = total_length_m / float(max(n_segments, 1))
    if direction == "left":
        x0 = (x_anchor if align == "left" else x_anchor - total_length_m)
        xdir = +1
    elif direction == "right":
        x0 = (x_anchor if align == "left" else x_anchor + total_length_m)
        if align == "right":
            x0 = x_anchor - total_length_m
        xdir = +1
    else:
        raise ValueError("direction must be 'left' or 'right'")

    # Convert bar height (points) to data units using axes pixel height
    bbox = ax.get_window_extent()
    axpix_h = bbox.height
    y_min, y_max = ax.get_ylim()
    pt_to_data_y = (y_max - y_min) / axpix_h
    half_h = 0.5 * segment_height_pt * pt_to_data_y
    yb, yt = y_anchor - half_h, y_anchor + half_h

    colors = (segment_colors * ((n_segments + len(segment_colors) - 1) // len(segment_colors)))[:n_segments]

    patches = []
    for i in range(n_segments):
        xa = x0 + xdir * (i * seg_len)
        xb = x0 + xdir * ((i + 1) * seg_len)
        p = plt.Rectangle(
            (min(xa, xb), yb),
            abs(xb - xa),
            yt - yb,
            facecolor=colors[i],
            edgecolor=edgecolor,
            linewidth=edgewidth,
            zorder=5
        )
        ax.add_patch(p)
        patches.append(p)

    x_center = x0 + xdir * (total_length_m / 2.0)
    txt = None
    if label:
        txt = ax.text(x_center, y_anchor, f"{int(total_length_m)} m", **label_kwargs)
        dy = pad_text_pt if label_above else -pad_text_pt
        txt.set_transform(offset_copy(ax.transData, fig=fig, x=0, y=dy, units="points"))
        txt.set_zorder(6)

    if return_info:
        return {
            "center_data": (x_center, y_anchor),
            "y_anchor_data": y_anchor,
            "segment_height_pt": segment_height_pt,
            "offset_pt": offset_pt,
            "ax_xy": ax_xy,
            "total_length_m": total_length_m,
            "patches": patches,
            "text": txt,
        }
    return None

def add_compass(
    ax,
    ax_xy=(0.92, 0.18),
    offset_pt=(0, -95),
    arrow_len_pt=36,
    head_width_pt=10,
    head_length_pt=12,
    tail_width_pt=2.1,
    color="#f2f2f2",
    edgecolor="#f2f2f2",
    edgewidth=1.0,
    alpha=1.0,
    draw_N=True,
    N_fontsize=10,
    N_offset_pt=(0, 3)
):
    """
    North arrow drawn in AXES coordinates so it stays upright and consistent size.
    """
    fig = ax.figure
    if fig.canvas is not None:
        fig.canvas.draw()

    base = offset_copy(ax.transAxes, fig=fig, x=offset_pt[0], y=offset_pt[1], units="points")

    bbox = ax.get_window_extent()
    axpix_h = bbox.height
    dy_axes = (arrow_len_pt * fig.dpi / 72.0) / axpix_h

    x_axes, y_axes = ax_xy
    start = (x_axes, y_axes)
    end = (x_axes, y_axes + dy_axes)

    style = ArrowStyle.Simple(head_length=head_length_pt, head_width=head_width_pt, tail_width=tail_width_pt)
    patch = FancyArrowPatch(
        start, end,
        transform=ax.transAxes,
        arrowstyle=style,
        mutation_scale=1.0,
        linewidth=edgewidth,
        edgecolor=edgecolor,
        facecolor=color,
        alpha=alpha,
        joinstyle="miter",
        capstyle="butt",
        zorder=6
    )
    patch.set_transform(base)
    ax.add_patch(patch)

    if draw_N:
        tx = ax.text(
            x_axes, y_axes + dy_axes, "N",
            transform=ax.transAxes,
            ha="center",
            va="bottom",
            fontsize=N_fontsize,
            color=color,
            zorder=6,
            fontname="Arial"
        )
        tx.set_transform(offset_copy(
            ax.transAxes, fig=fig,
            x=N_offset_pt[0] + offset_pt[0],
            y=N_offset_pt[1] + offset_pt[1],
            units="points"
        ))

def _compact_destination_legend(*, show_dropout, gap_linestyle="--", gap_color="black"):
    """Return the notebook's map key for the lake, roost, releases, and gaps."""
    handles = [
        Patch(facecolor=LAKE_FILL, edgecolor=LAKE_EDGE, linewidth=.7,
              label=LAKE_LEGEND_LABEL),
        Line2D([0], [0], marker="*", color="none",
               markerfacecolor="white", markeredgecolor="black",
               markeredgewidth=0.8, markersize=7.2, label="Roost"),
        Line2D([0], [0], marker="X", color="none",
               markerfacecolor="white", markeredgecolor="black",
               markeredgewidth=0.8, markersize=6.2, label="Translocation"),
    ]
    if show_dropout:
        handles.append(Line2D([0, 1], [0, 0], color=gap_color, lw=1.0,
                              linestyle=gap_linestyle, alpha=0.95, label="Signal dropout"))
    return handles


def lake_outer_polygon_largest(geom):
    """
    Return a Polygon using the EXTERIOR ring of the largest polygon in `geom`.
    This is used ONLY for mask/field calculations (stable outer boundary).
    """
    if geom is None:
        return None

    if isinstance(geom, Polygon):
        main = geom
    elif isinstance(geom, MultiPolygon):
        main = max(list(geom.geoms), key=lambda p: float(p.area))
    else:
        try:
            return lake_outer_polygon_largest(geom.buffer(0))
        except Exception:
            return None

    return Polygon(main.exterior.coords)  # drop interiors/holes


def plot_treatment_coefficients_mu_kappa(idata_treatment, df_track, *, ax=None,
                                         save=True, save_path=None):
    """Population mu/kappa coefficients of the Bambi von Mises model (intercept + treatment effects) with circular/linear mean + 95% HDI.

    ``ax``: draw into an existing axes (for multi-panel figures) instead of
    creating its own figure; ``save`` is then the caller's business."""
    post = idata_treatment.posterior

    def _has(varname: str) -> bool:
        return varname in post.data_vars

    def _stack_1d(varname: str) -> np.ndarray:
        if not _has(varname):
            raise KeyError(f"Missing '{varname}' in posterior. Available: {list(post.data_vars)[:40]} ...")
        return post[varname].stack(sample=("chain", "draw")).values.astype(float)

    def circular_modulo(x):
        return (x + np.pi) % (2 * np.pi) - np.pi

    def circular_mean(theta):
        z = np.exp(1j * np.asarray(theta, float))
        return float(circular_modulo(np.angle(z.mean())))

    def circular_hdi(theta, hdi_prob=0.95):
        theta = np.asarray(theta, float)
        mu_c = circular_mean(theta)
        centered = circular_modulo(theta - mu_c)
        h = az.hdi(centered, prob=hdi_prob, skipna=True)
        low_c, high_c = float(h[0]), float(h[1])
        low = float(circular_modulo(low_c + mu_c))
        high = float(circular_modulo(high_c + mu_c))
        return low, high, mu_c

    def linear_hdi_mean(x, hdi_prob=0.95):
        x = np.asarray(x, float)
        h = az.hdi(x, prob=hdi_prob, skipna=True)
        return float(np.nanmean(x)), float(h[0]), float(h[1])

    def circ_dist(a, b):
        return float(circular_modulo(b - a))

    def _cat_dim(varname: str):
        da = post[varname]
        dims = [d for d in da.dims if d not in ("chain", "draw")]
        if len(dims) != 1:
            raise ValueError(f"Expected 1 non-(chain/draw) dim for '{varname}', got {da.dims}")
        return dims[0]

    def _sel_level(varname: str, lvl, nonref_levels):
        dim = _cat_dim(varname)
        coords = list(post[varname].coords[dim].values)
        if lvl in coords:
            return {dim: lvl}
        idx = nonref_levels.index(lvl)
        return {dim: coords[idx]}

    def _format_treatment_name(name: str) -> str:
        s = str(name).strip().lower()
        parts = [p.strip() for p in s.split(",") if p.strip()]
        if "control" in parts and len(parts) > 1:
            parts = [p for p in parts if p != "control"]
        if not parts:
            parts = ["control"]
        parts = sorted(parts)
        parts = [_title_first_alpha(p) for p in parts]
        return ", ".join(parts)

    # ---- treatment levels in fit order (for consistent colors/labels) ----
    treat_levels = (
        df_track["treatment"].cat.categories.tolist()
        if hasattr(df_track["treatment"], "cat")
        else sorted(df_track["treatment"].unique())
    )
    ref = treat_levels[0]
    nonref = treat_levels[1:]

    # ---- nice labels ----
    nice = {t: str(t) for t in treat_levels}
    if "treatmentName" in df_track.columns:
        name_map = df_track.groupby("treatment")["treatmentName"].first().to_dict()
        for t in treat_levels:
            nice[t] = _format_treatment_name(name_map.get(t, t))
    else:
        for t in treat_levels:
            nice[t] = _format_treatment_name(t)

    # ---- detect which coefficient blocks exist ----
    mu_has_intercept = _has("Intercept")
    mu_has_treat     = _has("treatment")

    k_has_intercept  = _has("kappa_Intercept")
    k_has_treat      = _has("kappa_treatment")

    have_mu_any = mu_has_intercept or mu_has_treat
    have_k_any  = k_has_intercept or k_has_treat
    if not (have_mu_any or have_k_any):
        raise ValueError(
            "Neither μ nor κ coefficients found in posterior. "
            "Expected at least one of: 'Intercept', 'treatment', 'kappa_Intercept', 'kappa_treatment'."
        )

    # ---- rows: include treatments if either μ or κ has treatment effects ----
    rows_have_treat = (mu_has_treat or k_has_treat) and (len(nonref) > 0)
    if rows_have_treat:
        terms_order = ["Control (Intercept)"] + [nice[t] for t in nonref]
        row_treatment = [ref] + nonref
    else:
        terms_order = ["Control (Intercept)"]
        row_treatment = [ref]

    y_base = np.arange(len(terms_order), dtype=float)

    # ---- colors by treatment row ----
    cmap = mpl.colormaps.get_cmap("tab10")
    treat_to_color = {t: cmap(i % 10) for i, t in enumerate(treat_levels)}

    # ---- allocate summaries (NaN = not present / not plotted) ----
    n = len(terms_order)
    mu_mean = np.full(n, np.nan)
    mu_lo   = np.full(n, np.nan)
    mu_hi   = np.full(n, np.nan)

    k_mean  = np.full(n, np.nan)
    k_lo    = np.full(n, np.nan)
    k_hi    = np.full(n, np.nan)

    # ---- fill intercept row (if present) ----
    if mu_has_intercept:
        mu_draws = circular_modulo(_stack_1d("Intercept"))
        mu_lo[0], mu_hi[0], mu_mean[0] = circular_hdi(mu_draws, hdi_prob=0.95)

    if k_has_intercept:
        k_draws = _stack_1d("kappa_Intercept")
        k_mean[0], k_lo[0], k_hi[0] = linear_hdi_mean(k_draws, hdi_prob=0.95)

    # ---- fill treatment rows (only for the parameters that exist) ----
    if rows_have_treat:
        for i, lvl in enumerate(nonref, start=1):
            if mu_has_treat:
                mu_draws = (
                    post["treatment"]
                    .sel(**_sel_level("treatment", lvl, nonref))
                    .stack(sample=("chain", "draw"))
                    .values.astype(float)
                )
                mu_draws = circular_modulo(mu_draws)
                mu_lo[i], mu_hi[i], mu_mean[i] = circular_hdi(mu_draws, hdi_prob=0.95)

            if k_has_treat:
                k_draws = (
                    post["kappa_treatment"]
                    .sel(**_sel_level("kappa_treatment", lvl, nonref))
                    .stack(sample=("chain", "draw"))
                    .values.astype(float)
                )
                k_mean[i], k_lo[i], k_hi[i] = linear_hdi_mean(k_draws, hdi_prob=0.95)

    # ---- xerr (NaN-safe; we’ll skip plotting where missing) ----
    mu_xerr = np.full((2, n), np.nan)
    for i in range(n):
        if np.isfinite(mu_mean[i]) and np.isfinite(mu_lo[i]) and np.isfinite(mu_hi[i]):
            mu_xerr[:, i] = [
                abs(circ_dist(mu_lo[i], mu_mean[i])),
                abs(circ_dist(mu_mean[i], mu_hi[i])),
            ]

    k_xerr = np.full((2, n), np.nan)
    for i in range(n):
        if np.isfinite(k_mean[i]) and np.isfinite(k_lo[i]) and np.isfinite(k_hi[i]):
            k_xerr[:, i] = [k_mean[i] - k_lo[i], k_hi[i] - k_mean[i]]

    # ---- y offsets: only separate μ/κ if both are present anywhere ----
    if have_mu_any and have_k_any:
        dy = 0.16
        y_mu = y_base - dy
        y_k  = y_base + dy
    else:
        dy = 0.0
        y_mu = y_base
        y_k  = y_base

    # ---- plot ----
    own_fig = ax is None
    if own_fig:
        fig = plt.figure(figsize=(1.8, 0.40 * len(terms_order)), dpi=_plots.DEFAULT_DISPLAY_DPI)
        ax = plt.gca()
    else:
        fig = ax.figure

    for i in range(n):
        c = treat_to_color[row_treatment[i]]

        # μ
        if np.isfinite(mu_mean[i]) and np.all(np.isfinite(mu_xerr[:, i])):
            ax.errorbar(
                mu_mean[i], y_mu[i], xerr=mu_xerr[:, [i]],
                fmt="D", color=c, ecolor=c,
                capsize=3, elinewidth=1, capthick=1,
                markersize=5,
                label=None,
            )

        # κ
        if np.isfinite(k_mean[i]) and np.all(np.isfinite(k_xerr[:, i])):
            ax.errorbar(
                k_mean[i], y_k[i], xerr=k_xerr[:, [i]],
                fmt="^", color=c, ecolor=c,
                capsize=3, elinewidth=1, capthick=1,
                markersize=5,
                label=None,
            )

    ax.axvline(0.0, linestyle="--", linewidth=1, color="k", zorder=0)
    ax.set_yticks(y_base)
    ax.set_yticklabels(terms_order)
    ax.invert_yaxis()
    ax.set_xlabel("Coefficient value")

    # ---- legend: only include what we actually plotted ----
    leg_c = "0.2"
    handles = []
    if have_mu_any:
        handles.append(Line2D([0], [0], marker="D", linestyle="None", color=leg_c, markersize=5, label="μ"))
    if have_k_any:
        handles.append(Line2D([0], [0], marker="^", linestyle="None", color=leg_c, markersize=5, label="κ"))
    if handles:
        ax.legend(handles=handles, loc="lower right", frameon=False)

    if own_fig:
        _save(fig, save, save_path)
    return fig

def plot_treatment_pred_density_at0_mu_kappa(idata_treatment, df_track, *, ax=None,
                                             save=True, save_path=None):
    """Predictive density at 0 deg of the Bambi von Mises model for the population intercept and each treatment shift (mean + 95% HDI, uniform reference line).

    ``ax``: draw into an existing axes (for multi-panel figures) instead of
    creating its own figure; ``save`` is then the caller's business."""
    post = idata_treatment.posterior

    # ----------------------
    # user knobs
    # ----------------------
    theta0_deg = 0.0
    theta0 = np.deg2rad(theta0_deg)  # radians

    # hide ONLY y ticks + labels (keep y-axis spine)
    HIDE_TREATMENT_TICKS_AND_LABELS = True
    show_treatment_labels = not HIDE_TREATMENT_TICKS_AND_LABELS
    show_treatment_ticks  = not HIDE_TREATMENT_TICKS_AND_LABELS

    # figure sizing (auto-narrow if both labels + ticks hidden)
    fig_width = None            # set a float to force width (e.g., 2.1)
    fig_width_with_labels = 3.3
    fig_width_no_labels   = 2.3

    # marker/interval style to match your other plots
    CAP = 0.18
    LW  = 1.2
    MS  = 5
    HDI_PROB = 0.95
    PALETTE_NAME = "colorblind"

    # ----------------------
    # helpers
    # ----------------------
    def _has(varname: str) -> bool:
        return varname in post.data_vars

    def vonmises_pdf(theta, mu, kappa):
        # pdf(theta | mu, kappa) = exp(kappa cos(theta-mu)) / (2π I0(kappa))
        return np.exp(kappa * np.cos(theta - mu)) / (2.0 * np.pi * np.i0(kappa))

    def _stack_samples(da):
        return da.stack(sample=("chain", "draw")).values.astype(float)

    def _format_treatment_name(name: str) -> str:
        s = str(name).strip().lower()
        parts = [p.strip() for p in s.split(",") if p.strip()]
        if "control" in parts and len(parts) > 1:
            parts = [p for p in parts if p != "control"]
        if not parts:
            parts = ["control"]
        parts = sorted(parts)
        parts = [_title_first_alpha(p) for p in parts]
        return ", ".join(parts)

    def _cat_dim(varname: str):
        da = post[varname]
        dims = [d for d in da.dims if d not in ("chain", "draw")]
        if len(dims) != 1:
            raise ValueError(f"Expected 1 non-(chain/draw) dim for '{varname}', got {da.dims}")
        return dims[0]

    def _sel_level(varname: str, lvl, nonref_levels):
        dim = _cat_dim(varname)
        coords = list(post[varname].coords[dim].values)
        if lvl in coords:
            return {dim: lvl}
        idx = nonref_levels.index(lvl)
        return {dim: coords[idx]}

    # ----------------------
    # require intercepts for μ and κ (density needs both)
    # ----------------------
    if not _has("Intercept"):
        raise KeyError(f"Missing 'Intercept' (needed for μ). Available: {list(post.data_vars)[:40]} ...")
    if not _has("kappa_Intercept"):
        raise KeyError(f"Missing 'kappa_Intercept' (needed for κ). Available: {list(post.data_vars)[:40]} ...")

    mu_has_treat = _has("treatment")
    k_has_treat  = _has("kappa_treatment")

    # ----------------------
    # treatment levels (fit order)
    # ----------------------
    treat_levels = (
        df_track["treatment"].cat.categories.tolist()
        if hasattr(df_track["treatment"], "cat")
        else sorted(df_track["treatment"].unique())
    )
    ref = treat_levels[0]
    nonref = treat_levels[1:]

    # ----------------------
    # nice labels
    # ----------------------
    nice = {t: str(t) for t in treat_levels}
    if "treatmentName" in df_track.columns:
        # observed=False avoids dropping unused categories if treatment is categorical
        name_map = df_track.groupby("treatment", observed=False)["treatmentName"].first().to_dict()
        for t in treat_levels:
            nice[t] = _format_treatment_name(name_map.get(t, t))
    else:
        for t in treat_levels:
            nice[t] = _format_treatment_name(t)

    # ----------------------
    # rows to plot
    # include treatment rows if either μ or κ has treatment effects
    # ----------------------
    rows_have_treat = (mu_has_treat or k_has_treat) and (len(nonref) > 0)
    if rows_have_treat:
        labels = ["Control"] + [nice[t] for t in nonref]
        row_treatment = [ref] + nonref
    else:
        labels = ["Control"]
        row_treatment = [ref]

    # ----------------------
    # pull population-level intercept draws
    # ----------------------
    b0_mu = _stack_samples(post["Intercept"])        # (S,)
    b0_k  = _stack_samples(post["kappa_Intercept"])  # (S,)

    # ----------------------
    # compute density at theta0 for each row
    # ----------------------
    dens_draws_by_row = []
    for t in row_treatment:
        eta_mu = b0_mu.copy()
        eta_k  = b0_k.copy()

        if t != ref:
            if mu_has_treat:
                b_trt_mu = _stack_samples(post["treatment"].sel(**_sel_level("treatment", t, nonref)))
                eta_mu = eta_mu + b_trt_mu
            if k_has_treat:
                b_trt_k = _stack_samples(post["kappa_treatment"].sel(**_sel_level("kappa_treatment", t, nonref)))
                eta_k = eta_k + b_trt_k

        mu    = circular_modulo(eta_mu)
        kappa = softplus(eta_k)

        dens0 = vonmises_pdf(theta0, mu, kappa)  # (S,)
        dens_draws_by_row.append(dens0)

    # ----------------------
    # summaries: mean + HDI
    # ----------------------
    mean = np.array([d.mean() for d in dens_draws_by_row], float)
    hdi  = np.array([az.hdi(d, prob=HDI_PROB) for d in dens_draws_by_row], float)  # (K, 2)
    lo, hi = hdi[:, 0], hdi[:, 1]

    # ----------------------
    # seaborn colorblind palette (stable order by treat_levels)
    # ----------------------
    palette = sns.color_palette(PALETTE_NAME, n_colors=len(treat_levels))
    treat_to_color = {t: palette[i] for i, t in enumerate(treat_levels)}
    colors = [treat_to_color[t] for t in row_treatment]

    # ----------------------
    # figure width (auto-narrow if hiding both y labels + y ticks)
    # ----------------------
    if fig_width is None:
        if (not show_treatment_labels) and (not show_treatment_ticks):
            fig_width = fig_width_no_labels
        else:
            fig_width = fig_width_with_labels

    fig_height = 0.35 * len(labels)

    # ----------------------
    # plot (match horizontal mean ± HDI style)
    # ----------------------
    y = np.arange(len(labels), dtype=float)

    own_fig = ax is None
    if own_fig:
        fig = plt.figure(figsize=(fig_width, fig_height), dpi=DPI)
        ax = plt.gca()
    else:
        fig = ax.figure

    for i in range(len(labels)):
        c = colors[i]
        ax.hlines(y[i], lo[i], hi[i], color=c, linewidth=LW, zorder=2)
        ax.vlines([lo[i], hi[i]], y[i] - CAP, y[i] + CAP, color=c, linewidth=LW, zorder=2)
        ax.plot(mean[i], y[i], "o", color=c, markersize=MS, markeredgewidth=0.0, zorder=3)

    # uniform reference (constant density 1/(2π))
    unif = 1.0 / (2.0 * np.pi)
    ax.axvline(unif, color="black", linestyle="--", linewidth=1)

    # y-axis: keep spine, optionally hide ONLY ticks/labels
    ax.set_yticks(y)
    if show_treatment_labels:
        ax.set_yticklabels(labels, fontsize=8)
    else:
        ax.set_yticklabels([""] * len(y))

    ax.tick_params(
        axis="y",
        which="both",
        left=show_treatment_ticks,
        length=3 if show_treatment_ticks else 0,
        labelleft=show_treatment_labels,
    )

    ax.invert_yaxis()
    ax.margins(y=0.12)
    ax.set_xlabel("Predictive density")

    # x-lims (include uniform line)
    xmin = float(min(np.min(lo), unif))
    xmax = float(max(np.max(hi), unif))
    pad = 0.10 * (xmax - xmin if xmax > xmin else 1.0)
    ax.set_xlim(xmin - pad, xmax + pad)

    # style clean-up to match other plot
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)

    if own_fig:
        plt.tight_layout()
        _save(fig, save, save_path)
    return fig

def plot_delta_total_and_by_treatment(
    delta_df,
    *,
    treatment_order=None,
    save=True,
    save_path=None,
    title=None,
    xlabel="ELPD difference (vMU - vM)",
    dpi=_plots.DEFAULT_DISPLAY_DPI,
    vline_at_zero=True,
    y_step=1.35,
    y_margins=0.10,
    ax=None,
    treatment_colors=None,
):
    """Plot paired ELPD differences on a new or supplied axis."""
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt

    out = delta_df.copy().reset_index(drop=True)

    treat_rows = out[out["row_type"] == "treatment"].copy()
    total_row = out[out["row_type"] == "total"].copy()

    if treatment_order is None:
        treatment_order = (
            treat_rows["treatment"].cat.categories.tolist()
            if len(treat_rows) and hasattr(treat_rows["treatment"], "cat")
            else sorted(treat_rows["treatment"].dropna().unique())
        )

    treat_rows["treatment"] = pd.Categorical(
        treat_rows["treatment"], categories=list(treatment_order), ordered=True
    )
    treat_rows = treat_rows.sort_values("treatment")

    out = pd.concat([total_row, treat_rows], ignore_index=True)

    if treatment_colors is None:
        cmap = mpl.colormaps.get_cmap("tab10")
        treatment_colors = {t: cmap(i % 10) for i, t in enumerate(treatment_order)}

    y = np.arange(len(out), dtype=float) * float(y_step)

    standalone = ax is None
    if standalone:
        fig_h = max(1.35, (0.20 * y_step) * len(out) + 0.20)
        fig, ax = plt.subplots(figsize=(3.0, fig_h), dpi=dpi)
    else:
        fig = ax.figure

    if vline_at_zero:
        ax.axvline(0.0, linestyle="--", linewidth=1.0, color="k", zorder=0)

    for yy, (_, r) in zip(y, out.iterrows()):
        x = float(r["delta_elpd"])
        se = float(r["se_delta_elpd"]) if np.isfinite(r.get("se_delta_elpd", np.nan)) else np.nan

        if r["row_type"] == "total":
            color = "black"
            ecolor = "black"
        else:
            t = r["treatment"]
            color = treatment_colors.get(t, "black")
            ecolor = color

        if np.isfinite(se):
            # error bars + caps (NO marker here)
            ax.errorbar(
                x, yy, xerr=se,
                fmt="none",
                ecolor=ecolor,
                capsize=3, capthick=1,   # <-- caps WILL show
                elinewidth=1,
                zorder=2
            )

        # marker (no edge)
        ax.plot(
            x, yy, "o",
            color=color,
            markersize=6,
            markeredgecolor="none",     # <-- no outline
            markeredgewidth=0,
            zorder=3
        )

    ax.set_yticks(y)
    ax.set_yticklabels(out["label"].tolist(), fontsize=8)
    ax.margins(y=float(y_margins))
    ax.invert_yaxis()

    ax.set_xlabel(xlabel)
    if title:
        ax.set_title(title)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)

    if standalone:
        fig.tight_layout()
    _save(fig, save, save_path)
    return fig, ax

def plot_delta_subplots_by_treatment(res_ind, treatment_order, *, save=True, save_path=None):
    """
    One row of subplots, one per treatment.
    Within each subplot, y-axis = individuals (sorted by delta_elpd).
    """
    res = res_ind.copy()
    res["treatment"] = pd.Categorical(res["treatment"], categories=list(treatment_order), ordered=True)

    # seaborn colorblind palette (stable order)
    palette = sns.color_palette("colorblind", n_colors=len(treatment_order))
    treat_to_color = {t: palette[i] for i, t in enumerate(treatment_order)}
    k = len(treatment_order)

    # global x-limits incl. errorbars
    global_min, global_max = np.inf, -np.inf
    for t in treatment_order:
        sub = res[res["treatment"] == t].sort_values("delta_elpd", ascending=False)
        if sub.empty:
            continue
        x = sub["delta_elpd"].to_numpy()
        xe = sub["se_delta_elpd"].to_numpy()
        xe = np.where(np.isfinite(xe), xe, 0.0)
        global_min = min(global_min, float(np.min(x - xe)))
        global_max = max(global_max, float(np.max(x + xe)))

    if not np.isfinite(global_min):
        global_min, global_max = -1.0, 1.0
    pad = 0.06 * (global_max - global_min if global_max > global_min else 1.0)
    xlim = (global_min - pad, global_max + pad)

    # compact sizing
    max_n = int(res.groupby("treatment").size().max()) if len(res) else 1
    fig_w = max(5.5, 1.6 * k)
    fig_h = max(2.0, 0.18 * max_n + 0.8)

    fig, axes = plt.subplots(1, k, figsize=(fig_w, fig_h), dpi=_plots.DEFAULT_DISPLAY_DPI, sharex=True)
    if k == 1:
        axes = [axes]

    marker_size = 3
    cap_size = 2
    err_lw = 0.8
    title_fs = 9
    ytick_fs = 7
    xtick_fs = 8

    for i, t in enumerate(treatment_order):
        ax = axes[i]
        sub = (res[res["treatment"] == t]
               .sort_values("delta_elpd", ascending=False)
               .reset_index(drop=True))

        label = sub["treatment_label"].iloc[0] if len(sub) else str(t)
        ax.set_title(label, fontsize=title_fs)
        ax.axvline(0.0, linestyle="--", linewidth=0.9, color="k", alpha=0.8, zorder=0)

        if len(sub):
            y = np.arange(len(sub))
            x = sub["delta_elpd"].to_numpy()
            xe = sub["se_delta_elpd"].to_numpy()
            color = treat_to_color.get(t, "black")

            for yy, xx, xerr in zip(y, x, xe):
                if np.isfinite(xerr):
                    ax.errorbar(
                        xx, yy, xerr=xerr,
                        fmt="o", capsize=cap_size, elinewidth=err_lw,
                        markersize=marker_size,
                        color=color, markeredgecolor=color,
                        markeredgewidth=0.5, zorder=3
                    )
                else:
                    ax.plot(
                        xx, yy, "o",
                        markersize=marker_size,
                        color=color, markeredgecolor=color,
                        markeredgewidth=0.5, zorder=3
                    )

            ax.set_yticks(y)
            ax.set_yticklabels(sub["individual"].astype(str).tolist(), fontsize=ytick_fs)
            ax.invert_yaxis()
        else:
            ax.set_yticks([])

        ax.set_xlim(*xlim)
        ax.tick_params(axis="x", labelsize=xtick_fs)
        ax.grid(False)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        if i != 0:
            ax.tick_params(axis="y", length=0)
            ax.set_ylabel("")

    fig.supxlabel("ELPD difference (vMU - vM)", fontsize=9)
    plt.tight_layout()

    _save(fig, save, save_path)
    return fig

def plot_mean_hdi_horizontal(
    res, value_col, lo_col, hi_col, xlabel, *,
    xlim=None, save=True, save_path=None,
    cap=0.18,
    lw=1.2,
    ms=5,
    palette_name="colorblind",
    show_treatment_labels=True,  # show/hide y tick labels (treatment names)
    show_treatment_ticks=True,   # show/hide y tick marks
    fig_width=None,              # override width (optional)
    fig_width_with_labels=3.3,   # default width when labels/ticks shown
    fig_width_no_labels=2.3,     # default width when labels+ticks hidden
    vline_x=None,                # optional dashed vertical reference
    vline_color="black",
    vline_ls="--",
    vline_lw=1.0,
):
    colors = sns.color_palette(palette_name, n_colors=len(res))
    y = np.arange(len(res), dtype=float)

    # --- auto width: narrower when BOTH labels and ticks are hidden ---
    if fig_width is None:
        if (not show_treatment_labels) and (not show_treatment_ticks):
            fig_width = fig_width_no_labels
        else:
            fig_width = fig_width_with_labels

    fig_height = 0.35 * len(res)
    fig = plt.figure(figsize=(fig_width, fig_height), dpi=DPI)
    ax = plt.gca()

    for yy, (_, r), c in zip(y, res.iterrows(), colors):
        x  = float(r[value_col])
        lo = float(r[lo_col])
        hi = float(r[hi_col])

        ax.hlines(yy, lo, hi, color=c, linewidth=lw, zorder=2)
        ax.vlines([lo, hi], yy - cap, yy + cap, color=c, linewidth=lw, zorder=2)
        ax.plot(x, yy, "o", color=c, markersize=ms, markeredgewidth=0.0, zorder=3)

    if vline_x is not None:
        ax.axvline(float(vline_x), color=vline_color, linestyle=vline_ls, linewidth=vline_lw, zorder=1)

    # keep y-axis spine; hide only ticks/labels if requested
    ax.set_yticks(y)

    if show_treatment_labels:
        ax.set_yticklabels(res["label"].tolist(), fontsize=8)
    else:
        ax.set_yticklabels([""] * len(y))

    ax.tick_params(
        axis="y",
        which="both",
        left=show_treatment_ticks,
        length=3 if show_treatment_ticks else 0,
        labelleft=show_treatment_labels,
    )

    ax.invert_yaxis()
    ax.margins(y=0.12)

    ax.set_xlabel(xlabel)
    if xlim is not None:
        ax.set_xlim(*xlim)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)

    plt.tight_layout()
    _save(fig, save, save_path)
    return fig, ax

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
    show_y=False,          # NO treatment labels/ticks
    cap=0.18,
    lw=1.2,
    ms=5,
):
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

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)

def plot_ppc_by_treatment(
    treat_levels, angles, bin_centers, obs_boot, ppc, treatment_label_map=None,
    *, save=True, save_path=None,
):
    """Polar population-level PPC per treatment: bootstrap KDE bands of the
    observed goal-relative headings vs the posterior-predictive KDE bands."""
    EDGE_RADIUS = 0.55
    BAND_ALPHA = 0.25
    HDI_PROB = 0.90  # 90% bands, matching the paper
    k = len(treat_levels)
    fig, axes = plt.subplots(
        1, k,
        figsize=(0.95 * k, 1.25),
        dpi=DPI,
        subplot_kw={"projection": "polar"},
        squeeze=True
    )
    if k == 1:
        axes = [axes]

    # --- swapped tab10 -> seaborn "colorblind" (keep cycling behavior) ---
    base_palette = sns.color_palette("colorblind", 10)
    colors = [base_palette[i % 10] for i in range(k)]

    # ---- convert theta to [0, 2pi) and sort for plotting ----
    theta_plot = (angles + 2 * np.pi) % (2 * np.pi)
    order = np.argsort(theta_plot)
    theta_plot = theta_plot[order]

    bins_plot = (bin_centers + 2 * np.pi) % (2 * np.pi)
    b_order = np.argsort(bins_plot)
    bins_plot = bins_plot[b_order]

    # ---- close the seam at 0° to avoid a thin renderer gap ----
    def _close_circle(theta, y):
        theta_c = np.concatenate([theta, [2.0 * np.pi]])
        y_c     = np.concatenate([y,     [y[0]]])
        return theta_c, y_c

    # Determine global density max (for consistent r scaling)
    global_hi = 0.0
    for t in treat_levels:
        _, o_lo, o_hi = summarize_band(obs_boot[t]["kde"], HDI_PROB)
        _, p_lo, p_hi = summarize_band(ppc[t]["kde"], HDI_PROB)
        global_hi = max(global_hi, float(np.nanmax(o_hi)), float(np.nanmax(p_hi)))

        _, _, o_hhi = summarize_band(obs_boot[t]["hist"], HDI_PROB)
        _, _, p_hhi = summarize_band(ppc[t]["hist"], HDI_PROB)
        global_hi = max(global_hi, float(np.nanmax(o_hhi)), float(np.nanmax(p_hhi)))

    # outer ring corresponds roughly to the upper density envelope (leave headroom)
    outer_ring = EDGE_RADIUS + 0.5
    rmax = EDGE_RADIUS + 0.5 * 1.15

    for ax, t, col in zip(axes, treat_levels, colors):
        format_polar(ax, edge_radius=EDGE_RADIUS, outer_radius=outer_ring)
        ax.set_ylim(0, rmax)

        # ---- Observed bootstrap KDE (black dashed + band) ----
        o_med, o_lo, o_hi = summarize_band(obs_boot[t]["kde"], HDI_PROB)
        o_med, o_lo, o_hi = o_med[order], o_lo[order], o_hi[order]

        theta_c, o_med_c = _close_circle(theta_plot, o_med)
        _,       o_lo_c  = _close_circle(theta_plot, o_lo)
        _,       o_hi_c  = _close_circle(theta_plot, o_hi)

        ax.fill_between(
            theta_c, EDGE_RADIUS + o_lo_c, EDGE_RADIUS + o_hi_c,
            color="black", alpha=BAND_ALPHA, edgecolor="none", zorder=1
        )
        ax.plot(
            theta_c, EDGE_RADIUS + o_med_c,
            color="black", ls="--", lw=LINE_LW, zorder=3
        )

        # ---- PPC KDE (color solid + band) ----
        p_med, p_lo, p_hi = summarize_band(ppc[t]["kde"], HDI_PROB)
        p_med, p_lo, p_hi = p_med[order], p_lo[order], p_hi[order]

        theta_c, p_med_c = _close_circle(theta_plot, p_med)
        _,       p_lo_c  = _close_circle(theta_plot, p_lo)
        _,       p_hi_c  = _close_circle(theta_plot, p_hi)

        ax.fill_between(
            theta_c, EDGE_RADIUS + p_lo_c, EDGE_RADIUS + p_hi_c,
            color=col, alpha=BAND_ALPHA, edgecolor="none", zorder=2
        )
        ax.plot(
            theta_c, EDGE_RADIUS + p_med_c,
            color=col, lw=LINE_LW, zorder=4
        )

        # # ---- Observed bootstrap histogram (points + error bars) ----
        # h_med, h_lo, h_hi = summarize_band(obs_boot[t]["hist"], HDI_PROB)
        # h_med, h_lo, h_hi = h_med[b_order], h_lo[b_order], h_hi[b_order]
        # yerr = np.vstack([h_med - h_lo, h_hi - h_med])
        #
        # # Optional seam-close for histogram too:
        # bins_c, h_med_c = _close_circle(bins_plot, h_med)
        # _,      h_lo_c  = _close_circle(bins_plot, h_lo)
        # _,      h_hi_c  = _close_circle(bins_plot, h_hi)
        # yerr_c = np.vstack([h_med_c - h_lo_c, h_hi_c - h_med_c])
        #
        # ax.errorbar(
        #     bins_c,
        #     EDGE_RADIUS + h_med_c,
        #     yerr=yerr_c,
        #     fmt="o",
        #     ecolor="black",
        #     markeredgecolor="black",
        #     markerfacecolor="black",
        #     lw=0.8,
        #     capsize=2,
        #     markersize=2,
        #     zorder=5
        # )

        title = str(t)
        if treatment_label_map is not None:
            title = format_treatment_title(t, treatment_label_map)

        ax.set_title(title, pad=6)

    # Shared legend
    handles = [
        mpl.lines.Line2D([0], [0], color="black", ls="--", lw=1.2, label="Data"),
        mpl.lines.Line2D([0], [0], color="black", lw=1.2, label="Model"),
    ]

    fig.legend(handles=handles, loc="center", bbox_to_anchor=(0.5, 0.02),
               ncol=3, frameon=True, handlelength=1.6, columnspacing=1.2)

    fig.subplots_adjust(left=0.03, right=0.99, top=0.93, bottom=0.18, wspace=0.22)

    _save(fig, save, save_path)
    return fig

def plot_individual_ppc_grid(ppc, *, save=True, save_path=None):
    """Polar grid (one panel per tag) of each animal's bootstrap KDE bands vs
    its posterior-predictive KDE bands; ``ppc`` is the dict from
    ``posthoc.individual_ppc``."""
    results = ppc["results"]
    angles = ppc["angles"]
    to_r = ppc["to_r"]
    RMAX = ppc["RMAX"]
    EDGE_RADIUS = ppc["EDGE_RADIUS"]
    AMP = ppc["AMP"]
    treat_levels = ppc["treat_levels"]
    treat_to_color = ppc["treat_to_color"]
    nice_treat_label = ppc["nice_treat_label"]
    treat_to_color = {
        t: c for t, c in zip(
            treat_levels,
            sns.color_palette("colorblind", n_colors=len(treat_levels))
        )
    }

    def _polar_format_grid(ax, rmax):
        ax.spines["polar"].set_visible(False)
        ax.grid(False)
        ax.set_yticks([])
        ax.set_yticklabels([])

        # Only show 0° label, with NO tick mark/line
        ax.set_xticks([0.0])
        ax.set_xticklabels(["0°"])
        ax.tick_params(axis="x", pad=-3, length=0, width=0)

        ax.set_ylim(0, rmax)
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)

        # Rings (outermost removed)
        ax.add_artist(Circle((0, 0), EDGE_RADIUS, transform=ax.transData._b,
                             color="0.80", fill=False, linewidth=0.6))
        ax.add_artist(Circle((0, 0), EDGE_RADIUS + 0.5 * AMP, transform=ax.transData._b,
                             color="0.86", fill=False, linewidth=0.6))

        # Gray radial reference line at 0°
        ax.plot([0, 0], [EDGE_RADIUS, rmax], color="0.85", lw=0.8, zorder=0)

    # ============================================================
    # Plot grid
    # ============================================================
    n = len(results)
    ncols = N_COLS
    nrows = int(np.ceil(n / ncols))

    fig, axes = plt.subplots(
        nrows, ncols,
        figsize=(0.86 * ncols, 0.86 * nrows),
        dpi=DPI,
        subplot_kw={"projection": "polar"},
        squeeze=False
    )

    # Delete unused axes
    for k in range(n, nrows * ncols):
        fig.delaxes(axes[k // ncols, k % ncols])

    for i, r in enumerate(results):
        ax = axes[i // ncols, i % ncols]
        _polar_format_grid(ax, rmax=RMAX)

        treat = r["treat"]
        col = treat_to_color.get(treat, "tab:blue")

        # Observed bootstrap KDE
        ax.fill_between(
            angles, to_r(r["obs_lo"]), to_r(r["obs_hi"]),
            facecolor="0.2", edgecolor="none", alpha=0.18, zorder=1
        )
        ax.plot(angles, to_r(r["obs_med"]), color="0.05", lw=0.9, ls="--", zorder=3)

        # PPC KDE
        ax.fill_between(
            angles, to_r(r["ppc_lo"]), to_r(r["ppc_hi"]),
            facecolor=col, edgecolor="none", alpha=0.28, zorder=2
        )
        ax.plot(angles, to_r(r["ppc_med"]), color=col, lw=1.0, ls="-", zorder=4)

        # Title (tight)
        ax.text(
            0.5, 1.2, f"{r['tag']}",
            transform=ax.transAxes, ha="center", va="bottom",
            fontsize=6, fontweight="bold",
        )

    # Legend
    handles_treat = [Line2D([0], [0], color=treat_to_color[t], lw=2.0) for t in treat_levels]
    labels_treat  = [nice_treat_label[t] for t in treat_levels]

    handles = [
        Line2D([0], [0], color="black", lw=1.6, ls="--"),
        Line2D([0], [0], color="black", lw=1.6, ls="-"),
    ] + handles_treat
    labels = ["Data", "Model"] + labels_treat

    fig.legend(
        handles, labels,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.012),
        ncol=min(6, len(labels)),
        frameon=True,
        handlelength=1.6,
        columnspacing=0.9
    )

    fig.subplots_adjust(
        left=0.015, right=0.985, top=0.985, bottom=0.085,
        wspace=0.25, hspace=0.45
    )

    _save(fig, save, save_path)
    return fig

def _polar_format_mix(ax, *, rmax):
    ax.spines["polar"].set_visible(False)
    ax.set_xticks([])
    ax.set_xticklabels([])
    ax.grid(False)
    ax.set_yticks([])
    ax.set_yticklabels([])

    ax.plot([0, 0], [EDGE_RADIUS, rmax], color="0.80", lw=0.9, ls="-", zorder=0)

    ax.add_artist(Circle((0, 0), EDGE_RADIUS,       transform=ax.transData._b,
                         color="0.75", fill=False, linewidth=OUTER_LW))
    ax.add_artist(Circle((0, 0), EDGE_RADIUS + AMP, transform=ax.transData._b,
                         color="0.85", fill=False, linewidth=OUTER_LW))

def _vonmises_pdf_mix(theta, mu, kappa):
    return np.exp(kappa * np.cos(theta - mu)) / (2 * np.pi * np.i0(kappa))

def plot_mixture_polar_pdfs(idata_mix_full, df_track, *, save=True, save_path=None):
    """2x2 polar panels of the full vMU mixture's predictive density on the
    goal-relative circle, population level, one panel per treatment band."""
    HDI_PROB = 0.95
    MAX_DRAWS = 4000
    EDGE_RADIUS = 1.0
    AMP = 1.0
    BAND_ALPHA = 0.35
    KAPPA_UNIFORM = 1e-6
    THETA_N = 900
    SHOW_LEGEND = False
    post = idata_mix_full.posterior

    # required base vars
    required = ["mu0", "eta_kappa0", "logit_p0"]
    missing = [v for v in required if v not in post.data_vars]
    if missing:
        raise KeyError(f"Missing {missing}. Available: {list(post.data_vars)[:120]} ...")

    # optional treatment vars (present in full model)
    has_mu_treat    = "mu_treat" in post.data_vars
    has_kappa_treat = "kappa_treat" in post.data_vars
    has_beta_treat  = "beta_treat" in post.data_vars

    # treatment levels/order (reference = first level)
    treat_levels = (
        df_track["treatment"].cat.categories.tolist()
        if hasattr(df_track["treatment"], "cat")
        else sorted(df_track["treatment"].unique())
    )
    ref = treat_levels[0]
    nonref = treat_levels[1:]

    # labels
    nice = {t: _format_treatment_name(t) for t in treat_levels}
    if "treatmentName" in df_track.columns:
        name_map = df_track.groupby("treatment", observed=False)["treatmentName"].first().to_dict()
        for t in treat_levels:
            nice[t] = _format_treatment_name(name_map.get(t, t))

    # panels: include all treatments if any treatment effect exists; else just control
    has_any_treat = (has_mu_treat or has_kappa_treat or has_beta_treat) and (len(nonref) > 0)
    if has_any_treat:
        panel_levels = [ref] + nonref
        panel_labels = ["Control"] + [nice[t] for t in nonref]
    else:
        panel_levels = [ref]
        panel_labels = ["Control"]

    # fixed 2x2 layout supports up to 4 panels
    if len(panel_levels) > 4:
        raise ValueError(
            f"2x2 layout supports up to 4 panels, but got {len(panel_levels)}. "
            "Filter panel_levels or switch to a larger grid."
        )

    # colors: seaborn colorblind (stable ordering by treat_levels)
    palette = sns.color_palette("colorblind", n_colors=max(3, len(treat_levels)))
    treat_to_color = {t: palette[i % len(palette)] for i, t in enumerate(treat_levels)}
    panel_colors = [treat_to_color[t] for t in panel_levels]

    # posterior draws (population-level only)
    rng = np.random.default_rng(123)
    theta = np.linspace(-np.pi, np.pi, THETA_N, endpoint=False)

    mu0 = circular_modulo(_stack_samples_first(post["mu0"]))          # (S,)
    ek0 = _stack_samples_first(post["eta_kappa0"]).reshape(-1)        # (S,)
    lp0 = _stack_samples_first(post["logit_p0"]).reshape(-1)          # (S,)

    if has_mu_treat:
        mu_tr = _stack_samples_first(post["mu_treat"])                # (S, Kmu)
        if mu_tr.ndim == 1:
            mu_tr = mu_tr[:, None]

    if has_kappa_treat:
        kt = _stack_samples_first(post["kappa_treat"])                # (S, Kk)
        if kt.ndim == 1:
            kt = kt[:, None]

    if has_beta_treat:
        bt = _stack_samples_first(post["beta_treat"])                 # (S, Kp)
        if bt.ndim == 1:
            bt = bt[:, None]

    # subsample once
    S = mu0.shape[0]
    if MAX_DRAWS is not None and S > MAX_DRAWS:
        idx = rng.choice(S, size=MAX_DRAWS, replace=False)
        mu0 = mu0[idx]
        ek0 = ek0[idx]
        lp0 = lp0[idx]
        if has_mu_treat:
            mu_tr = mu_tr[idx, :]
        if has_kappa_treat:
            kt = kt[idx, :]
        if has_beta_treat:
            bt = bt[idx, :]
        S = MAX_DRAWS

    # uniform component
    pdf_unif = _vonmises_pdf_mix(theta[None, :], 0.0, KAPPA_UNIFORM)  # (1, T)

    summ = {}
    peak_max = 0.0

    for t, lab in zip(panel_levels, panel_labels):
        is_ref = (t == ref)

        # mu(t): circular add on linear scale then wrap
        mu_t = mu0.copy()
        if (not is_ref) and has_mu_treat:
            j = nonref.index(t)
            mu_t = circular_modulo(mu_t + mu_tr[:, j])

        # kappa(t): eta_kappa0 + kappa_treat then softplus
        ek_t = ek0.copy()
        if (not is_ref) and has_kappa_treat:
            j = nonref.index(t)
            ek_t = ek_t + kt[:, j]
        k_t = softplus(ek_t)

        # p(t): logit_p0 + beta_treat then sigmoid
        lp_t = lp0.copy()
        if (not is_ref) and has_beta_treat:
            j = nonref.index(t)
            lp_t = lp_t + bt[:, j]
        p_goal = sigmoid(lp_t)

        # mixture pdf
        pdf_goal = _vonmises_pdf_mix(theta[None, :], mu_t[:, None], k_t[:, None])  # (S, T)
        pdf_mix  = p_goal[:, None] * pdf_goal + (1.0 - p_goal[:, None]) * pdf_unif  # (S, T)

        med = np.median(pdf_mix, axis=0)
        lo, hi = hdi_along_samples(pdf_mix, prob=HDI_PROB)

        summ[t] = dict(med=med, lo=lo, hi=hi, label=lab)
        peak_max = max(peak_max, float(np.nanmax(hi)))

    def to_r(y):
        return EDGE_RADIUS + AMP * (y / (peak_max + 1e-12))

    RMAX = EDGE_RADIUS + AMP * 1.03

    # ----------------------------
    # plot (fixed 2x2, compact)
    # ----------------------------
    k = len(panel_levels)
    nrows, ncols = 2, 2

    fig, axes = plt.subplots(
        nrows, ncols,
        figsize=(2.55, 2.35),  # compact overall figure
        dpi=DPI,
        subplot_kw={"projection": "polar"},
        squeeze=False
    )
    axes = axes.ravel()

    # hide unused panels (if k < 4)
    for ax in axes[k:]:
        ax.set_visible(False)

    for ax, t, col, lab in zip(axes[:k], panel_levels, panel_colors, panel_labels):
        _polar_format_mix(ax, rmax=RMAX)
        ax.set_ylim(0, RMAX)

        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)

        res = summ[t]
        ax.fill_between(
            theta, to_r(res["lo"]), to_r(res["hi"]),
            facecolor=col, edgecolor="none", alpha=BAND_ALPHA, zorder=1
        )
        ax.plot(theta, to_r(res["med"]), color=col, lw=LINE_LW, zorder=3)

        # Panel title helps in a 2x2 layout
        # ax.set_title(lab, pad=2, fontsize=FONT_SIZE)

    # legend (optional)
    if SHOW_LEGEND:
        handles = [Line2D([0], [0], color=treat_to_color[t], lw=1.6) for t in panel_levels]
        labels = panel_labels
        fig.legend(
            handles, labels,
            loc="lower center", bbox_to_anchor=(0.5, 0.01),
            ncol=min(2, k), frameon=True, handlelength=1.2, columnspacing=0.8
        )
        bottom = 0.14
    else:
        bottom = 0.05

    fig.subplots_adjust(
        left=0.04, right=0.99, top=0.95, bottom=bottom,
        wspace=0.06, hspace=0.10
    )

    _save(fig, save, save_path)
    return fig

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
