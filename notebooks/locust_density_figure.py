"""Rebuild the locust density/order publication figure without sampling.

Run from the repository root; see LOCUST_DENSITY_FIGURE.md for provenance,
the corrected predictor coordinates, and source-image extraction.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import io
import json
from pathlib import Path
import platform
import re
import subprocess
import urllib.request
import xml.etree.ElementTree as ET

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch
from matplotlib.path import Path as MplPath
from matplotlib.textpath import TextPath, TextToPath
from matplotlib.transforms import Affine2D
import numpy as np
from scipy.special import i0e, i1e
import xarray as xr

from unwrap.circular import circular_mean
from unwrap.link.numpy import circular_modulo, softplus

ROOT = Path(__file__).resolve().parents[1]
ASSETS = Path(__file__).parent / "assets/locust_density_order"
DATA_REVISION = "8298752a3e5ca6af4032c3809ba60f60c8abfb77"
INPUT_HASHES = {
    "fit_cache/locust_density_hier.nc": "fcea4676fe2f1005b86835bad304e708bc157e9d679da43b26ee039e7ede3d5a",
    "fit_cache/locust_density_hier.meta.json": "7063ad60d6829d9860f32555b59dafc54a1b6a98cb5e6e6414ffbc543a71a201",
}
INK, MUTED = "#262626", "#686868"
MU_COLOR, KAPPA_COLOR = "#8c564b", "#2ca02c"
ORDER_LEVELS = np.array([0, .2, .4, .6, .8, 1.])
DENSITY_LEVELS = np.array([1, 4, 8, 16, 32, 64.])
TERMS = ("Intercept", "t_density", "t_order", "t_density:t_order")
SVG = "http://www.w3.org/2000/svg"
CAPTION = (
    "Order and density of a virtual swarm shape locust directional responses. "
    "(a) Real locust. (b) Original front, lateral, and rear renderings of the "
    "virtual locust. (c) Panoramic VR arena and spherical treadmill, with the "
    "projection screen raised. (d) Real and virtual swarms; arrow indicates "
    "the virtual march direction. (e) Seeded illustrations of density and "
    "motion order; these are stimulus schematics, not recorded trajectories. "
    "(f) Model selection by PSIS leave-one-individual-out: one gated fit of the "
    "step-level hierarchical model per specification, each held-out individual "
    "scored with its concentration random intercept integrated out; 1–11 of 444 "
    "individuals per specification have Pareto k > 0.7. "
    "Points show ELPD differences from the best model, bars ±1 standard error. "
    "(g) Stimulus effects from the saved hierarchical fit to 23,740 headings "
    "from 444 individuals: the change in mean heading (degrees) and in "
    "alignment (mean resultant length) when one stimulus goes from its lowest "
    "to its highest value with the other held at either end. Points show "
    "posterior means, bars 90% highest-density intervals. (h) Rings show the "
    "posterior predictive von Mises density at three stimulus conditions, "
    "with 0° (the marching direction) pointing right; the dot marks its value "
    "at 0°, which the curves below trace. Reference density at the march direction, f(0), with "
    "the individual concentration offset set to zero. Curves are exp(mean(log "
    "f(0))), with exponentiated 90% highest-density intervals of log f(0). "
    "These are geometric posterior summaries of density per radian, not "
    "probabilities or ELPD scores. Dashed lines mark uniform density 1/(2π). "
    "Curves use the original scaled coordinates of the stored Bambi "
    "coefficients, correcting the notebook helper's extra centering. "
    "Photos and stimulus renderings are extracted from the manuscript figure; "
    "photo credit: Centre for the Advanced Study of Collective Behaviour "
    "(manuscript states used with permission)."
)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def prepare_inputs(root, *, download=False):
    root = Path(root)
    for relative, expected in INPUT_HASHES.items():
        path = root / relative
        if not path.exists():
            if not download:
                raise FileNotFoundError(f"Missing {path}; supply --download or --data-root")
            url = f"https://raw.githubusercontent.com/jgraving/unwrap-data/{DATA_REVISION}/{relative}"
            with urllib.request.urlopen(url, timeout=60) as response:
                data = response.read()
            if hashlib.sha256(data).hexdigest() != expected:
                raise ValueError(f"Downloaded checksum mismatch: {relative}")
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
        if sha256(path) != expected:
            raise ValueError(f"Checksum mismatch: {path}; existing files are never overwritten")
    return root


def resolve_fonts(directory=None, family="Arial"):
    if directory:
        for path in font_manager.findSystemFonts(fontpaths=[str(directory)]):
            font_manager.fontManager.addfont(path)
    fonts = {}
    for weight in ("normal", "bold"):
        try:
            path = font_manager.findfont(font_manager.FontProperties(family=family, weight=weight),
                                         fallback_to_default=False)
        except ValueError as exc:
            raise ValueError(f"{family} unavailable; supply licensed fonts with --font-dir") from exc
        fonts[weight] = {"file": Path(path).name, "sha256": sha256(path)}
    return fonts


def hdi(samples, probability):
    """Shortest contiguous interval, matching the notebook's ArviZ convention."""
    values = np.sort(np.asarray(samples), axis=0)
    count = int(np.floor(probability * len(values)))
    widths = values[count:] - values[:len(values) - count]
    indices = np.argmin(widths, axis=0)
    return np.take_along_axis(values, indices[None], axis=0)[0], np.take_along_axis(values, (indices + count)[None], axis=0)[0]


def reference_parameters(post, order, density):
    """Stored Bambi intercepts have already been uncentred after sampling.

    Use the original scaled predictors and their product. In particular, do
    not subtract training means again or multiply centred marginal columns.
    The concentration random intercept is zero for these reference curves.
    """
    order, density = np.broadcast_arrays(np.asarray(order, float), np.asarray(density, float))
    if (not np.isfinite(order).all() or not np.isfinite(density).all()
            or np.any((order < 0) | (order > 1) | (density < 1) | (density > 64))):
        raise ValueError("Prediction requested outside the fitted stimulus range")
    o, d = 2 * order.ravel() - 1, np.log2(density.ravel()) / 3 - 1
    design = np.stack([np.ones_like(o), d, o, d * o])
    eta = []
    for prefix in ("", "kappa_"):
        coefs = np.stack([post[prefix + term].transpose("chain", "draw").values.ravel() for term in TERMS])
        if not np.isfinite(coefs).all():
            raise ValueError("Non-finite posterior coefficients")
        eta.append(coefs.T @ design)
    return circular_modulo(eta[0]), softplus(eta[1])


def reference_summary(post, order, density):
    mu, kappa = reference_parameters(post, order, density)
    # Stable log density at zero: i0(k) = exp(k) * i0e(k).
    logp = kappa * (np.cos(mu) - 1) - np.log(2 * np.pi) - np.log(i0e(kappa))
    low, high = hdi(logp, .90)
    return {"mean": np.exp(logp.mean(axis=0)), "low": np.exp(low), "high": np.exp(high)}


#: Panel g contrasts: (label, (order, density) start, (order, density) end).
CONTRASTS = (
    ("Order 0 → 1\nat density 1", (0., 1.), (1., 1.)),
    ("Order 0 → 1\nat density 64", (0., 64.), (1., 64.)),
    ("Density 1 → 64\nat order 0", (0., 1.), (0., 64.)),
    ("Density 1 → 64\nat order 1", (1., 1.), (1., 64.)),
)


def _summary(values):
    lo, hi = hdi(values[:, None], .90)
    return [float(values.mean()), float(lo[0]), float(hi[0])]


def contrast_stats(post):
    """Change in mean heading (degrees) and in alignment, the mean resultant
    length A(kappa) = I1(kappa)/I0(kappa), between two stimulus conditions,
    with the concentration offset at zero. The heading change is the wrapped
    difference of the predicted mean directions (identity link, so exact);
    alignment is compared on its own 0-1 scale because the softplus
    concentration link makes a coefficient's effect on kappa depend on the
    baseline."""
    rows = []
    for label, start, end in CONTRASTS:
        (mu_a, k_a), (mu_b, k_b) = (reference_parameters(post, *c) for c in (start, end))
        heading = np.degrees(circular_modulo(mu_b - mu_a)).ravel()
        align = (i1e(k_b) / i0e(k_b) - i1e(k_a) / i0e(k_a)).ravel()
        rows.append({"label": label, "heading_deg": _summary(heading),
                     "alignment": _summary(align)})
    return rows


#: Panel h rings: von Mises posterior predictive PDFs at three conditions
#: along the top curve of each panel, (order, density).
RINGS = {"over_order": ((0., 64.), (.5, 64.), (1., 64.)),
         "over_density": ((1., 1.), (1., 8.), (1., 64.))}
RING_THETA = np.linspace(-np.pi, np.pi, 361)


def ring_pdf(post, order, density):
    """exp(mean log f(theta)) over draws with the concentration offset at
    zero: the same geometric summary as panel h, so f(0) on the ring is the
    plotted curve value."""
    mu, kappa = reference_parameters(post, order, density)
    mu, kappa = mu.ravel()[:, None], kappa.ravel()[:, None]
    logp = kappa * (np.cos(RING_THETA[None] - mu) - 1) - np.log(2*np.pi) - np.log(i0e(kappa))
    low, high = hdi(logp, .90)
    return {"order": order, "density": density, "mean": np.exp(logp.mean(axis=0)),
            "low": np.exp(low), "high": np.exp(high)}


def statistics(post):
    order_grid = np.linspace(0, 1, 101)
    density_grid = np.geomspace(1, 64, 101)
    coefficients = []
    for term in TERMS:
        row = []
        for prefix in ("", "kappa_"):
            values = post[prefix + term].values.ravel()
            if term == "Intercept" and prefix == "":
                mean = float(circular_mean(values))
                lo, hi = hdi(circular_modulo(values - mean), .90)
                lo, hi = lo + mean, hi + mean
            else:
                mean = float(values.mean())
                lo, hi = hdi(values, .90)
            row.append([mean, float(lo), float(hi)])
        coefficients.append(row)
    return {"order_grid": order_grid, "density_grid": density_grid,
            "over_order": [reference_summary(post, order_grid, d) for d in DENSITY_LEVELS],
            "over_density": [reference_summary(post, o, density_grid) for o in ORDER_LEVELS],
            "coefficients": np.asarray(coefficients),
            "contrasts": contrast_stats(post),
            "rings": {k: [ring_pdf(post, o, d) for o, d in v] for k, v in RINGS.items()}}


# Native superscript metrics measured in the original circstats PDF:
# 7 1/3-point exponent on 11-point type, raised 2.626465 points.
SUPERSCRIPT_SCALE = 2/3
SUPERSCRIPT_RISE = 2.626465/11


def compact_unit_path(label, unit, exponent, *, fontsize=9, family="Arial", prop=None):
    """Ordinary sans-serif parentheses with the manuscript's compact exponent."""
    prop = prop.copy() if prop is not None else font_manager.FontProperties(family=family)
    writer = TextToPath()

    def part(text, size):
        font = prop.copy()
        font.set_size(size)
        path = TextPath((0, 0), text, size=size, prop=font, usetex=False)
        advance = writer.get_text_width_height_descent(text, font, ismath=False)[0]
        return path, advance

    prefix, width = part((label + " " if label else "") + "(" + unit, fontsize)
    power, power_width = part(str(exponent), fontsize * SUPERSCRIPT_SCALE)
    closing, closing_width = part(")", fontsize)
    path = MplPath.make_compound_path(
        prefix,
        power.transformed(Affine2D().translate(width, fontsize * SUPERSCRIPT_RISE)),
        closing.transformed(Affine2D().translate(width + power_width, 0)),
    )
    return path, width + power_width + closing_width


def add_compact_unit_label(fig, x, y, label, unit, exponent, *,
                           fontsize=9, family="Arial", rotation=0, prop=None):
    """Place a vector label in page points, centred along its baseline."""
    path, advance = compact_unit_path(label, unit, exponent, fontsize=fontsize,
                                     family=family, prop=prop)
    transform = (Affine2D().translate(-advance/2, 0).rotate_deg(rotation)
                 .translate(x, y)
                 .scale(1/(fig.get_figwidth()*72), 1/(fig.get_figheight()*72))
                 + fig.transFigure)
    patch = PathPatch(path, transform=transform, facecolor=INK, edgecolor="none",
                      gid="predictive-density-label")
    fig.patches.append(patch)
    return patch


def restore_pdf_source_images(path):
    """Keep the checked-in high-resolution JPEG streams in the exported PDF.

    CairoSVG preserves the pixel dimensions but decodes/re-encodes the source
    images into Flate DeviceRGB. The stored JPEGs are the high-resolution
    rasters from the author's Keynote export (see images.json); copy those
    image objects back without changing any placement, crop, scale bar or
    drawing command.
    """
    import fitz
    manifest = json.loads((ASSETS / "images.json").read_text())
    document = fitz.open(path)
    geometry = document[0].get_image_info()
    targets = {(item[2], item[3]): item[0]
               for item in document[0].get_images(full=True)
               if item[2] > 24}
    temporary_page = len(document)
    scratch = fitz.open()
    scratch.new_page(width=750, height=525)
    for name, item in manifest["images"].items():
        scratch[0].insert_image(fitz.Rect(0, 0, item["width"], item["height"]),
                                filename=str(ASSETS / name))
    document.insert_pdf(scratch)
    scratch.close()
    sources = {(item[2], item[3]): item[0]
               for item in document[temporary_page].get_images(full=True)
               if item[2] > 24}
    if targets.keys() != sources.keys() or len(targets) != 7:
        raise ValueError("Source photo inventory changed; review image replacements")
    for dimensions, target in targets.items():
        document.xref_copy(sources[dimensions], target)
        document.xref_set_key(target, "Interpolate", "true")
    document.delete_page(temporary_page)
    if [item["bbox"] for item in geometry] != [item["bbox"] for item in document[0].get_image_info()]:
        raise ValueError("Photo placement changed during PDF export")
    data = document.tobytes(garbage=4, deflate=True)
    document.close()
    Path(path).write_bytes(data)


def style_axis(ax):
    for side, spine in ax.spines.items():
        spine.set_visible(side in ("left", "bottom"))
        spine.set_linewidth(.65)
        spine.set_color(INK)
    ax.tick_params(length=3, width=.65, pad=3, colors=INK, labelsize=9)
    ax.grid(False)


def round_ticks(lo, hi, steps=(10, 20, 25, 50, 100, 200, 250, 500), max_ticks=3):
    """Round tick positions inside ``[lo, hi]``: the smallest step whose
    multiples there number two to ``max_ticks``, or every other one of an
    odd count that overshoots (keeps both end labels, evenly spread)."""
    for step in steps:
        ticks = np.arange(np.ceil(lo / step), np.floor(hi / step) + 1) * step
        if 2 <= len(ticks) <= max_ticks:
            return ticks.tolist()
        if len(ticks) % 2 and (len(ticks) + 1) // 2 <= max_ticks:
            return ticks[::2].tolist()
    return [lo, hi]


def draw_figure(stats, selection, *, family="Arial"):
    """Polish the manuscript's 750 × 525-point multipanel layout.

    Source photo transforms and the calibrated scale bar are retained.
    The presentation pass lightens frames, updates typography, and redraws
    f–h from the same numerical inputs. Units remain single math expressions.
    """
    width, height = 750, 525
    def axes_at(fig, x, y, w, h):
        return fig.add_axes([x/width, (height-y-h)/height, w/width, h/height])

    with mpl.rc_context({"font.family": family, "font.size": 9,
                         "text.color": INK, "axes.labelcolor": INK,
                         "mathtext.fontset": "custom", "mathtext.rm": family,
                         "mathtext.it": family + ":italic", "mathtext.bf": family + ":bold",
                         "mathtext.cal": family, "svg.fonttype": "path",
                         "svg.hashsalt": "unwrap-locust-density-polish-v1"}):
        fig = plt.figure(figsize=(width/72, height/72))
        fig.patch.set_visible(False)
        # Retain the original title wording and positions with a common weight.
        for text, x, y in (("Model selection", 471.45, 198.81),
                           ("Stimulus effects", 663.04, 198.81),
                           ("Predictive density in the marching direction (0°)", 547.97, 377.55)):
            fig.text(x/width, 1-y/height, text, ha="center", va="top",
                     fontsize=11, weight="bold", linespacing=1)
        # The order key sits in one row under the title, so the axes start
        # lower instead of leaving an empty band above Density × Order.
        ax = axes_at(fig, 420.534, 233.492, 107.159, 103.196)
        style_axis(ax)
        rows = selection["models"]
        for y, row in enumerate(rows[::-1]):
            color = "#1f77b4" if row["has_order"] else "#ff7f0e"
            ax.errorbar(row["delta"], y, xerr=row["se"], color=color,
                        fmt="o" if row["has_order"] else "s", ms=5.7,
                        capsize=3, elinewidth=1.1, capthick=1)
        ax.axvline(0, lw=.8, color=MUTED, ls=(0, (4, 3)))
        ax.set_yticks(range(5), [r["name"] for r in rows[::-1]])
        ax.set_ylim(-.5, 4.5)
        # Fit the ELPD axis to the plotted whiskers (5% of their span past
        # each end, never short of 0) so a refit cannot clip a model's bar.
        lo = min(r["delta"] - r["se"] for r in rows)
        hi = max(max(r["delta"] + r["se"] for r in rows), 0.0)
        pad = .05 * (hi - lo)
        ax.set_xlim(lo - pad, hi + pad)
        ax.set_xticks(round_ticks(lo - pad, hi + pad))
        ax.set_xlabel("ELPD difference", labelpad=6)
        ax.legend(handles=[Line2D([], [], color=c, marker=m, label=t, ms=5.5)
                           for c, m, t in (("#1f77b4", "o", "Order included"),
                                           ("#ff7f0e", "s", "Order excluded"))],
                  loc="lower center", bbox_to_anchor=(.12, 1.0), ncol=2, frameon=False,
                  fontsize=9, borderpad=.2, borderaxespad=.1, handlelength=.8,
                  handletextpad=.35, columnspacing=1.0)
        # Panel g: each contrast's change in mean heading (left) and in
        # alignment (right), on their own scales, sharing the row labels.
        n = len(stats["contrasts"])
        for k, (key, color, marker, xlabel, ref) in enumerate((
                ("heading_deg", MU_COLOR, "D", "Δ heading (°)", 0.0),
                ("alignment", KAPPA_COLOR, "^", "Δ alignment", 0.0))):
            ax = axes_at(fig, 607.833 + k*58.0, 220.492, 49.159, 116.196)
            style_axis(ax)
            for i, row in enumerate(stats["contrasts"]):
                mean, low, high = row[key]
                y = n - 1 - i
                ax.errorbar((low+high)/2, y, xerr=(high-low)/2, color=color,
                            fmt="none", capsize=3, elinewidth=1.1, capthick=1)
                ax.plot(mean, y, marker, ms=6, color=color)
            ax.axvline(ref, lw=.8, color=MUTED, ls=(0, (4, 3)))
            ax.set_ylim(-.5, n - .5)
            if k == 0:
                ax.set_yticks(range(n), [r["label"] for r in stats["contrasts"]][::-1])
                for t in ax.get_yticklabels():
                    t.set_linespacing(1.0)
                ax.set_xlim(-55, 55); ax.set_xticks([-40, 0, 40])
            else:
                ax.set_yticks(range(n), [""]*n)
                ax.tick_params(axis="y", length=0)
                ax.set_xlim(-.15, 1.0); ax.set_xticks([0, .5, 1], ["0", "0.5", "1"])
            ax.set_xlabel(xlabel, labelpad=6)
        for key, grid, x, levels, cmap, xlabel in (
            ("over_order", "order_grid", 405.066, DENSITY_LEVELS, plt.cm.Reds, "Order"),
            ("over_density", "density_grid", 587.715, ORDER_LEVELS, plt.cm.Purples, "Density"),
        ):
            # Axes start lower to leave a row for the ring PDFs above them.
            ax = axes_at(fig, x, 432.301, 110.682, 58.75)
            style_axis(ax)
            handles = []
            for i in range(len(levels)-1, -1, -1):
                curve = stats[key][i]
                color = cmap(.45 + .10*i)
                ax.fill_between(stats[grid], curve["low"], curve["high"], color=color, alpha=.16, lw=0)
                line, = ax.plot(stats[grid], curve["mean"], color=color, lw=1.5)
                handles.append(line)
            ax.axhline(1/(2*np.pi), color=MUTED, lw=.8, ls=(0, (4, 3)))
            ax.set_ylim(0, 1); ax.set_yticks(np.linspace(0, 1, 6))
            ax.set_xlabel(xlabel, labelpad=6)
            if key == "over_order":
                ax.set_xlim(0, 1); ax.set_xticks(np.linspace(0, 1, 6))
                ax.set_xticklabels(["0", "0.2", "0.4", "0.6", "0.8", "1.0"])
                add_compact_unit_label(fig, 380.576, height - (432.301 + 58.75/2),
                                       "Predictive density", "rad", -1,
                                       fontsize=9, family=family, rotation=90)
            else:
                ax.set_xscale("log", base=2); ax.set_xlim(1, 64)
                ax.set_xticks([1, 2, 4, 8, 16, 32, 64], ["1", "2", "4", "8", "16", "32", "64"])
            # Ring PDFs (0° = marching direction, pointing right): density
            # drawn outward from a unit ring; the dot is f(0), the value the
            # connector carries down to the curve.
            top_i = len(levels) - 1
            ring_color = cmap(.45 + .10*top_i)
            for r_i, ring in enumerate(stats["rings"][key]):
                xval = ring["order"] if key == "over_order" else ring["density"]
                f0 = float(np.interp(0.0, RING_THETA, ring["mean"]))
                # place ring centre in page points above the axes
                xa = ax.transData.transform((xval, f0))
                xfig = fig.transFigure.inverted().transform(xa)
                size = 28.0
                cx_pt = np.clip(xfig[0]*width, x + size/2, x + 110.682 - size/2)
                rax = fig.add_axes([(cx_pt - size/2)/width, (height - 392.0 - size)/height,
                                    size/width, size/height])
                rax.set_aspect("equal"); rax.axis("off")
                scale = 1.0
                for band, alpha in ((("low", "high"), .25),):
                    r_lo = 1 + scale*ring[band[0]]; r_hi = 1 + scale*ring[band[1]]
                    rax.fill(np.r_[r_hi*np.cos(RING_THETA), (r_lo*np.cos(RING_THETA))[::-1]],
                             np.r_[r_hi*np.sin(RING_THETA), (r_lo*np.sin(RING_THETA))[::-1]],
                             color=ring_color, alpha=alpha, lw=0)
                r_m = 1 + scale*ring["mean"]
                rax.fill(np.r_[r_m*np.cos(RING_THETA), np.cos(RING_THETA)[::-1]],
                         np.r_[r_m*np.sin(RING_THETA), np.sin(RING_THETA)[::-1]],
                         color=ring_color, alpha=.55, lw=0)
                rax.plot(r_m*np.cos(RING_THETA), r_m*np.sin(RING_THETA), color=ring_color, lw=.9)
                rax.plot(np.cos(RING_THETA), np.sin(RING_THETA), color=MUTED, lw=.5)
                rax.plot([1, 1 + scale*f0], [0, 0], color=INK, lw=.6)
                rax.plot(1 + scale*f0, 0, "o", ms=2.2, color=INK)
                rax.set_xlim(-2.0, 2.0); rax.set_ylim(-2.0, 2.0)
                ax.plot(xval, f0, "o", ms=3, mfc="white", mec=INK, mew=.7, zorder=5, clip_on=False)
                from matplotlib.patches import ConnectionPatch
                ax.add_artist(ConnectionPatch(
                    xyA=(0, -1.15), coordsA=rax.transData, xyB=(xval, f0), coordsB=ax.transData,
                    color="#9e9e9e", lw=.6, zorder=4, clip_on=False))
            labels = [f"{v:g}" if key == "over_order" else f"{v:.1f}" for v in levels[::-1]]
            ax.legend(handles=handles, labels=labels,
                      title="Density" if key=="over_order" else "Order",
                      loc="center left", bbox_to_anchor=(1.08, .5), ncol=1,
                      frameon=False, fontsize=9, title_fontsize=9,
                      handlelength=1.2, handletextpad=.4, labelspacing=.15, borderpad=.3)
        buffer = io.StringIO()
        fig.savefig(buffer, format="svg", metadata={"Date": None, "Creator": "unwrap locust_density_figure.py"})
        plt.close(fig)
    return embed_original_panels(buffer.getvalue())


def polish_original_panels(root):
    """Style selected vector elements without moving photos or the scale bar.

    Operate on a parsed copy; the checksum-verified reproduction asset stays
    intact. The source SVG retains its original PDF coordinates and clips.
    """
    parents = {child: parent for parent in root.iter() for child in parent}
    anchors = [(28.97936, 25.457), (237.8304, 25.739808), (377.0035, 24.89151),
               (28.45983, 209.1947), (189.6003, 209.1947), (351.6703, 209.1947),
               (557.7246, 209.1947), (349.0309, 392.63349)]
    changed_letters = removed_titles = schematic_borders = photo_borders = 0
    for node in list(root.iter()):
        transform = node.get("transform", "")
        match = re.fullmatch(r"matrix\(([^)]+)\)", transform)
        values = [float(v) for v in re.split(r"[ ,]+", match[1])] if match else []
        if node.tag == f"{{{SVG}}}use" and len(values) == 6:
            size, _, _, _, x, y = values
            if abs(size - 19) < .001:
                ax, ay = min(anchors, key=lambda a: abs(a[0]-x) + 10*abs(a[1]-y))
                scale = 16/19
                node.set("transform", f"matrix(16,0,0,-16,{ax+(x-ax)*scale},{ay-1.5})")
                changed_letters += 1
            elif abs(size - 11) < .001 and x > 420 and (198 < y < 215 or 385 < y < 390):
                parents[node].remove(node)
                removed_titles += 1
        if node.tag != f"{{{SVG}}}path" or node.get("stroke") != "#000000":
            continue
        path = node.get("d", "")
        if transform.startswith("matrix(1.651933,") and node.get("stroke-width") == ".8" \
                and re.fullmatch(r"M[\d.]+ [\d.]+[VH][\d.]+", path):
            node.set("stroke-width", ".4")
            node.set("stroke", "#858585")
            schematic_borders += 1
        elif node.get("stroke-width") == "1.5" and path == "M0 0V119.125H119.4375V0H0ZM0 0":
            node.set("stroke-width", ".75")
            node.set("stroke", "#858585")
            photo_borders += 1
    if (changed_letters, schematic_borders, photo_borders) != (16, 48, 2) or removed_titles < 50:
        raise ValueError("Original SVG structure changed; review the targeted presentation edits")


def embed_original_panels(svg):
    """Compose preserved a–e artwork underneath newly computed f–h panels."""
    ET.register_namespace("", SVG)
    root = ET.fromstring(svg)
    manifest = json.loads((ASSETS / "images.json").read_text())
    info = manifest["original_panels"]
    path = ASSETS / info["file"]
    if sha256(path) != info["sha256"]:
        raise ValueError("Original panel artwork checksum mismatch")
    original = ET.parse(path).getroot()
    polish_original_panels(original)
    original.set("x", "0"); original.set("y", "0")
    title = ET.Element(f"{{{SVG}}}title", id="figure-title"); title.text = "Locust density and order"
    desc = ET.Element(f"{{{SVG}}}desc", id="figure-description"); desc.text = CAPTION
    background = ET.Element(f"{{{SVG}}}rect", x="0", y="0", width="750", height="525", fill="white")
    for index, item in enumerate((title, desc, background, original)):
        root.insert(index, item)
    root.set("role", "img"); root.set("aria-labelledby", "figure-title figure-description")
    return "\n".join(line.rstrip() for line in ET.tostring(root, encoding="unicode").splitlines()) + "\n"


def write_outputs(output, stats, selection, metadata, *, family="Arial"):
    import cairosvg
    output = Path(output); output.mkdir(parents=True, exist_ok=True)
    stem = output / "locust_density_publication"
    svg = draw_figure(stats, selection, family=family)
    stem.with_suffix(".svg").write_text(svg)
    cairosvg.svg2pdf(bytestring=svg.encode(), write_to=str(stem.with_suffix(".pdf")))
    restore_pdf_source_images(stem.with_suffix(".pdf"))
    import fitz
    with fitz.open(stem.with_suffix(".pdf")) as document:
        document[0].get_pixmap(matrix=fitz.Matrix(4, 4)).save(stem.with_suffix(".png"))
    stem.with_suffix(".html").write_text(f'''<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Locust density and order</title>
<style>body{{margin:0;background:#f5f5f4;color:#262626;font:15px/1.65 Arial,sans-serif}}
main{{max-width:1180px;margin:40px auto;padding:0 24px}}figure{{margin:0}}.figure{{background:white;padding:20px;border:1px solid #e6e6e6}}svg{{display:block;width:100%;height:auto}}figcaption{{max-width:96ch;margin:24px auto}}a{{color:#665017}}</style>
<main><nav><a href="locust_density_publication.svg">SVG</a> · <a href="locust_density_publication.pdf">PDF</a></nav>
<figure><div class="figure">{svg}</div><figcaption>{CAPTION}</figcaption></figure></main></html>''')
    metadata["summaries"] = {"coefficients": stats["coefficients"].tolist(),
        "contrasts": stats["contrasts"],
        "density_at_zero_order_endpoints": [dict(density=float(d), geometric_mean=curve["mean"][[0,-1]].tolist(),
            low=curve["low"][[0,-1]].tolist(), high=curve["high"][[0,-1]].tolist())
            for d,curve in zip(DENSITY_LEVELS,stats["over_order"])]}
    metadata["outputs_sha256"] = {s: sha256(stem.with_suffix(s)) for s in (".svg", ".pdf", ".png", ".html")}
    stem.with_suffix(".json").write_text(json.dumps(metadata, indent=2) + "\n")
    return stem


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=ROOT / ".cache/locust-figure" / DATA_REVISION)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "figures/locust-density")
    parser.add_argument("--font-dir", type=Path)
    parser.add_argument("--font-family", default="Arial")
    args = parser.parse_args(argv)
    fonts = resolve_fonts(args.font_dir, args.font_family)
    root = prepare_inputs(args.data_root, download=args.download)
    path = root / "fit_cache/locust_density_hier.nc"
    with xr.open_dataset(path, group="posterior", engine="h5netcdf") as ds:
        post = ds.load()
    with xr.open_dataset(path, group="sample_stats", engine="h5netcdf") as ds:
        divergences = int(ds.diverging.sum())
    if divergences:
        raise ValueError(f"Cached fit has {divergences} divergences; review before plotting")
    selection = json.loads((ASSETS / "psis_loio_selection.json").read_text())
    sources = [Path(__file__), ROOT / "tools/prepare_locust_figure_assets.py",
               ROOT / "unwrap/link/numpy.py", ROOT / "unwrap/circular.py",
               ROOT / "unwrap/bessel.py", *sorted(ASSETS.iterdir())]
    metadata = {"data_repository": "jgraving/unwrap-data", "data_revision": DATA_REVISION,
        "inputs_sha256": INPUT_HASHES, "code_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "source_sha256": {p.relative_to(ROOT).as_posix(): sha256(p) for p in sources if p.is_file()},
        "python": platform.python_version(), "font_family": args.font_family, "fonts": fonts,
        "packages": {p: importlib.metadata.version(p) for p in ("numpy", "scipy", "matplotlib", "xarray", "h5netcdf", "h5py", "cairosvg")},
        "posterior_chains": post.sizes["chain"], "posterior_draws_per_chain": post.sizes["draw"],
        "divergences": divergences, "selection_source": selection,
        "prediction_basis": "Original scaled coordinates of stored Bambi coefficients; concentration offset zero",
        "prediction_summary": "exp(mean(log density at zero)); exponentiated 90% log-density HDI",
        "coefficient_hdi_probability": .90, "layout": "Polished original 750 × 525-point manuscript layout",
        "illustration_basis": "Original PDF artwork for panels a–e, including calibrated scale bar",
        "presentation": {"panel_letter_points": 16, "title_points": 11, "title_weight": "bold",
                         "statistical_label_points": 9, "prediction_line_points": 1.5,
                         "prediction_band_alpha": .16, "legend_columns": 1, "legend_frames": False},
        "caption": CAPTION}
    stem = write_outputs(args.output_dir, statistics(post), selection, metadata, family=args.font_family)
    print(f"Wrote SVG, PDF, PNG, HTML and provenance JSON: {stem}")


if __name__ == "__main__":
    main()
