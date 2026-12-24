"""
Shared matplotlib plumbing for the research notebooks.

Every research notebook draws figures with the same look (Arial, white
figures, type-42 PDF outlines, consistent ticks) and saves them to a
per-study subdirectory of ``<repo>/figures/``. The per-study
``notebooks/<study>_plots.py`` modules hold the study-specific figure
functions; this module holds the machinery those functions share so the
style and save behaviour live in exactly one place.

The save helpers report paths *relative to the repository root* (e.g.
``figures/bats/kappa_hat.pdf``) so baked notebook output is identical no
matter where the checkout lives.
"""

from __future__ import annotations

import warnings
from pathlib import Path

import matplotlib as mpl
import numpy as np


#: Mathtext (``$...$`` labels) in Arial: no glyph from DejaVu or STIX.
ARIAL_MATHTEXT = {
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.sf": "Arial",
    "mathtext.tt": "Arial",
    "mathtext.cal": "Arial",
    "mathtext.fallback": None,
}

#: Two resolution tiers, so the notebook file stays small while the figure
#: file stays publication-crisp:
#:
#: * :data:`DISPLAY_DPI`  -> ``figure.dpi``; the resolution of the raster that
#:   ``plt.show()`` embeds in the cell. Kept low so a baked ``.ipynb`` is a
#:   few hundred KB, not tens of MB, and reads fine in a browser/GitHub.
#: * :data:`PUBLICATION_DPI` -> ``savefig.dpi``; the resolution of the written
#:   file. PDFs are vector (resolution-independent) so they reproduce at any
#:   zoom; the raster dpi only matters for a non-embeddable fallback.
DEFAULT_DISPLAY_DPI = 100
PUBLICATION_DPI = 300

#: Inline (notebook) figures are shown as SVG, which stays sharp at any zoom
#: on the docs site, GitHub and Colab. A figure whose SVG would be larger
#: than this (dense tracks, many thousands of points) is shown as a PNG at
#: :data:`INLINE_RASTER_SCALE` times the display resolution instead, at the
#: same on-page size, with a 256-colour palette to keep it small. See :func:`use_vector_display`.
INLINE_SVG_MAX_BYTES = 500_000
INLINE_RASTER_SCALE = 2
INLINE_JPEG_QUALITY = 92


def _default_rc(display_dpi: int = DEFAULT_DISPLAY_DPI, publication_dpi: int = PUBLICATION_DPI):
    return {
        "font.family": "Arial",
        "font.sans-serif": ["Arial"],
        "figure.dpi": display_dpi,
        "savefig.dpi": publication_dpi,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        # Inline SVGs: glyphs as outlines, so they read in Arial on a
        # machine without it, and a fixed id salt so a rerun that draws the
        # same figure writes the same bytes (no churn in the notebook diff).
        "svg.fonttype": "path",
        "svg.hashsalt": "unwrap",
    }


#: Defaults shared by every study figure set (display 100 dpi / publication 300 dpi).
DEFAULT_RC = _default_rc()


def set_style(figure_dir, extra_rc=None):
    """Apply the shared figure style and echo where figures will be saved.

    ``figure_dir`` is the absolute path of the study's figures directory (a
    subdirectory of ``<repo>/figures/``). ``extra_rc`` merges study-specific
    rcParams (font size, linewidths, tick sizes) on top of :data:`DEFAULT_RC`.
    """
    rc = dict(DEFAULT_RC)
    rc.update(extra_rc or {})
    mpl.rcParams.update(rc)
    use_vector_display()
    print(f"Figures will be saved to: {repo_rel(Path(figure_dir))}")
    return rc


def inline_figure(fig, max_svg_bytes=None, raster_scale=None):
    """Render ``fig`` the way a notebook shows it inline.

    Returns ``(mimetype, data, metadata)``: an ``image/svg+xml`` string when
    the SVG is at most ``max_svg_bytes`` (default
    :data:`INLINE_SVG_MAX_BYTES`), otherwise ``image/png`` bytes drawn at
    ``raster_scale`` (default :data:`INLINE_RASTER_SCALE`) times the
    figure's dpi, with ``width``/``height`` metadata that keep the on-page
    size of a ``figure.dpi`` render. A figure with ``fig.unwrap_raster``
    set skips the SVG: ``True`` or ``"png"`` gives the PNG, ``"jpeg"`` a
    JPEG (quality :data:`INLINE_JPEG_QUALITY`), the right choice for a map
    over an aerial photograph. Returns ``None`` for an empty figure, as
    IPython's own formatter does.
    """
    from IPython.core.pylabtools import print_figure

    if not fig.axes and not fig.lines:
        return None
    if max_svg_bytes is None:
        max_svg_bytes = INLINE_SVG_MAX_BYTES
    if raster_scale is None:
        raster_scale = INLINE_RASTER_SCALE
    hi_dpi = fig.dpi * raster_scale
    raster = getattr(fig, "unwrap_raster", False)
    if not raster:
        # dpi only sets the resolution of raster layers inside the SVG
        # (images, rasterized artists); the vector parts have none.
        svg = print_figure(fig, "svg", dpi=hi_dpi, metadata={"Date": None})
        if svg is not None and len(svg.encode("utf-8")) <= max_svg_bytes:
            return "image/svg+xml", svg, {}
    if raster == "jpeg":
        mime = "image/jpeg"
        data = print_figure(fig, "jpeg", dpi=hi_dpi,
                            pil_kwargs={"quality": INLINE_JPEG_QUALITY})
    else:
        mime = "image/png"
        data = print_figure(fig, "png", dpi=hi_dpi)
        if data is not None:
            data = _palette_png(data)
    if data is None:
        return None
    width, height = _pixel_size(data)
    return mime, data, {"width": round(width / raster_scale),
                        "height": round(height / raster_scale)}


def _palette_png(data):
    """Re-encode a figure PNG with a 256-colour palette.

    Plots use few colours, so this is about four times smaller and looks the
    same (no dithering; antialiased edges keep enough shades). Transparency
    is kept when the figure has any.
    """
    import io

    from PIL import Image

    with Image.open(io.BytesIO(data)) as image:
        if image.mode == "RGBA" and image.getextrema()[3][0] == 255:
            image = image.convert("RGB")
        elif image.mode not in ("RGB", "RGBA"):
            image = image.convert("RGBA")
        palette = image.quantize(256, method=Image.Quantize.FASTOCTREE,
                                 dither=Image.Dither.NONE)
    out = io.BytesIO()
    palette.save(out, "PNG", optimize=True)
    return out.getvalue()


def _pixel_size(data):
    """Pixel width and height of PNG or JPEG bytes."""
    import io

    from PIL import Image

    with Image.open(io.BytesIO(data)) as image:
        return image.size


def use_vector_display(max_svg_bytes=None, raster_scale=None):
    """Show matplotlib figures inline as SVG in the running IPython kernel.

    Replaces the inline backend's PNG formatter with :func:`inline_figure`,
    so each figure is stored in the notebook once: as an SVG, or as a sharp
    PNG when the SVG would be too large (or the figure is marked
    ``fig.unwrap_raster = True``). Does nothing outside IPython. Called by
    :func:`set_style`, so every study notebook gets it.
    """
    try:
        from IPython import get_ipython
    except ImportError:
        return False
    shell = get_ipython()
    if shell is None:
        return False
    from matplotlib.figure import Figure

    formatters = shell.display_formatter.formatters
    # IPython asks the svg formatter first, then png, then jpeg. The svg one
    # renders the figure once and the others hand over that result when it
    # is theirs, so a figure is never drawn or stored twice.
    rendered = {}

    def render(fig, fresh):
        if fresh or id(fig) not in rendered:
            rendered[id(fig)] = inline_figure(fig, max_svg_bytes, raster_scale)
        return rendered[id(fig)]

    def formatter_for(mime, fresh=False, last=False):
        def format_figure(fig):
            result = render(fig, fresh)
            if last:
                rendered.pop(id(fig), None)
            if result is None or result[0] != mime:
                return None
            return result[1] if mime == "image/svg+xml" else (result[1], result[2])
        return format_figure

    for mime in ("application/pdf", "image/svg+xml", "image/png", "image/jpeg"):
        formatters[mime].pop(Figure, None)
    formatters["image/svg+xml"].for_type(Figure, formatter_for("image/svg+xml", fresh=True))
    formatters["image/png"].for_type(Figure, formatter_for("image/png"))
    formatters["image/jpeg"].for_type(Figure, formatter_for("image/jpeg", last=True))
    return True


def save_figure(fig, figure_dir, name, pdf=True, png=False, svg=False,
                transparent=False, dpi=300, pad_inches=0.01, verbose=True):
    """Save ``fig`` into ``figure_dir`` as ``<name>.pdf`` / ``<name>.png`` /
    ``<name>.svg`` as requested.

    Creates ``figure_dir`` if needed and prints the repo-relative paths
    written, matching the text the notebooks' figure cells always showed
    (``verbose=False`` prints nothing, for a cell that saves many panels).
    Returns the list of paths written (absolute).
    """
    out = Path(figure_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    written = []
    if pdf:
        p = out / (name + ".pdf")
        fig.savefig(p, dpi=dpi, bbox_inches="tight", pad_inches=pad_inches,
                    transparent=transparent)
        written.append(p)
    if png:
        p = out / (name + ".png")
        fig.savefig(p, dpi=dpi)
        written.append(p)
    if svg:
        p = out / (name + ".svg")
        fig.savefig(p, bbox_inches="tight", pad_inches=pad_inches)
        written.append(p)
    if written and verbose:
        shown = [str(repo_rel(p)) for p in written]
        plural = "s" if len(shown) > 1 else ""
        print("Saved figure" + plural + " to: " + "; ".join(shown))
    return written


def save_by_path(fig, fig_dir, save_path, *, transparent=False, dpi=300,
                 verbose=True):
    """Save ``fig`` to the repo-relative ``save_path``, routing by its suffix.

    The shared core of the per-study ``_save`` wrappers: a ``.svg`` suffix
    writes the SVG, anything else writes the type-42 vector PDF — in both
    cases through :func:`save_figure` into ``fig_dir`` (which the notebook
    passes as its ``figures/<study>`` directory, with the same stem as
    ``save_path``), with the publication ``dpi`` of :func:`save_figure`
    (the basemap figures pass a lower one for their raster layers).
    """
    p = Path(save_path)
    if p.suffix.lower() == ".svg":
        return save_figure(fig, fig_dir, p.stem, pdf=False, png=False, svg=True,
                           transparent=transparent, dpi=dpi, verbose=verbose)
    return save_figure(fig, fig_dir, p.stem, pdf=True, png=False, svg=False,
                       transparent=transparent, dpi=dpi, verbose=verbose)


def study_style(figure_dir, extra_rc=None):
    """The ``set_style`` and ``_save`` of one study's figure module.

    Every figure module defines both the same way, so it makes them here::

        set_style, _save = study_style(FIG_DIR, {"font.size": 7})

    ``set_style()`` applies the house style plus ``extra_rc`` (see
    :func:`set_style`). ``_save(fig, save, save_path, **options)`` does
    nothing when ``save`` is false; otherwise it writes ``fig`` to
    ``save_path`` (a repo-relative path such as ``figures/zebra/x.pdf``) in
    ``figure_dir`` with :func:`save_by_path`.
    """
    def study_set_style():
        set_style(figure_dir, extra_rc)

    def study_save(fig, save, save_path, **options):
        if save:
            save_by_path(fig, figure_dir, save_path, **options)

    study_set_style.__name__ = study_set_style.__qualname__ = "set_style"
    study_set_style.__doc__ = "Apply the house figure style with this study's settings."
    study_save.__name__ = study_save.__qualname__ = "_save"
    study_save.__doc__ = "Write a figure to its repo-relative path if ``save`` is true."
    return study_set_style, study_save


def tight_layout(fig):
    """``fig.tight_layout()`` without the warning about incompatible axes.

    Colorbar, inset and twin axes are skipped by the layout, which is right
    for the example figures, so the published notebooks need no warning.
    """
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", category=UserWarning,
            message="This figure includes Axes that are not compatible with tight_layout")
        fig.tight_layout()


def repo_rel(path):
    """``path`` relative to the repository root, as a plain string.

    The figures trees live at ``<root>/figures/<study>/``; for a file under
    that the result is ``figures/<study>/<file>``, and for the study
    directory itself ``figures/<study>``. Paths with no ``figures`` ancestor
    are returned unchanged as strings.
    """
    p = Path(path).resolve()
    root = None
    for i, anc in enumerate(p.parents):
        if anc.name == "figures" and i + 1 < len(p.parents):
            root = p.parents[i + 1]
            break
    if root is None:
        return str(p)
    try:
        # as_posix(): the reported strings are platform-independent so baked
        # notebook output is identical on Windows/macOS/Linux.
        return p.relative_to(root).as_posix()
    except ValueError:
        return str(p)


def tick_style(ax, width=1.0, length=None):
    """Point every tick outward with a consistent width (and optional length).

    Replaces the per-notebook ``_restore_ticks`` helpers; safe to call on any
    axis to normalise matplotlib's default inward ticks.
    """
    kwargs = dict(bottom=True, top=False, left=True, right=False, width=width)
    if length is not None:
        kwargs["length"] = length
    ax.tick_params(axis="both", which="both", direction="out", **kwargs)
    ax.xaxis.set_ticks_position("bottom")
    ax.yaxis.set_ticks_position("left")


def despine(ax):
    """Hide the top and right spines of ``ax``."""
    ax.spines[["top", "right"]].set_visible(False)


def bare_polar(ax, rings=(), ray=None):
    """Remove the frame, grid and ticks of a polar axis, and draw reference
    lines instead.

    ``rings`` lists circles as ``(radius, color, linewidth)`` around the
    centre of the disc, and ``ray`` is ``(inner radius, outer radius, color,
    linewidth)`` of a line at angle 0, behind the data.
    """
    from matplotlib.patches import Circle

    ax.spines["polar"].set_visible(False)
    ax.grid(False)
    ax.set_xticks([])
    ax.set_yticks([])
    if ray is not None:
        inner, outer, color, width = ray
        ax.plot([0, 0], [inner, outer], color=color, lw=width, zorder=0)
    for radius, color, width in rings:
        ax.add_artist(Circle((0, 0), radius, transform=ax.transData._b,
                             color=color, fill=False, linewidth=width))


def wrap_into(y, lower=-180.0, period=360.0):
    """Wrap values into the window ``[lower, lower + period)``.

    For placing observed angles (degrees by default) on a linear axis that
    shows one full turn starting at ``lower``.
    """
    return lower + np.mod(np.asarray(y, float) - lower, period)


def plot_wrapped_band(ax, x, center, lo=None, hi=None, *, lower=-180.0,
                      degrees=True, color="#2f64ad", alpha=0.22, lw=1.8,
                      label=None, band_label=None, **line_kw):
    """Draw an angular curve and its band on a linear axis showing one turn.

    ``center``, ``lo`` and ``hi`` are continuous (unwrapped) angles along
    ``x``, as returned by :func:`unwrap.intervals.circular_band`, in radians.
    The y axis is set to ``[lower, lower + 360)`` degrees (or the radian
    equivalent with ``degrees=False``). Instead of wrapping the values,
    which makes lines and bands jump from top to bottom at the seam, the
    curve and band are drawn once for every whole-turn shift that overlaps
    the window, and the axis limits clip them: a band crossing the top edge
    leaves the plot and re-enters from the bottom.

    Returns ``(line, band)`` handles for a legend (``band`` is ``None``
    without ``lo``/``hi``).
    """
    conv = np.degrees if degrees else (lambda v: np.asarray(v, float))
    period = 360.0 if degrees else 2 * np.pi
    c = conv(center)
    lo_v = conv(lo) if lo is not None else c
    hi_v = conv(hi) if hi is not None else c
    upper = lower + period
    k_min = int(np.floor((lower - np.max(hi_v)) / period))
    k_max = int(np.ceil((upper - np.min(lo_v)) / period))
    line = band = None
    for k in range(k_min, k_max + 1):
        shift = k * period
        if np.max(hi_v) + shift < lower or np.min(lo_v) + shift > upper:
            continue
        if lo is not None and hi is not None:
            b = ax.fill_between(x, lo_v + shift, hi_v + shift, color=color,
                                alpha=alpha, lw=0,
                                label=band_label if band is None else None)
            band = band or b
        (ln,) = ax.plot(x, c + shift, color=color, lw=lw,
                        label=label if line is None else None, **line_kw)
        line = line or ln
    ax.set_ylim(lower, upper)
    return line, band


def resolve_fonts(directory=None, family="Arial", *, italic=False):
    """Register the fonts in ``directory`` and require ``family``.

    Every figure is set in Arial (AGENTS.md). Returns
    ``{"normal"|"bold": {"file", "sha256"}}`` for the provenance record, plus
    ``"italic"`` when ``italic`` is true (a figure with italic mathtext), and
    raises instead of letting matplotlib substitute another family.
    """
    from matplotlib import font_manager

    from unwrap.pinned import sha256

    if directory:
        paths = font_manager.findSystemFonts(fontpaths=[str(directory)])
        if not paths:
            raise ValueError(f"no font files in {directory}")
        for path in paths:
            font_manager.fontManager.addfont(path)
    faces = {"normal": {}, "bold": {"weight": "bold"},
             **({"italic": {"style": "italic"}} if italic else {})}
    fonts = {}
    for face, style in faces.items():
        try:
            path = font_manager.findfont(
                font_manager.FontProperties(family=family, **style),
                fallback_to_default=False)
        except ValueError as exc:
            raise ValueError(f"{family} unavailable; supply licensed fonts with "
                             "--font-dir") from exc
        fonts[face] = {"file": Path(path).name, "sha256": sha256(path)}
    return fonts


def register_pinned_fonts(font_dir, font_hashes, family="Arial"):
    """Register the pinned font files and require that ``family`` resolves to them.

    ``font_hashes`` maps each file name in ``font_dir`` to its SHA-256.
    Every file is checked (:func:`unwrap.pinned.check_files`) and
    registered with matplotlib. Matplotlib may still pick an installed copy
    of ``family`` over the registered one, so the regular and bold faces it
    resolves must each be byte-identical to a pinned file; otherwise this
    raises ``SystemExit``. Returns the provenance record
    ``{"font_family", "files_sha256", "resolved"}``.
    """
    from matplotlib import font_manager

    from unwrap.pinned import check_files, sha256

    font_dir = Path(font_dir)
    pinned = check_files(font_dir, font_hashes, "fonts")
    for name in font_hashes:
        font_manager.fontManager.addfont(str(font_dir / name))
    resolved = {}
    for weight in ("normal", "bold"):
        path = Path(font_manager.findfont(
            font_manager.FontProperties(family=family, weight=weight),
            fallback_to_default=False))
        digest = sha256(path)
        if digest not in font_hashes.values():
            raise SystemExit(f"{family} ({weight}) resolved to {path}, which is not a pinned file")
        resolved[weight] = {"file": path.name, "sha256": digest}
    return {"font_family": family, "files_sha256": pinned, "resolved": resolved}
