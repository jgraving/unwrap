"""Plots of directions with matplotlib, in the style of the example studies.

Distributions of directions are drawn as ring plots: :func:`ring_axes` makes the axes,
and :func:`ring_density`, :func:`ring_points` and :func:`ring_interval` draw on them. A
mean direction along a predictor is drawn on ordinary axes with
:func:`plot_wrapped_band`, which crosses the seam at ±180° without jumps.
:class:`Page` places the panels of a larger figure.

The functions take matplotlib axes and return matplotlib objects, so everything else
matplotlib can do works on the same axes.
"""

from __future__ import annotations

import warnings
from pathlib import Path

import matplotlib as mpl
import numpy as np

# What the API reference lists. The other functions serve the example notebooks and
# the scripts that write the paper figures.
__all__ = ["ring_axes", "ring_density", "ring_points", "ring_interval", "plot_wrapped_band",
           "wrap_into", "plot_interval", "set_style", "save_figure", "tight_layout",
           "tick_style", "despine", "bare_polar", "Page"]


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
    """Set the style of the example figures for all figures that follow.

    It sets Arial as the font, a white background, a resolution of 100 dpi on screen and 300
    dpi in files, and PDFs with text that can be edited. In a notebook, figures are shown as
    SVG, or as PNG if the SVG is very large. Arial has to be installed.

    Parameters
    ----------
    figure_dir : str or pathlib.Path
        The folder in which the figures will be saved, which is printed.
    extra_rc : dict, optional
        Other settings of matplotlib (``rcParams``), such as ``{"font.size": 7}``.

    Returns
    -------
    dict
        The settings that were applied.

    See Also
    --------
    save_figure : Save a figure to the folder.

    Examples
    --------
    >>> from unwrap.plots import set_style
    >>> settings = set_style("figures/my_study", {"font.size": 7})  # doctest: +SKIP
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
    """Save a figure to one or more formats.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        The figure.
    figure_dir : str or pathlib.Path
        The folder. It is created if it does not exist.
    name : str
        Name of the files, without the extension.
    pdf, png, svg : bool
        The formats to write.
    transparent : bool
        Whether the PDF has a transparent background.
    dpi : float
        Resolution of the PNG and of images inside the PDF.
    pad_inches : float
        Margin around the PDF and SVG, which are cropped to their content.
    verbose : bool
        Print the files that were written.

    Returns
    -------
    list of pathlib.Path
        The files that were written.

    Examples
    --------
    >>> from unwrap.plots import ring_axes, save_figure
    >>> ax = ring_axes()
    >>> files = save_figure(ax.figure, "figures", "headings", png=True)  # doctest: +SKIP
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
    """Call ``fig.tight_layout()`` without the warning about incompatible axes.

    Color bars, insets and twin axes are left out of the layout, about which matplotlib
    warns.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        The figure.

    Examples
    --------
    >>> import matplotlib.pyplot as plt
    >>> from unwrap.plots import tight_layout
    >>> fig, axes = plt.subplots(1, 2)
    >>> tight_layout(fig)
    """
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", category=UserWarning,
            message="This figure includes Axes that are not compatible with tight_layout")
        fig.tight_layout()


class Page:
    """A figure laid out in points (1/72 inch) from its top left corner.

    Use it to place the panels, the text and the legends of a figure at exact positions.

    Parameters
    ----------
    width, height : float
        Size of the figure in points.
    left, top : float
        Coordinates of the top left corner. With other values than 0, a figure can show a
        part of a larger page and keep the coordinates of the page.
    fig : matplotlib.figure.Figure, optional
        A figure of this size to use. The default is a new one.
    **figure_kw
        Other arguments for ``plt.figure``.

    Attributes
    ----------
    fig : matplotlib.figure.Figure
        The figure.
    width, height, left, top : float
        The arguments.

    Examples
    --------
    >>> from unwrap.plots import Page
    >>> page = Page(400, 200)
    >>> ax = page.axes(40, 30, 150, 140)
    >>> label = page.text(10, 15, "a", weight="bold")
    """

    def __init__(self, width, height, *, left=0, top=0, fig=None, **figure_kw):
        self.width, self.height, self.left, self.top = width, height, left, top
        if fig is None:
            import matplotlib.pyplot as plt

            fig = plt.figure(figsize=(width / 72, height / 72), **figure_kw)
        self.fig = fig

    def point(self, x, y):
        """Convert a point on the page to a fraction of the figure.

        Parameters
        ----------
        x, y : float
            The point, in points from the top left.

        Returns
        -------
        tuple of float
            The point for ``fig.transFigure``.
        """
        return (x - self.left) / self.width, 1 - (y - self.top) / self.height

    def bounds(self, x, y, width, height):
        """Convert a box on the page to a fraction of the figure.

        Parameters
        ----------
        x, y : float
            Its top left corner.
        width, height : float
            Its size.

        Returns
        -------
        tuple of float
            ``(left, bottom, width, height)``, for ``ax.set_position``.
        """
        return (*self.point(x, y + height), width / self.width, height / self.height)

    def axes(self, x, y, width, height, **kwargs):
        """Add axes to the page.

        Parameters
        ----------
        x, y : float
            Their top left corner.
        width, height : float
            Their size.
        **kwargs
            Other arguments for ``fig.add_axes``, such as ``projection="polar"``.

        Returns
        -------
        matplotlib.axes.Axes
            The axes.
        """
        return self.fig.add_axes(self.bounds(x, y, width, height), **kwargs)

    def canvas(self, zorder=0):
        """Add invisible axes over the whole page, for lines, arrows and patches.

        Their data coordinates are the points of the page.

        Parameters
        ----------
        zorder : float
            Position of the axes in front of or behind the others.

        Returns
        -------
        matplotlib.axes.Axes
            The axes.
        """
        ax = self.fig.add_axes((0, 0, 1, 1), zorder=zorder, facecolor="none")
        ax.set(xlim=(self.left, self.left + self.width), ylim=(self.top + self.height, self.top))
        ax.axis("off")
        return ax

    def text(self, x, y, text, **kwargs):
        """Write text on the page.

        Parameters
        ----------
        x, y : float
            Its position. The text is centered vertically unless ``va`` is given.
        text : str
            The text.
        **kwargs
            Other arguments for ``fig.text``.

        Returns
        -------
        matplotlib.text.Text
            The text.
        """
        return self.fig.text(*self.point(x, y), text, **{"va": "center", **kwargs})

    def legend(self, x, y, handles, **kwargs):
        """Add a legend without a frame to the page.

        Parameters
        ----------
        x, y : float
            Position of the corner of the legend that ``loc`` names.
        handles : list
            The lines, markers or patches with their labels.
        **kwargs
            Other arguments for ``fig.legend``, such as ``loc="upper left"``.

        Returns
        -------
        matplotlib.legend.Legend
            The legend.
        """
        return self.fig.legend(handles=handles, frameon=False,
                               bbox_to_anchor=self.point(x, y), **kwargs)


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
    """Draw all ticks outward, at the bottom and on the left only.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes.
    width : float
        Width of the ticks in points.
    length : float, optional
        Length of the ticks in points.

    Examples
    --------
    >>> import matplotlib.pyplot as plt
    >>> from unwrap.plots import despine, tick_style
    >>> fig, ax = plt.subplots()
    >>> tick_style(ax, width=0.6, length=3)
    >>> despine(ax)
    """
    kwargs = dict(bottom=True, top=False, left=True, right=False, width=width)
    if length is not None:
        kwargs["length"] = length
    ax.tick_params(axis="both", which="both", direction="out", **kwargs)
    ax.xaxis.set_ticks_position("bottom")
    ax.yaxis.set_ticks_position("left")


def despine(ax):
    """Hide the top and right border of axes.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes.

    Examples
    --------
    >>> import matplotlib.pyplot as plt
    >>> from unwrap.plots import despine
    >>> fig, ax = plt.subplots()
    >>> despine(ax)
    """
    ax.spines[["top", "right"]].set_visible(False)


def bare_polar(ax, rings=(), ray=None):
    """Remove the frame, the grid and the ticks of polar axes, and draw other lines.

    Parameters
    ----------
    ax : matplotlib.projections.polar.PolarAxes
        The axes.
    rings : iterable of tuple
        Circles around the center, each as ``(radius, color, linewidth)``.
    ray : tuple, optional
        A line at angle 0 behind the data, as
        ``(inner radius, outer radius, color, linewidth)``.

    See Also
    --------
    ring_axes : Axes for a ring plot.

    Examples
    --------
    Two circles and a line at angle 0:

    >>> import matplotlib.pyplot as plt
    >>> from unwrap.plots import bare_polar
    >>> ax = plt.figure().add_subplot(projection="polar")
    >>> bare_polar(ax, rings=[(0.5, "lightgray", 0.6), (1, "gray", 0.6)],
    ...            ray=(0, 1, "gray", 0.6))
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


#: Radius of the ring where a density is zero, and of the outer rim with the
#: observed headings, in the ring plots below.
RING_BASE, RING_RIM = 1.0, 2.0


def ring_axes(ax=None, *, zero="N", clockwise=True, base=RING_BASE, rim=RING_RIM,
              labels=("0°", "90°", "180°", "−90°"), label_size=9, label_color="#6b6b6b",
              rule_color="#c8c8c8", cross_color=None):
    """Prepare polar axes for a ring plot of directions.

    A ring plot draws densities outward from a circle instead of from the center. Drawn
    from the center, a density looks narrower than it is, because its area shrinks near
    zero. Observed headings sit on an outer circle and intervals are arcs.

    Parameters
    ----------
    ax : matplotlib.projections.polar.PolarAxes, optional
        The axes. The default is a new figure.
    zero : str
        Position of angle 0: ``"N"`` for the top, ``"E"`` for the right and so on.
    clockwise : bool
        Whether angles increase clockwise, as on a compass.
    base : float
        Radius of the circle where a density is zero.
    rim : float
        Radius of the outer circle with the observed headings.
    labels : sequence of str, optional
        Labels at 0°, 90°, 180° and 270°. ``None`` draws none.
    label_size : float
        Size of the labels in points.
    label_color : color
        Color of the labels.
    rule_color : color
        Color of the two circles.
    cross_color : color, optional
        Draw lines between the circles at the four labeled directions, in this color.

    Returns
    -------
    matplotlib.projections.polar.PolarAxes
        The axes. Their data coordinates are angles in radians and radii.

    See Also
    --------
    ring_density : Draw a density.
    ring_points : Draw observed headings.
    ring_interval : Draw an interval.

    Examples
    --------
    Headings, their mean direction with an interval, and the density of a von Mises:

    >>> import numpy as np
    >>> from unwrap.plots import ring_axes, ring_density, ring_interval, ring_points
    >>> from unwrap.vonmises import vonmises_pdf
    >>> ax = ring_axes()
    >>> dots = ring_points(ax, np.radians([5, 20, 30, 42, 60, 75]))
    >>> theta = np.linspace(-np.pi, np.pi, 361)
    >>> line = ring_density(ax, theta, vonmises_pdf(theta, np.radians(38), 6.0))
    >>> ring_interval(ax, np.radians(20), np.radians(56), radius=1.85)
    """
    if ax is None:
        import matplotlib.pyplot as plt

        ax = plt.figure(figsize=(3, 3)).add_subplot(projection="polar")
    ax.set_theta_zero_location(zero)
    ax.set_theta_direction(-1 if clockwise else 1)
    ax.grid(False)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines["polar"].set_visible(False)
    ax.set_ylim(0, rim * 1.16)
    ax._ring_base, ax._ring_rim = base, rim         # for the functions below
    quarters = np.arange(4) * np.pi / 2
    if cross_color is not None:
        for angle in quarters:
            ax.plot([angle, angle], [base, rim], color=cross_color, lw=0.8, zorder=0)
    circle = np.linspace(0, 2 * np.pi, 361)
    ax.plot(circle, np.full_like(circle, rim), color=rule_color, lw=0.9, zorder=1)
    ax.plot(circle, np.full_like(circle, base), color=rule_color, lw=0.8, zorder=1)
    if labels is not None:
        for angle, text in zip(quarters, labels):
            ax.text(angle, rim * 1.14, text, ha="center", va="center",
                    size=label_size, color=label_color)
    return ax


def ring_density(ax, theta, density, lo=None, hi=None, *, color="#2f64ad", scale=1.0,
                 base=None, fill=True, alpha=0.22, lw=1.8, zorder=3, **line_kw):
    """Draw a density outward from the inner circle of a ring plot.

    Parameters
    ----------
    ax : matplotlib.projections.polar.PolarAxes
        The axes, from :func:`ring_axes`.
    theta : array_like
        Angles in radians, in increasing order.
    density : array_like
        The density at these angles.
    lo, hi : array_like, optional
        Bounds of a band around the density, such as its 90% HDI over posterior draws.
    color : color
        Color of the line and the area.
    scale : float
        The line is drawn at the radius ``base + scale * density``, so a density of
        ``1 / scale`` reaches the outer circle. Use the same scale for all densities that
        are compared. The axes grow for higher densities.
    base : float, optional
        Radius where the density is zero. The default is that of :func:`ring_axes`.
    fill : bool
        Without a band, fill the area under the line.
    alpha : float
        Opacity of the band or the area.
    lw : float
        Width of the line in points.
    zorder : float
        Drawing order of the line.
    **line_kw
        Other arguments for ``ax.plot``, such as ``label``.

    Returns
    -------
    matplotlib.lines.Line2D
        The line, for a legend.

    See Also
    --------
    unwrap.vonmises.vonmises_kde : A density of observed headings.

    Examples
    --------
    The densities of 200 posterior draws, as their median and 90% HDI:

    >>> import numpy as np
    >>> from unwrap.intervals import linear_hdi
    >>> from unwrap.plots import ring_axes, ring_density
    >>> from unwrap.vonmises import vonmises_pdf
    >>> rng = np.random.default_rng(1)
    >>> mu, kappa = rng.normal(0.5, 0.1, 200), rng.normal(5, 0.5, 200)
    >>> theta = np.linspace(-np.pi, np.pi, 361)
    >>> densities = vonmises_pdf(theta, mu[:, None], kappa[:, None])
    >>> lo, hi = linear_hdi(densities, 0.9, axis=0)
    >>> line = ring_density(ring_axes(), theta, np.median(densities, axis=0), lo, hi)
    """
    theta = np.asarray(theta, float)
    base = getattr(ax, "_ring_base", RING_BASE) if base is None else base
    curves = [None if c is None else base + scale * np.asarray(c, float)
              for c in (density, lo, hi)]
    if not np.isclose(theta[-1] - theta[0], 2 * np.pi):       # close the circle
        theta = np.append(theta, theta[0] + 2 * np.pi)
        curves = [None if c is None else np.append(c, c[0]) for c in curves]
    line, inner, outer = curves
    top = max(np.nanmax(c) for c in curves if c is not None)
    if top > ax.get_ylim()[1]:
        ax.set_ylim(0, 1.05 * top)
    if lo is not None and hi is not None:
        ax.fill_between(theta, inner, outer, color=color, alpha=alpha, lw=0, zorder=zorder - 1)
    elif fill:
        ax.fill_between(theta, base, line, color=color, alpha=alpha, lw=0, zorder=zorder - 1)
    return ax.plot(theta, line, color=color, lw=lw, zorder=zorder, **line_kw)[0]


def ring_points(ax, angles, *, radius=None, color="#3a3a3a", s=30, **scatter_kw):
    """Draw headings as dots on the outer circle of a ring plot.

    Parameters
    ----------
    ax : matplotlib.projections.polar.PolarAxes
        The axes, from :func:`ring_axes`.
    angles : array_like
        Headings in radians.
    radius : float, optional
        Another radius for the dots.
    color : color
        Color of the dots.
    s : float
        Size of the dots, as in ``ax.scatter``.
    **scatter_kw
        Other arguments for ``ax.scatter``.

    Returns
    -------
    matplotlib.collections.PathCollection
        The dots.

    Examples
    --------
    >>> from unwrap.plots import ring_axes, ring_points
    >>> dots = ring_points(ring_axes(), [0.1, 0.4, 0.5, 1.2])
    """
    radius = getattr(ax, "_ring_rim", RING_RIM) if radius is None else radius
    angles = np.asarray(angles, float).ravel()
    style = {"edgecolor": "white", "linewidths": 0.6, "zorder": 6, "clip_on": False,
             **scatter_kw}
    return ax.scatter(angles, np.full(angles.size, radius), s=s, color=color, **style)


def ring_interval(ax, lo, hi, *, radius, color="#2f64ad", lw=1.4, cap=0.06, zorder=7):
    """Draw an interval of directions as an arc with caps.

    Parameters
    ----------
    ax : matplotlib.projections.polar.PolarAxes
        The axes, from :func:`ring_axes`.
    lo, hi : float
        The ends of the interval in radians. The arc goes from ``lo`` to ``hi`` in the
        direction of increasing angles, so it can cross ±180°.
        :func:`unwrap.intervals.circ_hdi` returns the ends in this order.
    radius : float
        Radius of the arc.
    color : color
        Color of the arc.
    lw : float
        Width of the line in points.
    cap : float
        Half the length of the caps, as a radius.
    zorder : float
        Drawing order.

    See Also
    --------
    plot_interval : An interval on ordinary axes.

    Examples
    --------
    An interval across ±180°:

    >>> import numpy as np
    >>> from unwrap.plots import ring_axes, ring_interval
    >>> ring_interval(ring_axes(), np.radians(160), np.radians(-150), radius=1.8)
    """
    span = (hi - lo) % (2 * np.pi)
    arc = lo + np.linspace(0, span, 200)
    style = {"color": color, "lw": lw, "zorder": zorder, "solid_capstyle": "butt"}
    ax.plot(arc, np.full_like(arc, radius), **style)
    for end in (lo, lo + span):
        ax.plot([end, end], [radius - cap, radius + cap], **style)


def plot_interval(ax, position, center, lo, hi, *, vertical=False, color="#2f64ad",
                  marker="o", ms=4, lw=1.0, capsize=0, capthick=None, zorder=3,
                  clip_on=True, **marker_kw):
    """Draw an estimate and its interval on ordinary axes, as a marker and a bar.

    ``ax.errorbar`` refuses an estimate outside its interval, which can happen for the mean
    and the HDI of a skewed posterior. This function draws it.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes.
    position : float
        The y position of a horizontal bar, or the x position of a vertical one.
    center : float
        The estimate.
    lo, hi : float
        The ends of the interval. For directions on a linear axis, pass angles that are
        continuous with ``center`` and not wrapped.
    vertical : bool
        Draw a vertical bar.
    color : color
        Color of the marker and the bar.
    marker : str
        The marker.
    ms : float
        Size of the marker in points.
    lw : float
        Width of the bar in points.
    capsize : float
        Half the length of the caps in points.
    capthick : float, optional
        Width of the caps in points. The default is ``lw``.
    zorder : float
        Drawing order.
    clip_on : bool
        With False, a marker or cap at the edge of the axes is drawn in full.
    **marker_kw
        Other arguments for the marker, such as ``mfc="white"`` for an open one.

    Returns
    -------
    matplotlib.lines.Line2D
        The marker, for a legend.

    See Also
    --------
    ring_interval : An interval on a ring plot.

    Examples
    --------
    >>> import matplotlib.pyplot as plt
    >>> from unwrap.plots import plot_interval
    >>> fig, ax = plt.subplots()
    >>> handle = plot_interval(ax, 0, center=1.8, lo=0.9, hi=3.1)
    """
    middle, half = (lo + hi) / 2, (hi - lo) / 2
    x, y = (position, middle) if vertical else (middle, position)
    bar = ax.errorbar(x, y, **{"yerr" if vertical else "xerr": half}, fmt="none", ecolor=color,
                      elinewidth=lw, capsize=capsize, capthick=lw if capthick is None else capthick,
                      zorder=zorder)
    for artist in (*bar.lines[1], *bar.lines[2]):
        artist.set_clip_on(clip_on)
    x, y = (position, center) if vertical else (center, position)
    return ax.plot(x, y, marker, color=color, ms=ms, zorder=zorder + 0.1, clip_on=clip_on,
                   **marker_kw)[0]


def wrap_into(y, lower=-180.0, period=360.0):
    """Wrap values into a window of one turn.

    Use it for observed angles on a linear axis that starts at ``lower``.

    Parameters
    ----------
    y : array_like
        The values, in degrees by default.
    lower : float
        Start of the window.
    period : float
        Length of one turn, such as ``2 * np.pi`` for radians.

    Returns
    -------
    numpy.ndarray
        The values in ``[lower, lower + period)``.

    See Also
    --------
    plot_wrapped_band : A curve and its band in the same window.

    Examples
    --------
    >>> from unwrap.plots import wrap_into
    >>> wrap_into([-190, 10, 200])
    array([ 170.,   10., -160.])
    """
    return lower + np.mod(np.asarray(y, float) - lower, period)


def plot_wrapped_band(ax, x, center, lo=None, hi=None, *, lower=-180.0,
                      degrees=True, color="#2f64ad", alpha=0.22, lw=1.8,
                      label=None, band_label=None, **line_kw):
    """Draw a mean direction and its band on a linear axis that shows one turn.

    Wrapped values make a line jump from the top of the plot to the bottom where it crosses
    ±180°. This function draws the continuous curve once for every whole turn that overlaps
    the axis. A band that leaves the plot at the top then comes back from the bottom.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        The axes. The limits of the y axis are set to one turn.
    x : array_like
        Values of the predictor.
    center : array_like
        Continuous angles along ``x``, in radians, from
        :func:`unwrap.intervals.circular_band`.
    lo, hi : array_like, optional
        The band, as continuous angles in radians.
    lower : float
        Start of the axis, in the unit of the axis.
    degrees : bool
        Whether the axis is in degrees or in radians.
    color : color
        Color of the curve and the band.
    alpha : float
        Opacity of the band.
    lw : float
        Width of the curve in points.
    label, band_label : str, optional
        Labels for the legend.
    **line_kw
        Other arguments for ``ax.plot``.

    Returns
    -------
    line : matplotlib.lines.Line2D
        The curve.
    band : matplotlib.collections.PolyCollection or None
        The band, or None without ``lo`` and ``hi``.

    See Also
    --------
    unwrap.intervals.circular_band : The curve and band from posterior draws.

    Examples
    --------
    A mean direction that rotates through 180°:

    >>> import numpy as np, matplotlib.pyplot as plt
    >>> from unwrap.intervals import circular_band
    >>> from unwrap.plots import plot_wrapped_band
    >>> x = np.linspace(0, 1, 50)
    >>> slope = np.random.default_rng(1).normal(2.0, 0.2, (400, 1))
    >>> center, lo, hi = circular_band(np.radians(120) + slope * x)
    >>> fig, ax = plt.subplots()
    >>> line, band = plot_wrapped_band(ax, x, center, lo, hi)
    >>> [float(limit) for limit in ax.get_ylim()]
    [-180.0, 180.0]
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
