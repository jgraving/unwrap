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

from pathlib import Path

import matplotlib as mpl
import numpy as np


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
    print(f"Figures will be saved to: {repo_rel(Path(figure_dir))}")
    return rc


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
    ``x``, as returned by :func:`unwrap.circular.circular_band`, in radians.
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


def resolve_fonts(directory=None, family="Arial"):
    """Register the fonts in ``directory`` and require ``family``.

    Every figure is set in Arial (AGENTS.md). Returns
    ``{"normal"|"bold": {"file", "sha256"}}`` for the provenance record, and
    raises instead of letting matplotlib substitute another family.
    """
    from matplotlib import font_manager

    from unwrap.pinned import sha256

    if directory:
        for path in font_manager.findSystemFonts(fontpaths=[str(directory)]):
            font_manager.fontManager.addfont(path)
    fonts = {}
    for weight in ("normal", "bold"):
        try:
            path = font_manager.findfont(
                font_manager.FontProperties(family=family, weight=weight),
                fallback_to_default=False)
        except ValueError as exc:
            raise ValueError(f"{family} unavailable; supply licensed fonts with "
                             "--font-dir") from exc
        fonts[weight] = {"file": Path(path).name, "sha256": sha256(path)}
    return fonts
