"""Export helpers shared by the scripts that draw the paper figures.

They save a figure with bytes that depend only on its content, check that a
PDF holds no face other than Arial, and choose round axis ticks. Fonts are
registered by :func:`unwrap.plots.resolve_fonts`, and the inputs and the code
revision a figure records come from :mod:`unwrap.pinned`.
"""
from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import numpy as np

__all__ = ["save_pdf", "redirect_save", "pdf_fonts", "check_pdf_fonts", "round_ticks"]


def save_pdf(fig, path, metadata=None):
    """:func:`unwrap.plots.save_figure`'s PDF call without the creation date
    (matplotlib's default Creator and Producer are kept unless ``metadata``
    changes them), so the bytes depend only on the content and the
    matplotlib version."""
    fig.savefig(path, dpi=300, bbox_inches="tight", pad_inches=0.01, transparent=False,
                metadata={"CreationDate": None, **(metadata or {})})


class redirect_save:
    """Temporarily route a plots module's ``_save`` to ``path``, and require
    exactly one save.

    ``module`` must be the one that defines the figure function: a module that
    only re-exports it does not use its own ``_save``."""

    def __init__(self, module, path):
        self.module, self.path, self.calls = module, Path(path), 0

    def __enter__(self):
        self.original = self.module._save

        def _save(fig, save, save_path):
            if save:
                save_pdf(fig, self.path)
                self.calls += 1
        self.module._save = _save
        return self

    def __exit__(self, *exc):
        self.module._save = self.original
        if exc[0] is None and self.calls != 1:
            raise RuntimeError(f"expected one save, got {self.calls}")


def pdf_fonts(path) -> list[str]:
    """Font names embedded in a PDF, without their subset prefixes
    (``pdffonts``, else PyMuPDF)."""
    if shutil.which("pdffonts"):
        lines = subprocess.run(["pdffonts", str(path)], check=True, capture_output=True,
                               text=True).stdout.splitlines()[2:]
        names = {line.split()[0] for line in lines if line.strip()}
    else:
        import pymupdf

        with pymupdf.open(path) as doc:
            names = {font[3] for page in doc for font in page.get_fonts(full=True)}
    return sorted({name.split("+", 1)[-1] for name in names})


def check_pdf_fonts(path) -> list[str]:
    """:func:`pdf_fonts`, raising ``ValueError`` if any is not an Arial face."""
    names = pdf_fonts(path)
    other = [name for name in names if not name.startswith("Arial")]
    if other:
        raise ValueError(f"{Path(path).name}: non-Arial fonts {other} (AGENTS.md: Arial only)")
    return names


def round_ticks(lo, hi, steps=(10, 20, 25, 50, 100, 200, 250, 500, 1000), max_ticks=3):
    """Round tick positions inside ``[lo, hi]``: the smallest step in ``steps``
    whose multiples there number two to ``max_ticks``, or, when an odd count
    overshoots, every other one of them, which keeps both end labels and
    spreads them evenly (e.g. -4100/-3900/-3700)."""
    for step in steps:
        ticks = np.arange(np.ceil(lo / step), np.floor(hi / step) + 1) * step
        if 2 <= len(ticks) <= max_ticks:
            return ticks.tolist()
        if len(ticks) % 2 and (len(ticks) + 1) // 2 <= max_ticks:
            return ticks[::2].tolist()
    return [lo, hi]
