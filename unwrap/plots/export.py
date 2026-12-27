"""Export helpers shared by the scripts that draw the paper figures.

They save a figure with bytes that depend only on its content, check that a
PDF holds no face other than Arial, and choose round axis ticks. Fonts are
registered by :func:`unwrap.plots.resolve_fonts`, and the inputs and the code
revision a figure records come from :mod:`unwrap.pinned`.
"""
from __future__ import annotations

import base64
import hashlib
import io
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

__all__ = ["save_pdf", "redirect_save", "pdf_fonts", "check_pdf_fonts", "round_ticks",
           "stabilize_pdf", "stabilize_pdf_id", "restore_jpeg_images"]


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


def check_pdf_fonts(path, *, also=()) -> list[str]:
    """:func:`pdf_fonts`, raising ``ValueError`` if any is not an Arial face or
    a face of the families in ``also``, such as ``("DejaVuSansMono",)`` for a
    figure that shows code."""
    names = pdf_fonts(path)
    other = [name for name in names if name.split("-")[0] not in also
             and not name.startswith("Arial")]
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


def stabilize_pdf(path):
    """Rewrite the PDF ``path`` in place so its bytes depend only on its content.

    Cairo (``cairosvg.svg2pdf``) stamps the current time as the creation date
    and does not read ``SOURCE_DATE_EPOCH``, so two renders of the same figure
    differ. This clears the dates, drops the optional trailer ``/ID`` and
    rewrites the file with PyMuPDF. Returns the path.
    """
    import pymupdf

    path = Path(path)
    with pymupdf.open(path) as doc:
        doc.set_metadata(dict(doc.metadata, creationDate="", modDate=""))
        doc.xref_set_key(-1, "ID", "null")
        data = doc.tobytes(garbage=3, deflate=True, no_new_id=True)
    path.write_bytes(data)
    return path


PDF_ID_RE = re.compile(rb"/ID\[<([0-9A-Fa-f]{32})>"
                       rb"<([0-9A-Fa-f]{32})>\]")
# MuPDF writes each /ID slot as a hex string, but when the random bytes
# allow it, it writes a slot as a literal string instead, e.g.
# ``/ID[<C291...>(2ywf\250...)]``. Match either form in either slot.
PDF_ID_SLOT = rb"(?:<[0-9A-Fa-f]*>|\((?:\\.|[^\\)])*\))"
PDF_ANY_ID_RE = re.compile(rb"/ID\[" + PDF_ID_SLOT + rb"\s*" + PDF_ID_SLOT
                           + rb"\]", re.DOTALL)
# The hashed base zeroes everything between the outer brackets of the
# hex array, ``<`` + 66 zeros + ``>``, as earlier exports did.
ZEROED_ID = b"/ID[<" + b"0" * 66 + b">]"


def stabilize_pdf_id(data):
    """Pin the trailer /ID array to a content-derived hash.

    MuPDF derives the /ID from write-time details, the last
    non-deterministic bytes of the export. Both slots are set to the
    16-byte (slot-width) truncation of the SHA-256 of the document
    with the ID array zeroed, so the file is a
    pure function of its content.

    MuPDF sometimes writes a slot as a literal string rather than hex.
    The array is then rewritten in hex, which can change its length.
    That is only safe in a classic trailer dictionary, which follows the
    cross-reference table, so no byte offset in the file points past it.
    """
    matches = PDF_ANY_ID_RE.findall(data)
    if len(matches) != 1:
        raise ValueError(f"expected one trailer /ID, found {len(matches)}")
    m = PDF_ANY_ID_RE.search(data)
    resized = PDF_ID_RE.fullmatch(m.group(0)) is None
    if resized:
        trailer = data.rfind(b"trailer")
        startxref = data.rfind(b"startxref")
        if not (0 <= trailer < m.start() and m.end() <= startxref):
            raise ValueError(
                "a literal-string /ID outside the trailer dictionary "
                "cannot be resized safely")
    head, tail = data[:m.start()], data[m.end():]
    base = head + ZEROED_ID + tail
    digest = hashlib.sha256(base).hexdigest()[:32].upper().encode("ascii")
    out = head + b"/ID[<" + digest + b"><" + digest + b">]" + tail
    if not resized and len(out) != len(data):
        raise ValueError("ID stabilisation changed the byte length")
    return out


def restore_jpeg_images(pdf_path, svg):
    """Restore each SVG JPEG only to a PDF image with identical decoded pixels.

    CairoSVG stores decoded RGB pixels in the PDF. Matching those pixels
    before copying the JPEG stream preserves every placement and clip,
    including rotated crops and the orientation of the mosaic.
    """
    import pymupdf as fitz
    from PIL import Image

    with fitz.open(pdf_path) as doc:
        page = doc[0]
        rasters = {}
        for row in page.get_images(full=True):
            pix = fitz.Pixmap(doc, row[0])
            key = (pix.width, pix.height, hashlib.sha256(pix.samples).digest())
            rasters.setdefault(key, set()).add(row[0])

        scratch = doc.new_page()
        used = set()
        for el in ET.fromstring(svg).iter("{http://www.w3.org/2000/svg}image"):
            mime, encoded = el.get("{http://www.w3.org/1999/xlink}href").split(",", 1)
            if mime != "data:image/jpeg;base64":
                raise ValueError("Expected only embedded JPEG images in the SVG")
            data = base64.b64decode(encoded)
            with Image.open(io.BytesIO(data)) as im:
                key = (*im.size, hashlib.sha256(im.convert("RGB").tobytes()).digest())
            targets = rasters.get(key)
            if not targets:
                raise ValueError("No PDF raster matches the decoded SVG JPEG")
            src = scratch.insert_image(fitz.Rect(0, 0, 1, 1), stream=data)
            for dst in targets:
                doc.xref_copy(src, dst)
                doc.xref_set_key(dst, "Interpolate", "true")
            used.update(targets)
        if used != {xref for targets in rasters.values() for xref in targets}:
            raise ValueError("PDF contains an unexpected raster")
        doc.delete_page(-1)
        doc.set_metadata(dict(doc.metadata, creationDate="", modDate=""))
        data = doc.tobytes(garbage=4, deflate=True)
    pdf_path.write_bytes(stabilize_pdf_id(data))
