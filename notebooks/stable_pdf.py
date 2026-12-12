"""Make a PDF written by cairo (``cairosvg.svg2pdf``) byte-reproducible.

Cairo stamps the current time as the document's ``/CreationDate`` and does
not read ``SOURCE_DATE_EPOCH``, so two renders of the same figure differ.
:func:`stabilize_pdf` clears the dates and drops the trailer ``/ID`` (an
optional entry) and rewrites the file with PyMuPDF, so the bytes depend on
the content alone.
"""
from pathlib import Path


def stabilize_pdf(path):
    """Rewrite ``path`` in place without creation/modification dates or /ID."""
    import pymupdf

    path = Path(path)
    with pymupdf.open(path) as doc:
        doc.set_metadata(dict(doc.metadata, creationDate="", modDate=""))
        doc.xref_set_key(-1, "ID", "null")
        data = doc.tobytes(garbage=3, deflate=True, no_new_id=True)
    path.write_bytes(data)
    return path
