#!/usr/bin/env python3
"""Extract the original JPEGs and panels a–e from the manuscript figure.

Panel f's model comparison is extracted from the notebook by
``notebooks/locust_marching/figure_loio_selection.py``.

No page screenshots or resampling: image streams retain their native pixels.
PyMuPDF is required only for this optional source-preparation command.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[2]
PAPER_REV = "9bef710eb44fd8d20a61a7119a12e4933d02ce6d"
PDF_SHA = "48609fdc9185e20227ae0b1c20dd377301d5aa962c7d57078ef1bf5873d0bf21"
IMAGES = {11: "vr_arena", 12: "real_locust", 13: "virtual_locust_lateral",
          14: "virtual_locust_front", 15: "virtual_locust_rear",
          20: "real_swarm", 21: "virtual_swarm"}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def extract_original_panels(doc):
    """Retain a–e as source artwork, including every crop and the scale bar.

    Remove only completely covered graphics on the statistical side. A
    touch-based redaction would also delete schematic paths that extend
    beyond their visible clipping boxes. Verify all retained pixels before
    exporting vector paths and original image transforms.
    """
    import fitz
    import numpy as np
    page = doc[0]
    original = page.get_pixmap(matrix=fitz.Matrix(2, 2))
    # Preserve the original f/g/h panel letters and titles as source paths.
    page.add_redact_annot(fitz.Rect(345, 217, 750, 370), fill=None)
    page.add_redact_annot(fitz.Rect(345, 397, 750, 525), fill=None)
    page.apply_redactions(images=0, graphics=1, text=0)
    # The density unit already uses the correct compact superscript and
    # ordinary Arial parentheses. Preserve it directly from the manuscript.
    retained = page.get_pixmap(matrix=fitz.Matrix(2, 2))
    a = np.frombuffer(original.samples, dtype=np.uint8).reshape(original.height, original.width, 3)
    b = np.frombuffer(retained.samples, dtype=np.uint8).reshape(retained.height, retained.width, 3)
    mask = np.zeros(a.shape[:2], dtype=bool)
    mask[:370] = True
    mask[370:, :680] = True
    mask[370:434, 690:] = True
    mask[740:794, 690:] = True
    changed = int(np.count_nonzero(np.any(a != b, axis=-1) & mask))
    if changed:
        raise ValueError(f"Extraction altered {changed} retained source pixels")
    svg = page.get_svg_image(text_as_path=True)
    # Source and Matplotlib glyph/clip IDs must never collide on composition.
    root = ET.fromstring(svg)
    ids = {el.get("id"): "original-" + el.get("id") for el in root.iter() if el.get("id")}
    for el in root.iter():
        if el.get("id"):
            el.set("id", ids[el.get("id")])
        for key, value in list(el.attrib.items()):
            if value.startswith("#") and value[1:] in ids:
                el.set(key, "#" + ids[value[1:]])
            elif "url(#" in value:
                el.set(key, re.sub(r"url\(#([^)]*)\)", lambda m: "url(#" + ids[m[1]] + ")", value))
    # Some PDF compound paths combine a–e graphics with an old legend frame.
    # Keep their retained parts but prevent any f–h remnants from painting
    # underneath the regenerated statistical panels.
    ns = "{http://www.w3.org/2000/svg}"
    defs = root.find(ns + "defs")
    clip = ET.SubElement(defs, ns + "clipPath", id="original-visible-panels")
    for x, y, w, h in ((0, 0, 750, 185), (0, 185, 340, 340),
                        (345, 185, 405, 32), (345, 370, 405, 27)):
        ET.SubElement(clip, ns + "rect", x=str(x), y=str(y), width=str(w), height=str(h))
    visible = ET.Element(ns + "g", {"clip-path": "url(#original-visible-panels)"})
    for child in list(root):
        if child.tag != ns + "defs":
            root.remove(child); visible.append(child)
    root.append(visible)
    return ET.tostring(root, encoding="unicode") + "\n", changed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", required=True, type=Path)
    parser.add_argument("--output-dir", type=Path,
                        default=ROOT / "notebooks/assets/locust_density_order")
    args = parser.parse_args()
    data = args.pdf.read_bytes()
    if digest(data) != PDF_SHA:
        raise ValueError("PDF differs from the pinned manuscript figure")
    import fitz
    args.output_dir.mkdir(parents=True, exist_ok=True)
    doc = fitz.open(stream=data, filetype="pdf")
    images = {}
    for xref, name in IMAGES.items():
        image = doc.extract_image(xref)
        path = args.output_dir / (name + "." + image["ext"])
        path.write_bytes(image["image"])
        images[path.name] = dict(xref=xref, width=image["width"], height=image["height"],
                                 sha256=digest(image["image"]))
    original_svg, changed = extract_original_panels(doc)
    (args.output_dir / "original_panels.svg").write_text(original_svg)
    manifest = {"source_repository": "manuscript", "source_revision": PAPER_REV,
                "source_path": "figures/locust_density_order_figure.pdf",
                "source_sha256": PDF_SHA, "page": 1, "images": images,
                "original_panels": {"file": "original_panels.svg", "sha256": digest(original_svg.encode()),
                                    "page_points": [750, 525], "retained_panel_pixel_changes": changed,
                                    "verification_pixels_per_point": 2,
                                    "scale_bar_source_endpoints": [139.50950622558594, 163.97853088378906],
                                    "scale_bar_label": "10 cm", "extractor": "PyMuPDF " + fitz.VersionBind},
                "credit": "Centre for the Advanced Study of Collective Behaviour; manuscript states used with permission. No additional redistribution licence is inferred."}
    (args.output_dir / "images.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Extracted {len(images)} native JPEGs to {args.output_dir}")


if __name__ == "__main__":
    main()
