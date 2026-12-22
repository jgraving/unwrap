"""Refresh artwork exports in the cloud without recomputing model summaries.

Use after typography/artwork edits; statistical paths and numerical summaries
are retained. Full figure regeneration remains locust_marching/figures.py.
"""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

import fitz
import cairosvg

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "notebooks"))
from locust_marching import figures as figure
from locust_marching import figure_assets as prepare
from locust_marching import figure_images as upgrade_tool

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preview", action="store_true", help="Emit review PNGs as base64")
    args = parser.parse_args(argv)
    reference = figure.ASSETS / "reference.pdf"
    assert figure.sha256(reference) == prepare.PDF_SHA
    # Re-extract panels a-e (and their compact density unit) from the
    # manuscript PDF, then swap in the high-resolution photos.
    with fitz.open(reference) as original:
        source_svg, changed = prepare.extract_original_panels(original)
    assert changed == 0
    source_svg = upgrade_tool.upgrade_svg_payloads(source_svg)
    (figure.ASSETS / "original_panels.svg").write_text(source_svg)
    manifest_path = figure.ASSETS / "images.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["original_panels"]["sha256"] = hashlib.sha256(source_svg.encode()).hexdigest()
    manifest["original_panels"]["extractor"] = "PyMuPDF " + fitz.VersionBind
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    stem = ROOT / "assets/locust-density-publication/locust_density_publication"
    before_svg = stem.with_suffix(".svg").read_text()
    root = ET.fromstring(before_svg)
    original_node = next(item for item in root if item.tag == "{"+figure.SVG+"}svg")
    index = list(root).index(original_node)
    source = ET.fromstring(source_svg)
    figure.polish_original_panels(source)
    source.set("x", "0"); source.set("y", "0")
    root.remove(original_node); root.insert(index, source)
    ET.register_namespace("", figure.SVG)
    svg = "\n".join(line.rstrip() for line in ET.tostring(root, encoding="unicode").splitlines()) + "\n"
    stem.with_suffix(".svg").write_text(svg)
    # Keep the committed PDF's creation date, so unchanged artwork gives an
    # unchanged PDF apart from the random file identifier.
    with fitz.open(stem.with_suffix(".pdf")) as previous:
        created = previous.metadata["creationDate"]
    cairosvg.svg2pdf(bytestring=svg.encode(), write_to=str(stem.with_suffix(".pdf")))
    figure.restore_pdf_source_images(stem.with_suffix(".pdf"), creation_date=created)
    with fitz.open(stem.with_suffix(".pdf")) as output:
        output[0].get_pixmap(matrix=fitz.Matrix(4, 4)).save(stem.with_suffix(".png"))
        if args.preview:
            preview = output[0].get_pixmap(matrix=fitz.Matrix(2, 2))
            print("FIGURE_PREVIEW_START")
            print(base64.b64encode(preview.tobytes("png")).decode())
            print("FIGURE_PREVIEW_END")
            for name, rect in (("units", (225, 199, 267, 232)),
                               ("ylabel", (368, 389, 387, 503))):
                pix = output[0].get_pixmap(matrix=fitz.Matrix(5, 5), clip=fitz.Rect(rect))
                print("PREVIEW_" + name + "_START")
                print(base64.b64encode(pix.tobytes("png")).decode())
                print("PREVIEW_" + name + "_END")
    html = stem.with_suffix(".html").read_text()
    html = re.sub(r"<svg\b[\s\S]*</svg>", lambda m: svg.rstrip(), html, count=1)
    stem.with_suffix(".html").write_text(html)
    metadata = json.loads(stem.with_suffix(".json").read_text())
    metadata["code_revision"] = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    metadata["source_sha256"] = {
        path.relative_to(ROOT).as_posix(): figure.sha256(path)
        for path in (*figure.source_files(), Path(__file__))}
    metadata["artwork_refresh"] = {
        "source": "Original manuscript PDF",
        "superscript_scale": figure.SUPERSCRIPT_SCALE,
        "superscript_rise_em": figure.SUPERSCRIPT_RISE,
        "density_unit": "Retained original vector artwork",
        "pdf_photos": "Checked-in high-resolution JPEG streams (Keynote export)",
        "png_pixels": [3000, 2100],
        "numerical_summaries": "Unchanged"
    }
    metadata["outputs_sha256"] = {s: figure.sha256(stem.with_suffix(s))
                                 for s in (".svg", ".pdf", ".png", ".html")}
    stem.with_suffix(".json").write_text(json.dumps(metadata, indent=2) + "\n")
    print("ARTWORK_REFRESH", json.dumps(metadata["artwork_refresh"]))

if __name__ == "__main__":
    main()
