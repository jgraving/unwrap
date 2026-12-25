"""Hermetic checks for the zebra paper figure (``zebra_group_escape.figures``).

No ``unwrap-data`` checkout, fits or licensed fonts are needed: the input
pins and their verification, the pinned-track loading of ``build_context``
(with the group summaries stubbed), the committed artwork manifest, and the
PDF post-processing that keeps the original JPEG streams and a stable
trailer ID.
"""
import base64
import hashlib
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import numpy as np
import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "notebooks"))
from zebra_group_escape import figures as figure  # noqa: E402

SVG_NS = "http://www.w3.org/2000/svg"


def small_jpeg(path, w=60, h=40, seed=3):
    from PIL import Image
    rng = np.random.default_rng(seed)
    a = rng.integers(0, 255, (h, w, 3), dtype="uint8")
    Image.fromarray(a).save(path)
    return Path(path)




# ---------------------------------------------------------------------------
# PDF post-processing
# ---------------------------------------------------------------------------
def test_restore_pdf_refuses_mismatched_pixels(tmp_path):
    cairosvg = pytest.importorskip("cairosvg")
    pytest.importorskip("pymupdf")

    def svg_with(jpeg):
        data = base64.b64encode(jpeg.read_bytes()).decode("ascii")
        return (f'<svg xmlns="{SVG_NS}" xmlns:xlink="http://www.w3.org/1999/xlink" '
                f'width="72" height="48"><image width="72" height="48" '
                f'xlink:href="data:image/jpeg;base64,{data}"/></svg>')

    pdf = tmp_path / "input.pdf"
    svg = svg_with(small_jpeg(tmp_path / "a.jpg", 72, 48, seed=1))
    cairosvg.svg2pdf(bytestring=svg.encode(), write_to=str(pdf))
    wrong = svg_with(small_jpeg(tmp_path / "b.jpg", 72, 48, seed=2))
    with pytest.raises(ValueError, match="matches the decoded SVG JPEG"):
        figure.restore_pdf_source_images(pdf, wrong)


def test_stabilize_pdf_id_pins_the_trailer_id():
    trailer = (b"/ID[<0123456789ABCDEF0123456789ABCDEF>"
               b"<FEDCBA9876543210FEDCBA9876543210>]>>")
    data = (b"%PDF-1.7\ntrailer\n<</Size 2/Root 1 0 R" + trailer
            + b"\nstartxref\n0\n%%EOF")
    out = figure.stabilize_pdf_id(data)
    assert len(out) == len(data)
    # the result does not depend on the ID MuPDF happened to stamp
    other = data.replace(b"FEDCBA9876543210FEDCBA9876543210",
                         b"00112233445566778899001122334455")
    assert figure.stabilize_pdf_id(other) == out
    # both slots carry the SHA-256 of the document with the ID zeroed,
    # truncated to the 16-byte slot width
    m = figure.PDF_ID_RE.search(out)
    digest = out[m.start(1):m.end(1)]
    base = (out[:m.start(1)]
            + b"0" * (m.end(2) - m.start(1))
            + out[m.end(2):])
    assert digest == (hashlib.sha256(base).hexdigest()[:32]
                      .upper().encode("ascii"))
    assert m.group(1) == m.group(2)
    for bad in (b"%PDF-1.7\nno trailer here",
                data + b"trailer/ID[<ABCDEF0123456789ABCDEF0123456789>"
                      b"<ABCDEF0123456789ABCDEF0123456789>]>"):
        with pytest.raises(ValueError, match="one trailer /ID"):
            figure.stabilize_pdf_id(bad)


def test_stabilize_pdf_id_accepts_a_literal_string_slot():
    """MuPDF sometimes writes the second /ID slot as a literal string."""
    hex_id = (b"/ID[<0123456789ABCDEF0123456789ABCDEF>"
              b"<FEDCBA9876543210FEDCBA9876543210>]")
    literal_id = (b"/ID[<0123456789ABCDEF0123456789ABCDEF>"
                  b"(2ywf\\250\\202WeUo\\254Zy\\031\\267\\)b)]")
    head = b"%PDF-1.7\nxref\n0 1\ntrailer\n<</Size 2/Root 1 0 R"
    tail = b">>\nstartxref\n9\n%%EOF\n"
    from_hex = figure.stabilize_pdf_id(head + hex_id + tail)
    from_literal = figure.stabilize_pdf_id(head + literal_id + tail)
    # the output depends only on the content, not on how MuPDF wrote the ID
    assert from_literal == from_hex
    assert figure.PDF_ID_RE.search(from_literal)
    # a literal-string ID outside a classic trailer is refused
    with pytest.raises(ValueError, match="cannot be resized safely"):
        figure.stabilize_pdf_id(b"%PDF-1.7\n<<" + literal_id + tail)


def test_stabilize_pdf_id_on_real_mupdf_output():
    fitz = pytest.importorskip("pymupdf")
    seen_literal = False
    for _ in range(400):
        doc = fitz.open()
        doc.new_page()
        data = doc.tobytes(garbage=4, deflate=True)
        seen_literal |= figure.PDF_ID_RE.search(data) is None
        out = figure.stabilize_pdf_id(data)
        assert fitz.open(stream=out, filetype="pdf").page_count == 1
    if not seen_literal:
        pytest.skip("MuPDF wrote only hex IDs in this sample")


# ---------------------------------------------------------------------------
# Pinned inputs and committed assets
# ---------------------------------------------------------------------------
def test_input_pins_cover_the_documented_inputs():
    assert figure.DATA_REVISION == "df425cc5feca1e05644c63e20e116f69f7268398"
    expected = (
        ["zebra_bearings/scare_frames.csv",
         "zebra_bearings/spp_ids.csv",
         "zebra_bearings/mosaic/manifest.json"]
        + [f"zebra_bearings/mosaic/tile_{i:03d}.png" for i in range(8)]
        + [f"zebra_bearings/postures/observation088-{i}.parquet"
           for i in range(18)]
        + [f"zebra_bearings/raw/observation088-{i}.parquet"
           for i in range(18)]
        + [f"zebra_panel_a/{name}" for name in
           ("088-5_f13100.jpg", "088-5_f76470.jpg", "extents.json",
            "postures_observation088.parquet")])
    assert figure.PANEL_A_REVISION == "bbf3949f60a7066f4411c1cdd87748b2280f737d"
    assert set(figure.INPUT_HASHES) == set(expected)
    assert all(len(h) == 64 for h in figure.INPUT_HASHES.values())


def test_prepare_inputs_verifies_and_tamper_proofs(tmp_path, monkeypatch):
    payload = b"pinned zebra input\n"
    monkeypatch.setattr(
        figure, "INPUT_HASHES",
        {"zebra_bearings/x.dat": hashlib.sha256(payload).hexdigest()})
    root = tmp_path / "data"
    (root / "zebra_bearings").mkdir(parents=True)
    (root / "zebra_bearings" / "x.dat").write_bytes(payload)
    assert figure.prepare_inputs(root) == root

    # existing files are verified, never overwritten
    (root / "zebra_bearings" / "x.dat").write_bytes(b"tampered")
    with pytest.raises(ValueError, match="Checksum mismatch"):
        figure.prepare_inputs(root)

    # missing files require an explicit download
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(FileNotFoundError):
        figure.prepare_inputs(empty, download=False)


def test_build_context_reads_only_pinned_tracks(tmp_path, monkeypatch):
    # unwrap.trajectory needs the "notebook" extra (joblib, numba).
    pytest.importorskip("joblib")
    pytest.importorskip("numba")
    from unwrap import datasets

    # Pieces of at least data.MIN_SEGMENT_FRAMES frames, so the glitch mask
    # keeps them (a stationary track has no jumps).
    frames = np.r_[np.arange(0, 40), np.arange(45, 85)]
    pos = pd.DataFrame({"track_number": figure.FOCAL_TRACK, "frame": frames,
                        "kp0_x": 1.0, "kp0_y": 2.0})
    bearings = pd.DataFrame({"track_number": figure.FOCAL_TRACK,
                             "observation": figure.OBS, "frame": frames,
                             "compass_bearing": 90.0,
                             "row_index": np.arange(frames.size)})
    pins = {}
    for name, table in (("postures", pos), ("raw", bearings)):
        directory = tmp_path / "zebra_bearings" / name
        directory.mkdir(parents=True)
        path = directory / f"{figure.FOCAL_TRACK}.parquet"
        table.to_parquet(path)
        pins[path.relative_to(tmp_path).as_posix()] = figure.sha256(path)
        # Any attempt to read an unpinned track will fail on this file.
        (directory / f"{figure.OBS}-99.parquet").write_bytes(b"unpinned")
    (tmp_path / "zebra_bearings" / "scare_frames.csv").write_text(
        f"observation,scare_frame\n{figure.OBS},50\n")

    monkeypatch.setattr(figure, "INPUT_HASHES", pins)
    monkeypatch.setitem(figure.G_INSET_FRAMES, "pre", 10)
    monkeypatch.setitem(figure.G_INSET_FRAMES, "post", 60)
    monkeypatch.setattr(figure, "ANCHOR_WINDOW_FRAMES", 5)
    monkeypatch.setattr(figure, "load_group_context",
                        lambda root, group_fit_dir, cache_dir, before_after_fit: {})
    monkeypatch.setattr(figure, "load_frame_insets", lambda root: {})
    monkeypatch.setattr(figure, "load_step_panel", lambda root: {})
    monkeypatch.setattr(datasets, "load_zebra_group_escape_mosaic",
                        lambda **kwargs: (np.zeros((2, 2, 4)), (0, 1, 0, 1)))

    ctx = figure.build_context(figure.prepare_inputs(tmp_path))
    pd.testing.assert_frame_equal(ctx["df_pos"], pos.assign(segment=0))
    pd.testing.assert_frame_equal(
        ctx["df_bearings"], bearings.assign(pre_scare=bearings["frame"] < 50))
    assert ctx["anchors"]["pre"]["frame"] == 10
    assert ctx["anchors"]["post"]["arrow_bearing_deg"] == pytest.approx(90.0)


def test_committed_assets_match_manifest():
    manifest = figure.check_assets()
    assert "zebra_photo.jpg" in manifest["images"]
    assert figure.sha256(figure.ASSETS / "reference.pdf") == \
        manifest["source_sha256"]


def test_compact_ppc_png_preserves_panels_and_short_gaps(tmp_path):
    from PIL import Image

    png = tmp_path / "zebra_ppc.png"
    pixels = np.full((100, 8, 3), 255, dtype=np.uint8)
    pixels[2, 0] = 0
    pixels[28, 2, 0] = 254  # even a faint mark ends a gap
    pixels[90, 7] = (87, 30, 95)
    Image.fromarray(pixels).save(png)
    figure.compact_ppc_png(png)

    # Keep both exterior margins, the 25-row gap, and 8 pt of the 61-row gap.
    stop = 29 + round(8 * figure.PNG_DPI / 72)
    expected = np.concatenate((pixels[:stop], pixels[90:]))
    with Image.open(png) as result:
        np.testing.assert_array_equal(np.asarray(result), expected)
    before = png.read_bytes()
    figure.compact_ppc_png(png)
    assert png.read_bytes() == before


# ---------------------------------------------------------------------------
# Standalone panels (drawn in the notebook)
# ---------------------------------------------------------------------------

def test_page_window_maps_to_the_figure_and_restores_the_page():
    saved = figure.PAGE_W, figure.PAGE_H, figure.PAGE_X0, figure.PAGE_Y0
    with figure.page_window(100.0, 50.0, 300.0, 150.0):
        # the window's top-left quarter, y down on the page
        assert figure.page_to_figure_rect((100.0, 50.0, 200.0, 100.0)) == [0.0, 0.5, 0.5, 0.5]
        assert figure.page_to_figure_point((300.0, 150.0)) == (1.0, 0.0)
    assert (figure.PAGE_W, figure.PAGE_H, figure.PAGE_X0, figure.PAGE_Y0) == saved


def _toy_pose(x, y):
    """Ten keypoints of a zebra facing +y at (x, y): centre, snout, head,
    neck, shoulders, hips, tail base, tail tip."""
    return np.array([[x, y], [x, y + 1.2], [x, y + 1.0], [x, y + 0.6],
                     [x - 0.2, y + 0.3], [x + 0.2, y + 0.3],
                     [x - 0.2, y - 0.5], [x + 0.2, y - 0.5],
                     [x, y - 0.7], [x, y - 1.2]], float)


def test_plot_callouts_draws_both_frames_with_their_photographs(tmp_path):
    import io
    import matplotlib.pyplot as plt
    from PIL import Image

    buf = io.BytesIO()
    Image.fromarray(np.full((40, 40, 3), 120, np.uint8)).save(buf, "JPEG")
    inset = {"frame": 1, "extent": [-5.0, 5.0, -5.0, 5.0], "jpeg": buf.getvalue(),
             "keypoints": {figure.FOCAL_TRACK: _toy_pose(0.0, 0.0),
                           "other": _toy_pose(1.5, 0.0)},
             "ghosts": [{figure.FOCAL_TRACK: _toy_pose(0.0, -0.5)}],
             "future": [{figure.FOCAL_TRACK: _toy_pose(0.0, 0.5)}]}
    insets = {"pre": dict(inset, key="pre"), "post": dict(inset, key="post")}
    fig = figure.plot_callouts(insets)
    frames = [ax for ax in fig.axes if (ax.get_gid() or "").startswith("frame-")]
    assert [ax.get_gid() for ax in frames] == ["frame-pre", "frame-post"]
    for ax in frames:
        assert len(ax.images) == 1 and ax.images[0].get_clip_path() is not None
        # current poses, earlier and later ones, all as polygons
        assert len(ax.patches) == 4
    plt.close(fig)
