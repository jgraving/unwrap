"""Offline checks of paper_figures/graphical_abstract: figure.py (the workflow figure) and
model.py (its simulated experiment and fits)."""
import hashlib
import re
import struct
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")
from matplotlib.font_manager import FontProperties, findfont  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "paper_figures"))
from graphical_abstract import figure as ga  # noqa: E402

model = ga.model


def available_font():
    for family in ("Arial", "Liberation Sans"):
        try:
            findfont(FontProperties(family=family), fallback_to_default=False)
            return family
        except ValueError:
            continue
    return "DejaVu Sans"


@pytest.fixture(scope="module")
def rendered(tmp_path_factory):
    pytest.importorskip("pymupdf")
    folder = tmp_path_factory.mktemp("figure")
    return folder, ga.render(folder, family=available_font())


def test_simulated_headings():
    y = model.simulate()
    assert y.shape == (12, 18)
    assert ((-np.pi <= y) & (y <= np.pi)).all()


def test_fit_converges_on_the_circle_but_not_on_the_line():
    result = model.fit()
    # Each chain stays on the turn where it started.
    turns = np.round(result.mu[..., 0].mean(axis=1) / (2 * np.pi))
    np.testing.assert_array_equal(turns, model.START_TURNS)
    diagnostics = model.diagnostics()
    assert diagnostics["direction_rhat_linear"] > 2
    assert diagnostics["direction_rhat_circular"] < model.RHAT_PASS
    assert diagnostics["max_rhat"] < model.RHAT_PASS
    assert diagnostics["min_ess"] > model.ESS_PASS


def test_leaving_an_individual_out_removes_its_information():
    fitted = model.fit().flat("eta_individual")[:, 0].std()
    left_out = model.fit(leave_out=0).flat("eta_individual")[:, 0].std()
    assert left_out > 1.2 * fitted


def test_model_comparison_ranks_the_simulated_truth_first():
    table = model.model_comparison()
    differences = [table[name]["elpd_difference"] for name in ("both", "direction", "none")]
    assert differences[0] == 0
    assert differences[0] > differences[1] > differences[2]


def test_predicted_region_holds_the_requested_mass():
    vectors = model.replicated_mean_vectors()[1][1]
    grid, z, level = ga.predicted_region(vectors)
    column = np.abs(grid[:, None] - vectors.imag).argmin(0)
    row = np.abs(grid[:, None] - vectors.real).argmin(0)
    assert np.mean(z[row, column] >= level) == pytest.approx(0.9, abs=0.04)


def test_density_integrates_to_one():
    np.testing.assert_allclose(
        np.trapezoid(ga.density([0.0, 2.0], [0.5, 9.0]), ga.THETA), 1, atol=1e-6)


def test_exports_and_record_agree(rendered):
    folder, record = rendered
    for ext in ("svg", "pdf", "png", "html"):
        assert record["exports"][f"{ext}_sha256"] == ga.sha256(folder / f"{ga.FIGURE_NAME}.{ext}")
    png = (folder / f"{ga.FIGURE_NAME}.png").read_bytes()
    assert struct.unpack(">II", png[16:24]) == (3 * 599, 3 * 392)
    assert ga.CAPTION in (folder / f"{ga.FIGURE_NAME}.html").read_text(encoding="utf-8")


def test_pdf_is_vector_with_editable_text(rendered):
    import pymupdf
    folder, _ = rendered
    with pymupdf.open(folder / f"{ga.FIGURE_NAME}.pdf") as doc:
        page = doc[0]
        assert (page.rect.width, page.rect.height) == (599, 392)
        assert page.get_images(full=True) == []
        text = re.sub(r"\s+", " ", page.get_text())
        size = {s["size"] for b in page.get_text("dict")["blocks"] if b["type"] == 0
                for line in b["lines"] for s in line["spans"] if s["text"].strip()}
    for label in ("Experimental design", "model.py", "Predictive density", "Convergence",
                  "Predictive check", "Data summary", "Posterior predictive",
                  "Model comparison", "Predictive probability", "Population", "Individual"):
        assert label in text
    # Only subscripts may be smaller than the code (6.7 pt).
    assert min(size) >= 5.5


def test_committed_exports_match_their_record():
    import json
    folder = ga.ROOT / "assets" / "paper_figures" / "graphical_abstract"
    record = json.loads((folder / f"{ga.FIGURE_NAME}.json").read_text(encoding="utf-8"))
    assert record["caption"] == ga.CAPTION
    assert record["fonts"]["text"].lower().startswith("arial")
    for name, digest in record["exports"].items():
        ext = name.removesuffix("_sha256")
        data = (folder / f"{ga.FIGURE_NAME}.{ext}").read_bytes()
        if ext in ("svg", "html"):  # Git may check text files out with CRLF on Windows.
            data = data.replace(b"\r\n", b"\n")
        assert digest == hashlib.sha256(data).hexdigest()
