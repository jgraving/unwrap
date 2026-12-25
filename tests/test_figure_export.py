"""The export helpers the figure scripts share."""
from types import SimpleNamespace

import pytest

pytest.importorskip("matplotlib")

from matplotlib.figure import Figure  # noqa: E402

from unwrap import figure_export  # noqa: E402


def _figure(**text):
    fig = Figure(figsize=(1, 1))
    fig.text(.5, .5, "text", **text)
    return fig


def test_saved_pdfs_depend_only_on_the_content(tmp_path):
    for name in ("a.pdf", "b.pdf"):
        figure_export.save_pdf(_figure(), tmp_path / name)
    data = (tmp_path / "a.pdf").read_bytes()
    assert data == (tmp_path / "b.pdf").read_bytes()
    assert b"CreationDate" not in data and b"/Creator" in data
    figure_export.save_pdf(_figure(), tmp_path / "c.pdf", {"Creator": None})
    assert b"/Creator" not in (tmp_path / "c.pdf").read_bytes()


def test_redirect_save_requires_one_save(tmp_path):
    original = object()
    module = SimpleNamespace(_save=original)
    with figure_export.redirect_save(module, tmp_path / "a.pdf"):
        module._save(_figure(), True, "ignored.pdf")
    assert (tmp_path / "a.pdf").is_file() and module._save is original
    with pytest.raises(RuntimeError, match="expected one save, got 0"):
        with figure_export.redirect_save(module, tmp_path / "b.pdf"):
            module._save(_figure(), False, "ignored.pdf")
    assert module._save is original


def test_other_fonts_are_refused(tmp_path):
    import shutil

    if shutil.which("pdffonts") is None:
        pytest.importorskip("pymupdf")
    path = tmp_path / "a.pdf"
    figure_export.save_pdf(_figure(family="DejaVu Sans"), path)
    names = figure_export.pdf_fonts(path)
    assert len(names) == 1 and names[0].startswith("DejaVuSans")
    with pytest.raises(ValueError, match="non-Arial fonts"):
        figure_export.check_pdf_fonts(path)
    with pytest.raises(ValueError, match="non-Arial fonts"):  # another family
        figure_export.check_pdf_fonts(path, also=("DejaVuSansMono",))
    assert figure_export.check_pdf_fonts(path, also=("DejaVuSans",)) == names


@pytest.mark.parametrize("lo, hi, expected", [
    (-3, 23, [0, 10, 20]),
    (-4110, -3690, [-4100, -3900, -3700]),
    (1, 9, [1, 9]),
])
def test_round_ticks(lo, hi, expected):
    assert figure_export.round_ticks(lo, hi) == expected
