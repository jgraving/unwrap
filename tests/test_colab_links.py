"""The "Open in Colab" button of every Python notebook page opens a real file.

The script in ``docs/jupyter_templates/notebook.html.j2`` makes the address
from the name of the page, so a notebook that is moved or renamed without its
folder would get a button that says "notebook not found".
"""
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOKS = ROOT / "notebooks"
TEMPLATE = ROOT / "docs" / "jupyter_templates" / "notebook.html.j2"


def test_button_opens_the_notebook_in_its_own_folder():
    script = " ".join(TEMPLATE.read_text(encoding="utf-8").split())
    assert ('colab.href = "https://colab.research.google.com/github/jgraving/unwrap/'
            'blob/main/notebooks/" + py[1] + "/" + py[1] + ".ipynb";') in script


@pytest.mark.parametrize(
    "notebook", sorted(NOTEBOOKS.rglob("*.ipynb")), ids=lambda path: path.stem)
def test_notebook_is_where_its_button_points(notebook):
    expected = NOTEBOOKS / notebook.stem / notebook.name
    assert notebook == expected, (
        f"the Colab button opens {expected.relative_to(ROOT)}, "
        f"but the notebook is {notebook.relative_to(ROOT)}")
