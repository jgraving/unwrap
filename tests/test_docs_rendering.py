"""Mistakes in the documentation that the website build does not report."""

import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DELIMITER = re.compile(r"^\|?\s*:?-{3,}:?\s*(\|\s*:?-{3,}:?\s*)*\|?$")


def count_cells(row):
    """Return the number of cells of a Markdown table row; ``\\|`` does not divide cells."""
    return len(re.split(r"(?<!\\)\|", row.strip().strip("|")))


def uneven_rows(text):
    """Return the table rows of a Markdown text whose number of cells is not that of the header."""
    uneven, columns, previous = [], None, ""
    in_code = False
    for line in text.splitlines():
        if line.lstrip().startswith("```"):
            in_code = not in_code
        if in_code or "|" not in line:
            columns = None
        elif columns is None and DELIMITER.match(line.strip()) and "|" in previous:
            columns = count_cells(line)
            if count_cells(previous) != columns:
                uneven.append(previous)
        elif columns is not None and count_cells(line) != columns:
            uneven.append(line)
        previous = line
    return uneven


def notebook_texts():
    """Yield the name and the Markdown of every notebook."""
    for folder in ("notebooks", "notebooks_r"):
        for path in sorted((ROOT / folder).rglob("*.ipynb")):
            if ".ipynb_checkpoints" in path.parts:
                continue
            cells = json.loads(path.read_text(encoding="utf-8"))["cells"]
            text = "\n\n".join("".join(c["source"]) for c in cells if c["cell_type"] == "markdown")
            yield str(path.relative_to(ROOT)), text


def test_table_rows_have_the_cells_of_the_header():
    """A ``|`` in a cell, as in `1|individual`, needs a backslash, or the table shows as text."""
    uneven = {name: rows for name, text in notebook_texts() if (rows := uneven_rows(text))}
    assert not uneven


def test_uneven_rows_finds_an_unescaped_pipe():
    header = "| Prior | Name |\n| --- | --- |\n"
    assert uneven_rows(header + "| Normal | `1|individual` |") == ["| Normal | `1|individual` |"]
    assert uneven_rows(header + r"| Normal | `1\|individual` |") == []


def figures_with_dark_version():
    record = json.loads((ROOT / "docs/assets/docs-figures.json").read_text(encoding="utf-8"))
    return sorted(
        file for figure in record["figures"].values() for file in figure["files"]
        if "-dark" in file and file.endswith(".svg")
    )


@pytest.mark.parametrize("file", figures_with_dark_version())
def test_dark_figures_have_the_dark_background(file):
    svg = (ROOT / file).read_text(encoding="utf-8")
    background = re.search(r'id="patch_1".*?fill: (#[0-9a-f]{6})', svg, re.DOTALL)
    assert background and background.group(1) == "#121413"
