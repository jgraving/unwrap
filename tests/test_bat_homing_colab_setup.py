"""The bat notebook's Colab setup cell fetches everything the notebook imports.

Colab receives only the ``.ipynb``: the setup cell installs unwrap and fetches
the files named in ``install_colab(scripts=[...])``. This stages exactly those
files in an empty ``notebooks/`` folder and, in a fresh interpreter that cannot
see the repository's ``notebooks/`` or PyMuPDF, imports the composite renderer
and the fit cache and reads the committed assets. Nothing is fitted or drawn.
"""
import ast
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import textwrap

import pytest

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOK = ROOT / "notebooks" / "bat_homing" / "bat_homing.ipynb"


def _code_cells():
    cells = json.loads(NOTEBOOK.read_text(encoding="utf-8"))["cells"]
    return ["".join(c["source"]) for c in cells if c["cell_type"] == "code"]


def _colab_files():
    for source in _code_cells():
        for node in ast.walk(ast.parse(source)):
            if (isinstance(node, ast.Call)
                    and getattr(node.func, "id", None) == "install_colab"):
                for keyword in node.keywords:
                    if keyword.arg == "scripts":
                        return ast.literal_eval(keyword.value)
    raise AssertionError("no install_colab(scripts=...) call in the notebook")


def test_notebook_imports_the_fit_cache_from_the_package():
    # ``import fit_cache`` needs the repository's notebooks/ shim, which
    # Colab does not have.
    for source in _code_cells():
        assert "\nimport fit_cache" not in "\n" + source


def test_listed_files_are_enough_to_import_the_renderer(tmp_path):
    for module in ("geopandas", "shapely", "PIL", "scipy", "matplotlib"):
        pytest.importorskip(module)
    files = _colab_files()
    staged = tmp_path / "notebooks"
    for name in files:
        target = staged / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT / "notebooks" / name, target)

    script = textwrap.dedent(f"""
        import importlib.abc, sys

        class Block(importlib.abc.MetaPathFinder):
            # Colab has no PyMuPDF; the notebook must not need it.
            def find_spec(self, name, path=None, target=None):
                if name.split(".")[0] in {{"pymupdf", "fitz"}}:
                    raise ImportError(f"{{name}} is blocked for this test")

        sys.meta_path.insert(0, Block())
        sys.path.insert(0, {str(staged)!r})

        from bat_homing import figures
        from bat_homing.figure_core import ASSET_DIR, load_artwork
        from unwrap import fit_cache

        assert ASSET_DIR.parent.parent == __import__("pathlib").Path({str(staged)!r})
        for name in ("artwork.json", "basemap_osm.geojson.gz",
                     "goldshtein_tagged_bat_photo.jpg", "vanimo.txt"):
            assert (ASSET_DIR / name).is_file(), name
        load_artwork()
        assert figures.OSM_BASEMAP_PATH.is_file()
        assert callable(fit_cache.load_or_fit)
        try:
            import fit_cache as shim  # noqa: F401
        except ImportError:
            pass
        else:
            raise AssertionError("the repository's fit_cache shim is visible")
    """)
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    env["MPLBACKEND"] = "Agg"
    result = subprocess.run([sys.executable, "-c", script], cwd=tmp_path,
                            capture_output=True, text=True,
                            env=env)
    assert result.returncode == 0, result.stderr[-3000:]
