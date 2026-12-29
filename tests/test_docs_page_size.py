"""The hooks that move figures and styles out of the notebook pages."""

import base64
import importlib.util
import struct
import types
from pathlib import Path

import pytest

pytest.importorskip("mkdocs")

HOOKS = Path(__file__).resolve().parents[1] / "website/hooks"
SVG = b'<svg xmlns="http://www.w3.org/2000/svg" width="72pt" height="36pt" viewBox="0 0 72 36"></svg>'
PNG = b"\x89PNG\r\n\x1a\n" + struct.pack(">I4sII", 13, b"IHDR", 40, 30)
JPEG = b"\xff\xd8" + struct.pack(">BBH", 0xFF, 0xE0, 4) + b"\0\0" + struct.pack(">BBHBHH", 0xFF, 0xC0, 11, 8, 30, 40)


def load(name):
    spec = importlib.util.spec_from_file_location(name, HOOKS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def notebook_page():
    return types.SimpleNamespace(file=types.SimpleNamespace(src_uri="notebooks/a.ipynb"), url="notebooks/a/")


@pytest.mark.parametrize("mime, data, size", [
    ("image/svg+xml", SVG, "width: 96px; aspect-ratio: auto 96.00 / 48.00"),
    ("image/png", PNG, "aspect-ratio: auto 40 / 30"),
    ("image/jpeg", JPEG, "aspect-ratio: auto 40 / 30"),
])
@pytest.mark.parametrize("output", ["", " jp-OutputArea-executeResult"])
def test_figures_are_files_with_a_size(tmp_path, mime, data, size, output):
    kind = "SVG" if "svg" in mime else "Image"
    page = (f'<div class="jp-Rendered{kind} jp-OutputArea-output{output}" tabindex="0">\n'
            f'<img alt="x" src="data:{mime};base64,{base64.b64encode(data).decode()}"/>')
    html = load("notebook_figures").on_page_content(page, page=notebook_page(), config={"site_dir": tmp_path})
    assert "data:" not in html
    assert 'loading="lazy"' in html and size in html
    (figure,) = (tmp_path / "assets/notebook-figures").iterdir()
    assert figure.read_bytes() == data
    assert f'src="../../assets/notebook-figures/{figure.name}"' in html


def test_notebooks_share_the_template_styles_only(tmp_path):
    hook = load("notebook_css")
    html = ('<style type="text/css">a { b: c }</style><div class="unwrap-nb-toolbar"></div>'
            '<style type="text/css">#T_1 { d: e }</style>')
    html = hook.on_page_content(html, page=notebook_page(), config={"site_dir": tmp_path})
    assert "a { b: c }" not in html and "#T_1" in html
    (sheet,) = (tmp_path / "assets/stylesheets").iterdir()
    assert sheet.read_text(encoding="utf-8") == "a { b: c }"
    head = hook.on_post_page("<head></head>", page=notebook_page(), config={})
    assert f'rel="stylesheet" data-uw-notebook-styles href="../../assets/stylesheets/{sheet.name}"' in head
