"""The interactive example studies (docs/javascripts/lab/studies.js) show the
numbers that the study pages state. Their data, docs/assets/explorers/, come from
website/diagrams/export_explorers.py.
"""

import importlib.util
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path
from types import ModuleType, SimpleNamespace

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
LAB = ROOT / "docs" / "javascripts" / "lab"
STUDIES = {"beetles": "beetle_light_pollution", "bats": "bat_homing",
           "locusts": "locust_marching", "bears": "bear_activity"}


def explorer(name):
    return json.loads((ROOT / "docs" / "assets" / "explorers" / f"{name}.json").read_text("utf-8"))


def page(name):
    """The text and the printed output of a study notebook."""
    stem = STUDIES[name]
    cells = json.loads((ROOT / "notebooks" / stem / f"{stem}.ipynb").read_text("utf-8"))["cells"]
    parts = ["".join(c["source"]) for c in cells]
    for cell in cells:
        for out in cell.get("outputs", []):
            parts.append("".join(out.get("data", {}).get("text/plain", "")) or "".join(out.get("text", "")))
    return "\n".join(parts)


def test_beetles_match_the_page():
    data, text = explorer("beetles"), page("beetles")
    on, off = data["population"]["on"], data["population"]["off"]
    low, high = [v % 360 for v in on["direction"][1:]]
    assert f"{on['direction'][0] % 360:.0f}° [{low:.0f}°, {high:.0f}°]" in text
    for values in (on["between"], on["within"], off["within"]):
        assert "{:.2f} [{:.2f}, {:.2f}]".format(*values) in text
    assert [b["name"] for b in data["individuals"]] == [str(i) for i in range(1, 11)]
    counts = [sum(len(b[light]["headings"]) for b in data["individuals"]) for light in ("off", "on")]
    assert counts == [100, 96]


def test_bats_match_the_page():
    data, text = explorer("bats"), page("bats")
    assert f"{len(data['individuals'])} bats" in text
    control = data["treatments"][0]
    assert "{:.1f} [{:.1f}, {:.1f}] in the control".format(*control["concentration"]) in text
    weights = [t["weight"][0] for t in data["treatments"]]
    assert f"{min(weights):.2f} to {max(weights):.2f} in all four treatments" in text
    assert sum(b["steps"] for b in data["individuals"]) == 13573
    for bat in data["individuals"]:
        n = len(bat["directed"])
        assert len(bat["track"]) == 2 * n == 2 * len(bat["heading"]) == 2 * len(bat["evidence"])
        assert sum(p for _, p in bat["onset"]) + bat["never"] == pytest.approx(1, abs=0.03)
        # The onset follows the lowest point of the cumulative directedness.
        best = max(bat["onset"], key=lambda o: o[1])[0]
        assert bat["evidence"][best - 1] - min(0, *bat["evidence"]) < 8


@pytest.mark.parametrize("season, pattern", [
    ("Spring", r"Spring morning +\S+ \S+ \S+ +(\S+) .*\n +evening +\S+ \S+ \S+ +(\S+) "),
    ("Autumn", r"Autumn morning +\S+ \S+ \S+ +(\S+) .*\n +evening +\S+ \S+ \S+ +(\S+) ")])
def test_bears_match_the_page(season, pattern):
    data, text = explorer("bears"), page("bears")
    hours, mean = np.array(data["hours"]), np.array(data["models"]["two"][season]["mean"])
    morning, evening = (float(v) for v in re.search(pattern, text).groups())
    # The page takes the highest value of each draw, so it is a little higher.
    assert 0 <= evening - mean[hours >= 13].max() < 0.05
    if season == "Spring":
        assert 0 <= morning - mean[(hours >= 3) & (hours < 13)].max() < 0.05
    else:
        jump = data["models"]["hour"]["Autumn"]["mean"]
        assert f"{jump[-1]:.1f} detections per 1,000 camera-hours just before midnight" in text
        assert f"and {jump[0]:.1f} just after it" in text
    for model in ("one", "two"):  # a daily rhythm has no step at midnight
        curve = data["models"][model][season]["mean"]
        assert curve[0] == curve[-1]
    assert sum(data["observed"]["Spring"]["count"]) == 773
    assert sum(data["observed"]["Autumn"]["count"]) == 244


# The three scripts, run without a page.
SETUP = """
const fs = require("fs"), vm = require("vm");
const noop = () => {}, node = { setAttribute: noop, appendChild: noop };
globalThis.window = { matchMedia: () => ({ matches: false, addEventListener: noop }) };
globalThis.document = { currentScript: null, readyState: "loading", addEventListener: noop,
  querySelectorAll: () => [], createElementNS: () => node, createElement: () => node,
  documentElement: { removeAttribute: noop, dataset: {} } };
for (const f of process.argv.slice(2, 5)) vm.runInThisContext(fs.readFileSync(f, "utf8"), { filename: f });
"""


def node(name, code, *args):
    """What ``code`` prints, as JSON, with the data of a figure in ``data``."""
    run = subprocess.run(
        ["node", "-", *[str(LAB / f) for f in ("circle-lab.js", "lessons.js", "studies.js")],
         str(ROOT / "docs" / "assets" / "explorers" / f"{name}.json"), *map(str, args)],
        input=SETUP + 'const data = JSON.parse(fs.readFileSync(process.argv[5], "utf8"));' + code,
        capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    return json.loads(run.stdout)


@pytest.mark.skipif(shutil.which("node") is None, reason="needs Node.js")
def test_draws_of_the_cumulative_directedness():
    """The 50 draws of each bat agree with the mean over 2,000 draws."""
    traces = node("bats", "console.log(JSON.stringify(data.individuals.map(window.uwLab.math.cumulative)));")
    for bat, lines in zip(explorer("bats")["individuals"], traces, strict=True):
        lines = np.array(lines)
        assert lines.shape == (50, len(bat["evidence"]))
        error = lines.std(axis=0) / np.sqrt(50)
        assert np.all(np.abs(lines.mean(axis=0) - bat["evidence"]) < 4.5 * error + 1), bat["name"]


@pytest.mark.skipif(shutil.which("node") is None, reason="needs Node.js")
def test_locust_figure_matches_the_page():
    """The figure uses 1,000 of the 4,000 draws, so the last decimal can differ."""
    table = re.findall(r"^(\d\.\d) +(\d\.\d+) \[(\d\.\d+), (\d\.\d+)\] +(\d\.\d+) \[(\d\.\d+), (\d\.\d+)\]$",
                       page("locusts"), re.M)[-6:]
    data = explorer("locusts")
    density = 2 ** (3 * (1 + data["centres"][0]))  # the mean over the steps, as in the table
    got = node("locusts", """
const model = window.uwLab.math.locustModel(data);
const out = [0, 0.2, 0.4, 0.6, 0.8, 1].map((o) => { const k = model.concentrations(o, +process.argv[6]);
  return [...model.length(k.within), ...model.length(k.between)]; });
const d = model.density(model.concentrations(1, 64).between);
console.log(JSON.stringify({ out, top: Math.max(...d.slice(0, 72)) }));
""", density)
    assert len(table) == 6
    np.testing.assert_allclose(got["out"], np.array(table, float)[:, 1:], atol=0.02)
    assert got["top"] == pytest.approx(1.03, abs=0.03)
    assert len(data["individuals"]) == 454


def test_figure_follows_its_section(monkeypatch):
    """The hook adds the figure to the page and to its table of contents."""

    class Link(SimpleNamespace):
        """An entry of the table of contents, as in mkdocs.structure.toc."""

        def __init__(self, title, id, level):
            super().__init__(title=title, id=id, level=level, children=[])

    path = ROOT / "website" / "hooks" / "notebook_opening.py"
    spec = importlib.util.spec_from_file_location("notebook_opening", path)
    hook = importlib.util.module_from_spec(spec)
    try:
        import mkdocs.plugins  # noqa: F401
    except ImportError:  # the hook needs only this decorator from MkDocs
        plugins = ModuleType("mkdocs.plugins")
        plugins.event_priority = lambda priority: lambda function: function
        monkeypatch.setitem(sys.modules, "mkdocs", ModuleType("mkdocs"))
        monkeypatch.setitem(sys.modules, "mkdocs.plugins", plugins)
    spec.loader.exec_module(hook)
    top = Link("Title", "title", 1)
    top.children = [Link("A", "a", 2), Link("B", "b", 2)]
    target = SimpleNamespace(toc=SimpleNamespace(items=[top]), file=SimpleNamespace(src_uri="notebooks/x.ipynb"))
    html = ('<div class="jp-Cell "><h2 id="a">A</h2></div><div class="jp-Cell "><p>text</p></div>'
            '<div class="jp-Cell "><h2 id="b">B</h2></div>')
    out = hook._add_explorer(html, {"explorer": {"figure": "bats", "after": "a"}}, target)
    assert out.index("text") < out.index('data-lab="study-bats"') < out.index('id="b"')
    assert out.startswith('<div class="jp-Cell "><h2 id="a">') and "</section><div" in out
    assert [item.id for item in top.children] == ["a", hook.EXPLORER_ID, "b"]
