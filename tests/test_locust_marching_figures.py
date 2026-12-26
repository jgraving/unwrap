"""Scientific and export checks for the saved-fit publication figure."""
import json
from pathlib import Path
import sys
from unittest.mock import patch
import xml.etree.ElementTree as ET

import numpy as np
import pytest

from unwrap import pinned
from scipy.stats import vonmises
import xarray as xr

sys.path.insert(0, str(Path(__file__).parents[1] / "notebooks"))
from locust_marching import figures as figure
from locust_marching import fit

MODELS = ("Density × Order", "Density + Order", "Order", "Density", "Intercept-only")
CENTRES = {"t_density": .15, "t_order": .2, "t_density:t_order": .08}


def test_input_integrity_never_replaces_existing_file(tmp_path, monkeypatch):
    path = tmp_path / "example.nc"; path.write_bytes(b"modified")
    monkeypatch.setattr(figure, "INPUT_HASHES", {"example.nc": "expected"})
    with patch.object(pinned.urllib.request, "urlopen") as download:
        with pytest.raises(ValueError, match="Checksum mismatch"):
            figure.prepare_inputs(tmp_path, download=True)
        download.assert_not_called()
    assert path.read_bytes() == b"modified"


def test_assets_selection_and_vector_export(direction_agreement, comparison, tmp_path):
    pytest.importorskip("cairosvg")
    manifest = json.loads((figure.ASSETS / "images.json").read_text())
    assert len(manifest["images"]) == 7
    for name, item in manifest["images"].items(): assert figure.sha256(figure.ASSETS / name) == item["sha256"]
    stats = figure.level_statistics(direction_agreement, CENTRES)
    svg = figure.draw_figure(stats, comparison, family="DejaVu Sans")
    assert svg == figure.draw_figure(stats, comparison, family="DejaVu Sans")
    root = ET.fromstring(svg)
    # Seven source photos/renderings plus the original scale-label backing
    # and its alpha mask; statistical panels contain no raster images.
    assert len(root.findall(".//{http://www.w3.org/2000/svg}image")) == 9
    original = manifest["original_panels"]
    assert figure.sha256(figure.ASSETS / original["file"]) == original["sha256"]
    assert original["retained_panel_pixel_changes"] == 0
    assert original["scale_bar_label"] == "10 cm"
    ids = [node.get("id") for node in root.iter() if node.get("id")]
    assert len(ids) == len(set(ids))
    assert not root.findall(".//{http://www.w3.org/2000/svg}text")
    assert root.find("{http://www.w3.org/2000/svg}desc").text == figure.CAPTION
    stem = figure.write_outputs(tmp_path, stats, comparison, {}, family="DejaVu Sans")
    assert stem.with_suffix(".pdf").read_bytes().startswith(b"%PDF-")
    assert stem.with_suffix(".png").read_bytes().startswith(b"\x89PNG")


def test_artwork_is_moved_and_scaled_as_whole_pieces():
    """Placing panels a-e must not distort an image or detach the scale bar.

    Every image keeps its own attributes and every transform it had inside
    the original drawing; the only addition is one uniform scale and shift
    per piece, shared by the real swarm photograph and its scale bar.
    """
    tag = "{" + figure.SVG + "}"
    original = ET.parse(figure.ASSETS / "original_panels.svg").getroot()
    placed = ET.parse(figure.ASSETS / "original_panels.svg").getroot()
    figure.arrange_original_panels(placed)

    def chain(root, node):
        parents = {child: parent for parent in root.iter() for child in parent}
        nodes = []
        while node in parents:
            nodes.append(node)
            node = parents[node]
        return nodes

    def transforms(nodes):
        return [node.get("transform") for node in nodes if node.get("transform")]

    def piece(root, node):
        return next(n for n in chain(root, node) if n.get("id", "").startswith("artwork-"))

    before = {node.get("id"): node for node in original.iter(tag + "image")}
    after = {node.get("id"): node for node in placed.iter(tag + "image")}
    assert len(before) == 9 and before.keys() == after.keys()
    for name, node in after.items():
        assert node.attrib == before[name].attrib
        inner = transforms(chain(placed, node))
        if any(n.tag == tag + "mask" for n in chain(placed, node)):
            continue
        assert inner[:-1] == transforms(chain(original, before[name]))
        a, b, c, d, _, _ = (float(v) for v in inner[-1][7:-1].split(","))
        assert a == d and b == c == 0

    bars = [node for node in placed.iter(tag + "path") if node.get("d") == "M0 0H24.46902"]
    assert len(bars) == 1
    photo = max((node for node in after.values() if "artwork-d-real" in [n.get("id") for n in chain(placed, node)]),
                key=lambda node: float(node.get("width")))
    assert piece(placed, bars[0]) is piece(placed, photo)
    assert len(figure.artwork_placements()) == 17


def test_pdf_export_preserves_native_photo_streams(direction_agreement, comparison, tmp_path):
    """PDF rendering must retain each checked-in high-resolution JPEG stream."""
    fitz = pytest.importorskip("fitz")
    stem = figure.write_outputs(tmp_path, figure.level_statistics(direction_agreement, CENTRES), comparison, {},
                                family="DejaVu Sans")
    with fitz.open(stem.with_suffix(".pdf")) as exported:
        actual = {(row[2], row[3]): exported.xref_stream_raw(row[0])
                  for row in exported[0].get_images(full=True) if row[2] > 24}
        expected = {(item["width"], item["height"]): (figure.ASSETS / name).read_bytes()
                    for name, item in
                    json.loads((figure.ASSETS / "images.json").read_text())["images"].items()}
        assert len(actual) == 7
        assert actual == expected
        for row in exported[0].get_images(full=True):
            if row[2] > 24:
                assert exported.xref_get_key(row[0], "Interpolate") == ("bool", "true")
                assert row[5] == "ICCBased"


@pytest.fixture
def direction_agreement():
    """Posterior draws of the direction-agreement density x order model."""
    rng = np.random.default_rng(7)
    terms = list(figure.TERMS[1:])
    return xr.Dataset(
        {**{name: (("chain", "draw"), rng.normal(.5, .3, size=(2, 30)))
            for name in ("mu", "kmu_intercept", "kappa_intercept")},
         # stored in another order than the figure's, which must not matter
         **{f"{p}_slope": (("chain", "draw", "term"), rng.normal(.5, .3, size=(2, 30, 3)))
            for p in ("kmu", "kappa")}}, coords={"term": terms[::-1]})


@pytest.fixture
def comparison():
    """A comparison table with the structure of ``direction_agreement.json``."""
    rng = np.random.default_rng(8)
    base = rng.normal(-60, 5, 444)
    scores = {name: (base - .1 * i + rng.normal(0, .3, 444)).tolist() for i, name in enumerate(MODELS)}
    return {"centres": CENTRES, "scores": scores, "models": [
        {"name": name, "has_order": "Order" in name, "delta": -20.0 * i, "se": 5.0,
         "sigma": {"mean": 1.5 + .1 * i, "low": 1.4 + .1 * i, "high": 1.6 + .1 * i}}
        for i, name in enumerate(MODELS)]}


def test_level_density_matches_scipy(direction_agreement):
    """Panels h and i: each level uses its own concentration, with the
    predictors centred as in the model."""
    order, density = .8, 16.
    o, d = 2 * order - 1, np.log2(density) / 3 - 1
    for prefix, inverse in (("kmu", lambda x: np.logaddexp(0, x)), ("kappa", np.exp)):
        eta = direction_agreement[f"{prefix}_intercept"].values.ravel() + sum(
            direction_agreement[f"{prefix}_slope"].sel(term=t).values.ravel() * (x - CENTRES[t])
            for t, x in zip(figure.TERMS[1:], (d, o, d * o)))
        pdf = vonmises.pdf(0, inverse(eta), loc=direction_agreement["mu"].values.ravel())
        result = figure.level_density(direction_agreement, prefix, CENTRES, order, density)
        np.testing.assert_allclose(result["mean"], pdf.mean(), atol=1e-12)
        assert result["low"] <= result["mean"] <= result["high"]
    with pytest.raises(ValueError, match="outside"):
        figure.level_density(direction_agreement, "kmu", CENTRES, 0, 128)


def test_figure_ignores_the_active_style(direction_agreement, comparison):
    """The notebook's style must not change the paper figure's text sizes."""
    import matplotlib as mpl

    stats = figure.level_statistics(direction_agreement, CENTRES)
    expected = figure.draw_figure(stats, comparison, family="DejaVu Sans")
    with mpl.rc_context({"axes.labelsize": 5, "axes.titlesize": 5, "xtick.labelsize": 5,
                         "ytick.labelsize": 5, "legend.fontsize": 5}):
        assert figure.draw_figure(stats, comparison, family="DejaVu Sans") == expected


def test_ring_meets_its_curve(direction_agreement):
    stats = figure.level_statistics(direction_agreement, CENTRES)
    for prefix in ("kmu", "kappa"):
        ring = stats[prefix]["rings"]["over_order"][-1]
        np.testing.assert_allclose(ring["mean"][len(figure.RING_THETA) // 2],
                                   stats[prefix]["over_order"][-1]["mean"][-1])
        # each ring is a density on the circle
        step = figure.RING_THETA[1] - figure.RING_THETA[0]
        np.testing.assert_allclose(ring["mean"][:-1].sum() * step, 1, atol=1e-6)


def test_ranked_differences():
    scores = {"a": [1., 5., 2.], "b": [2., 1., 2.5]}
    np.testing.assert_allclose(figure.ranked_differences(scores, "a", "b"), [4., -.5, -1.])
    with pytest.raises(ValueError, match="Invalid individual scores"):
        figure.ranked_differences({"a": [np.nan], "b": [0.]}, "a", "b")


def test_model_comparison_table(direction_agreement):
    """The supplementary comparison pairs the three models by individual."""
    from locust_marching import figure_model_comparison as models

    table = json.loads(models.TABLE.read_text(encoding="utf-8"))
    scores = models.load_scores(table)
    assert {len(v) for v in scores.values()} == {454}
    rows = models.differences(scores)
    assert rows["full"] == (0, 0)
    d = scores["by_order"] - scores["full"]
    np.testing.assert_allclose(rows["by_order"], (d.sum(), np.sqrt(454 * d.var(ddof=1))))
    for model in table["models"].values():
        np.testing.assert_allclose(sum(model["scores"]), model["elpd"], atol=.01)
        allowed = fit.ACCEPTED_DIVERGENCES.get(model["fit"], 0)
        assert model["gate"]["divergences"] <= allowed and model["n_k_over_0_7"] == 0
        assert all(low <= mean <= high for mean, low, high in model["kappa_mu"])
    assert len(table["models"]["by_order"]["kappa_mu"]) == len(figure.ORDER_LEVELS)

    # the full model's curve is its between-individual concentration
    order, curves = models.agreement_curves(direction_agreement, CENTRES)
    kappa = figure.level_concentration(direction_agreement, "kmu", CENTRES, order, figure.DENSITY_LEVELS[-1])
    np.testing.assert_allclose(curves[-1]["mean"], kappa.mean(axis=0))

    other = dict(table, models={k: dict(m, animal_id=m["animal_id"][::-1])
                                for k, m in table["models"].items()})
    with pytest.raises(ValueError, match="different individuals"):
        models.load_scores(other)
