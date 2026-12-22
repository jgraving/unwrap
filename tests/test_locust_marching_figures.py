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


@pytest.fixture
def posterior():
    rng = np.random.default_rng(13)
    return xr.Dataset({prefix + term: (("chain", "draw"), rng.normal(scale=.3, size=(2, 30)))
                       for prefix in ("", "kappa_") for term in figure.TERMS})


def test_reference_matches_bambi_pymc_graph(posterior):
    """Independent graph check, with unequal means and nonzero interaction mean.

    No fitting: transport the stored-scale draws back to Bambi's centred
    PyMC coordinates, then evaluate each component's actual link.
    """
    import bambi as bmb
    import pandas as pd
    import pymc as pm
    from unwrap.link.bambi import LINKS

    order = np.array([0., .2, .4, .4, .8, 1., 1.])
    density = np.array([1., 4., 4., 8., 32., 64., 64.])
    df = pd.DataFrame({"y": np.arange(7) / 10, "t_order": 2*order-1,
                       "t_density": np.log2(density)/3-1})
    model = bmb.Model(bmb.Formula("y ~ t_density*t_order", "kappa ~ t_density*t_order"),
                      df, family="vonmises", center_predictors=True,
                      link={"mu": "identity", "kappa": LINKS["softplus"]})
    model.build()
    stored = xr.DataTree.from_dict({"posterior": posterior})
    internal = model._re_center_intercept(stored)
    graph = pm.compute_deterministics(internal.posterior.to_dataset(), model=model.backend.model,
                                      var_names=["mu", "kappa"], progressbar=False)
    mu, kappa = figure.reference_parameters(posterior, order, density)
    np.testing.assert_allclose(mu, graph.mu.values.reshape(mu.shape), atol=1e-12)
    np.testing.assert_allclose(kappa, graph.kappa.values.reshape(kappa.shape), atol=1e-12)


def test_stable_density_and_intervals(posterior):
    orders = [0., .3, 1.]; densities = [1., 8., 64.]
    mu, kappa = figure.reference_parameters(posterior, orders, densities)
    expected = vonmises.logpdf(0, kappa, loc=mu)
    result = figure.reference_summary(posterior, orders, densities)
    np.testing.assert_allclose(result["mean"], np.exp(expected.mean(axis=0)), atol=1e-13)
    import arviz as az
    for i in range(3):
        lo, hi = az.hdi(expected[:, i], prob=.90)
        np.testing.assert_allclose([result["low"][i], result["high"][i]], np.exp([lo, hi]), atol=1e-13)
    wrapped = posterior.copy(deep=True); wrapped["Intercept"] += 2*np.pi
    for key in result:
        np.testing.assert_allclose(result[key], figure.reference_summary(wrapped, orders, densities)[key], atol=1e-13)


def test_uniform_and_dimension_order(posterior):
    uniform = posterior.copy(deep=True)
    for term in figure.TERMS:
        uniform["kappa_"+term][:] = -1000 if term == "Intercept" else 0
    result = figure.reference_summary(uniform, [0, 1], [1, 64])
    for values in result.values():
        np.testing.assert_allclose(values, 1/(2*np.pi))
    expected = figure.reference_parameters(posterior, [0, 1], [1, 64])
    actual = figure.reference_parameters(posterior.transpose("draw", "chain"), [0, 1], [1, 64])
    for x, y in zip(expected, actual): np.testing.assert_array_equal(x, y)
    with pytest.raises(ValueError, match="outside"):
        figure.reference_parameters(posterior, 0, 128)


def test_input_integrity_never_replaces_existing_file(tmp_path, monkeypatch):
    path = tmp_path / "example.nc"; path.write_bytes(b"modified")
    monkeypatch.setattr(figure, "INPUT_HASHES", {"example.nc": "expected"})
    with patch.object(pinned.urllib.request, "urlopen") as download:
        with pytest.raises(ValueError, match="Checksum mismatch"):
            figure.prepare_inputs(tmp_path, download=True)
        download.assert_not_called()
    assert path.read_bytes() == b"modified"


def test_assets_selection_and_vector_export(posterior, tmp_path):
    pytest.importorskip("cairosvg")
    manifest = json.loads((figure.ASSETS / "images.json").read_text())
    assert len(manifest["images"]) == 7
    for name, item in manifest["images"].items(): assert figure.sha256(figure.ASSETS / name) == item["sha256"]
    selection = json.loads((figure.ASSETS / "psis_loio_selection.json").read_text())
    assert len(selection["models"]) == 5
    assert selection["models"][0]["delta"] == 0
    # The Pareto k summary is reported for every specification.
    assert all((row["n_k_over_0_7"] > 0) == (row["pareto_k_max"] > .7)
               for row in selection["models"])
    stats = figure.statistics(posterior)
    svg = figure.draw_figure(stats, selection, family="DejaVu Sans")
    assert svg == figure.draw_figure(stats, selection, family="DejaVu Sans")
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
    stem = figure.write_outputs(tmp_path, stats, selection, {}, family="DejaVu Sans")
    assert stem.with_suffix(".pdf").read_bytes().startswith(b"%PDF-")
    assert stem.with_suffix(".png").read_bytes().startswith(b"\x89PNG")


def test_individual_sd_rows_follow_panel_f():
    """Panel g draws one checked-in SD summary per model, in panel f's order."""
    selection = json.loads((figure.ASSETS / "psis_loio_selection.json").read_text())
    asset = json.loads((figure.ASSETS / "individual_sd.json").read_text())
    rows = figure.individual_sd_rows(selection)
    assert [row["name"] for row in rows] == [model["name"] for model in selection["models"]]
    assert all(row["has_order"] == model["has_order"]
               for row, model in zip(rows, selection["models"]))
    assert asset["variable"] == "kappa_1|animal_id_sigma" and asset["hdi_probability"] == .90
    assert all(row["divergences"] == 0 and row["chains"]*row["draws_per_chain"] == 4000
               for row in rows)
    # Every model with order leaves less variation between individuals than
    # every model without it (the intervals do not overlap).
    assert (max(row["high"] for row in rows if row["has_order"])
            < min(row["low"] for row in rows if not row["has_order"]))
    reference = next(row for row in rows if row["name"] == asset["reference"])
    assert reference["variance_explained"] == 0
    shuffled = dict(asset, models=asset["models"][::-1])
    assert figure.individual_sd_rows(selection, shuffled) == rows
    with pytest.raises(ValueError, match="different models"):
        figure.individual_sd_rows(selection, dict(asset, models=asset["models"][:4]))
    broken = dict(asset, models=[dict(row, low=row["high"] + 1) for row in asset["models"]])
    with pytest.raises(ValueError, match="Invalid between-individual SD"):
        figure.individual_sd_rows(selection, broken)


def test_extract_individual_sd_from_cached_fits(tmp_path):
    """The extractor summarises sigma per fit and refuses a changed cache."""
    pytest.importorskip("h5netcdf")  # fit caches are grouped netCDF4 (figure extra)
    import hashlib
    from locust_marching import figure_individual_sd as extract

    cache = tmp_path / "fit_cache"; cache.mkdir()
    rng = np.random.default_rng(5)
    scales = dict(zip(extract.FITS, (1.9, 2.0, 1.95, 2.5, 2.45)))
    for name, stem in extract.FITS.items():
        sigma = scales[name] + rng.normal(scale=.05, size=(2, 50))
        path = cache / f"{stem}.nc"
        xr.Dataset({extract.VARIABLE: (("chain", "draw"), sigma)}).to_netcdf(
            path, group="posterior", engine="h5netcdf")
        xr.Dataset({"diverging": (("chain", "draw"), np.zeros((2, 50), bool))}).to_netcdf(
            path, group="sample_stats", engine="h5netcdf", mode="a")
        (cache / f"{stem}.meta.json").write_text(json.dumps(
            {"sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "extra": {"seed": 123}}))
    rows = {row["name"]: row for row in extract.summarize(tmp_path)}
    assert list(rows) == list(extract.FITS)
    for name, row in rows.items():
        assert row["low"] < row["mean"] < row["high"]
        assert abs(row["mean"] - scales[name]) < .03
        assert row["has_order"] == ("Order" in name)
    assert rows["Intercept-only"]["variance_explained"] == 0
    assert abs(rows["Density × Order"]["variance_explained"] - (1 - (1.9/2.5)**2)) < .03
    stem = extract.FITS["Order"]
    (cache / f"{stem}.meta.json").write_text(json.dumps({"sha256": "0"*64, "extra": {}}))
    with pytest.raises(ValueError, match="metadata checksum"):
        extract.summarize(tmp_path)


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


def test_pdf_export_preserves_native_photo_streams(posterior, tmp_path):
    """PDF rendering must retain each checked-in high-resolution JPEG stream."""
    fitz = pytest.importorskip("fitz")
    selection = json.loads((figure.ASSETS / "psis_loio_selection.json").read_text())
    stem = figure.write_outputs(tmp_path, figure.statistics(posterior), selection, {},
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


def test_individual_scores_cover_every_individual():
    order, difference, unreliable = figure.individual_scores()
    assert len(order) == len(difference) == len(unreliable) == 444
    assert np.isfinite(difference).all()
