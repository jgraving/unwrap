"""Scientific and file-integrity checks for the cached-fit figure command."""
import hashlib
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch
import xml.etree.ElementTree as ET

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from unwrap import pinned
from unwrap.link.numpy import circular_modulo, softplus
import xarray as xr

sys.path.insert(0, str(Path(__file__).parents[1] / "notebooks"))
from beetle_light_pollution import figures as figure
from beetle_light_pollution import plots as beetles_plots


@pytest.fixture
def posterior():
    shape = (2, 40)
    mu = np.linspace(-np.pi - 0.4, np.pi + 0.4, 80).reshape(shape)
    ds = xr.Dataset({
        "Intercept": (("chain", "draw"), mu),
        "Light": (("chain", "draw"), 0.8 + mu / 10),
        "kappa_Intercept": (("chain", "draw"), 2 + mu / 5),
        "kappa_Light": (("chain", "draw"), 1 - mu / 20),
        "1|Individual": (("chain", "draw", "individual"),
                         np.broadcast_to([0.2, -0.3, 1.4], (*shape, 3))),
        "Light|Individual": (("chain", "draw", "individual"),
                             np.broadcast_to([-0.1, 0.1, -1.2], (*shape, 3))),
        "kappa_1|Individual": (("chain", "draw", "individual"),
                               np.broadcast_to([0.3, -0.2, 0.5], (*shape, 3))),
        "kappa_Light|Individual": (("chain", "draw", "individual"),
                                   np.broadcast_to([-0.4, 0.2, 0.1], (*shape, 3))),
        "1|Individual_kappa": (("chain", "draw"), np.full(shape, 4.0)),
        "Light|Individual_kappa": (("chain", "draw"), np.full(shape, 8.0)),
        "kappa_1|Individual_sigma": (("chain", "draw"), np.full(shape, 0.5)),
        "kappa_Light|Individual_sigma": (("chain", "draw"), np.full(shape, 0.4)),
    })
    return ds


def test_matches_existing_notebook_estimands(posterior):
    """Compare every draw with what the original plotting function receives."""
    captured = []
    with patch.object(beetles_plots, "draw_mean_hdi", side_effect=lambda ax, x, s, *a, **k: captured.append(s)), \
         patch.object(beetles_plots, "ensure_style"):
        old = beetles_plots.plot_concentration(
            SimpleNamespace(posterior=posterior), None,
            save=False,
        )
    plt.close(old)
    arrays = figure.posterior_arrays(posterior)
    expected = [*arrays["within"], *arrays["between"], *arrays["mass"], arrays["difference"]]
    assert len(captured) == len(expected) == 7
    for before, after in zip(captured, expected):
        np.testing.assert_allclose(before, after, atol=1e-14)


def _assert_same(a, b, atol=1e-14):
    if isinstance(a, list):
        assert len(a) == len(b)
        for x, y in zip(a, b):
            assert (x is None) == (y is None)
            if x is not None:
                np.testing.assert_allclose(x, y, atol=atol)
    elif a is None:
        assert b is None
    else:
        np.testing.assert_allclose(a, b, atol=atol)


def test_named_dimensions_and_circular_wrap(posterior):
    arrays = figure.posterior_arrays(posterior)
    transposed = figure.posterior_arrays(posterior.transpose("individual", "draw", "chain", missing_dims="ignore"))
    shifted = posterior.copy(deep=True)
    shifted["Intercept"] += 2 * np.pi
    wrapped = figure.posterior_arrays(shifted)
    for key in arrays:
        _assert_same(arrays[key], transposed[key])
        _assert_same(arrays[key], wrapped[key], atol=1e-12)
    np.testing.assert_array_equal(arrays["difference"], arrays["mass"][1] - arrays["mass"][0])


def test_sector_center_and_independent_quadrature(posterior):
    """Check the recentered, seam-crossing sector without using the CDF helper.

    The fine grid is independent of the CDF implementation; the coarse grid
    matches the R notebook's existing 181-point trapezoid integration.
    """
    from scipy.integrate import trapezoid
    from scipy.stats import vonmises

    assert figure.STUDY["sector_center_degrees"] == 202.5
    assert figure.STUDY["sector_halfwidth_degrees"] == 45
    arrays = figure.posterior_arrays(posterior)
    kappa = np.stack([
        softplus(posterior["kappa_Intercept"].values.ravel()),
        softplus((posterior["kappa_Intercept"] + posterior["kappa_Light"]).values.ravel()),
    ])
    for points, atol in ((20001, 1e-8), (181, 3e-5)):
        theta = np.linspace(np.deg2rad(157.5), np.deg2rad(247.5), points)
        density = vonmises.pdf(theta[:, None, None], kappa, loc=arrays["mu"])
        mass = trapezoid(density, theta, axis=0)
        np.testing.assert_allclose(np.stack(arrays["mass_population"]), mass, atol=atol, rtol=0)


def test_negative_difference_interval_is_visible(posterior):
    shifted = posterior.copy(deep=True)
    shifted["Intercept"][:] = figure.FLOOD_DIR
    shifted["Light"][:] = np.pi
    arrays = figure.posterior_arrays(shifted)
    assert arrays["difference"].max() < 0
    fig = plt.figure()
    ax = figure.draw_summary(fig, 0, arrays["difference"], "Change", difference=True)
    assert ax.get_xlim()[0] <= arrays["difference"].min()
    plt.close(fig)
    with patch.object(beetles_plots, "ensure_style"):
        fig = beetles_plots.plot_concentration(
            SimpleNamespace(posterior=shifted), None,
            save=False,
        )
    assert fig.axes[-1].get_xlim()[0] <= min(figure.linear_hdi_mean(arrays["difference"], .89))
    plt.close(fig)


def test_uniform_distribution_and_identical_conditions(posterior):
    uniform = posterior.copy(deep=True)
    uniform["kappa_Intercept"][:] = -1000  # softplus underflows to zero
    uniform["kappa_Light"][:] = 0
    arrays = figure.posterior_arrays(uniform)
    np.testing.assert_allclose(arrays["mass"], 0.25, atol=1e-14)
    np.testing.assert_allclose(arrays["within"], 0, atol=1e-12)
    np.testing.assert_allclose(arrays["difference"], 0, atol=1e-14)
    same = posterior.copy(deep=True)
    for key in ("Light", "kappa_Light", "Light|Individual", "kappa_Light|Individual"):
        same[key][:] = 0
    arrays = figure.posterior_arrays(same)
    for key in ("mu", "within", "between", "mass"):
        np.testing.assert_array_equal(arrays[key][0], arrays[key][1])


def test_rejects_incomplete_or_nonfinite_posterior(posterior):
    with pytest.raises(ValueError, match="missing"):
        figure.posterior_arrays(posterior.drop_vars("Light"))
    posterior["Light"][0, 0] = np.nan
    with pytest.raises(ValueError, match="Non-finite"):
        figure.posterior_arrays(posterior)


def test_checksum_failure_never_overwrites_data(tmp_path, monkeypatch):
    path = tmp_path / "data.txt"
    path.write_bytes(b"local modification")
    monkeypatch.setattr(figure, "INPUT_HASHES", {"data.txt": hashlib.sha256(b"expected").hexdigest()})
    with patch.object(pinned.urllib.request, "urlopen") as download:
        with pytest.raises(ValueError, match="Checksum mismatch"):
            figure.prepare_inputs(tmp_path, download=True)
        download.assert_not_called()
    assert path.read_bytes() == b"local modification"
    path.unlink()
    with pytest.raises(FileNotFoundError, match="--download"):
        figure.prepare_inputs(tmp_path)


def test_missing_font_is_explicit():
    with pytest.raises(ValueError, match="unavailable"):
        figure.resolve_fonts(family="AnIntentionallyMissingFigureFont")


def test_lamp_aligns_with_sector_after_polar_aspect_adjustment(posterior):
    """The final on-screen lamp and centre tick must lie on the same ray."""
    data = pd.DataFrame({"Individual": [1, 1], "Light": [0, 1],
                         "HeadingRadians": [0.1, -2.4]})
    fig = plt.figure(figsize=(7.2, 4.8))
    lamp_fig = figure.draw_polar(fig, figure.posterior_arrays(posterior), data)
    fig.canvas.draw()
    ax = fig.axes[0]
    origin = ax.transData.transform((0, 0))
    tick = ax.transData.transform((figure.FLOOD_DIR, 1.15)) - origin
    lamp = fig.transFigure.transform(lamp_fig) - origin
    np.testing.assert_allclose(lamp / np.linalg.norm(lamp),
                               tick / np.linalg.norm(tick), atol=1e-12)
    assert np.linalg.norm(lamp) > np.linalg.norm(tick)
    plt.close(fig)


def test_vector_export_and_reproducible_svg(posterior, tmp_path):
    pytest.importorskip("cairosvg")
    data = pd.DataFrame({"Individual": [1, 2, 3] * 2, "Light": [0] * 3 + [1] * 3,
                         "HeadingRadians": [0.1, 2, -2, -2.1, -2.3, -2.4]})
    arrays = figure.posterior_arrays(posterior)
    svg = figure.build_svg(arrays, data, family="DejaVu Sans")
    assert svg == figure.build_svg(arrays, data, family="DejaVu Sans")
    root = ET.fromstring(svg)
    assert not root.findall(".//{http://www.w3.org/2000/svg}image")
    assert not root.findall(".//{http://www.w3.org/2000/svg}text")
    assert root.find("{http://www.w3.org/2000/svg}desc").text == figure.CAPTION
    stem = figure.write_outputs(tmp_path, arrays, data, {}, family="DejaVu Sans")
    assert stem.with_suffix(".pdf").read_bytes().startswith(b"%PDF-")
    assert stem.with_suffix(".png").read_bytes().startswith(b"\x89PNG")
    assert stem.with_suffix(".json").exists()
    assert "observed circular mean" in stem.with_suffix(".html").read_text()


def test_individual_and_density_estimands(posterior):
    """Zero offsets reproduce the population; narrow sectors approach density."""
    zero = posterior.copy(deep=True)
    for name in ("1|Individual", "Light|Individual", "kappa_1|Individual", "kappa_Light|Individual"):
        zero[name] = zero[name] * 0
    arrays = figure.posterior_arrays(zero)
    for condition in (0, 1):
        for beetle in range(3):
            np.testing.assert_allclose(arrays["mass_individual"][condition, :, beetle],
                                       arrays["mass_population"][condition], atol=1e-12)
            np.testing.assert_allclose(arrays["density_individual"][condition, :, beetle],
                                       arrays["density_population"][condition], atol=1e-12)
            np.testing.assert_allclose(arrays["within_individual"][condition, :, beetle],
                                       arrays["within_population"][condition], atol=1e-12)
    np.testing.assert_allclose(arrays["mass"], arrays["mass_individual"].mean(axis=-1))
    arrays = figure.posterior_arrays(posterior)
    assert arrays["mass_individual"].shape == arrays["density_individual"].shape == (2, 80, 3)
    np.testing.assert_allclose(arrays["difference_individual"],
                               arrays["mass_individual"][1] - arrays["mass_individual"][0])
    halfwidth = 1e-4
    narrow = beetles_plots.floodlight_estimands(
        posterior, figure.FLOOD_DIR, halfwidth)
    np.testing.assert_allclose(narrow["mass"], 2 * halfwidth * np.stack(arrays["density_population"]),
                               rtol=1e-4)


def test_density_supplement_export(posterior, tmp_path):
    pytest.importorskip("cairosvg")
    data = pd.DataFrame({"Individual": [1, 2, 3] * 2, "Light": [0] * 3 + [1] * 3,
                         "HeadingRadians": [0.1, 2, -2, -2.1, -2.3, -2.4]})
    arrays = figure.posterior_arrays(posterior)
    svg = figure.build_density_svg(arrays, family="DejaVu Sans")
    assert svg == figure.build_density_svg(arrays, family="DejaVu Sans")
    assert ET.fromstring(svg).find("{http://www.w3.org/2000/svg}desc").text == figure.SUPPLEMENT_CAPTION
    figure.write_outputs(tmp_path, arrays, data, {}, family="DejaVu Sans")
    for suffix in (".svg", ".pdf", ".png"):
        assert (tmp_path / "beetles_density_supplement").with_suffix(suffix).exists()


def _write_group_loo(root, light, baseline, beetles=("1", "2", "3")):
    folder = root / "fit_cache"
    folder.mkdir(parents=True, exist_ok=True)
    for name, elpd in (("light", light), ("baseline", baseline)):
        pd.DataFrame({"beetle": beetles, "n_exits": 20, "elpd_psis": elpd,
                      "pareto_k": [0.2, 0.8, 0.3], "elpd": elpd,
                      "method": ["psis", "exact_refit", "psis"]}).to_csv(
            folder / f"beetles_loio_{name}.csv", index=False)


def test_group_loo_summary_pairs_differences_across_beetles(tmp_path):
    light, baseline = np.array([-10.0, -12.0, -9.0]), np.array([-15.0, -11.0, -20.0])
    _write_group_loo(tmp_path, light, baseline)
    out = figure.group_loo_summary(tmp_path)
    diff = baseline - light
    assert out["light"]["delta_elpd"] == 0 and out["light"]["se_delta_elpd"] == 0
    assert out["baseline"]["delta_elpd"] == pytest.approx(diff.sum())
    assert out["baseline"]["se_delta_elpd"] == pytest.approx(np.sqrt(3 * np.var(diff, ddof=1)))
    assert out["light"]["exact_refits"] == ["2"]
    assert out["light"]["n_pareto_k_above_0.7"] == 1
    _write_group_loo(tmp_path, light, baseline, beetles=("1", "3", "2"))
    (tmp_path / "fit_cache/beetles_loio_light.csv").write_text(
        (tmp_path / "fit_cache/beetles_loio_light.csv").read_text().replace("\n3,", "\n9,"))
    with pytest.raises(ValueError, match="different order"):
        figure.group_loo_summary(tmp_path)


def test_five_panel_svg_with_group_loo(posterior, tmp_path):
    pytest.importorskip("cairosvg")
    data = pd.DataFrame({"Individual": [1, 2, 3] * 2, "Light": [0] * 3 + [1] * 3,
                         "HeadingRadians": [0.1, 2, -2, -2.1, -2.3, -2.4]})
    arrays = figure.posterior_arrays(posterior)
    _write_group_loo(tmp_path, [-10.0, -12.0, -9.0], [-15.0, -11.0, -20.0])
    group_loo = figure.group_loo_summary(tmp_path)
    svg = figure.build_svg(arrays, data, family="DejaVu Sans", group_loo=group_loo)
    assert svg == figure.build_svg(arrays, data, family="DejaVu Sans", group_loo=group_loo)
    assert svg != figure.build_svg(arrays, data, family="DejaVu Sans")
    assert "(f) Leave-one-individual-out (LOIO) cross-validation" in figure.CAPTION


def test_group_loo_panel_shows_differences_only_when_intervals_overlap():
    apart = {"light": {"elpd": -180.0, "se": 17.0}, "baseline": {"elpd": -272.0, "se": 33.0}}
    close = {"light": {"elpd": -180.0, "se": 17.0}, "baseline": {"elpd": -190.0, "se": 15.0}}
    assert not figure.group_loo_intervals_overlap(apart)
    assert figure.group_loo_intervals_overlap(close)


# --- The treatment model: free light-off directions, pooled light-on offsets

@pytest.fixture
def treatment_posterior():
    shape = (2, 40)
    mu = np.linspace(-np.pi - 0.4, np.pi + 0.4, 80).reshape(shape)
    return xr.Dataset({
        "on": (("chain", "draw"), 0.8 + mu / 10),
        "on|Individual_kappa": (("chain", "draw"), 10 + mu),
        "kappa_Intercept": (("chain", "draw"), 2 + mu / 5),
        "kappa_Light": (("chain", "draw"), 1 - mu / 20),
        "off:Individual": (("chain", "draw", "off_dim"),
                           np.broadcast_to([0.2, 2.5, -1.4], (*shape, 3))),
        "on|Individual": (("chain", "draw", "individual"),
                          np.broadcast_to([-0.1, 0.1, -0.2], (*shape, 3))),
        "kappa_1|Individual": (("chain", "draw", "individual"),
                               np.broadcast_to([0.3, -0.2, 0.5], (*shape, 3))),
        "kappa_Light|Individual": (("chain", "draw", "individual"),
                                   np.broadcast_to([-0.4, 0.2, 0.1], (*shape, 3))),
        "kappa_1|Individual_sigma": (("chain", "draw"), np.full(shape, 0.5)),
        "kappa_Light|Individual_sigma": (("chain", "draw"), np.full(shape, 0.4)),
    })


def test_treatment_estimands(treatment_posterior):
    from unwrap.circular import resultant_length
    from unwrap.vonmises import resultant_length_from_concentration

    post = treatment_posterior
    arrays = figure.posterior_arrays(post)
    assert arrays["mu"][0] is None
    # No light-off population direction: a typical (and new) beetle's
    # light-off exits are uniform, while each fitted beetle keeps its own.
    np.testing.assert_allclose(arrays["mass"][0], 0.25)
    np.testing.assert_allclose(arrays["density"][0], 1 / (2 * np.pi))
    np.testing.assert_allclose(arrays["difference"], arrays["mass"][1] - 0.25)
    np.testing.assert_allclose(arrays["between"][0], 0.0)
    np.testing.assert_allclose(arrays["between"][1],
                               resultant_length_from_concentration(post["on|Individual_kappa"].values.reshape(-1)))
    np.testing.assert_allclose(arrays["between_sample"][0],
                               resultant_length(np.array([0.2, 2.5, -1.4])))
    on = circular_modulo(post["on"].values.reshape(-1)[:, None] + np.array([-0.1, 0.1, -0.2]))
    np.testing.assert_allclose(arrays["between_sample"][1], resultant_length(on, axis=1))
    # A new beetle: uniform with the light off, and a density that
    # integrates to one with it on.
    pred = arrays["predictive"]
    np.testing.assert_allclose(pred[0], 1 / (2 * np.pi))
    step = 2 * np.pi / figure.PREDICTIVE_THETA.size
    np.testing.assert_allclose(pred[1].sum(axis=1) * step, 1.0, atol=1e-3)


def test_pooled_model_estimands(treatment_posterior):
    from unwrap.vonmises import resultant_length_from_concentration

    post = treatment_posterior.drop_vars(["on", "off:Individual"]).assign(
        Intercept=treatment_posterior["on"] * 0 + 0.3,
        Light=treatment_posterior["on"] - 0.3,
        **{"off|Individual": treatment_posterior["on|Individual"] * 2,
           "off|Individual_kappa": treatment_posterior["on|Individual_kappa"] / 2})
    arrays = figure.posterior_arrays(post)
    assert all(m is not None for m in arrays["mu"])
    np.testing.assert_allclose(arrays["between_population"][0],
                               resultant_length_from_concentration(post["off|Individual_kappa"].values.reshape(-1)))
    assert arrays["difference_population"] is not None


def test_treatment_matches_notebook_estimands(treatment_posterior):
    captured = []
    with patch.object(beetles_plots, "draw_mean_hdi", side_effect=lambda ax, x, s, *a, **k: captured.append(s)), \
         patch.object(beetles_plots, "ensure_style"):
        old = beetles_plots.plot_concentration(
            SimpleNamespace(posterior=treatment_posterior), None,
            save=False)
    plt.close(old)
    arrays = figure.posterior_arrays(treatment_posterior)
    expected = [*arrays["within"], *arrays["between"], *arrays["mass"], arrays["difference"]]
    for before, after in zip(captured, expected):
        np.testing.assert_allclose(before, after, atol=1e-14)


def test_treatment_svg(treatment_posterior, tmp_path):
    pytest.importorskip("cairosvg")
    data = pd.DataFrame({"Individual": [1, 2, 3] * 2, "Light": [0] * 3 + [1] * 3,
                         "HeadingRadians": [0.1, 2, -2, -2.1, -2.3, -2.4]})
    arrays = figure.posterior_arrays(treatment_posterior)
    _write_group_loo(tmp_path, [-10.0, -12.0, -9.0], [-15.0, -11.0, -20.0])
    svg = figure.build_svg(arrays, data, family="DejaVu Sans", group_loo=figure.group_loo_summary(tmp_path))
    assert svg.startswith("<?xml") or "<svg" in svg[:400]


def test_scores_from_the_notebook_keep_their_model_names():
    from types import SimpleNamespace

    from beetle_light_pollution import figures

    names = [label for _, label in figures.GROUP_LOO_MODELS]
    results = {name: SimpleNamespace(elpd_i=np.array([-1.0, -2.0]) - 10 * i)
               for i, name in enumerate(names)}
    summary = figures.group_loo_summary_from_results(results)
    assert {label: summary[key]["delta_elpd"] for key, label in figures.GROUP_LOO_MODELS} == {
        name: -20.0 * i for i, name in enumerate(names)}
