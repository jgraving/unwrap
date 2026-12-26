"""Offline checks of the periwinkle rotation study package."""
from pathlib import Path
import sys

import arviz as az
import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm, vonmises

sys.path.insert(0, str(Path(__file__).parents[1] / "notebooks"))
from periwinkle_rotation import data, fit, models, posthoc  # noqa: E402

from unwrap.circular import wrap_pi  # noqa: E402


@pytest.fixture
def table():
    rng = np.random.default_rng(0)
    df = pd.DataFrame({"distance": rng.integers(1, 120, 31).astype(float),
                       "direction": rng.uniform(0.5, 2.5, 31)})
    df["log_distance"] = np.log1p(df["distance"])
    df["direction_unshifted"] = wrap_pi(df["direction"])
    df["direction_shifted"] = wrap_pi(df["direction"] + data.ROTATION)
    return df


def _idata(name, response, df, rng, intercept=0.4, slope=0.15):
    shape = (2, 50)
    post = {"Intercept": intercept + 0.01 * rng.standard_normal(shape),
            "log_distance": slope + 0.01 * rng.standard_normal(shape)}
    mu = models.mean_direction(name, post["Intercept"], post["log_distance"],
                               df["log_distance"].to_numpy())
    y = df[response].to_numpy()
    if name == "gaussian":
        post["sigma"] = 0.7 + 0.01 * rng.standard_normal(shape)
        ll = norm.logpdf(y, mu, post["sigma"][..., None])
    else:
        post["kappa"] = 3.0 + 0.05 * rng.standard_normal(shape)
        ll = vonmises.logpdf(y, post["kappa"][..., None], loc=mu)
    return az.from_dict({"posterior": post, "log_likelihood": {response: ll},
                         "sample_stats": {"diverging": np.zeros(shape, bool)}})


def test_mean_direction_links():
    x = np.array([0.0, 1.0, 2.0])
    eta = 0.3 + 0.5 * x
    np.testing.assert_allclose(models.mean_direction("vm_identity", 0.3, 0.5, x), eta)
    np.testing.assert_allclose(models.mean_direction("gaussian", 0.3, 0.5, x), eta)
    np.testing.assert_allclose(models.mean_direction("vm_tan2", 0.3, 0.5, x), 2 * np.arctan(eta))
    assert np.all(np.abs(models.mean_direction("vm_tan2", 50.0, 0.0, x)) < np.pi)
    draws = models.mean_direction("vm_tan2", np.zeros((4, 3)), np.ones((4, 3)), x)
    assert draws.shape == (4, 3, 3)


def test_pins_cover_all_six_fits():
    names = {fit.fit_name(f, m) for f in data.FRAMES for m in models.MODELS}
    assert len(names) == 6
    assert set(fit.PIN_DATA_SHA256) == names
    assert {Path(k).name for k in fit.PIN_SHA256} == {
        n + ext for n in names for ext in (".nc", ".meta.json")}
    assert all(len(v) == 64 for v in fit.PIN_SHA256.values())
    assert len(fit.PIN_REVISION) == 40 and fit.PIN_REVISION == data.DATA_REVISION
    # the same file Bambi ships as bmb.load_data("periwinkles")
    assert data.DATA_SHA256.startswith("50da9791b7a66fbc")


@pytest.mark.parametrize("name", models.MODELS)
@pytest.mark.parametrize("frame", list(data.FRAMES))
def test_mean_direction_reproduces_log_likelihood(table, frame, name):
    idata = _idata(name, data.FRAMES[frame], table, np.random.default_rng(1))
    assert posthoc.check_mean_direction(frame, name, idata, table) < 1e-10


def test_check_mean_direction_rejects_bambi_style_mu(table):
    """A likelihood built on the linear predictor (what Bambi reports as mu
    for the 2arctan link) is not mistaken for the 2arctan model."""
    idata = _idata("vm_identity", "direction_unshifted", table, np.random.default_rng(2))
    with pytest.raises(AssertionError, match="does not reproduce"):
        posthoc.check_mean_direction("original", "vm_tan2", idata, table)


def test_rotation_is_undone(table):
    rng = np.random.default_rng(3)
    orig = _idata("vm_identity", "direction_unshifted", table, rng, intercept=0.4)
    rot = _idata("vm_identity", "direction_shifted", table, rng, intercept=0.4 + data.ROTATION)
    a = posthoc.residual_bias("original", "vm_identity", orig, table)
    b = posthoc.residual_bias("rotated", "vm_identity", rot, table)
    assert abs(np.angle(np.mean(np.exp(1j * (a - b))))) < 0.05


def test_gate_flags_only_unexpected_failures(table):
    rng = np.random.default_rng(4)
    fits = {f: {m: (None, _idata(m, data.FRAMES[f], table, rng)) for m in models.MODELS}
            for f in data.FRAMES}
    gate = posthoc.convergence_gate(fits)
    assert set(gate) == {(f, m) for f in data.FRAMES for m in models.MODELS}
    assert [k for k, g in gate.items() if not g["should_converge"]] == [("rotated", "vm_tan2")]
    for g in gate.values():  # 100 iid draws are too few for the ESS threshold
        g["passed"] = True
    gate[("rotated", "vm_tan2")]["passed"] = False
    posthoc.check_gate(gate)  # the expected failure is allowed
    gate[("original", "gaussian")]["passed"] = False
    with pytest.raises(AssertionError, match="original"):
        posthoc.check_gate(gate)


def test_elpd_diff_vs_best(table):
    rng = np.random.default_rng(5)
    by_model = {m: (None, _idata(m, "direction_unshifted", table, rng)) for m in models.MODELS}
    diffs, best = posthoc.elpd_diff_vs_best(by_model)
    assert diffs[best] == (0.0, 0.0)
    assert all(d <= 0 for d, _ in diffs.values())


def test_elpd_reference_skips_unconverged_fits(table):
    rng = np.random.default_rng(6)
    by_model = {m: (None, _idata(m, "direction_unshifted", table, rng)) for m in models.MODELS}
    _, best = posthoc.elpd_diff_vs_best(by_model)
    gate = {("original", m): {"passed": m != best} for m in models.MODELS}
    diffs, best2 = posthoc.elpd_diff_vs_best(by_model, "original", gate)
    assert best2 != best and diffs[best2] == (0.0, 0.0)


@pytest.mark.parametrize("name", models.MODELS)
def test_predictive_density_averages_the_model_over_draws(table, name):
    idata = _idata(name, "direction_shifted", table, np.random.default_rng(7))
    distances, directions = np.array([2.0, 40.0]), np.linspace(-np.pi, np.pi, 9)
    density = posthoc.predictive_density("rotated", name, idata, distances, directions)
    mu = posthoc.mean_direction_draws("rotated", name, idata, np.log1p(distances))
    for row, direction in zip(density, directions):
        if name == "gaussian":
            sigma = idata.posterior["sigma"].values.reshape(-1, 1)
            direct = sum(norm.pdf(direction + 2 * np.pi * turn, mu, sigma)
                         for turn in range(-5, 6))
        else:
            direct = vonmises.pdf(direction, idata.posterior["kappa"].values.reshape(-1, 1),
                                  loc=mu)
        np.testing.assert_allclose(row, direct.mean(axis=0), atol=1e-10)


def test_estimates_table_rotates_back_and_marks_unconverged_fits(table):
    rng = np.random.default_rng(8)
    by_frame = {"original": (None, _idata("vm_identity", "direction_unshifted", table, rng)),
                "rotated": (None, _idata("vm_identity", "direction_shifted", table, rng,
                                         intercept=0.4 + data.ROTATION))}
    out = posthoc.estimates_table(by_frame, "vm_identity")
    first = [out.loc["Mean direction at 20 cm", c].split("°")[0]
             for c in ("Recorded headings", "Rotated headings")]
    assert abs(int(first[0]) - int(first[1])) <= 1
    gate = {("original", "vm_identity"): {"passed": True},
            ("rotated", "vm_identity"): {"passed": False}}
    out = posthoc.estimates_table(by_frame, "vm_identity", gate)
    assert set(out["Rotated headings"]) == {"did not converge"}


def test_load_frames_passes_the_model_and_the_sampler(table, monkeypatch):
    calls = {}

    def load_or_fit(frame, name, df, root=None, *, model=None, fit_fn=None):
        calls[frame] = (name, model, fit_fn())
        return model, "fit"

    monkeypatch.setattr(fit, "load_or_fit", load_or_fit)
    out = fit.load_frames("gaussian", table, lambda response: response.upper(),
                          lambda model: f"sampled {model}")
    assert out == {f: (r.upper(), "fit") for f, r in data.FRAMES.items()}
    assert calls["rotated"] == ("gaussian", "DIRECTION_SHIFTED", "sampled DIRECTION_SHIFTED")
