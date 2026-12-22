"""Unit tests of the correlated-steps helpers (no data, no fits)."""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

from correlated_steps import data, posthoc  # noqa: E402


def _table(pos_by_run, heading="y"):
    rows = []
    for run, positions in enumerate(pos_by_run):
        for p in positions:
            rows.append({"animal": f"a{run // 2}", "run": run, "pos": p})
    df = pd.DataFrame(rows)
    df[heading] = 0.0
    return df


def test_lag_pairs_stay_within_runs_and_skip_gaps():
    df = _table([[0, 1, 2, 4], [0, 1]])
    i, j = data.lag_pairs(df, 1)
    pairs = set(zip(i.tolist(), j.tolist()))
    # run 0: 0-1, 1-2 (2-4 is a gap); run 1: 0-1; never across runs
    assert pairs == {(0, 1), (1, 2), (4, 5)}
    i2, j2 = data.lag_pairs(df, 2)
    assert set(zip(i2.tolist(), j2.tolist())) == {(0, 2), (2, 3)}


def test_thin_keeps_every_kth_position_of_each_run():
    df = _table([[0, 1, 2, 3, 4], [0, 1, 2]])
    assert data.thin(df, 2)["pos"].tolist() == [0, 2, 4, 0, 2]
    assert data.thin(df, 2, 1)["pos"].tolist() == [1, 3, 1]
    assert data.thin(df, 3)["pos"].tolist() == [0, 3, 0]


def test_mean_resultant_matches_bessel_ratio():
    from scipy.special import i0, i1

    k = np.array([0.0, 0.5, 2.0, 30.0])
    assert np.allclose(posthoc.mean_resultant(k), i1(k) / i0(k))
    assert np.isfinite(posthoc.mean_resultant(1e4))


def test_heading_acf_near_zero_for_independent_headings(monkeypatch):
    rng = np.random.default_rng(0)
    n_animals, n_steps = 40, 200
    df = pd.DataFrame({
        "animal": np.repeat(np.arange(n_animals), n_steps),
        "run": np.repeat(np.arange(n_animals), n_steps),
        "pos": np.tile(np.arange(n_steps), n_animals),
        "y": rng.vonmises(0.5, 2.0, n_animals * n_steps),
    })
    res = posthoc.heading_acf("locust_marching", df, lags=[1, 2], n_boot=50)
    assert np.all(np.abs(res["mean"]) < 0.05)
    assert np.all(res["lo"] <= res["mean"]) and np.all(res["mean"] <= res["hi"])


def test_heading_acf_detects_an_ar1_heading():
    rng = np.random.default_rng(1)
    n_animals, n_steps, phi = 30, 300, 0.7
    ys = []
    for _ in range(n_animals):
        x = np.zeros(n_steps)
        for t in range(1, n_steps):
            x[t] = phi * x[t - 1] + rng.normal(0, 0.3)
        ys.append(x)
    df = pd.DataFrame({
        "animal": np.repeat(np.arange(n_animals), n_steps),
        "run": np.repeat(np.arange(n_animals), n_steps),
        "pos": np.tile(np.arange(n_steps), n_animals),
        "y": np.concatenate(ys),
    })
    res = posthoc.heading_acf("locust_marching", df, lags=[1, 2], n_boot=50)
    assert res["mean"].iloc[0] == pytest.approx(phi, abs=0.08)
    assert res["mean"].iloc[1] == pytest.approx(phi ** 2, abs=0.08)


def test_se_by_animal_is_the_step_se_for_one_step_per_animal():
    rng = np.random.default_rng(2)
    a, b = rng.normal(size=500), rng.normal(size=500)
    out = posthoc.se_by_animal(a, b, np.arange(500))
    assert out["se_animal"] == pytest.approx(out["se_step"])
    assert out["delta_elpd"] == pytest.approx(float((a - b).sum()))


def test_design_effect():
    assert posthoc.design_effect([0.0, 0.0]) == (1.0, 1.0)
    d, f = posthoc.design_effect([0.43, 0.22, 0.11, 0.05])
    assert d == pytest.approx(2.62) and f == pytest.approx(np.sqrt(2.62))


def _turn_table(turns_by_animal):
    """Steps whose successive turns are ``turns_by_animal`` (one run each)."""
    rows = []
    for a, turns in enumerate(turns_by_animal):
        heading = np.concatenate([[0.0], np.cumsum(turns)])
        for p, h in enumerate(heading):
            rows.append({"animal": a, "run": a, "pos": p, "h": h})
    return pd.DataFrame(rows)


def test_turning_angle_correlation_is_pearson_of_successive_turn_sines():
    rng = np.random.default_rng(1)
    turns = [rng.normal(0, 0.6, 50) for _ in range(6)]
    df = _turn_table(turns)
    r, lo, hi, n = posthoc.turning_angle_correlation(df, df["h"], n_boot=200)
    x = np.concatenate([np.sin(t[:-1]) for t in turns])
    y = np.concatenate([np.sin(t[1:]) for t in turns])
    assert n == len(x) == 6 * 49
    assert r == pytest.approx(np.corrcoef(x, y)[0, 1])
    assert lo <= r <= hi


def test_turning_angle_correlation_wraps_turns_and_skips_gaps():
    # a turn of 350 degrees is a turn of -10 degrees
    df = _turn_table([np.deg2rad([10.0, 350.0, 10.0, 350.0, 10.0])])
    r, *_ = posthoc.turning_angle_correlation(df, df["h"], n_boot=10)
    assert r == pytest.approx(-1.0)
    # alternating turns, but a missing step breaks the run: no pair spans it
    gap = df.drop(index=3).reset_index(drop=True)
    _, _, _, n = posthoc.turning_angle_correlation(gap, gap["h"], n_boot=10)
    assert n == 1


def test_turning_angle_correlation_positive_for_smooth_turning():
    rng = np.random.default_rng(2)
    turns = []
    for _ in range(20):
        t = np.zeros(300)
        for k in range(1, 300):  # AR(1) turning: oversampled curves
            t[k] = 0.7 * t[k - 1] + rng.normal(0, 0.2)
        turns.append(t)
    df = _turn_table(turns)
    r, lo, _, _ = posthoc.turning_angle_correlation(df, df["h"], n_boot=100)
    assert r > 0.6 and lo > 0.5


def test_load_steps_step_length_only_for_trajectories():
    with pytest.raises(ValueError):
        data.load_steps("beetle_light_pollution", step_length=2.0)


def _walk(n_animals=30, n_steps=150, kappa=4.0, seed=0, gap=False):
    """Independent, directed headings, one run per animal (two if ``gap``)."""
    rng = np.random.default_rng(seed)
    pos = np.tile(np.arange(n_steps), n_animals)
    run = np.repeat(np.arange(n_animals), n_steps) * 2
    if gap:
        run = run + (pos >= n_steps // 2)
    return pd.DataFrame({"animal": np.repeat(np.arange(n_animals), n_steps), "run": run,
                         "pos": pos, "direction": rng.vonmises(0.3, kappa, n_animals * n_steps)})


def test_shuffle_headings_permutes_within_animals():
    df = _walk(5, 40)
    h = df["direction"].to_numpy()
    out = posthoc.shuffle_headings(df, h, np.random.default_rng(1))
    assert not np.allclose(out, h)
    for a in df["animal"].unique():
        m = (df["animal"] == a).to_numpy()
        assert np.allclose(np.sort(out[m]), np.sort(h[m]))


def test_shuffle_turns_keeps_each_animals_turns_and_chain_starts():
    df = _walk(5, 40, gap=True)
    h = df["direction"].to_numpy()
    out = posthoc.shuffle_turns(df, h, np.random.default_rng(1))
    i, j = data.lag_pairs(df, 1)
    before = np.angle(np.exp(1j * (h[j] - h[i])))
    after = np.angle(np.exp(1j * (out[j] - out[i])))
    animal = df["animal"].to_numpy()[j]
    assert not np.allclose(before, after)
    for a in np.unique(animal):
        assert np.allclose(np.sort(before[animal == a]), np.sort(after[animal == a]))
    starts = df["pos"].isin([0, 20]).to_numpy()  # the first step of each run
    assert np.allclose(out[starts], h[starts])


def test_turning_nulls_for_independent_directed_headings():
    # independent concentrated headings: successive turns share a heading,
    # so their correlation is near -1/2, while shuffled turns are uncorrelated
    df = _walk(kappa=20.0)
    h = df["direction"].to_numpy()
    nulls = posthoc.turning_nulls(df, h, n_perm=20)
    assert abs(nulls["turns"][0]) < 0.05
    assert -0.6 < nulls["headings"][0] < -0.4
    r = posthoc.turning_angle_correlation(df, h, n_boot=20)[0]
    assert nulls["headings"][1] - 0.05 < r < nulls["headings"][2] + 0.05


def test_metric_comparison_separates_directedness_from_dependence():
    df = pd.concat([_walk(kappa=k, seed=s).assign(order=o, animal=lambda d, o=o: d["animal"] + 100 * o)
                    for o, (k, s) in enumerate([(0.5, 1), (8.0, 2)])], ignore_index=True)
    df["run"] = df["animal"]
    t = posthoc.metric_comparison(df, n_perm=20, n_boot=50).set_index(["order", "metric"])
    # directedness raises the plain heading correlation and its null alike
    assert t.loc[(1, "plain"), "value"] > t.loc[(0, "plain"), "value"] + 0.3
    assert abs(t.loc[(1, "plain"), "value"] - t.loc[(1, "plain"), "null_mean"]) < 0.05
    # the centred autocorrelation and its null stay near zero
    for o in (0, 1):
        assert abs(t.loc[(o, "centred"), "value"]) < 0.06
        assert abs(t.loc[(o, "centred"), "null_mean"]) < 0.06
        assert abs(t.loc[(o, "turning"), "turns_null_mean"]) < 0.06
    assert t.loc[(1, "turning"), "null_mean"] < t.loc[(0, "turning"), "null_mean"] - 0.1


def test_the_r_fit_script_sources_what_the_r_notebook_does():
    """``Rscript fit.R`` sources its files itself. It needs every file that
    the notebook sources up to ``models.R``, in the same order (``data.R``
    calls ``rediscretize_cpp_engine`` from ``R/unwrap_preprocess.R``)."""
    folder = Path(__file__).resolve().parents[1] / "notebooks_r" / "correlated_steps"

    def sourced(name):
        block = re.search(r"for \(f in c\((.*?)\)\)", (folder / name).read_text(), re.S)[1]
        files = re.findall(r'"([^"]+)"', block)
        return files[:files.index("notebooks_r/correlated_steps/models.R") + 1]

    assert sourced("fit.R") == sourced("correlated_steps.qmd")


def _locust_fit(n_draws=50):
    """A two-locust table and draws of the full density--order model."""
    import xarray as xr

    df = pd.DataFrame({"animal_id": ["a"] * 4 + ["b"] * 4, "y": 0.1,
                       "density": 8.0, "order": [0.0] * 4 + [1.0] * 4,
                       "t_density": 0.0, "t_order": [-0.5] * 4 + [0.5] * 4})
    rng = np.random.default_rng(0)
    terms = ["t_density", "t_order", "t_density:t_order"]
    shape = (4, n_draws)
    one = lambda c, sd=0.01: (("chain", "draw"), c + sd * rng.normal(size=shape))
    slope = lambda c: (("chain", "draw", "term"), np.asarray(c) + 0.01 * rng.normal(size=(*shape, 3)))
    post = xr.Dataset({
        "mu": one(0.0), "sigma": one(1.0),
        "kappa_intercept": one(2.0), "kappa_slope": slope([0.4, 1.5, 0.7]),
        "kmu_intercept": one(2.5), "kmu_slope": slope([1.0, 3.0, 1.4]),
        "direction": (("chain", "draw", "locust"),
                      np.array([1.0, -2.0]) + 0.001 * rng.normal(size=(*shape, 2))),
        "z": (("chain", "draw", "locust"), np.zeros((*shape, 2)))},
        coords={"term": terms, "locust": ["a", "b"]})
    return df, xr.DataTree.from_dict({"posterior": post})


def test_locust_expected_vectors_follow_each_locusts_own_mean_direction():
    df, idata = _locust_fit()
    e = posthoc.expected_vectors("locust_marching", None, idata, df).mean(0)
    assert np.allclose(np.angle(e), [1.0] * 4 + [-2.0] * 4, atol=0.01)
    assert (np.abs(e) < 1).all()
    assert np.abs(e[-1]) > np.abs(e[0])  # more concentrated at the higher order


def test_locust_effects_cover_both_concentrations():
    _, idata = _locust_fit()
    t = posthoc.effect_table("locust_marching", {"All steps": idata}).set_index("effect")
    assert np.isclose(t.loc["κ: density", "mean"], 0.4, atol=0.01)
    assert np.isclose(t.loc["κ_μ: order", "mean"], 3.0, atol=0.01)
    assert t.loc["μ: population", "kind"] == "mu"
