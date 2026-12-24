"""Dependence between successive steps, on simulated paths."""
import numpy as np
import pandas as pd
import pytest
from numpy.testing import assert_allclose

from unwrap.autocorrelation import (
    Steps, design_effect, expected_vector, heading_autocorrelation, residual_autocorrelation,
    shuffle_headings, shuffle_turns, turning_angle_correlation, turning_angle_nulls,
)
from unwrap.predictive import simulate_headings


def steps_of(df):
    return Steps(df["animal"], df["run"], df["pos"])


def test_pairs_stay_within_runs_and_skip_gaps():
    steps = Steps(list("aaaabb"), run=[0, 0, 0, 0, 0, 0], position=[0, 1, 2, 4, 0, 1])
    pairs = [set(zip(*map(np.ndarray.tolist, steps.pairs(lag)))) for lag in (1, 2)]
    # a: 0-1, 1-2 (2-4 is a gap); b: 0-1. The run label 0 of a and of b differ.
    assert pairs == [{(0, 1), (1, 2), (4, 5)}, {(0, 2), (2, 3)}]
    in_order = Steps(["a", "b", "a", "b"])
    assert set(zip(*map(np.ndarray.tolist, in_order.pairs()))) == {(0, 2), (1, 3)}
    with pytest.raises(ValueError, match="same position"):
        Steps(["a", "a"], position=[1, 1])


def test_expected_vector_is_the_mean_of_simulated_headings():
    y = simulate_headings(np.full(200_000, 2.0), 3.0, 0.7)
    assert abs(np.exp(1j * y).mean() - expected_vector(2.0, 3.0, 0.7)) < 0.01


def test_residual_autocorrelation_finds_what_the_model_leaves_out():
    """Directions that change along the path, with and without the change in the model."""
    n_animals, n = 20, 200
    steps = Steps(np.repeat(np.arange(n_animals), n))
    drift = np.tile(1.2 * np.sin(np.arange(n) / 12), n_animals)
    y = np.random.default_rng(0).vonmises(drift, 4.0)
    right = residual_autocorrelation(y, np.tile(expected_vector(drift, 4.0), (30, 1)), steps, [1, 5])
    assert ((right["mean"] > right["null_lo"] - 0.01) & (right["mean"] < right["null_hi"] + 0.01)).all()
    wrong = residual_autocorrelation(y, expected_vector(np.zeros(len(steps)), 2.0), steps, [1, 5])
    assert (wrong["mean"] > wrong["null_hi"] + 0.2).all()


def test_heading_autocorrelation_of_an_ar1_heading():
    rng = np.random.default_rng(1)
    n_animals, n, phi = 30, 300, 0.7
    x = np.zeros((n_animals, n))
    for t in range(1, n):
        x[:, t] = phi * x[:, t - 1] + rng.normal(0, 0.3, n_animals)
    table = heading_autocorrelation(x.ravel(), Steps(np.repeat(np.arange(n_animals), n)), [1, 2], n_boot=50)
    assert_allclose(table["mean"], [phi, phi ** 2], atol=0.08)
    assert (table["lo"] <= table["mean"]).all() and (table["mean"] <= table["hi"]).all()


def turn_table(turns_by_animal):
    """Steps whose successive turns are ``turns_by_animal`` (one run each)."""
    rows = []
    for a, turns in enumerate(turns_by_animal):
        heading = np.concatenate([[0.0], np.cumsum(turns)])
        for p, h in enumerate(heading):
            rows.append({"animal": a, "run": a, "pos": p, "h": h})
    return pd.DataFrame(rows)


def walk(n_animals=30, n_steps=150, kappa=4.0, seed=0, gap=False):
    """Independent, directed headings, one run per animal (two if ``gap``)."""
    rng = np.random.default_rng(seed)
    pos = np.tile(np.arange(n_steps), n_animals)
    run = np.repeat(np.arange(n_animals), n_steps) * 2
    if gap:
        run = run + (pos >= n_steps // 2)
    return pd.DataFrame({"animal": np.repeat(np.arange(n_animals), n_steps), "run": run,
                         "pos": pos, "direction": rng.vonmises(0.3, kappa, n_animals * n_steps)})


def test_design_effect():
    assert design_effect([0.0, 0.0]) == (1.0, 1.0)
    d, f = design_effect([0.43, 0.22, 0.11, 0.05])
    assert d == pytest.approx(2.62) and f == pytest.approx(np.sqrt(2.62))


def test_turning_angle_correlation_is_pearson_of_successive_turn_sines():
    rng = np.random.default_rng(1)
    turns = [rng.normal(0, 0.6, 50) for _ in range(6)]
    df = turn_table(turns)
    r, lo, hi, n = turning_angle_correlation(df["h"].to_numpy(), steps_of(df), n_boot=200)
    x = np.concatenate([np.sin(t[:-1]) for t in turns])
    y = np.concatenate([np.sin(t[1:]) for t in turns])
    assert n == len(x) == 6 * 49
    assert r == pytest.approx(np.corrcoef(x, y)[0, 1])
    assert lo <= r <= hi


def test_turning_angle_correlation_wraps_turns_and_skips_gaps():
    # a turn of 350 degrees is a turn of -10 degrees
    df = turn_table([np.deg2rad([10.0, 350.0, 10.0, 350.0, 10.0])])
    r, *_ = turning_angle_correlation(df["h"].to_numpy(), steps_of(df), n_boot=10)
    assert r == pytest.approx(-1.0)
    # alternating turns, but a missing step breaks the run: no pair spans it
    gap = df.drop(index=3).reset_index(drop=True)
    _, _, _, n = turning_angle_correlation(gap["h"].to_numpy(), steps_of(gap), n_boot=10)
    assert n == 1


def test_turning_angle_correlation_positive_for_smooth_turning():
    rng = np.random.default_rng(2)
    turns = []
    for _ in range(20):
        t = np.zeros(300)
        for k in range(1, 300):  # AR(1) turning: oversampled curves
            t[k] = 0.7 * t[k - 1] + rng.normal(0, 0.2)
        turns.append(t)
    df = turn_table(turns)
    r, lo, _, _ = turning_angle_correlation(df["h"].to_numpy(), steps_of(df), n_boot=100)
    assert r > 0.6 and lo > 0.5


def test_shuffle_headings_permutes_within_animals():
    df = walk(5, 40)
    h = df["direction"].to_numpy()
    out = shuffle_headings(h, steps_of(df), np.random.default_rng(1))
    assert not np.allclose(out, h)
    for a in df["animal"].unique():
        m = (df["animal"] == a).to_numpy()
        assert np.allclose(np.sort(out[m]), np.sort(h[m]))


def test_shuffle_turns_keeps_each_animals_turns_and_chain_starts():
    df = walk(5, 40, gap=True)
    h = df["direction"].to_numpy()
    out = shuffle_turns(h, steps_of(df), np.random.default_rng(1))
    i, j = steps_of(df).pairs()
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
    df = walk(kappa=20.0)
    h = df["direction"].to_numpy()
    nulls = turning_angle_nulls(h, steps_of(df), n_permutations=20)
    assert abs(nulls["turns"][0]) < 0.05
    assert -0.6 < nulls["headings"][0] < -0.4
    r = turning_angle_correlation(h, steps_of(df), n_boot=20)[0]
    assert nulls["headings"][1] - 0.05 < r < nulls["headings"][2] + 0.05


def test_a_missing_position_is_refused():
    with pytest.raises(ValueError, match="no position"):
        Steps(["a", "a"], position=[0, np.nan])
