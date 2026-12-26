"""The change point of a flight (``onset_probability``, ``summarize_onset``,
``flight_onset``), ``population_directedness`` (the treatment curves), and the values of
``flight_directedness``, as drawn by ``draw_directedness_panel``."""
from pathlib import Path
from types import SimpleNamespace
import sys

import numpy as np
import pandas as pd
import xarray as xr

from unwrap.mixture import directed_probability

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

from bat_homing import figures, posthoc  # noqa: E402


def test_onset_probability_matches_the_definition():
    """The likelihood of each split, multiplied out: undirected steps have a log ratio of 0."""
    log_ratio = np.random.default_rng(1).normal(size=(8, 3))
    usable = np.ones(8, bool)
    usable[4] = False
    likelihood = np.array([[np.exp(log_ratio[t:, s][usable[t:]].sum()) * usable[t] for s in range(3)]
                           for t in range(8)] + [[1.0] * 3])
    expected = (likelihood / likelihood.sum(axis=0)).mean(axis=1)
    np.testing.assert_allclose(posthoc.onset_probability(log_ratio, usable), expected)


def test_onset_follows_the_minimum_of_the_running_sum():
    log_ratio = np.repeat(np.r_[np.full(10, -2.0), np.full(20, 1.0)][:, None], 5, axis=1)
    usable = np.ones(30, bool)
    probability = posthoc.onset_probability(log_ratio, usable)
    assert np.argmax(probability) == np.argmin(np.cumsum(log_ratio[:, 0])) + 1 == 10
    step, _, kind = figures.flight_onset(log_ratio, usable)
    assert step == 10 and kind == "change_point"
    log_ratio[10] = -0.5                          # one step against does not move it far
    assert figures.flight_onset(log_ratio, usable)[0] == 11
    assert figures.flight_onset(np.ones((30, 5)), usable)[2] == "flight_start"
    assert figures.flight_onset(-np.ones((30, 5)), usable) is None  # never directed


def test_onset_region_has_one_piece_per_peak():
    onset, pieces = posthoc.summarize_onset(np.array([0.05, 0.0, 0.3, 0.6, 0.05, 0.0]))
    assert onset == 3 and [piece[:2] for piece in pieces] == [(2, 3)]
    # Two peaks, with half of the probability on "never directed".
    onset, pieces = posthoc.summarize_onset(np.array([0.1, 0.15, 0.01, 0.01, 0.2, 0.03, 0.5]))
    assert onset == 4 and [piece[:2] for piece in pieces] == [(0, 1), (4, 4)]
    np.testing.assert_allclose([piece[2] for piece in pieces], [0.5, 0.4])


def test_population_curve_weights_steps_and_drops_thin_bins():
    n_individuals = figures.POPULATION_MIN_TAGS
    counts = np.tile([10.0, 10.0], (n_individuals, 1))
    counts[0, 1] = 0                                     # one bat too few in the second bin
    sums = np.repeat(0.7 * counts[..., None], 20, axis=2)
    curve = figures.population_directedness(sums, counts, 200.0)
    np.testing.assert_allclose(curve["x_mid"], [-300, -100])
    assert np.isnan(curve["mean"][0])
    np.testing.assert_allclose([curve[k][1] for k in ("mean", "lo", "hi")], 0.7)
    assert list(curve["n_tags_by_x"]) == [n_individuals - 1, n_individuals]


def test_values_are_raw_and_the_onset_is_the_change_point():
    """A step away from the goal shows in the heatmap, and the onset stays at the start."""
    n, turn = 30, 6
    theta = np.zeros(n)
    theta[turn] = np.deg2rad(80)
    steps = pd.DataFrame({"tag": "a", "treatment": 1, "HeadingRadians": theta, "gap_before": 0})
    draws = xr.DataArray(np.ones((1, 4, n)), dims=("chain", "draw", "obs"))
    posterior = xr.Dataset({"mu": 0 * draws, "kappa": 3 * draws})
    route, heatmaps, onsets, _ = figures.flight_directedness(
        {"df_track": steps, "track_w_treat": steps,
         "idata_vmu": SimpleNamespace(posterior=posterior)}, posthoc, [1])
    raw = directed_probability(theta, 0.0, 3.0)
    np.testing.assert_allclose(heatmaps[1][0], raw)
    np.testing.assert_allclose(route, raw)
    assert raw[turn] < 0.5
    (_, onset, pieces, kind), = onsets[1]
    assert kind == "flight_start"
    np.testing.assert_allclose(onset, (n - 1) * figures.source.STEP_LENGTH_M / 1000)
    assert pieces[0, 0] > onset > pieces[0, 1]
