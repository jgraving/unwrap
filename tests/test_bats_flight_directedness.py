"""The change point of a flight (``onset_probability``, ``onset_peaks``), ``population_directedness`` (the treatment curves), and the values of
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
    assert posthoc.main_onset(posthoc.onset_peaks(probability)) == 10
    never = posthoc.onset_probability(-np.ones((30, 5)), usable)
    assert posthoc.onset_peaks(never) == []


def test_onset_peaks_are_separate_parts_of_the_region():
    probability = np.array([0.05, 0.0, 0.3, 0.6, 0.05, 0.0])
    (step, first, last, total), = posthoc.onset_peaks(probability)
    assert (step, first, last) == (3, 2, 3)
    np.testing.assert_allclose(total, 0.9)
    # Two peaks, with half of the probability on "never directed".
    probability = np.array([0.1, 0.15, 0.01, 0.01, 0.2, 0.03, 0.5])
    peaks = posthoc.onset_peaks(probability, min_gap=2)
    assert [peak[:3] for peak in peaks] == [(1, 0, 1), (4, 4, 4)]
    np.testing.assert_allclose([peak[3] for peak in peaks], [0.5, 0.4])
    assert posthoc.main_onset(peaks) == 1               # more probable as a whole
    (step, first, last, _), = posthoc.onset_peaks(probability, min_gap=3)
    assert (step, first, last) == (4, 0, 4)             # too close to be two peaks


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
    (_, onset, start, end, _, kind), = onsets[1]
    assert kind == "flight_start"
    np.testing.assert_allclose(onset, (n - 1) * figures.source.STEP_LENGTH_M / 1000)
    assert start > onset > end


def test_onset_table_and_summary_describe_each_peak():
    n = 40
    flight = pd.DataFrame({"treatment": 1, "treatmentName": "Control"}, index=range(n))
    log_ratio = np.repeat(np.r_[-np.ones(10), np.ones(30)][:, None], 4, axis=1)
    usable = np.ones(n, bool)
    probability = posthoc.onset_probability(log_ratio, usable)
    peaks = posthoc.onset_peaks(probability)
    onsets = {7: posthoc.describe_onset(flight, usable, log_ratio, probability, peaks)}
    assert onsets[7]["cumulative"][0].argmin() == 9          # the last undirected step
    table = posthoc.onset_table(onsets)
    np.testing.assert_allclose(table["Onset (km remaining)"], 29 * 0.02)
    summary = posthoc.onset_summary(onsets).loc["Control"]
    assert summary["Bats"] == 1 and summary["Bats with more than one peak"] == 0
    assert summary["Directed from the first step"] == 0
    np.testing.assert_allclose(summary["Highest"], 10 * 0.02)
