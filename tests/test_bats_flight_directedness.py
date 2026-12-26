"""``bat_homing.figures.bout_onset`` (where a flight's first goalward bout starts)
and ``population_directedness`` (the treatment curves), and the values of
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

RUN = figures.source.BOUT_STEPS


def test_onset_is_the_start_of_the_first_goalward_bout():
    n = RUN + 6
    headings, usable, gaps = np.zeros(n), np.ones(n, bool), np.zeros(n, bool)
    scores = np.zeros((n, 5))
    scores[3:] = 0.9
    indices, kind = figures.bout_onset(scores, headings, usable, gaps)
    assert list(indices) == [3, 3, 3] and kind == "bout_onset"
    scores[:] = 0.9
    assert figures.bout_onset(scores, headings, usable, gaps)[1] == "flight_start"
    assert figures.bout_onset(scores, headings + np.pi, usable, gaps) is None  # away from the goal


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


def test_values_are_raw_and_only_the_onset_is_smoothed():
    """One step away from the goal shows in the heatmap, and does not end the bout."""
    n, turn = 2 * RUN, 6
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
    (_, *onset, kind), = onsets[1]
    assert kind == "flight_start"
    np.testing.assert_allclose(onset, (n - 1) * figures.source.STEP_LENGTH_M / 1000)
