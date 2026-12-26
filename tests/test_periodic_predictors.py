"""The black bear example: predictors that repeat every day, and times on the clock."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

import periodic_not_circular_posthoc as posthoc  # noqa: E402
import periodic_not_circular_preprocess as preprocess  # noqa: E402


def test_only_the_harmonics_repeat_at_midnight():
    values = preprocess.hour_predictors([0, 24])
    for name in ("cos24", "sin24", "cos12", "sin12"):
        assert values[name][0] == pytest.approx(values[name][1])
    assert list(values["hour"]) == [-1, 1]


def test_times_are_averaged_on_the_clock():
    assert posthoc.time_text([23.0, 1.0], 0.9).startswith("00:00")
    assert posthoc.time_text([11.0, 13.0], 0.9).startswith("12:00")
    # a 12-hour cycle has its peak again 12 hours later
    assert posthoc.time_text([11.5, 0.5], 0.9, period=12).startswith("00:00")


def test_clock_stays_within_a_day():
    assert posthoc.clock(7.75) == "07:45"
    assert posthoc.clock(-0.5) == "23:30"
    assert posthoc.clock(23.9999) == "00:00"


def test_time_interval_crosses_midnight():
    hours = np.random.default_rng(1).normal(23.9, 0.5, 4000)
    mean, low, high = posthoc.time_text(hours, 0.9).replace("[", "").replace("]", "").replace(
        ",", "").split()
    assert mean.startswith("23:5") and low.startswith("23:0") and high.startswith("00:")
