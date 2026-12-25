"""``bat_homing.summaries.treatment_coefficients`` (the plotted coefficients) and
``bat_homing.treatment_plots.total_then_treatments`` (the row order of the ELPD
differences)."""
from pathlib import Path
from types import SimpleNamespace
import sys

import numpy as np
import pandas as pd
import pytest
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

from bat_homing.summaries import treatment_coefficients  # noqa: E402
from bat_homing.treatment_plots import total_then_treatments  # noqa: E402

DRAWS = ("chain", "draw")
TREATMENTS = pd.DataFrame({"treatment": pd.Categorical([1, 2, 3])})


def fit(**variables):
    return SimpleNamespace(posterior=xr.Dataset(variables, coords={"level": [2, 3]}))


def test_direction_coefficients_are_summarized_on_the_circle():
    rng = np.random.default_rng(0)
    around_180 = np.pi + rng.normal(0, 0.2, (2, 200))
    effects = np.stack([around_180, around_180 - np.pi], axis=-1)
    table = treatment_coefficients(
        fit(Intercept=(DRAWS, around_180), treatment=(DRAWS + ("level",), effects)), TREATMENTS)
    assert list(table["label"]) == ["Control (Intercept)", "2", "3"]
    np.testing.assert_allclose(np.abs(table["mu_mean"]), [np.pi, np.pi, 0], atol=0.05)
    assert table["mu_lo"][0] > 0 > table["mu_hi"][0]        # the interval crosses 180 degrees


def test_coefficients_that_the_model_leaves_out_are_missing():
    table = treatment_coefficients(fit(kappa_Intercept=(DRAWS, np.ones((2, 50)))), TREATMENTS)
    assert len(table) == 1
    assert table["mu_mean"].isna().all() and table["kappa_mean"][0] == 1
    with pytest.raises(ValueError, match="none of the coefficients"):
        treatment_coefficients(fit(), TREATMENTS)


def test_the_total_comes_before_the_treatments():
    delta = pd.DataFrame({"row_type": ["treatment", "treatment", "total"],
                          "treatment": ["b", "a", None], "label": ["B", "A", "Total"]})
    rows, order = total_then_treatments(delta)
    assert list(rows["label"]) == ["Total", "A", "B"] and order == ["a", "b"]
    rows, _ = total_then_treatments(delta, ["b", "a"])
    assert list(rows["label"]) == ["Total", "B", "A"]
