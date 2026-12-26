"""``bat_homing.treatment_plots.total_then_treatments`` (the row order of the ELPD
differences)."""
from pathlib import Path
import sys

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

from bat_homing.treatment_plots import total_then_treatments  # noqa: E402


def test_the_total_comes_before_the_treatments():
    delta = pd.DataFrame({"row_type": ["treatment", "treatment", "total"],
                          "treatment": ["b", "a", None], "label": ["B", "A", "Total"]})
    rows, order = total_then_treatments(delta)
    assert list(rows["label"]) == ["Total", "A", "B"] and order == ["a", "b"]
    rows, _ = total_then_treatments(delta, ["b", "a"])
    assert list(rows["label"]) == ["Total", "B", "A"]
