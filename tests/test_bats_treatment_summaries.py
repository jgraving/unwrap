"""``bat_homing.treatment_plots.total_then_treatments`` (the row order of the ELPD
differences), and the scores of a new bat in ``checks/results/``."""
import json
from pathlib import Path
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "notebooks"))

from bat_homing.treatment_plots import total_then_treatments  # noqa: E402


def test_the_total_comes_before_the_treatments():
    delta = pd.DataFrame({"row_type": ["treatment", "treatment", "total"],
                          "treatment": ["b", "a", None], "label": ["B", "A", "Total"]})
    rows, order = total_then_treatments(delta)
    assert list(rows["label"]) == ["Total", "A", "B"] and order == ["a", "b"]
    rows, _ = total_then_treatments(delta, ["b", "a"])
    assert list(rows["label"]) == ["Total", "B", "A"]


def test_the_scores_of_the_r_notebook_are_those_of_the_paper_figure():
    """The R notebook reads the leave-one-individual-out score of each bat from
    ``checks/results/treatment_loio.csv``."""
    scores = pd.read_csv(ROOT / "notebooks/bat_homing/checks/results/treatment_loio.csv")
    review = json.loads((ROOT / "assets/goldshtein-bats-layout-review/bat_layout_review.json")
                        .read_text(encoding="utf-8"))["loio_treatment_codings"]
    for column, coding in (("all", "full"), ("eyes", "pooled"), ("none", "null")):
        difference = scores[f"elpd_{column}"] - scores["elpd_eyes"]
        assert abs(scores[f"elpd_{column}"].sum() - review[coding]["elpd"]) < 0.01
        assert abs(difference.sum() - review[coding]["delta_elpd"]) < 0.01
        assert abs(scores[f"pareto_k_{column}"].max() - review[coding]["max_pareto_k"]) < 1e-3
