"""The zebra predictive check of the mean direction, on made-up replicates."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))

from zebra_group_escape import ppc  # noqa: E402


@pytest.mark.parametrize("by", ["alignment", "group_direction"])
def test_direction_check_averages_the_steps_of_each_replicate(monkeypatch, by):
    rng = np.random.default_rng(0)
    df = pd.DataFrame({"Track": np.repeat(["a", "b"], 40), "Approach": np.tile([0.0, 1.0], 40),
                       "GroupHeading": rng.uniform(-3, 3, 80),
                       "GroupAlignment": rng.uniform(0, 1, 80),
                       "RelHeading": rng.normal(0, 0.2, 80)})
    # each replicate turns every step by the same angle, and the steps after
    # the approach by 1 more, across the seam
    turn = np.linspace(2.0, 2.4, 41)
    replicates = np.angle(np.exp(1j * (turn[:, None] + df["Approach"].to_numpy())))
    monkeypatch.setattr(ppc, "_simulate_rel_heading", lambda *_: replicates)
    monkeypatch.setattr(ppc, "_track_draws", lambda *_: (None, ["a", "b"]))
    pop, indiv = ppc.ppc_direction_stats(None, df, by=by, n_boot=20, n_bins=2)
    assert len(pop) == 4 and len(indiv) == 4
    for table in (pop, indiv):
        expected = np.where(table["Condition"] == "pre-approach", 2.2, 3.2)
        difference = np.radians(table["ppc_mean"]) - expected
        np.testing.assert_allclose(np.angle(np.exp(1j * difference)), 0, atol=1e-9)
        width = np.radians(table["ppc_high"] - table["ppc_low"])
        assert ((width > 0.3) & (width <= 0.4 + 1e-9)).all()
