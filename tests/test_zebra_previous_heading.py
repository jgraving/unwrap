"""The zebra models with each zebra's own previous heading."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "notebooks"))
check = pytest.importorskip("zebra_group_escape.checks.previous_heading")
pytest.importorskip("bambi")


@pytest.fixture(scope="module")
def steps():
    rng = np.random.default_rng(3)
    n = 60
    df = pd.DataFrame({"Track": np.repeat(["a-1", "a-2", "a-10"], n // 3), "Approach": np.tile([0, 1], n // 2),
                       "Heading": rng.uniform(-3, 3, n), "GroupHeading": rng.uniform(-3, 3, n),
                       "OwnRel": rng.uniform(-3, 3, n)})
    for t in check.TERMS:
        df[t] = rng.normal(size=n)
    return df


def test_without_the_previous_heading_it_is_the_model_of_the_study(steps):
    from zebra_group_escape import models

    study = models.build_model("+ neighbor alignment", steps)
    study.build()
    study = study.backend.model
    ours = check.build_model(steps, own=False)
    point = study.initial_point()
    assert set(point) == set(ours.initial_point())
    rng = np.random.default_rng(0)
    a, b = study.compile_logp(), ours.compile_logp()
    for _ in range(3):
        point = {k: np.asarray(v + rng.normal(0, 0.3, np.shape(v))) for k, v in point.items()}
        assert a(point) == pytest.approx(b(point), rel=1e-9)


def test_weights_of_zero_and_one_give_the_two_directions():
    own = np.array([-2.0, 0.5, 3.0])
    assert check.turn_toward_own(0.0, own) == pytest.approx([0, 0, 0])
    assert check.turn_toward_own(1.0, own) == pytest.approx(own)
    assert check.turn_toward_own(0.5, own) == pytest.approx(own / 2)
