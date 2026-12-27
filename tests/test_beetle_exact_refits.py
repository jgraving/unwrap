"""The exact leave-one-beetle-out refits (``checks/exact_loio.py``)."""
import importlib.util
import sys
from pathlib import Path

import arviz as az
import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "notebooks"))
SPEC = importlib.util.spec_from_file_location(
    "exact_loio", ROOT / "notebooks" / "beetle_light_pollution" / "checks" / "exact_loio.py")
exact = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(exact)

BEETLES = pd.DataFrame({"HeadingRadians": [0.1, 0.2, 0.3], "Light": [0, 1, 0],
                        "Individual": pd.Categorical(["1", "2", "3"])})


def draws(angles, divergences=0):
    rng = np.random.default_rng(1)
    diverging = np.zeros((4, 1000), bool)
    diverging[0, :divergences] = True
    return az.from_dict({"posterior": {name: rng.normal(size=(4, 1000)) for name in angles},
                         "sample_stats": {"diverging": diverging}})


def test_every_compared_model_can_be_refitted():
    from beetle_light_pollution import figures

    assert {k: v[0] for k, v in exact.MODELS.items()} == dict(figures.GROUP_LOO_MODELS)


@pytest.mark.parametrize("divergences, attempts, passed",
                         [([0], 1, True), ([3, 0], 2, True), ([3, 2], 2, False)])
def test_a_failed_refit_is_repeated_once(divergences, attempts, passed):
    calls = []

    def fit_model(table, **settings):
        calls.append((table, settings))
        return draws(exact.MODELS["pooled"][3], divergences[len(calls) - 1])

    _, checks = exact.refit_without("pooled", "3", BEETLES, fit_model=fit_model)
    assert len(calls) == len(checks) == attempts
    assert checks[-1]["passed"] == passed
    assert calls[0][0]["Individual"].cat.categories.tolist() == ["1", "2"]
    if attempts == 2:
        assert calls[1][1]["draws"] == 2 * calls[0][1]["draws"]
        assert calls[1][1]["random_seed"] != calls[0][1]["random_seed"]


def test_a_refit_replaces_only_the_score_of_its_beetle(monkeypatch):
    from unwrap.loo import GroupLOO

    from beetle_light_pollution import posthoc

    seen = {}

    def held_out_elpd(idata, held_out, *, baseline):
        seen[idata] = (held_out["Individual"].astype(str).tolist(), baseline)
        return -5.0

    monkeypatch.setattr(posthoc, "held_out_elpd", held_out_elpd)
    psis = {name: GroupLOO([-1.0, -2.0, -3.0], [0.1, 0.8, 0.2], ["1", "2", "3"], None, None, 0.7)
            for name in ("Pooled per treatment", "No treatment")}
    scores = posthoc.exact_scores(psis, {("No treatment", "2"): "refit"}, BEETLES)
    assert seen == {"refit": (["2"], True)}
    assert scores["No treatment"].elpd_i.tolist() == [-1, -5, -3]
    assert scores["Pooled per treatment"].elpd_i.tolist() == [-1, -2, -3]
    assert psis["No treatment"].elpd_i.tolist() == [-1, -2, -3]
    assert scores["No treatment"].pareto_k.tolist() == [0.1, 0.8, 0.2]


def test_every_pinned_refit_has_a_hash():
    from beetle_light_pollution import figures, fit

    assert set(fit.REFITS.values()) == set(fit.REFITS_PIN_SHA256)
    assert {name for name, _ in fit.REFITS} <= {label for _, label in figures.GROUP_LOO_MODELS}
