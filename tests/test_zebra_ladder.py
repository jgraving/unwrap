"""The zebra model ladder: each model adds one predictor to the one before.

Checks the formulas, cache codes, panel e labels and pinned fit hashes agree.
No data and no sampling.
"""
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "notebooks"))

models = pytest.importorskip("zebra_group_escape.models")
modelslots = pytest.importorskip("zebra_group_escape.plots")
zfig = pytest.importorskip("zebra_group_escape.figures")
zfit = pytest.importorskip("zebra_group_escape.fit")
consensus = pytest.importorskip("zebra_group_escape.consensus")

LADDER = ["Approach only", "+ focal speed", "+ neighbor speed", "+ neighbor distance", "+ neighbor alignment"]


def test_ladder_order_and_terms():
    assert list(models.MODELS) == LADDER
    terms = [models.MODEL_TERMS[m] for m in LADDER]
    assert terms[0] == [] and terms[1] == ["SpeedZ"]
    for prev, nxt in zip(terms, terms[1:]):
        assert nxt[:len(prev)] == prev and len(nxt) == len(prev) + 1
    assert [t[-1] for t in terms[1:]] == [
        "SpeedZ", "NeighborSpeedZ", "DistanceZ", "AlignmentZ"]


def test_ladder_formulas_add_one_term():
    assert models.MODELS["Approach only"][2] == "Approach + (1 + Approach | Track)"
    for name in LADDER[1:]:
        kappa = models.MODELS[name][2]
        for term in models.MODEL_TERMS[name]:
            assert term in kappa
        assert "SpeedSq" not in kappa
        assert "SpeedSq" in models.MODEL_VARIANTS[f"{name} (quadratic speed)"][2]


def test_cache_codes_and_labels():
    codes = [models.CACHE_CODES[m] for m in LADDER]
    assert codes == ["M4", "M0", "M3", "M1", "M2"]
    assert len(set(models.CACHE_CODES.values())) == len(models.CACHE_CODES)
    assert [modelslots.MODEL_LABELS[m] for m in LADDER] == [
        "Approach only", "+ Focal speed", "+ Neighbor speed", "+ Neighbor distance",
        "+ Neighbor alignment"]


def test_every_fit_is_pinned():
    for code in (models.CACHE_CODES[m] for m in LADDER):
        for ext in ("nc", "meta.json"):
            assert len(zfit.PIN_SHA256[f"fit_cache/{zfit.CACHE_PREFIX}_{code}.{ext}"]) == 64


def test_every_reported_fit_is_pinned_and_labelled():
    for name, (file, _) in consensus.STUDY_FITS.items():
        assert len(zfig.GROUP_FIT_HASHES[f"zebra_consensus_{file}.nc"]) == 64
        assert name in modelslots.MODEL_LABELS
    assert list(consensus.model_table()["model"]) == list(consensus.STUDY_FITS)
    assert consensus.FULL == list(consensus.STUDY_FITS)[-1]
