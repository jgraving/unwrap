"""The zebra model ladder: each model adds one predictor to the one before.

Checks the formulas, cache codes, panel e labels and pinned fit hashes agree.
No data and no sampling.
"""
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "notebooks"))

zp = pytest.importorskip("zebra_group_escape.posthoc")
zplots = pytest.importorskip("zebra_group_escape.plots")
zfig = pytest.importorskip("zebra_group_escape.figures")

LADDER = ["Approach only", "Self", "+ neighbor speed", "+ others' motion", "+ neighbor alignment"]


def test_ladder_order_and_terms():
    assert list(zp.MODELS) == LADDER
    terms = [zp.MODEL_TERMS[m] for m in LADDER]
    assert terms[0] == [] and terms[1] == ["SpeedZ"]
    for prev, nxt in zip(terms, terms[1:]):
        assert nxt[:len(prev)] == prev and len(nxt) == len(prev) + 1
    assert [t[-1] for t in terms[1:]] == [
        "SpeedZ", "NeighborSpeedZ", "DistanceZ", "AlignmentZ"]


def test_ladder_formulas_add_one_term():
    assert zp.MODELS["Approach only"][2] == "Approach + (1 + Approach | Track)"
    for name in LADDER[1:]:
        kappa = zp.MODELS[name][2]
        for term in zp.MODEL_TERMS[name]:
            assert term in kappa
        assert "SpeedSq" not in kappa
        assert "SpeedSq" in zp.MODEL_VARIANTS[f"{name} (quadratic speed)"][2]


def test_cache_codes_and_labels():
    codes = [zp.CACHE_CODES[m] for m in LADDER]
    assert codes == ["M4", "M0", "M3", "M1", "M2"]
    assert len(set(zp.CACHE_CODES.values())) == len(zp.CACHE_CODES)
    assert [zplots.MODEL_LABELS[m] for m in LADDER] == [
        "Approach only", "+ Focal speed", "+ Neighbor speed", "+ Neighbor distance",
        "+ Neighbor alignment"]


def test_every_fit_is_pinned():
    for code in (zp.CACHE_CODES[m] for m in LADDER):
        for ext in ("nc", "meta.json"):
            name = f"{zfig.GROUP_FIT_PREFIX}_{code}.{ext}"
            assert len(zfig.GROUP_FIT_HASHES[name]) == 64
    assert len(zfig.GROUP_FIT_M3_REVISION) == 40
