"""The locust-decision figure records the data revision of a checked archive."""
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def figures():
    # the figure module imports the notebook stack (joblib through
    # unwrap.preprocess), which the minimum-dependencies job leaves out
    for module in ("matplotlib", "joblib"):
        pytest.importorskip(module)
    sys.path.insert(0, str(ROOT / "notebooks"))
    try:
        from locust_decision import figures
    finally:
        sys.path.remove(str(ROOT / "notebooks"))
    return figures


def test_checked_archive_revision(figures, tmp_path):
    assert figures._checked_archive_revision(tmp_path) is None
    (tmp_path / "checked-archive.json").write_text(json.dumps({"revision": "a" * 40}))
    assert figures._checked_archive_revision(tmp_path) == "a" * 40
    # no Git checkout there, so the provenance falls back to the stamp
    assert figures._git_revision(tmp_path / "unwrap-data") is None
