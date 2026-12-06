"""Runs the R fit-cache checks (tests/r/test_fit_cache.R) when Rscript
and the digest package are available; skips otherwise."""
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RSCRIPT = shutil.which("Rscript")


def _has_digest() -> bool:
    res = subprocess.run(
        [RSCRIPT, "-e", "quit(status = !requireNamespace('digest', quietly = TRUE))"],
        capture_output=True)
    return res.returncode == 0


@pytest.mark.skipif(RSCRIPT is None, reason="Rscript not installed")
def test_r_fit_cache_data_hash():
    if not _has_digest():
        pytest.skip("R package digest not installed")
    res = subprocess.run([RSCRIPT, "tests/r/test_fit_cache.R"], cwd=ROOT,
                         capture_output=True, text=True)
    assert res.returncode == 0, res.stdout + res.stderr
    assert "all fit-cache data-hash checks passed" in res.stdout
