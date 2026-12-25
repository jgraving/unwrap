"""tools/refit_locusts.py names fits, notebook cells and scripts that exist."""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("refit_locusts", ROOT / "tools/refit_locusts.py")
refit = importlib.util.module_from_spec(spec)
sys.modules["refit_locusts"] = refit
spec.loader.exec_module(refit)

ALL = [job for jobs in refit.JOBS.values() for job in jobs()]


def test_names_are_unique():
    assert len({job.name for job in ALL}) == len(ALL)


@pytest.mark.parametrize("job", ALL, ids=lambda job: job.name)
def test_job_refers_to_existing_files_and_cells(job):
    assert (ROOT / job.command[1]).is_file()
    if "run_notebook_cells.R" in job.command[1]:
        cells = {c["id"]: c["cell_type"] for c in json.loads(
            (ROOT / job.command[2]).read_text(encoding="utf-8"))["cells"]}
        wanted = [c for c in job.command[3:] if not c.startswith("--eval=")]
        assert wanted and all(cells.get(c) == "code" for c in wanted)
    elif "correlated_steps" in job.command[1] and job.language == "python":
        sys.path.insert(0, str(ROOT / "notebooks"))
        from correlated_steps import models

        assert job.name in models.REFITS


def test_every_thinned_locust_refit_is_listed():
    sys.path.insert(0, str(ROOT / "notebooks"))
    from correlated_steps import models

    assert {n for n, r in models.REFITS.items() if r.study.startswith("locust")} <= {
        job.name for job in ALL}


def test_every_order_density_fit_is_listed():
    sys.path.insert(0, str(ROOT / "notebooks"))
    from locust_marching import fit

    listed = {job.name for job in ALL if "locust_marching/fit.py" in job.command[1]}
    assert listed == {name for names in fit.KINDS.values() for name in names}


def test_python_fits_read_the_given_data():
    for job in ALL:
        command = refit.command(job, Path("/data"))
        if job.language == "python":
            root = Path("/data") if "locust_decision" in job.command[1] else Path("/data/unwrap-data")
            assert command[-2:] == ("--data-root", str(root))


def test_notebook_fits_build_their_step_table_first():
    for job in ALL:
        if "run_notebook_cells.R" in job.command[1]:
            cells = {c["id"]: "".join(c["source"]) for c in json.loads(
                (ROOT / job.command[2]).read_text(encoding="utf-8"))["cells"]}
            code = "\n".join(cells.get(c, "") for c in job.command[3:])
            table = "df <- locust_decision_steps(raw)" if "decision" in job.command[2] else (
                "data <- locust_fit_table(merged_df)")
            assert table in code and code.index(table) < code.index("unwrap_brms_fit(" if (
                "unwrap_brms_fit(" in code) else "fit_direction_agreement_candidates(")
