"""Refit the locust models of the paper, in Python and R, with one command.

    python tools/refit_locusts.py direction-choice --out DIR --data-root DIR [--jobs 2] --run

Without ``--run`` it only checks the inputs and prints the fits. It then

1. checks that the checkout has no uncommitted changes and that the step table
   has the expected number of steps and locusts (:data:`EXPECTED_STEPS`);
2. samples each fit in its own process, ``--jobs`` at a time with four cores
   each, and saves it in ``DIR/python`` or ``DIR/r`` (new fit caches, so no
   older fit can be loaded);
3. writes one log per fit in ``DIR/logs`` and a table of the results in
   ``DIR/results.json``.

Run it again to continue: a saved fit is loaded and checked, not sampled again.
``--language`` and ``--only`` split the fits over machines. ``DATA_ROOT`` is the
folder that holds the ``unwrap-data`` checkout.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

#: Steps and locusts of each study's table. The order and density table has the
#: 16 recordings that were missing from unwrap-data until December 2026
#: (``density_order/XY_part_00010`` to ``00013``).
EXPECTED_STEPS = {"direction-choice": (2383, 51), "order-density": (19015, 454)}

DECISION_R = "notebooks_r/locust_decision/locust_decision.ipynb"
#: The notebook's setup, data and mixture cells, and those of the one-direction
#: model. The last cell of each fit also checks its convergence.
DECISION_SETUP = ("locust-r-002", "locust-r-004", "locust-r-005", "locust-r-008", "locust-r-012",
                  "locust-r-013")
DECISION_GRID = ("--eval=animal_grid <- data.frame(animal = factor(levels(df$animal), "
                 "levels = levels(df$animal)))")
MARCHING_R = "notebooks_r/locust_marching/locust_marching.ipynb"
MARCHING_SETUP = tuple(f"locust-density-order-{n}" for n in ("02", "03", "05", "07", "08"))


@dataclass(frozen=True)
class Job:
    name: str
    language: str
    command: tuple


def r_cells(notebook, *cells):
    return ("Rscript", "tools/run_notebook_cells.R", notebook, *cells)


def thinned(language, *names):
    script = f"notebooks{'_r' if language == 'r' else ''}/correlated_steps/fit."
    if language == "r":
        return [Job(n, "r", ("Rscript", script + "R", n)) for n in names]
    return [Job(n, "python", (sys.executable, script + "py", "--only", n)) for n in names]


def direction_choice_jobs():
    python = [Job(f"locust_direction_{kind}", "python",
                  (sys.executable, "notebooks/locust_decision/fit.py", "--only", kind))
              for kind in ("bimodal", "unimodal")]
    r = [Job("locust_mix_bimodal", "r", r_cells(DECISION_R, *DECISION_SETUP, "locust-r-017",
                                                "locust-r-019", "locust-r-020")),
         Job("locust_mix_unimodal", "r", r_cells(DECISION_R, *DECISION_SETUP, DECISION_GRID,
                                                 "locust-r-023", "locust-r-025"))]
    return (python + r + thinned("python", "hac_locust_direction_bimodal_every2")
            + thinned("r", "hac_r_locust_direction_bimodal_every2"))


def order_density_jobs():
    terms = ("intercept", "t_density", "t_order", "t_densitypt_order", "t_densityxt_order")
    study = "locust_density_"
    names = ([f"{study}individual_direction_by_order", f"{study}individual_direction"]
             + [f"{study}direction_agreement_{t}{suffix}" for suffix in ("", "_integrated")
                for t in reversed(terms)] + [f"{study}mean_direction"])  # slowest first
    python = [Job(name, "python",
                  (sys.executable, "notebooks/locust_marching/fit.py", "--only", name))
              for name in names]
    r = [Job("locust_d_mean_direction", "r",
             r_cells(MARCHING_R, *MARCHING_SETUP, "mean-direction-table", "mean-direction-fit"))]
    # one process per candidate
    r += [Job(f"locust_d_own_direction_candidate_{i}", "r",
              r_cells(MARCHING_R, *MARCHING_SETUP, "mean-direction-table", "full-model-program",
                      f"--eval=candidate_rhs <- candidate_rhs[{i}]", "full-model-fits"))
          for i in range(1, 6)]
    full = "hac_locust_density_own_direction_"
    return (python + r
            + thinned("python", *(f"{full}{t}_integrated_every3" for t in terms),
                      f"{full}t_densityxt_order_integrated_every2",
                      f"{full}t_densityxt_order_integrated_every2_other")
            + thinned("r", *(f"hac_r_locust_density_own_direction_{t}_every3" for t in terms),
                      "hac_r_locust_density_own_direction_every2",
                      "hac_r_locust_density_own_direction_every2_other"))


JOBS = {"direction-choice": direction_choice_jobs, "order-density": order_density_jobs}


def check_checkout():
    """The commit of a checkout without uncommitted changes."""
    status = subprocess.run(["git", "status", "--porcelain", "--untracked-files=no"], cwd=ROOT,
                            check=True, capture_output=True, text=True).stdout
    if status.strip():
        raise SystemExit("commit or remove these changes first:\n" + status)
    return subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, check=True,
                          capture_output=True, text=True).stdout.strip()


def check_steps(study, data_root):
    """Stop unless the study's step table has the expected size."""
    expected = EXPECTED_STEPS[study]
    sys.path[:0] = [str(ROOT), str(ROOT / "notebooks")]
    if study == "direction-choice":
        from locust_decision import fit
    else:
        from locust_marching import fit
    df = fit.load_steps(study_root(fit.__file__, data_root))
    found = (len(df), df["animal_id"].nunique())
    if found != expected:
        raise SystemExit(f"{study}: {found[0]} steps from {found[1]} locusts, expected "
                         f"{expected[0]} from {expected[1]}")
    return found


def environment(out, data_root):
    # PYTHONPATH: this checkout's unwrap, whichever one is installed
    env = {**os.environ, "PYTHONPATH": str(ROOT), "UNWRAP_PY_FIT_CACHE": "1", "UNWRAP_R_FIT_CACHE": "1",
           "UNWRAP_PY_FIT_CACHE_DIR": str(out / "python"),
           "UNWRAP_R_FIT_CACHE_DIR": str(out / "r"),
           # the chains run in parallel, so each needs one thread
           "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    return ({**env, "UNWRAP_DATA_ROOT": str(data_root)},
            # R reads the checkout itself, Python the folder that holds it
            {**env, "UNWRAP_DATA_ROOT": str(data_root / "unwrap-data")})


def study_root(script, data_root):
    """What ``--data-root`` of a Python fit script means: the direction choice
    study takes the folder that holds the checkout, the others the checkout."""
    return data_root if "locust_decision" in script else data_root / "unwrap-data"


def command(job, data_root):
    """The job's command, with the data named explicitly for the Python scripts,
    which would otherwise use the copy in the user's cache."""
    if job.language == "r":
        return job.command
    return (*job.command, "--data-root", str(study_root(job.command[1], data_root)))


def run_job(job, out, environments, data_root):
    log = out / "logs" / f"{job.name.replace(' ', '_')}.log"
    start = time.time()
    print(f"start  {job.name}", flush=True)
    with open(log, "a") as stream:
        code = subprocess.run(command(job, data_root), cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT,
                              env=environments[job.language == "r"]).returncode
    minutes = round((time.time() - start) / 60, 1)
    print(f"{'done  ' if code == 0 else 'FAILED'} {job.name}: {minutes} min, {log}", flush=True)
    return {"fit": job.name, "language": job.language, "exit_code": code, "minutes": minutes,
            "log": str(log)}


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Refit the locust models of the paper.")
    parser.add_argument("study", choices=JOBS)
    parser.add_argument("--out", type=Path, required=True, help="folder for the fits and logs")
    parser.add_argument("--data-root", type=Path, required=True,
                        help="folder that holds the unwrap-data checkout")
    parser.add_argument("--jobs", type=int, default=1, help="fits at a time, four cores each")
    parser.add_argument("--language", choices=("python", "r"))
    parser.add_argument("--only", nargs="+", metavar="FIT")
    parser.add_argument("--run", action="store_true", help="sample the fits")
    args = parser.parse_args(argv)

    jobs = [j for j in JOBS[args.study]() if args.language in (None, j.language)]
    if args.only:
        unknown = set(args.only) - {j.name for j in jobs}
        if unknown:
            parser.error(f"unknown fits: {sorted(unknown)}")
        jobs = [j for j in jobs if j.name in args.only]
    out, data_root = args.out.resolve(), args.data_root.resolve()
    if not (data_root / "unwrap-data").is_dir():
        parser.error(f"no unwrap-data checkout in {data_root}")
    commit = check_checkout()
    steps, locusts = check_steps(args.study, data_root)
    print(f"{args.study}: {steps} steps from {locusts} locusts, commit {commit[:10]}")
    for job in jobs:
        print(f"  {job.name} ({job.language})")
    if not args.run:
        print("Nothing sampled; add --run.")
        return 0

    for folder in ("python", "r", "logs"):
        (out / folder).mkdir(parents=True, exist_ok=True)
    marker = out / "commit.txt"
    if marker.exists() and marker.read_text().strip() != commit:
        raise SystemExit(f"{out} holds fits of commit {marker.read_text().strip()}, "
                         "use another folder")
    marker.write_text(commit + "\n")
    environments = environment(out, data_root)
    with ThreadPoolExecutor(args.jobs) as pool:
        results = list(pool.map(lambda job: run_job(job, out, environments, data_root), jobs))
    path = out / "results.json"
    earlier = json.loads(path.read_text()) if path.exists() else []
    names = {r["fit"] for r in results}
    path.write_text(json.dumps([r for r in earlier if r["fit"] not in names] + results, indent=1))
    return int(any(r["exit_code"] for r in results))


if __name__ == "__main__":
    raise SystemExit(main())
