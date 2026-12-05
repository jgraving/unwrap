"""Exact leave-one-animal-out with a per-fold convergence gate, folds run in parallel.
Settings: nuts-rs low-rank mass matrix, 4 chains x (1000 tune + 1000 draws), target_accept 0.9.
Gate (all 453 parameters): R-hat <= 1.01, bulk ESS >= 400, tail ESS >= 400, 0 divergences.
A failing fold is refit exactly once with a new seed and 2000 draws; if it still fails it is recorded as failed (ok: false).

Usage: python loio_gated.py [--workers N] [--specs 110,010,...]
Each worker runs one fold at a time with 4 chain threads, so N workers use about 4N cores
(default N = cores // 4). Results go to gated_<mask>.json; finished folds are skipped on restart."""
import argparse, json, multiprocessing as mp, os, subprocess, tempfile, time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
B = os.path.join(HERE, "locust_rs", "target", "release", "locust_rs")
DATA = os.path.join(HERE, "data.bin")
SPECS = [("Density × Order", "111"), ("Density + Order", "110"), ("Order", "010"),
         ("Density", "100"), ("Intercept-only", "000")]


def _fit(i, mask, seed, draws, out):
    env = dict(os.environ, LOCUST_MASK=mask, LOCUST_LOWRANK="1")
    r = json.loads(subprocess.run([B, "sample", DATA, "suff", str(i), "1000", str(draws), "4",
                                   str(seed), "0.9", out], capture_output=True, text=True,
                                  check=True, env=env).stdout)
    from gate import gate
    g = gate(out)
    g["div"] = sum(r["divergences"]); g["seconds"] = r["seconds"]
    g["ok"] = bool(g["ok"] and g["div"] == 0)
    return g


def run_fold(i, mask):
    from loio_lib import read_rust, marg_loglik
    fd, out = tempfile.mkstemp(suffix=".bin"); os.close(fd)
    try:
        g = _fit(i, mask, 1000 + i, 1000, out); attempt = 1
        if not g["ok"]:
            g = _fit(i, mask, 50000 + i, 2000, out); attempt = 2
        mvec = np.array([int(c) for c in mask], float)
        A = read_rust(out, 453).reshape(-1, 453); A[:, 1:4] *= mvec; A[:, 5:8] *= mvec
        ll = marg_loglik(A, i)
    finally:
        os.remove(out)
    return dict(animal=i, elpd=float(logsumexp(ll) - np.log(len(ll))), attempt=attempt,
                **{k: (v if isinstance(v, bool) else float(v)) for k, v in g.items()})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 4) // 4))
    ap.add_argument("--specs", default=",".join(m for _, m in SPECS))
    a = ap.parse_args()
    os.chdir(HERE)
    from loio_lib import G
    for name, mask in SPECS:
        if mask not in a.specs.split(","):
            continue
        fn = f"gated_{mask}.json"
        done = {r["animal"]: r for r in (json.load(open(fn)) if os.path.exists(fn) else [])}
        todo = [i for i in range(G) if i not in done]
        print(f"{name}: {len(done)} done, {len(todo)} to run, {a.workers} workers", flush=True)
        t0 = time.time()
        with ProcessPoolExecutor(a.workers, mp_context=mp.get_context("spawn")) as ex:
            futs = {ex.submit(run_fold, i, mask): i for i in todo}
            for n, f in enumerate(as_completed(futs), 1):
                r = f.result(); done[r["animal"]] = r
                tmp = fn + ".tmp"
                json.dump([done[k] for k in sorted(done)], open(tmp, "w")); os.replace(tmp, fn)
                if not r["ok"]:
                    print(f"  FOLD FAILED GATE: {r}", flush=True)
                if n % 25 == 0:
                    print(f"  {name} {len(done)}/{G} {round(time.time()-t0)} s", flush=True)
        res = [done[k] for k in sorted(done)]
        print(f"{name} DONE {round(time.time()-t0)} s, failed: {sum(not r['ok'] for r in res)}, "
              f"retried: {sum(r['attempt'] == 2 for r in res)}, elpd {sum(r['elpd'] for r in res):.2f}", flush=True)
    print("ALLDONE")


if __name__ == "__main__":
    main()
