#!/usr/bin/env python3
"""Write panel f's model comparison from the locust notebook's saved output.

Reads the printed PSIS leave-one-individual-out table of
``notebooks/locust_density_order/locust_density_order.ipynb`` (the cell that calls
``posthoc.loio_comparison``) and writes
``notebooks/assets/locust_density_order/psis_loio_selection.json``. The
values are parsed from the notebook's stored output, not recomputed.
"""
import argparse
import hashlib
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NOTEBOOK = ROOT / "notebooks/locust_density_order/locust_density_order.ipynb"
OUT = ROOT / "notebooks/assets/locust_density_order/psis_loio_selection.json"
NUM = r"(-?\d+\.\d+)"
ROW = re.compile(r"^\s*(.+?)\s+" + r"\s+".join([NUM] * 5) + r"\s+(\d+)\s+(.+?)\s*$")


def extract(data):
    notebook = json.loads(data)
    matches = []
    for index, cell in enumerate(notebook["cells"]):
        if "posthoc.loio_comparison(" not in "".join(cell["source"]):
            continue
        text = "".join("".join(o.get("text", [])) for o in cell.get("outputs", []))
        rows = []
        for line in text.splitlines():
            m = ROW.match(line)
            if m:
                name, elpd, se, delta, se_delta, kmax, n_high, best = m.groups()
                rows.append(dict(name=name, elpd=float(elpd), elpd_se=float(se),
                                 delta=float(delta), se=float(se_delta),
                                 pareto_k_max=float(kmax), n_k_over_0_7=int(n_high),
                                 best=best, has_order="Order" in name))
        matches.append((index, rows))
    if len(matches) != 1 or len(matches[0][1]) != 5:
        raise ValueError("Expected one five-model PSIS-LOIO table in the notebook output")
    index, rows = matches[0]
    return {"source_repository": "jgraving/unwrap",
            "source_path": "notebooks/locust_density_order/locust_density_order.ipynb",
            "source_sha256": hashlib.sha256(data).hexdigest(), "cell_index": index,
            "basis": ("PSIS leave-one-individual-out (unwrap.inference.loo_group_marginal) "
                      "from one gated Bambi fit per specification of the step-level "
                      "hierarchical model (444 individuals, 23,740 headings). Each held-out "
                      "individual's concentration random intercept is integrated over "
                      "N(0, sigma^2) by adaptive quadrature around each draw's and individual's "
                      "mode. se is the SE of "
                      "the ELPD difference, paired across individuals. n_k_over_0_7 counts "
                      "individuals whose PSIS score is unreliable (Pareto k > 0.7)."),
            "recompute": "locust_density_order.fit.fit_candidates + posthoc.loio_comparison (seed 123)",
            "models": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--notebook", type=Path, default=NOTEBOOK)
    parser.add_argument("--output", type=Path, default=OUT)
    args = parser.parse_args()
    data = args.notebook.read_bytes()
    obj = extract(data)
    obj["source_revision"] = subprocess.run(
        ["git", "log", "-1", "--format=%H", "--", str(args.notebook)], cwd=ROOT,
        capture_output=True, text=True).stdout.strip() or None
    args.output.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + "\n")
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
