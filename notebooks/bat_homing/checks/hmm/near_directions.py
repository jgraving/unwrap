"""The two nearby mean directions of bat 7586 in the HMM.

    python near_directions.py --fits fits --out results

``direction_modes.py`` looks for directions far from the most probable one. This bat has
two plausible directions close together, and chains rarely move between them. Writes
``near_directions.csv``: for each coding of the treatments, the two peaks of the posterior
of the bat's direction (histogram with bins of 5 degrees), the lowest bin between them,
and the share of the draws on the far side of it.
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

import numpy as np
import pandas as pd

from bat_homing.checks.hmm import model as m
from bat_homing.checks.hmm.group_loo import stacked
from bat_homing.checks.hmm.steps import CODINGS, load_design

INDIVIDUAL, BIN = "7586", 5

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fits", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--data-root", type=Path, help="unwrap-data checkout (default: download the tracks)")
    args = parser.parse_args()
    design, rows = load_design(args.data_root), []
    individual = list(design.tags).index(INDIVIDUAL)
    for coding in CODINGS:
        draws, _ = stacked(args.fits / f"hmm_{coding}.nc")
        direction = np.rad2deg(np.angle(np.exp(1j * m.individual_parameters(draws, design, coding, True)["mu"][:, individual])))
        count, edges = np.histogram(direction, np.arange(-180, 181, BIN))
        centre = edges[:-1] + BIN / 2
        top = count.argmax()
        peaks = [k for k in range(1, len(count) - 1) if count[k] >= max(count[k - 1], count[k + 1])
                 and abs(k - top) > 2 and count[k] > 0]
        second = max(peaks, key=count.__getitem__)
        between = range(min(top, second), max(top, second) + 1)
        low = min(between, key=count.__getitem__)
        far = direction < centre[low] if second < top else direction > centre[low]
        rows.append({"coding": coding, "peak_deg": centre[top], "second_peak_deg": centre[second],
                     "lowest_between_deg": centre[low], "share_second": far.mean().round(3)})
    table = pd.DataFrame(rows)
    table.to_csv(args.out / "near_directions.csv", index=False)
    print(table.to_string(index=False))
