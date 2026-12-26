"""Is one switch from undirected to directed flight enough to describe a bat?

The onset of directed flight in the paper figure is a change point: the best
split of a flight into undirected steps, then directed steps
(``bat_homing.directedness.onset_probability``). This check looks for flights
that switch more than once. In each part of a flight, before and from the
median onset, it finds the stretch with the most evidence against the
split: the largest sum of the steps' mean log odds of the other state. A flight
counts as having more than one switch if such a stretch has a sum of at least 5
and at least 15 steps (300 m). Both limits are a choice, and steps are treated
as independent.

Answer: not for every bat. Of the 67 flights, 17 have such a stretch
(``results/one_switch.csv``). The onset still marks the best single split of these flights.
No fit is needed::

    python notebooks/bat_homing/checks/one_switch.py --data-root PATH [--output CSV]
"""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd

STUDY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STUDY.parent))

from unwrap.mixture import directed_log_ratio  # noqa: E402

from bat_homing import figure_core, posthoc  # noqa: E402
from bat_homing.numerics import step_parameter  # noqa: E402

MIN_EVIDENCE = 5.0
MIN_STEPS = 15


def strongest_stretch(evidence):
    """Sum and length of the run of steps with the largest sum of ``evidence``."""
    best, length, total, start = 0.0, 0, 0.0, 0
    for i, value in enumerate(evidence):
        if total <= 0:
            total, start = 0.0, i
        total += value
        if total > best:
            best, length = total, i - start + 1
    return best, length


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--output", type=Path,
                        default=Path(__file__).parent / "results" / "one_switch.csv")
    args = parser.parse_args(argv)
    tracks, observed, _ = figure_core.model_table(args.data_root)
    idata = figure_core.load_snapshot(args.data_root, figure_core.FIELD_FITS["harmonic"]["vmu"],
                                      figure_core.VMU_SNAPSHOT_META, figure_core.fit_data(observed))
    # The direction and concentration of each bat, in the order of the fit.
    tags, first = np.unique(observed["tag"].to_numpy(), return_index=True)
    treatments = pd.Categorical(observed["treatment"]).codes[first]
    idata = posthoc.restore_per_obs_deterministics(idata, np.arange(len(tags)), treatments)
    mu, kappa = (posthoc.stack_draws(step_parameter(idata.posterior, name)) for name in ("mu", "kappa"))

    rows = []
    for i, tag in enumerate(tags):
        flight = tracks[tracks["tag"] == tag]
        heading = observed["HeadingRadians"].reindex(flight.index).to_numpy()
        flight, heading = flight[np.isfinite(heading)], heading[np.isfinite(heading)]
        usable = flight["gap_before"].to_numpy() != 1
        log_ratio = directed_log_ratio(heading[:, None], mu[:, i], kappa[:, i])
        low, onset, high = posthoc.summarize_onset(posthoc.onset_probability(log_ratio, usable))
        evidence = np.where(usable, log_ratio.mean(axis=1), 0.0)
        before, steps_before = strongest_stretch(evidence[:onset])
        after, steps_after = strongest_stretch(-evidence[onset:])
        rows.append({
            "tag": tag, "treatment": int(flight["treatment"].iloc[0]), "steps": len(flight),
            "onset_low": low, "onset": onset, "onset_high": high,
            "directed_before": before, "directed_before_steps": steps_before,
            "undirected_after": after, "undirected_after_steps": steps_after,
            "more_than_one_switch": ((before >= MIN_EVIDENCE and steps_before >= MIN_STEPS)
                                     or (after >= MIN_EVIDENCE and steps_after >= MIN_STEPS))})
    table = pd.DataFrame(rows).sort_values(["treatment", "tag"])
    table.to_csv(args.output, index=False, float_format="%.2f", lineterminator="\n")
    width = (table["onset_high"] - table["onset_low"]).median() * figure_core.STEP_LENGTH_M
    print(table["more_than_one_switch"].sum(), "of", len(table),
          f"flights have more than one switch; median width of the 90% HDI {width:.0f} m")


if __name__ == "__main__":
    main()
