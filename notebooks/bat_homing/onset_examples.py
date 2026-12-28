"""The onset of directed flight in six example flights.

Supplement to the bat homing composite (panel d). For each flight, it draws the
route with the directedness of each step, the cumulative directedness (the running
sum of the steps' log odds, with its pointwise 90% HDI), and the posterior
of the onset (:func:`bat_homing.directedness.onset_probability`) with its 90%
highest density region. The flights were chosen to show where one switch describes a
flight well and where it does not.

    python notebooks/bat_homing/onset_examples.py --data-root PATH \
        --font-dir /path/to/arial-fonts
"""
import argparse
import json
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use("Agg")

NB = Path(__file__).resolve().parents[1]
if str(NB) not in sys.path:
    sys.path.insert(0, str(NB))  # the study package

from unwrap.datasets import bat_homing_lake_outline_path  # noqa: E402

from bat_homing import figure_core as core, panels, plots, posthoc  # noqa: E402
from bat_homing.layout_data import flight_log_ratios  # noqa: E402
from bat_homing.onset_plots import EXAMPLES, RC, plot_onsets  # noqa: E402

OUTPUT_DIR = Path(__file__).resolve().parents[2] / "assets" / "goldshtein-bats-onset-examples"


def example_flights(data_root):
    """What is drawn for each flight of :data:`EXAMPLES`, by tag."""
    flights = {}
    for tag, steps, usable, log_ratio in flight_log_ratios(data_root):
        if int(tag) not in EXAMPLES:
            continue
        probability = posthoc.onset_probability(log_ratio, usable)
        flights[int(tag)] = posthoc.describe_onset(
            steps, usable, log_ratio, probability, posthoc.onset_peaks(probability),
            step_length_m=core.STEP_LENGTH_M)
    return flights


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--font-dir", type=Path)
    args = parser.parse_args()
    core.resolve_fonts(args.font_dir)
    mpl.rcParams.update(RC)
    root = core.prepare_inputs(args.data_root, download=args.download)
    tracks, _, _ = core.model_table(root)
    maps = panels.map_inputs(tracks, bat_homing_lake_outline_path(data_root=root), plots)
    flights = example_flights(root)
    fig = plot_onsets(flights, maps)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output_dir / "bat_onset_examples.pdf",
                metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(args.output_dir / "bat_onset_examples.png", dpi=300)
    fit = f"fit_cache/{core.FIELD_FITS['harmonic']['vmu']}.nc"
    result = {"onset_km_before_end": {
                  tag: [{"most_probable": round(float(flight["remaining_km"][step]), 2),
                         "hdi_start": round(float(flight["remaining_km"][first]), 2),
                         "hdi_end": round(float(flight["remaining_km"][last]), 2),
                         "probability": round(probability, 2)}
                        for step, first, last, probability in flight["peaks"]]
                  for tag in EXAMPLES for flight in [flights[tag]]},
              "provenance": {"fit": fit, "sha256": core.INPUT_HASHES[fit],
                             "data_revision": core.DATA_REVISION, "hdi_prob": .90}}
    (args.output_dir / "bat_onset_examples.json").write_text(json.dumps(result, indent=1) + "\n")


if __name__ == "__main__":
    main()
