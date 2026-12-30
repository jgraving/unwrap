"""The onset of directed flight and the directedness around it, under both models.

    python onset.py --fits fits --out results

The study splits each flight once, into undirected steps followed by directed steps,
with the direction and concentration of each bat in the mixture
(``bat_homing.directedness``). This script asks whether that
description holds in the HMM:

* the probability that each step is directed given its whole sequence (forward-backward
  algorithm, ``states.py``), which uses the order of the steps, around the onsets of
  the mixture, on which the HMM had no influence;
* the onset from the HMM's own states: the split of the flight that puts the most
  steps on the right side, undirected before it and directed from it on
  (:func:`state_onset`). The HMM can switch more often, which ``switches_states`` counts;
* the calculation of the mixture's onset and directedness, one step at a time, with the
  direction and concentration of each bat in the HMM.

Steps without a usable bearing are left out, so a distance from the onset is a number
of usable steps times 20 m. Writes ``onset.csv`` (one row per bat), ``onset_curves.csv``
and ``onset.json``.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

import numpy as np
import pandas as pd
from bat_homing import directedness as d
from scipy.special import expit
from unwrap.circular import circ_dist
from unwrap.mixture import directed_log_ratio

from bat_homing.checks.hmm import model as m
from bat_homing.checks.hmm.compare import thinned
from bat_homing.checks.hmm.states import directed_draws
from bat_homing.checks.hmm.steps import load_design

BEFORE, AFTER, BIN = 50, 150, 5  # steps of 20 m: 1 km, 3 km and 100 m


def window_means(curve):
    """The mean of a curve in the last km before and the first km after the onset."""
    before = BEFORE // BIN
    return [round(float(curve[part].mean()), 3) for part in (slice(0, before), slice(before, 2 * before))]


def state_onset(p):
    """The split of a flight that agrees best with the probability ``p`` (steps, draws)
    that each step is directed: the first step after it, and the share of the steps
    expected on the right side. The first is the number of steps if no step comes after it."""
    p = p.mean(1)
    gain = np.r_[np.cumsum((2 * p - 1)[::-1])[::-1], 0]
    onset = int(gain.argmax())
    return onset, float(np.r_[1 - p[:onset], p[onset:]].mean())


def straightness(design, state, window=25):
    """How straight the flight is over ``window`` steps (500 m): the median, over stretches
    of one sequence, of the mean resultant length of the bearings, for stretches whose mean
    probability of the directed state is below 0.2 and above 0.8."""
    found = {"undirected": [], "directed": []}
    for sequence in np.unique(design.sequence):
        rows = np.flatnonzero(design.sequence == sequence)
        for first in range(0, len(rows) - window + 1, window):
            part = rows[first:first + window]
            p = state[part].mean()
            if p < 0.2 or p > 0.8:
                found["directed" if p > 0.8 else "undirected"].append(abs(np.exp(1j * design.y[part]).mean()))
    return {name: {"stretches": len(v), "median_resultant_length": round(float(np.median(v)), 3)}
            for name, v in found.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--fits", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--draws", type=int, default=1000)
    parser.add_argument("--data-root", type=Path, help="unwrap-data checkout (default: download the tracks)")
    args = parser.parse_args()
    design, rng = load_design(args.data_root), np.random.default_rng(20261230)
    rows, sums, counts, log_ratios, kappas = {}, {}, {}, {}, {}
    draws = {name: thinned(args.fits, name, args.draws) for name in ("mixture", "hmm")}
    states = directed_draws(draws["hmm"], design, True)
    turn = np.full(len(design.y), np.nan)
    same_sequence = np.r_[False, np.diff(design.sequence) == 0]
    turn[same_sequence] = np.abs(np.rad2deg(circ_dist(design.y[1:], design.y[:-1])))[same_sequence[1:]]
    turns = {"before": [], "after": []}
    parameters = {name: m.individual_parameters(draws[name], design, "full", name == "hmm") for name in draws}
    for name, individuals in parameters.items():
        mu, kappa = individuals["mu"], np.logaddexp(0, individuals["eta_kappa"])
        kappas[name] = kappa
        for i, tag in enumerate(design.tags):
            steps = design.individual == i
            log_ratio = directed_log_ratio(design.y[steps][:, None], mu[:, i], kappa[:, i])
            usable = np.ones(steps.sum(), bool)
            probability = d.onset_probability(log_ratio, usable)
            peaks = d.onset_peaks(probability)
            rows.setdefault(tag, {"tag": tag, "treatment": design.treatment[i] + 1, "steps": steps.sum()}).update({
                f"onset_{name}": d.main_onset(peaks) if peaks else np.nan, f"peaks_{name}": len(peaks),
                f"region_{name}": "; ".join(f"{a}-{b}" for _, a, b, _ in peaks)})
            onsets = d.sample_onsets(log_ratio, usable, rng)
            values = {name: expit(log_ratio)}
            if name == "hmm":
                values["hmm_states"] = states[:, steps].T
            else:
                p = states[:, steps].T
                values["hmm_states_at_mixture_onset"] = p
                # Each step alone, with the direction and concentration of each bat in the HMM
                hmm = parameters["hmm"]
                values["hmm_at_mixture_onset"] = expit(directed_log_ratio(
                    design.y[steps][:, None], hmm["mu"][:, i], np.logaddexp(0, hmm["eta_kappa"][:, i])))
                onset, agreement = state_onset(p)
                rows[tag].update(onset_states=onset if onset < len(p) else np.nan, agreement_states=agreement,
                                 switches_states=int((np.diff(p.mean(1) > 0.5) != 0).sum()))
            for key, value in values.items():
                aligned = d.align_to_onset(value, usable, onsets, BEFORE, AFTER)
                sums.setdefault(key, []).append(np.nan_to_num(aligned).reshape(-1, BIN, args.draws).sum(1))
                counts.setdefault(key, []).append(np.isfinite(aligned).reshape(-1, BIN, args.draws).sum(1))
            if name == "hmm" and peaks:
                k = d.main_onset(peaks)
                p, t = states[:, steps].mean(0), turn[steps]
                turns["before"].append(t[:k]); turns["after"].append(t[k:])
                rows[tag]["states_before"] = p[:k].mean() if k else np.nan
                rows[tag]["states_after"] = p[k:].mean()
    table = pd.DataFrame(rows.values())
    curves = {"distance_km": (np.arange((BEFORE + AFTER) // BIN) + .5) * BIN * .02 - 1}
    report = {}
    for key in sums:
        total, n = np.stack(sums[key]), np.stack(counts[key])
        curve = d.mean_over_bats(total, n)
        report[key] = dict(zip(("last_km_before", "first_km_after"), window_means(curve["mean"])))
        curves.update({f"{key}_{part}": curve[part] for part in curve})
        if key in kappas:
            for null, expected in zip(("undirected", "directed"), d.null_directedness(kappas[key].T)):
                line = d.mean_over_bats(expected[:, None] * n, n)["mean"]
                report[f"{key}_{null}_baseline"] = dict(zip(("last_km_before", "first_km_after"), window_means(line)))
    both = table.dropna(subset=["onset_mixture", "onset_hmm"])
    moved = (both.onset_hmm - both.onset_mixture).abs() * 20
    inside = [any(int(a) <= row.onset_hmm <= int(b) for a, b in (part.split("-") for part in row.region_mixture.split("; ")))
              for row in both.itertuples()]
    switched = table[table.onset_hmm > 0]
    report["onsets"] = {
        "individuals_with_onset_in_both": len(both), "never_directed_mixture": int(table.onset_mixture.isna().sum()),
        "never_directed_hmm": int(table.onset_hmm.isna().sum()), "same_step": int((moved == 0).sum()),
        "within_100_m": int((moved <= 100).sum()), "median_shift_m": float(moved.median()),
        "largest_shift_m": float(moved.max()), "inside_mixture_region": int(sum(inside)),
        "onset_after_first_step_hmm": len(switched),
        "states_higher_after": int((switched.states_after > switched.states_before).sum()),
        "one_peak_mixture": int((table.peaks_mixture == 1).sum()), "one_peak_hmm": int((table.peaks_hmm == 1).sum())}
    moved = (table.onset_states - table.onset_mixture) * 20
    report["onsets_from_states"] = {
        "individuals_with_onset_in_both": int(moved.notna().sum()), "within_100_m": int((moved.abs() <= 100).sum()),
        "median_shift_m": float(moved.abs().median()), "largest_shift_m": float(moved.abs().max()),
        "later_by_500_m": int((moved >= 500).sum()), "earlier_by_500_m": int((moved <= -500).sum()),
        "mean_share_of_steps_on_the_right_side": round(float(table.agreement_states.mean()), 3),
        "median_switches": float(table.switches_states.median())}
    report["median_turn_deg"] = {k: round(float(np.nanmedian(np.concatenate(v))), 1) for k, v in turns.items()}
    report["straightness_500_m"] = straightness(design, states.mean(0))
    args.out.mkdir(parents=True, exist_ok=True)
    table.round(4).to_csv(args.out / "onset.csv", index=False)
    pd.DataFrame(curves).round(4).to_csv(args.out / "onset_curves.csv", index=False)
    (args.out / "onset.json").write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report, indent=1))
    print(table.assign(shift_m=(table.onset_hmm - table.onset_mixture) * 20).sort_values("shift_m", key=abs).tail(12).to_string())


if __name__ == "__main__":
    main()
