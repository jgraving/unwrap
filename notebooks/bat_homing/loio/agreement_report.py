"""Summarise the test of a between-bat agreement for each treatment.

    python agreement_report.py --out SUMMARY_DIR MAIN_DIR [WIDE_DIR]

Each input folder is the output of fit.py and loio.py for the codings ``full``
and ``agreement`` with one prior on ``mu_tag_kappa`` (gate_*.json, post_*.nc and
loio_*.csv). Writes SUMMARY_DIR/summary.json and copies the per-bat scores there.

Intervals are 90% HDIs. The goalward contrasts are the difference from Control
in the probability that a step is within +/-30 or +/-90 degrees of the goal
direction, for the directed component: for a typical bat (offsets zero) and
averaged over bats. The average uses the Fourier series of the von Mises: its
j-th coefficient is multiplied by A_j(mu_tag_kappa) for the spread of the bats'
directions and averaged over the bats' concentrations by quadrature.
"""
import argparse
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.special import ive

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bat_homing.goalward_sweep import LABELS, hdi  # noqa: E402
from bat_homing.layout_data import _goal_window_probability  # noqa: E402
from unwrap.link.numpy import circular_modulo, softplus  # noqa: E402

CODINGS = ("full", "agreement")
WINDOWS = (30, 90)
HARMONICS = np.arange(1, 61)


def estimate(draws):
    lo, hi = hdi(draws)
    return {"mean": round(float(draws.mean()), 4), "hdi90": [round(float(lo), 4), round(float(hi), 4)]}


def bessel_ratios(kappa):
    """A_j(kappa) = I_j / I_0 for every harmonic, on a new last axis."""
    return np.stack([ive(j, kappa) / ive(0, kappa) for j in HARMONICS], -1)


def window_probability(mu, coefficients, degrees):
    d = np.deg2rad(degrees)
    terms = 2 / (HARMONICS * np.pi) * np.sin(HARMONICS * d) * coefficients
    return d / np.pi + (terms * np.cos(HARMONICS * mu[..., None])).sum(-1)


def contrasts(prob):
    return {LABELS[j]: estimate(prob[:, j] - prob[:, 0]) for j in range(1, 4)}


def summarise_fit(folder, coding):
    gate = json.loads((folder / f"gate_{coding}.json").read_text())
    post = xr.open_dataset(folder / f"post_{coding}.nc")
    n = post.sizes["chain"] * post.sizes["draw"]

    def get(name):
        return post[name].values.reshape(n, -1)

    zero = np.zeros((n, 1))
    mu = get("mu0") + np.hstack([zero, get("mu_treat")])
    eta = get("eta_kappa0") + np.hstack([zero, get("kappa_treat")])
    agreement = get("mu_tag_kappa")
    keep = ("max_rhat", "min_ess_bulk", "min_ess_tail", "divergences",
            "worst_rhat_param", "worst_ess_param", "ok")
    out = {"mu_tag_kappa_prior": dict(zip(("median", "log_sd"), gate["mu_tag_kappa_prior"])),
           "gate": {k: gate[k] for k in keep}}
    if agreement.shape[1] == 1:
        out["mu_tag_kappa"] = {"all treatments": estimate(agreement[:, 0])}
    else:
        out["mu_tag_kappa"] = {LABELS[j]: estimate(agreement[:, j]) for j in range(4)}
        out["p_mu_tag_kappa_below_control"] = {
            LABELS[j]: round(float((agreement[:, j] < agreement[:, 0]).mean()), 4) for j in range(1, 4)}

    x, w = np.polynomial.hermite_e.hermegauss(9)
    sd = get("sigma_kappa_tag")
    within = sum(wi * bessel_ratios(softplus(eta + sd * xi)) for xi, wi in zip(x, w / w.sum()))
    between = bessel_ratios(np.broadcast_to(agreement, (n, 4)))
    out["goalward_minus_control"] = {}
    for d in WINDOWS:
        typical = _goal_window_probability(circular_modulo(mu), softplus(eta), d)
        average = window_probability(mu, within * between, d)
        out["goalward_minus_control"][f"within_{d}_deg"] = {
            "typical bat": contrasts(typical), "averaged over bats": contrasts(average)}
    return out


def summarise_loio(folder):
    full, agreement = (pd.read_csv(folder / f"loio_{c}.csv") for c in CODINGS)
    assert (full.tag == agreement.tag).all()
    diff = agreement.elpd - full.elpd

    def total(v):
        return {"difference": round(float(v.sum()), 2),
                "se": round(float(np.sqrt(len(v) * v.var(ddof=1))), 2), "n_bats": len(v)}

    out = {c: {"elpd": round(float(s.elpd.sum()), 2), "max_pareto_k": round(float(s.pareto_k.max()), 3),
               "bats_pareto_k_above_0.7": s.tag[s.pareto_k > 0.7].astype(str).tolist()}
           for c, s in zip(CODINGS, (full, agreement))}
    out["agreement_minus_full"] = total(diff) | {
        "by_treatment": {LABELS[j]: total(diff[full.treatment == j]) for j in range(4)}}
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folders", type=Path, nargs="+")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    summary = {}
    for folder, label in zip(args.folders, ("main_prior", "wide_prior")):
        summary[label] = {c: summarise_fit(folder, c) for c in CODINGS} | {"loio": summarise_loio(folder)}
        for c in CODINGS:
            shutil.copyfile(folder / f"loio_{c}.csv", args.out / f"loio_{c}_{label}.csv")
    (args.out / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
