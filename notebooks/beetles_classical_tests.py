"""Classical circular tests and model estimates for the beetle experiment.

Runs the standard standalone tests (Rayleigh, V, Watson-Williams, Wallraff)
on the dung beetle floodlight data, once on the pooled exits and once on
each beetle's mean bearing, and summarises the saved multilevel von Mises
fit on the same questions. The numbers feed the comparison table in the
paper and the "Coming from classical circular tests" docs page.

Run ``python notebooks/beetles_classical_tests.py --download`` from the
repository root. No sampling: the fit is read from the pinned fit cache.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import optimize, stats
import xarray as xr

from beetles_figure import DATA_REVISION, INPUT_HASHES, HDI_PROB, posterior_arrays, prepare_inputs
from beetles_plots import FLOOD_DIR, STUDY, _mean_hdi
from beetles_preprocess import load_beetle_model_table
from unwrap.circular import A_of_kappa, circ_hdi_centered, circular_mean, resultant_length_angles
from unwrap.link.numpy import circular_modulo

REPO = Path(__file__).resolve().parents[1]
OUTPUT = REPO / "assets" / "beetles-classical-tests" / "beetles_classical_tests.json"


def rayleigh_test(angles):
    """Rayleigh test of uniformity (p-value from Zar 2010, eq. 27.4)."""
    a = np.asarray(angles, float)
    n = a.size
    r = float(resultant_length_angles(a))
    R = n * r
    p = np.exp(np.sqrt(1 + 4 * n + 4 * (n**2 - R**2)) - (1 + 2 * n))
    return {"n": n, "r": r, "z": R**2 / n, "p": float(min(p, 1.0))}


def v_test(angles, direction):
    """V test: uniformity against clustering around a specified direction."""
    a = np.asarray(angles, float)
    n = a.size
    u = np.sqrt(2 * n) * resultant_length_angles(a) * np.cos(circular_mean(a) - direction)
    return {"n": n, "u": float(u), "p": float(stats.norm.sf(u))}


def watson_williams_test(a, b):
    """Two-sample Watson-Williams test for equal mean directions.

    Assumes von Mises samples with a common, fairly high concentration
    (pooled weighted resultant length above about 0.45); ``r_weighted``
    is returned so the caller can check.
    """
    a, b = np.asarray(a, float), np.asarray(b, float)
    N = a.size + b.size
    R1 = a.size * resultant_length_angles(a)
    R2 = b.size * resultant_length_angles(b)
    R = N * resultant_length_angles(np.concatenate([a, b]))
    r_weighted = (R1 + R2) / N
    kappa = optimize.brentq(lambda k: A_of_kappa(k) - r_weighted, 1e-8, 500.0)
    F = (1 + 3 / (8 * kappa)) * (N - 2) * (R1 + R2 - R) / (N - R1 - R2)
    return {"n": [a.size, b.size], "F": float(F), "df": [1, N - 2],
            "p": float(stats.f.sf(F, 1, N - 2)), "r_weighted": float(r_weighted)}


def wallraff_test(a, b):
    """Wallraff test for equal dispersion: Mann-Whitney on distances to each sample's mean."""
    distances = [np.abs(circular_modulo(np.asarray(x, float) - circular_mean(x))) for x in (a, b)]
    U, p = stats.mannwhitneyu(*distances, alternative="two-sided")
    return {"n": [len(a), len(b)], "U": float(min(U, len(a) * len(b) - U)), "p": float(p)}


def classical_tests(df, direction=FLOOD_DIR):
    """Every test at two levels: pooled exits, and one mean bearing per beetle."""
    out = {}
    samples = {}
    for light, key in ((0, "off"), (1, "on")):
        g = df[df.Light == light]
        pooled = g.HeadingRadians.to_numpy()
        beetle_means = g.groupby("Individual", observed=True).HeadingRadians.apply(
            lambda x: circular_mean(x.to_numpy())).to_numpy()
        per_beetle_r = g.groupby("Individual", observed=True).HeadingRadians.apply(
            lambda x: float(resultant_length_angles(x.to_numpy())))
        samples[key] = {"pooled": pooled, "beetle_means": beetle_means}
        out[key] = {"per_beetle_resultant_length": [float(per_beetle_r.min()), float(per_beetle_r.max())]}
        for level, a in samples[key].items():
            out[key][level] = {
                "mean_direction_degrees": float(np.rad2deg(circular_mean(a)) % 360),
                "rayleigh": rayleigh_test(a),
                "v": v_test(a, direction),
            }
    out["on_vs_off"] = {
        level: {
            "watson_williams": watson_williams_test(samples["on"][level], samples["off"][level]),
            "wallraff": wallraff_test(samples["on"][level], samples["off"][level]),
        }
        for level in ("pooled", "beetle_means")
    }
    return out


def model_summaries(post, prob=HDI_PROB):
    """Posterior means and HDIs of the model's answers to the same questions."""
    arrays = posterior_arrays(post)

    def linear(x):
        mean, lo, hi = _mean_hdi(x, hdi_prob=prob)
        return {"mean": mean, "hdi": [lo, hi]}

    shift = circular_modulo(post["Light"].values.ravel())
    centre, lo, hi = circ_hdi_centered(shift, prob=prob)
    return {
        "hdi_probability": prob,
        "direction_shift_degrees": {"mean": float(np.rad2deg(centre)),
                                    "hdi": [float(np.rad2deg(lo)), float(np.rad2deg(hi))]},
        "within_individual_resultant_length": {
            "off": linear(arrays["within"][0]), "on": linear(arrays["within"][1]),
            "on_minus_off": linear(arrays["within"][1] - arrays["within"][0])},
        "between_individual_resultant_length": {
            "off": linear(arrays["between"][0]), "on": linear(arrays["between"][1]),
            "on_minus_off": linear(arrays["between"][1] - arrays["between"][0])},
        "sector_probability": {
            "off": linear(arrays["mass"][0]), "on": linear(arrays["mass"][1]),
            "on_minus_off": linear(arrays["difference"])},
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=REPO / ".cache" / "beetle-figure" / DATA_REVISION)
    parser.add_argument("--download", action="store_true", help="Fetch missing pinned beetle inputs (about 4 MB).")
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args(argv)
    data_root = prepare_inputs(args.data_root, download=args.download)
    df = load_beetle_model_table(data_root=data_root)
    with xr.open_dataset(data_root / "fit_cache" / "beetles_fit.nc", group="posterior", engine="h5netcdf") as ds:
        post = ds.load()
    result = {
        "data_repository": "jgraving/unwrap-data", "data_revision": DATA_REVISION,
        "inputs_sha256": INPUT_HASHES,
        "target_direction_degrees": STUDY["sector_center_degrees"],
        "sector_halfwidth_degrees": STUDY["sector_halfwidth_degrees"],
        "classical": classical_tests(df),
        "model": model_summaries(post),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
