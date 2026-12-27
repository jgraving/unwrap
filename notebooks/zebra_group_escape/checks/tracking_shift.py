"""Does the allowance for tracking noise in the neighbors' speed matter?

A standing zebra's tracked position still moves by a few centimetres. The
study averages the neighbors' speeds on a log scale, where these near-zero
movements would dominate, so it first adds 0.05 m to every neighbor's
displacement (:data:`data.NEIGHBOR_DISPLACEMENT_SHIFT_M`). This check compares
the final model with the same model fitted with 0.1 m added.

Answer: no. Every concentration coefficient with 0.1 m stays inside the
study's 90% HDI. The largest change is in the zebra's own speed, from 0.322 to
0.289. The neighbors' speed is standardized within each table, so its
coefficients are per SD of slightly different predictors.

Read the saved fits and rewrite ``results/tracking_shift.csv``::

    python notebooks/zebra_group_escape/checks/tracking_shift.py

To sample the 0.1 m fit again (seed 42, 4 x 2,000 draws, tune 2,000,
target_accept 0.95, as for the study's fit), run ``fit.py`` with the shift
changed::

    UNWRAP_PY_FIT_CACHE=1 UNWRAP_PY_FIT_CACHE_DIR=DIR \\
        UNWRAP_ZEBRA_NEIGHBOR_SHIFT_M=0.1 \\
        python notebooks/zebra_group_escape/fit.py --only "+ neighbor alignment"
"""
import argparse
from pathlib import Path

import arviz as az
import pandas as pd

from unwrap import pinned
from unwrap.intervals import linear_hdi

RESULTS = Path(__file__).parent / "results"
#: unwrap-fits commit with both fits.
REVISION = "a75abbb257da5f7fafb37a27220164e8f3ad0692"
#: Shift in metres -> file and SHA-256.
FITS = {
    0.05: ("fit_cache/zebra_masked5m_k3_log_lin_spread_M2.nc",
           "1962e298e46a85f25941aaecf2d386efe38870b26744462c8da703ffd017c977"),
    0.1: ("fit_cache/zebra_masked5m_k3_log_lin_spread_shift0p1_M2.nc",
          "eaac246c5e53a5e5a614dad0758f023b5744b2713419d6e0497f56d1aafef801"),
}


def coefficients(idata):
    """Mean and 90% HDI of every coefficient of the concentration and of every
    standard deviation between individuals."""
    post = idata.posterior
    rows = {}
    for name in post.data_vars:
        if name.startswith("kappa_") and post[name].ndim == 2:
            draws = post[name].to_numpy().ravel()
            rows[name] = [draws.mean(), *linear_hdi(draws, 0.9)]
    return pd.DataFrame.from_dict(rows, orient="index", columns=["mean", "hdi_low", "hdi_high"])


def compare(study, shifted):
    """The coefficients of both fits side by side."""
    table = coefficients(study).add_suffix("_0.05").join(
        coefficients(shifted).add_suffix("_0.1"))
    table["change"] = table["mean_0.1"] - table["mean_0.05"]
    table["inside_study_hdi"] = table["mean_0.1"].between(table["hdi_low_0.05"],
                                                          table["hdi_high_0.05"])
    return table.rename_axis("coefficient")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=Path, default=RESULTS, help="folder for the table")
    args = parser.parse_args(argv)
    root = pinned.fetch(Path.home() / ".cache" / "unwrap-fits" / REVISION, dict(FITS.values()),
                        REVISION, download=True, repo=pinned.FITS_REPO)
    study, shifted = (az.from_netcdf(root / path) for path, _ in FITS.values())
    table = compare(study, shifted).round(4)
    print(table.to_string())
    args.out.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out / "tracking_shift.csv")


if __name__ == "__main__":
    main()
