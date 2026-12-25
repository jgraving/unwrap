"""Does sampling the bat mixture in Bambi give the same results as in PyMC?

The study's mixture was sampled in PyMC. The notebook writes the same model in
Bambi and gives it those draws. This check compares them with a fit sampled in
Bambi, with the same priors, sampler settings and seed.

Answer: yes, to within sampling noise. The largest difference in a direction is
0.4 degrees, and none of the 12 values below differs by more than 2.5 MCSE.

Read the saved fits and rewrite ``results/bambi_refit.csv``. Differences are
divided by their Monte Carlo standard error (MCSE), so most should be within
2 of zero::

    python notebooks/bat_homing/checks/bambi_refit.py
"""
from pathlib import Path
import sys

import arviz as az
import numpy as np
import pandas as pd
from scipy.special import expit

STUDY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STUDY.parent))

from unwrap import pinned  # noqa: E402
from unwrap.intervals import linear_hdi  # noqa: E402
from unwrap.link.numpy import softplus  # noqa: E402

from bat_homing import fit  # noqa: E402
from bat_homing.figure_core import INPUT_HASHES  # noqa: E402
from bat_homing.numerics import mixture_draws  # noqa: E402

RESULTS = Path(__file__).parent / "results"
TREATMENTS = ("control", "eye cover", "+ magnet", "+ anosmia")

#: The refit: jgraving/unwrap-fits, branch ``bat-bambi-fit``.
REVISION = "6539960adb9bb4ff3dc51c093c1b7b7349879444"
PYMC, BAMBI = "fit_cache/bats_vmu_h2.nc", "fit_cache/bats_vmu_bambi.nc"
SHA256 = {
    PYMC: INPUT_HASHES[PYMC],
    BAMBI: "8ee1cba7c9a3f3ea21ed809e94bd5c0a716ee5d14ba6d6d2d4bdd3cdf1ce7bf5",
}


def population(idata):
    """Draws ``(chain, draw)`` of each treatment's parameters, for a bat with
    its own offsets at zero. The directions are far from +-180 degrees."""
    draws = mixture_draws(idata.posterior)
    shape = (idata.posterior.sizes["draw"], idata.posterior.sizes["chain"])
    quantities = {"direction (degrees)": np.degrees(draws.mu),
                  "concentration of directed steps": softplus(draws.eta_kappa),
                  "share of directed steps": expit(draws.logit_p)}
    # stack_draws runs through the draws of one chain after another
    return {(q, name): x[:, t].reshape(shape[::-1])
            for q, x in quantities.items() for t, name in enumerate(TREATMENTS)}


def main():
    root = Path.home() / ".cache" / "unwrap-fits" / REVISION
    pinned.fetch(root, SHA256, REVISION, download=True, repo=pinned.FITS_REPO)
    fits = {name: az.from_netcdf(root / path) for name, path in (("PyMC", PYMC), ("Bambi", BAMBI))}
    for name, idata in fits.items():
        print(name, fit.gates(idata))
    pymc, bambi = (population(idata) for idata in fits.values())
    rows = []
    for (quantity, treatment), x in pymc.items():
        y = bambi[quantity, treatment]
        mcse = np.hypot(float(az.mcse(x)), float(az.mcse(y)))
        row = {"quantity": quantity, "treatment": treatment}
        for name, values in (("pymc", x), ("bambi", y)):
            lo, hi = linear_hdi(values.ravel(), 0.9)
            row |= {name: values.mean(), f"{name}_hdi_low": lo, f"{name}_hdi_high": hi}
        rows.append(row | {"difference_over_mcse": (y.mean() - x.mean()) / mcse})
    table = pd.DataFrame(rows).round(4)
    print(table.to_string(index=False))
    table.to_csv(RESULTS / "bambi_refit.csv", index=False)


if __name__ == "__main__":
    main()
