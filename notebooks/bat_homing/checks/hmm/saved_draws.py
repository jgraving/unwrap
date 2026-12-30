"""Download the saved draws that the other scripts of this folder read.

    python saved_draws.py --out fits

Writes ``hmm_<coding>.nc``, 1,000 draws per chain of each hidden Markov model, and
``mixture_<coding>.nc``, the study's own fits of the mixture, whose joint log density
is the same as that of the mixture in ``model.py`` (``tests/test_bats_hmm.py``). The
coding is ``full`` (an effect of every treatment), ``pooled`` (one effect of covered
eyes) or ``null`` (no treatment effects).
"""
import argparse
from pathlib import Path

import xarray as xr

from unwrap import pinned

#: jgraving/unwrap-fits, with the convergence of each fit in ``checks/README.md``.
REVISION = "9d8c5ed9f642bfc9dce9170c9af353e0d8e6ccaf"
HMM = {
    "checks/bat_hmm/hmm_full.nc": "5eb13662d46509d3aa02e47e841f036d84d69e7031cad1ec510b0adf53a0d83e",
    "checks/bat_hmm/hmm_pooled.nc": "d5d42ebb1f23404ede1f7478a71507c2c48b7116d75afca6c2762edc911c2573",
    "checks/bat_hmm/hmm_null.nc": "199c5049fac7736a4461587c1525a9df0fe272baa6036670119f9d1c91041eb4",
}
MIXTURE = {
    "fit_cache/bats_vmu_h2.nc": "da09b33f21ef2e5285a6f1d54827507d4ab8f2482788775c45c76a792c884999",
    "fit_cache/bats_vmu_h2_pooled.nc": "2a4bb428d6e94eb13cde5b4429fdd0134ecc2cead8f276ae52190e1f5a95a564",
    "fit_cache/bats_vmu_h2_null.nc": "fcef434bee46fbed0fa409d72d587696c121bf8aeec973f32720f4fbbefa05f2",
}


def open_posterior(path):
    """The posterior of a fit, which some files hold in a group and others at the top."""
    posterior = xr.open_dataset(path)
    return posterior if posterior.data_vars else xr.open_dataset(path, group="posterior")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cache", type=Path, default=Path.home() / ".cache/unwrap-fits/bat_hmm",
                        help="folder for the downloaded files, or an unwrap-fits checkout")
    args = parser.parse_args()
    pinned.fetch(args.cache, HMM | MIXTURE, REVISION, repo=pinned.FITS_REPO, download=True, timeout=600)
    args.out.mkdir(parents=True, exist_ok=True)
    for model, paths in (("hmm", HMM), ("mixture", MIXTURE)):
        for coding, path in zip(("full", "pooled", "null"), paths):
            open_posterior(args.cache / path).to_netcdf(args.out / f"{model}_{coding}.nc", group="posterior")


if __name__ == "__main__":
    main()
