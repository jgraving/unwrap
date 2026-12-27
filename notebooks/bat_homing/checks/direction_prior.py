"""How wide should the prior on the between-individual concentration be?

The bats' mean directions are pooled with a von Mises population whose
concentration has a LogNormal prior with median 30. This check fits the
mixture with a log-scale SD of 0.1, 0.3 and 0.5.

Answer: 0.5. The prior with SD 0.1 held the concentration at 15.7, while the
wider ones let it fall to 7.4 and 6.1. The treatment effects barely change, and
all three fits converge (``results/direction_prior.csv``, from
jgraving/unwrap#563). The study used 0.1 before and now uses 0.5.

The script of the original runs was not kept, so this one rebuilds the models
from the study's own. Without ``--refit`` it only builds them::

    python notebooks/bat_homing/checks/direction_prior.py --data-root PATH [--refit DIR]

``--refit DIR`` samples them and saves the fits and a table in ``DIR``. Run it
on a compute machine.
"""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd

STUDY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STUDY.parent))

from unwrap.circular import circular_mean  # noqa: E402
from unwrap.intervals import linear_hdi  # noqa: E402
from unwrap.link.numpy import circular_modulo  # noqa: E402

from bat_homing import fit, models  # noqa: E402

MEDIAN = 30.0
WIDTHS = (0.1, 0.3, 0.5)
TREATMENTS = ("eye cover", "+ magnet", "+ anosmia")


def build(width, df_track):
    return models.vmu_model(df_track, direction_prior=(MEDIAN, width))


def summarise(idata):
    """Between-individual concentration and each direction shift: mean and 90% HDI."""
    kappa = idata.posterior["mu_tag_kappa"].values.ravel()
    rows = [("concentration of between-individual directions", kappa.mean(), *linear_hdi(kappa, 0.9))]
    shifts = idata.posterior["mu_treat"].values
    for t, label in enumerate(TREATMENTS):
        x = shifts[..., t].ravel()
        centre = circular_mean(x)
        lo, hi = linear_hdi(np.degrees(circular_modulo(x - centre)), 0.9)
        mean = np.degrees(centre)
        rows.append((f"direction shift, {label} (deg)", mean, mean + lo, mean + hi))
    return pd.DataFrame(rows, columns=["quantity", "mean", "hdi_low", "hdi_high"])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-root", type=Path, required=True, help="unwrap-data checkout")
    parser.add_argument("--refit", type=Path, metavar="DIR", help="sample the three models")
    args = parser.parse_args(argv)
    import pymc as pm

    from bat_homing import figure_core
    _, df_track, _ = figure_core.model_table(args.data_root)
    tables = []
    for width in WIDTHS:
        model = build(width, df_track)
        print(f"prior SD {width}: {len(model.free_RVs)} free variables, {len(df_track)} steps",
              flush=True)
        if not args.refit:
            continue
        args.refit.mkdir(parents=True, exist_ok=True)
        keep = [v.name for v in model.unobserved_RVs
                if v.name not in fit.VMU_STRIPPED_POSTERIOR]
        with model:
            idata = pm.sample(**fit.VMU_SAMPLER, random_seed=fit.SEED, progressbar=False,
                              var_names=keep)
        idata.to_netcdf(args.refit / f"bats_direction_prior_{width:g}.nc")
        print(fit.gates(idata), flush=True)
        tables.append(summarise(idata).assign(prior_sd=width))
    if tables:
        table = pd.concat(tables).round(4)
        print(table.to_string(index=False))
        table.to_csv(args.refit / "direction_prior.csv", index=False)


if __name__ == "__main__":
    main()
