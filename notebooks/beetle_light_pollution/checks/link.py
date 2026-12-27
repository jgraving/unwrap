"""Do the beetle results depend on the link for the concentration?

The study puts the concentration on a softplus scale. This check refits the
treatment model with a log link instead, once with priors that cover a similar
range of concentrations and once with wider ones, and also refits the softplus
model with wider priors.

Answer: no reported effect changes sign, or stops or starts excluding zero.
The log link predicts a held-out beetle slightly better (ELPD +7.5, SE 3.2, better
for 8 of 10 beetles), but softplus with wider priors gains about as much
(+6.8, SE 3.6), so the gain may come from the priors. One quantity the study
does not report, the resultant length within each fitted beetle averaged over
beetles, just includes zero with softplus and just excludes it with log.

Read the saved fits and rewrite ``results/link_*.csv`` (a few minutes, faster
on a GPU)::

    python notebooks/beetle_light_pollution/checks/link.py

``--no-group-loo`` leaves out the ELPD scores. ``--refit DIR`` samples the three
fits again, saves them in ``DIR`` and reads those. Run it on a compute machine.
"""
import argparse
from pathlib import Path
import sys

import arviz as az
import bambi as bmb
import numpy as np
import pandas as pd

STUDY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STUDY.parent))

from unwrap import pinned  # noqa: E402
from unwrap.circular import circular_mean  # noqa: E402
from unwrap.diagnostics import check_convergence  # noqa: E402
from unwrap.intervals import linear_hdi  # noqa: E402
from unwrap.vonmises import resultant_length_from_concentration  # noqa: E402
from unwrap.link.numpy import circular_modulo, inverse_softplus, softplus  # noqa: E402

from beetle_light_pollution import data, fit, models, posthoc  # noqa: E402

RESULTS = Path(__file__).parent / "results"
MAIN = "softplus"

#: The saved fits: jgraving/unwrap-fits, branch ``prior-and-link-checks``.
REVISION = "f7072bd4ec4aa47ff2d29191da3eba4ebfd82019"
FILES = {
    "softplus, wider priors": "checks/link/beetleswide_sp.nc",
    "log": "checks/link/beetles.nc",
    "log, wider priors": "checks/link/beetlesw.nc",
}
SHA256 = {
    "checks/link/beetleswide_sp.nc":
        "60cc3b19321b6edbc36aba2841c12f33290aba231da55f8ae85d63160cdcdf3f",
    "checks/link/beetles.nc":
        "92a8aeda04b8aaeca0e99e6abeaa7665741eaffae61b03a152f604b04f16be7d",
    "checks/link/beetlesw.nc":
        "4986b5ef238e5eff3a59d0013b3c3c4b82bd383334b25855b56fa0a15cec677b",
}

#: Link, then the prior SD of the concentration's intercept, light effect and
#: between-individual SDs. The intercept's prior median is a concentration of 5 in
#: every fit, as in the study.
SPECS = {
    "softplus, wider priors": ("softplus", 2.0, 3.0, 3.0),
    "log": ("log", 0.25, 0.25, 0.25),
    "log, wider priors": ("log", 0.5, 0.5, 0.5),
}


def build(name, df):
    """The treatment model with the link and concentration priors of ``name``."""
    link, intercept_sd, slope_sd, between_sd = SPECS[name]
    to_link_scale = {"softplus": inverse_softplus, "log": np.log}[link]

    def between():
        return bmb.Prior("Normal", mu=0, sigma=bmb.Prior("HalfNormal", sigma=between_sd),
                         noncentered=True)

    priors = {
        "Intercept": bmb.Prior("Normal", mu=to_link_scale(5.0), sigma=intercept_sd),
        "Light": bmb.Prior("Normal", mu=0, sigma=slope_sd),
        "1|Individual": between(),
        "Light|Individual": between(),
    }
    return models.treatment_model(df, concentration_priors=priors, concentration_link=link)


def refit(name, df, folder):
    idata = build(name, df).fit(**fit.TREATMENT_SAMPLER, random_seed=fit.SEED,
                                progressbar=False)
    path = folder / FILES[name]
    path.parent.mkdir(parents=True, exist_ok=True)
    idata.to_netcdf(path)


def sampling(idata):
    """Divergences, maximum R-hat and minimum ESS over every parameter."""
    angles = [v for v in ("on", "off:Individual", "on|Individual")
              if v in idata.posterior]
    check = check_convergence(idata, angles).as_dict()
    return {k: check[k] for k in ("divergences", "max_rhat", "min_ess_bulk", "min_ess_tail")}


def effects(idata, link):
    """The reported quantities, as posterior draws. Directions in degrees."""
    inverse = {"softplus": softplus, "log": np.exp}[link]
    post = idata.posterior
    draws = {v: post[v].stack(s=("chain", "draw")).transpose("s", ...).values
             for v in post.data_vars}
    off, light = draws["kappa_Intercept"], draws["kappa_Light"]
    kappa_off, kappa_on = inverse(off), inverse(off + light)
    agreement_off, agreement_on = posthoc.between_agreement(post)
    u_off, u_light = draws["kappa_1|Individual"], draws["kappa_Light|Individual"]
    within_off = resultant_length_from_concentration(inverse(off[:, None] + u_off)).mean(1)
    individual_on = inverse((off + light)[:, None] + u_off + u_light)
    within_on = resultant_length_from_concentration(individual_on).mean(1)
    return {
        "direction, light on (deg)": np.degrees(draws["on"]),
        "light effect on concentration (link scale)": light,
        "concentration, light off": kappa_off,
        "concentration, light on": kappa_on,
        "concentration, on minus off": kappa_on - kappa_off,
        "resultant length between individuals, on minus off": agreement_on - agreement_off,
        "resultant length within an individual, on minus off": within_on - within_off,
    }


def summarise(name, x):
    """Posterior mean and 90% HDI, on the circle for a direction."""
    if name.endswith("(deg)"):
        centre = circular_mean(np.radians(x))
        lo, hi = linear_hdi(np.degrees(circular_modulo(np.radians(x) - centre)), 0.9)
        mean = np.degrees(centre)
        return {"mean": mean, "hdi_low": mean + lo, "hdi_high": mean + hi}
    lo, hi = linear_hdi(x, 0.9)
    return {"mean": x.mean(), "hdi_low": lo, "hdi_high": hi}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--refit", type=Path, metavar="DIR", help="sample the fits again")
    parser.add_argument("--no-group-loo", action="store_true", help="leave out the ELPD scores")
    parser.add_argument("--data-root")
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args(argv)

    df = data.load_model_table(data_root=args.data_root)
    if args.refit:
        root = args.refit
        for name in SPECS:
            refit(name, df, root)
    else:
        root = Path.home() / ".cache" / "unwrap-fits" / REVISION
        pinned.fetch(root, SHA256, REVISION, download=True, repo=pinned.FITS_REPO)
    fits = {MAIN: fit.load_pinned(fit.TREATMENT, meta=fit.treatment_meta(),
                                  data=df[fit.TREATMENT_COLUMNS])}
    fits |= {name: az.from_netcdf(root / FILES[name]) for name in SPECS}

    fit_rows, effect_rows, main_elpd = [], [], None
    for name, idata in fits.items():
        link = SPECS[name][0] if name in SPECS else "softplus"
        row = {"fit": name, **sampling(idata)}
        if not args.no_group_loo:
            loo = posthoc.group_loo_light(idata, df, kappa_link=link)
            main_elpd = loo.elpd_i if name == MAIN else main_elpd
            gain = loo.elpd_i - main_elpd
            row |= {"loio_elpd": loo.elpd, "max_pareto_k": loo.pareto_k.max(),
                    "gain_over_softplus": gain.sum(),
                    "gain_se": np.sqrt(gain.size * gain.var(ddof=1)),
                    "beetles_better": int((gain > 0).sum())}
        fit_rows.append(row)
        effect_rows += [{"quantity": q, "fit": name, **summarise(q, x)}
                        for q, x in effects(idata, link).items()]

    tables = {"link_effects": pd.DataFrame(effect_rows).sort_values("quantity", kind="stable")}
    if args.no_group_loo:
        print(pd.DataFrame(fit_rows).round(4).to_string(index=False))
    else:
        tables["link_fits"] = pd.DataFrame(fit_rows)
    args.out.mkdir(parents=True, exist_ok=True)
    for stem, table in tables.items():
        print(table.round(4).to_string(index=False))
        table.round(4).to_csv(args.out / f"{stem}.csv", index=False)


if __name__ == "__main__":
    main()
