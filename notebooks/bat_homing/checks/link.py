"""Do the bat results depend on the link for the concentration?

The study puts the concentration of the directed steps on a softplus scale.
This check refits the von Mises and uniform mixture with a log link instead,
once with priors that cover a similar range of concentrations and once with
wider ones.

Answer: with matched priors, no reported effect changes sign, or stops or
starts excluding zero. With wider priors, one difference that only just
includes zero (within 90 degrees of the goal, eye cover) just excludes it. The
log link predicts a new bat slightly better, by less than two standard errors
(ELPD +8.1, SE 4.9, better for 40 of 67 bats).

Read the saved fits and rewrite ``results/link_*.csv``. The ELPD scores
integrate over every bat's offsets, so run them on a GPU machine (about six
hours on a GTX 1080)::

    python notebooks/bat_homing/checks/link.py --data-root PATH

``--no-loio`` leaves out the ELPD scores and needs no bat tracks.
``--refit DIR`` samples the fits again, saves them in ``DIR`` and reads those.
"""
import argparse
from pathlib import Path
import sys

import arviz as az
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import vonmises

STUDY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STUDY.parent))

from unwrap import pinned  # noqa: E402
from unwrap.circular import linear_hdi, stack_draws  # noqa: E402
from unwrap.inference import GroupEffect, loo_group_marginal  # noqa: E402
from unwrap.link.numpy import softplus  # noqa: E402

from bat_homing import fit, models  # noqa: E402

RESULTS = Path(__file__).parent / "results"
MAIN = "softplus"
TREATMENTS = ("control", "eye cover", "+ magnet", "+ anosmia")

#: The saved fits: jgraving/unwrap-fits, branch ``prior-and-link-checks``. The
#: softplus one is the study's model, sampled again on the same machine as the
#: others.
REVISION = "f7072bd4ec4aa47ff2d29191da3eba4ebfd82019"
FILES = {
    MAIN: "checks/link/bats_softplus.nc",
    "log": "checks/link/bats.nc",
    "log, wider priors": "checks/link/batsw.nc",
}
SHA256 = {
    "checks/link/bats_softplus.nc":
        "56d2c45f2dadf586894d50a2fd48efa471bc083ce98a5f5e89f0b5dd90d14ff0",
    "checks/link/bats.nc":
        "4e2decf11188f207aaa78ef2d3e394da2e0eca91ec2934fa1e5dba815918cf5a",
    "checks/link/batsw.nc":
        "94c977f0798ce338f5dd770164650c14e748117569cf4934b96af1175780e778",
}

#: Link, and the prior SD shared by the concentration's intercept, treatment
#: effects and between-bat SD. The intercept's prior median is a concentration
#: of 5 in every fit.
SPECS = {
    MAIN: ("softplus", 1.0),
    "log": ("log", 0.25),
    "log, wider priors": ("log", 0.5),
}


def build(name, df_track):
    """The mixture with the link and concentration priors of ``name``."""
    link, sd = SPECS[name]
    return models.vmu_model(df_track, concentration_link=link, concentration_sd=sd)


def refit(name, df_track, folder):
    import pymc as pm

    model = build(name, df_track)
    keep = [v.name for v in model.unobserved_RVs if v.name not in fit.VMU_STRIPPED_POSTERIOR]
    with model:
        idata = pm.sample(**fit.VMU_SAMPLER, random_seed=fit.SEED, progressbar=False,
                          var_names=keep)
    path = folder / FILES[name]
    path.parent.mkdir(parents=True, exist_ok=True)
    idata.to_netcdf(path)


def _with_control(contrasts):
    """Treatment contrasts with a first column of zeros for the control."""
    return np.column_stack([np.zeros(len(contrasts)), contrasts])


def effects(idata, link):
    """Each treatment minus control, for a bat with its own offsets at zero."""
    inverse = {"softplus": softplus, "log": np.exp}[link]
    mu = (stack_draws(idata.posterior["mu0"])[:, None]
          + _with_control(stack_draws(idata.posterior["mu_treat"])))
    kappa = inverse(stack_draws(idata.posterior["eta_kappa0"])[:, None]
                    + _with_control(stack_draws(idata.posterior["kappa_treat"])))
    weight = expit(stack_draws(idata.posterior["logit_p0"])[:, None]
                   + _with_control(stack_draws(idata.posterior["beta_treat"])))

    def within(degrees):
        """Probability that a directed step is within ``degrees`` of the goal."""
        half = np.radians(degrees)
        return vonmises.cdf(half - mu, kappa) - vonmises.cdf(-half - mu, kappa)

    quantities = {"directed steps within 30 degrees of the goal": within(30),
                  "directed steps within 90 degrees of the goal": within(90),
                  "concentration of directed steps": kappa,
                  "share of directed steps": weight}
    return {(q, TREATMENTS[t]): x[:, t] - x[:, 0]
            for q, x in quantities.items() for t in range(1, len(TREATMENTS))}


def loio(idata, df_track, link, thin=4):
    """Leave-one-bat-out ELPD, each bat's three offsets integrated out."""
    idata = idata.isel(draw=slice(None, None, thin))
    _, treatment, _ = models.indices(df_track)

    def predictor(intercept, contrasts):
        return (stack_draws(idata.posterior[intercept])[:, None]
                + _with_control(stack_draws(idata.posterior[contrasts]))[:, treatment])

    return loo_group_marginal(
        idata, df_track["tag"].astype(str).to_numpy(),
        y=df_track["HeadingRadians"].to_numpy(float),
        mu=predictor("mu0", "mu_treat"), eta=predictor("eta_kappa0", "kappa_treat"),
        weight_eta=predictor("logit_p0", "beta_treat"),
        effects=[GroupEffect("mu", kappa="mu_tag_kappa"),
                 GroupEffect("kappa", sigma="sigma_kappa_tag"),
                 GroupEffect("weight", sigma="sigma_p_tag")],
        kappa_link={"softplus": "softplus", "log": "exp"}[link], backend="jax")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-root", type=Path, help="unwrap-data checkout")
    parser.add_argument("--refit", type=Path, metavar="DIR", help="sample the fits again")
    parser.add_argument("--no-loio", action="store_true", help="leave out the ELPD scores")
    parser.add_argument("--out", type=Path, default=RESULTS)
    args = parser.parse_args(argv)

    df_track = None
    if args.refit or not args.no_loio:
        if args.data_root is None:
            parser.error("--data-root is needed to refit or to score the fits")
        from bat_homing import figure_core
        _, df_track, _ = figure_core.model_table(args.data_root)
    if args.refit:
        root = args.refit
        for name in SPECS:
            refit(name, df_track, root)
    else:
        root = Path.home() / ".cache" / "unwrap-fits" / REVISION
        pinned.fetch(root, SHA256, REVISION, download=True, repo=pinned.FITS_REPO)

    fit_rows, effect_rows, main_elpd = [], [], None
    for name, (link, _) in SPECS.items():
        idata = az.from_netcdf(root / FILES[name])
        row = {"fit": name, **fit.gates(idata)}
        if not args.no_loio:
            loo = loio(idata, df_track, link)
            main_elpd = loo.elpd_i if name == MAIN else main_elpd
            gain = loo.elpd_i - main_elpd
            row |= {"loio_elpd": loo.elpd, "max_pareto_k": loo.pareto_k.max(),
                    "gain_over_softplus": gain.sum(),
                    "gain_se": np.sqrt(gain.size * gain.var(ddof=1)),
                    "bats_better": int((gain > 0).sum())}
        fit_rows.append(row)
        for (quantity, treatment), x in effects(idata, link).items():
            lo, hi = linear_hdi(x, 0.9)
            effect_rows.append({"quantity": quantity, "treatment_minus_control": treatment,
                                "fit": name, "mean": x.mean(), "hdi_low": lo, "hdi_high": hi})

    tables = {"link_effects": pd.DataFrame(effect_rows).sort_values(
        ["quantity", "treatment_minus_control"], kind="stable")}
    if args.no_loio:
        print(pd.DataFrame(fit_rows).round(4).to_string(index=False))
    else:
        tables["link_fits"] = pd.DataFrame(fit_rows)
    args.out.mkdir(parents=True, exist_ok=True)
    for stem, table in tables.items():
        print(table.round(4).to_string(index=False))
        table.round(4).to_csv(args.out / f"{stem}.csv", index=False)


if __name__ == "__main__":
    main()
